# Reader performance improvements

This document describes the changes made to the reading part of `ofReader`
(`readOpenFOAMFile` and everything it calls) to make it faster, what else
changed along the way, and how the result was checked.

## Result in short

Measured with the post-processing run that motivated the work: 10 MPI ranks,
each reading 34 ASCII fields of one time directory with 18.6 million cells.

| Version | "Eulerian read" (slowest of 10 ranks) |
|---|---|
| Before | 209.8 s |
| New reader, without the compiled parser | 93.4 s |
| New reader, with the compiled parser | 15.4 s |

That is about 14 times faster. Existing calls of `readOpenFOAMFile` did not
have to be changed, and the returned values are identical to those of the old
reader.

For a single ASCII scalar field of that case (`H2O2`, 258 MB) on one core the
time went from 6.33 s to 0.33 s.

## Why the old reader was slow

1. **ASCII values were converted one at a time in Python.** Every value went
   through its own `readline`, a number conversion and an assignment into the
   array. For vectors each line was additionally split three times.
2. **Binary files were read in small pieces.** Scalars and labels were read
   1000 values at a time and vectors 500 at a time, each piece copied into a
   pre-allocated array, with a progress bar per file. Particle positions were
   read one particle at a time with four separate read calls.
3. **Every file was opened three times**, twice in text mode only to find the
   header and the number of values.
4. **Decomposed cases were stitched together step by step.** After each
   processor the whole array read so far was copied again, and the case
   directory was listed twice per call.

## What changed

### One pass per file

Each file is now opened once in binary mode. The header and the start of the
data block are found in the first 64 kB, and the data is then read from that
position.

The start of the data block is located explicitly. For fields, the reader
looks for the `internalField` entry. Before, it took the first line that
consisted only of a number, which is wrong for uniform fields (see
"Corrected behaviour" below).

### ASCII files: a compiled parser

Converting text to numbers is the real cost of reading an ASCII file, so this
part is now done by a small C extension, `ofReader/_fastParse.c`.

- The file is read in chunks of 4 MB into one buffer. The C code converts the
  numbers of each chunk and writes them directly into the result array, so no
  intermediate copies are made.
- It handles scalar and label lists, vectors and particle positions. Brackets
  are treated as separators, and the end of the list is found while parsing.
- Numbers are converted with the Eisel-Lemire algorithm (D. Lemire, "Number
  Parsing at a Gigabyte per Second", 2021). It gives the correctly rounded
  value, i.e. exactly the same result as Python's `float()`. The rare numbers
  it cannot decide, and special values such as `nan` and `inf`, are passed to
  Python's own conversion.
- The parser makes no assumption about a specific case. It does not depend on
  the write precision, the size of the values or the number of cells.

The extension is optional. If it is not available, the reader falls back in
this order:

1. the compiled parser,
2. `pyarrow`, for large lists with one value per line (scalars and labels),
3. numpy, which reads the list in large blocks instead of value by value.

All three give the same values. When a large file ends up being parsed by
numpy, a warning is printed once, because that is several times slower.
The parser in use can be queried:

```python
from ofReader.ofFileReader import asciiParser
print(asciiParser())  # 'compiled', 'pyarrow' or 'numpy'
```

### Binary files: one read per block

Scalars, vectors and labels are read with a single call. Particle positions
are read in one go as fixed-size records, instead of one particle at a time.
The compact face list of a binary mesh is read with two block reads.

### Decomposed cases

The processor directories are counted in one pass over the case directory,
and the data of all processors is joined once at the end.

### Progress bars and messages

The progress bars were removed from the reader. The "Reading ..." messages
are still controlled by `printInfo`. The "Allocate space ..." messages when
reading a binary mesh are gone.

## Corrected behaviour

These cases crashed or returned wrong data before and now work:

- **Uniform fields** (`internalField uniform 0;`). The reader returns a full
  array with the number of cells of the mesh, which it takes from the header
  of `constant/polyMesh/owner`. The old reader crashed on such files or could
  return the values of a boundary patch instead.
- **Short lists written in one line**, e.g. `3(1 2 3)`, **empty lists** `0()`
  and **lists of identical values** `7{0.25}`. These occur for example in
  processor directories with few or no particles.
- **Truncated or damaged files** raise a `ValueError` that states how many
  values were expected and how many were found.

## New function: `readFields`

`readFields(casePath, time, fieldNames)` reads several fields of the same
kind from one time directory into a single array of shape
`[nFields, nValues]`. It is not needed for the speed-up above, but it avoids
stacking the fields afterwards.

- `dtype=np.float32` stores the result in single precision to halve the
  memory. By default the precision of the files is kept.
- `decomposed=True` reads the processor directories. The cells are sorted
  with `cellProcAddressing`, so the result has the cell order of the
  reconstructed mesh. `meshOrder=False` keeps the order in which
  `readOpenFOAMFile` returns decomposed data.

## Compatibility

- `readOpenFOAMFile` has the same arguments and returns arrays of the same
  shape and data type as before. Fields written with 64-bit scalars are
  returned as 64-bit.
- The helper functions of the old reader (`readScalarField`,
  `readVectorFieldASCII`, `readBinaryDataBlock`, ...) still exist with the
  same arguments.
- `time` may now also be given as a string, e.g. `'0.000457635'`.

## Installation

`setup.py` builds the C extension together with the wheel. This needs a C
compiler and the Python headers (`python3-dev`) on the machine where the wheel
is built. If the extension cannot be compiled, the installation still
succeeds and the reader uses `pyarrow` or numpy.

`Install.sh` now installs the wheel that was just built, because the name of
the wheel depends on the platform once it contains compiled code. To update an
installed version:

```bash
./Install.sh --force-reinstall --no-deps
python3 -c "from ofReader.ofFileReader import asciiParser; print(asciiParser())"
```

The second command should print `compiled`.

## How it was checked

- **Old against new reader.** Every file type of the test case and generated
  ASCII and binary files (scalars, vectors, labels with 32 and 64 bit,
  particle positions, face lists, decomposed reads) were read with the old and
  the new reader. Values, shapes and data types are identical, with each of
  the three parsers.
- **Real data.** Fields of the 18.6-million-cell case (`H2O2`, `T`, `Cy`)
  are identical between the old and the new reader.
- **The compiled parser against Python.** More than 60 million generated
  numbers were converted and compared bit by bit with Python's `float()`:
  the full range of exponents, up to 19 digits, subnormal numbers, values
  exactly halfway between two doubles, `nan` and `inf`. There was no
  difference. The table of powers of ten used by the algorithm was compared
  with the published table of the Go standard library.
- **Tests.** `tests/test_ofFileReader.py` covers the ASCII and binary types
  with all three parsers, chunk borders, uniform and short lists, truncated
  files and `readFields`.

## Measurements

One core, files already in memory, 18.6 to 20 million cells.

| File | Old reader | numpy | pyarrow | Compiled parser |
|---|---|---|---|---|
| ASCII scalar field | 4.6 s | 1.7 s | 0.7 s | 0.35 s |
| ASCII scalar field with very small values | 6.5 s | 3.3 s | 0.7 s | 0.38 s |
| ASCII vector field | 20.6 s | 5.9 s | 5.9 s | 1.0 s |
| Binary scalar field | 0.18 s | | | 0.03 s |

With the compiled parser about 80 % of the time of an ASCII file is the
conversion of text to numbers, at roughly 1 GB of text per second, and the
rest is reading the file. The cost per value does not depend on the size of
the file: a file with 1 million cells takes 16 ms.

Reading all 34 fields of one time directory of the real case takes 10.6 s on
one core with the files in memory and 13.5 s when they come from disk.

## Tried and not kept

- **A cache of the read fields as numpy files.** It only helps when the same
  time directory is read again and it needs considerable disk space. As each
  directory is read once, it was removed.
- **Further tuning of the C parser** (converting eight digits at once, finding
  the parts of a number for 32 characters at once). On the real files this
  gave no gain or was slower, so the simple version was kept.
- **Read-ahead hints to the operating system and memory-mapped files.** No
  measurable difference.

## What remains slow

- **ASCII itself.** Writing the fields in binary (`writeFormat binary` in
  `controlDict`) removes the conversion completely. The files are also
  smaller, about 149 MB instead of 258 MB per field of the case above.
- **Face lists.** Each face is still returned as its own small array, which
  needs a Python loop over all faces.
- **ASCII files written with 32-bit scalars** are parsed with numpy.
- Not changed at all: `fvMesh`, `MapParticleToPlane`, `samplePlaneReader`,
  `sampleLineReader` and `ofFileWriter`. Collated cases (`processors`
  directories) are still not supported.
