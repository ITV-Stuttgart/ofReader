# ofReader - Python Library for OpenFOAM

Read OpenFOAM fields, meshes, particle data, and sampled lines/planes in Python.
Write complete scalar or vector volume fields in ASCII or binary format.

## Installation

```bash
python3 -m pip install .
# Optional alternative ASCII parser:
python3 -m pip install '.[fast]'
```

The project uses `pyproject.toml` metadata. `setup.py` builds the optional C ASCII
parser when a compiler and Python headers are available. `./Install.sh` passes
its arguments to pip, for example `./Install.sh --force-reinstall --no-deps`.

## Read fields

The default API returns NumPy arrays, including for volume fields:

```python
from ofReader import readOpenFOAMFile, readFields

U = readOpenFOAMFile('/path/to/case/0.005/U', printInfo=False)
U = readOpenFOAMFile('/path/to/case', fileName='U', time='0.005', decomposed=True)
m = readOpenFOAMFile('/path/to/case', fileName='m', time='0.005',
                     decomposed=True, lagrangianCloud=1)
Y = readFields('/path/to/case', '0.005', ['H2', 'O2', 'H2O'])
```

`readFields` returns `[nFields,nCells]` for scalars or `[nFields,nCells,3]` for
vectors. It can read directly into `dtype=np.float32`. For decomposed cases it
uses `cellProcAddressing` to restore mesh order by default; `meshOrder=False`
concatenates processor data, as `readOpenFOAMFile` does. Pass time directory names
as strings to preserve their exact spelling.

## Read, scale, and write a complete velocity field

Use `readBoundary=True` to return an `ofVolField` with `internal_data`, `boundary`,
`header`, and `dimensions`. This explicit option keeps existing array-based
postprocessing scripts compatible. The earlier `main` branch returned an
`ofVolField` automatically; callers using that API should add this option.

```python
from ofReader import readOpenFOAMFile, writeOpenFOAMFile

field = readOpenFOAMFile('/path/to/U_DNSbinary', readBoundary=True, printInfo=False)
field.internal_data *= 0.5  # Example factor

# If prescribed boundary velocities should also scale, edit those explicitly:
for name in ('top', 'bottom'):
    field.boundary[name].data *= 0.5
    field.boundary[name].fieldInf *= 0.5

# Keep the original format, or choose 'ASCII' or 'binary'.
field.header.format = 'binary'
writeOpenFOAMFile('/path/to/scaled/U', field.header, field.internal_data,
                  field.boundary, field.dimensions)
```

The destination directory must already exist. Patch types, uniform/nonuniform
values, and other entries are preserved, including `gamma`, `lInf`, unknown
properties, and nested dictionaries. Patches without values, such as cyclic,
empty, and zeroGradient, are retained. `.boundary.patches` is a dictionary;
`.boundary['top'].data` accesses a patch value. Scaling applies only to values
you explicitly modify; dimensionless coefficients and length parameters stay
unchanged. Boundary-aware reading requires a reconstructed volume field.

For a new field use `FileHeader()` and `ofBoundaryData()` from `ofReader`:
set `header.type = 'volVectorField'` or `'volScalarField'`, add patches with
`boundary.addPatch(name, type)`, and pass seven dimension exponents to the writer.
`ofFileFormat` remains available as the older name for `FileHeader`.

## Other readers and mapping

```python
from ofReader import sampleLineReader, readOpenFOAMDictionary
from ofReader.fvMesh import fvMesh

data = sampleLineReader('/path/to/line_alpha.liquid_k_rho_sigma.csv')
settings = readOpenFOAMDictionary('/path/to/cloudProperties')
mesh = fvMesh('/path/to/case')
centers = mesh.centers()
```

`fvMesh` can be slow; for cell centers alone consider OpenFOAM's
`postProcess -func writeCellCentres`. `samplePlaneReader` supports planes from
the companion `samplePlane` tools.

```python
from ofReader import MapParticleToPlane

mapper = MapParticleToPlane()
mapper.createPlane(pos=positions, coords=(0, 1), cylinderDomain=True)
mapper.map(positions, particle_values)
mapper.writeVTKFile('sampledPlane.vtk')
```

Plotting dependencies load when the visualization helpers are used.

## Performance and limits

```python
from ofReader.ofFileReader import asciiParser
print(asciiParser())  # 'compiled', 'pyarrow', or 'numpy'
```

The compiled parser reads scalar/vector lists and particle coordinates in chunks.
Without it, large scalar lists can use optional `pyarrow`; other lists use NumPy.
Malformed numeric input raises an error. For Arrow threading set
`ofReader.ofFileReader.parseThreads = True`. Binary fields avoid ASCII parsing.
See [PERFORMANCE.md](PERFORMANCE.md) for measurements and methodology.

`.gz` decompression, collated processor directories, and MSB byte order are not
supported. Boundary entries are preserved literally; dictionary directives and
external includes are not expanded. Dictionary reading does not evaluate
OpenFOAM expressions.

## Tests

```bash
python3 -m pytest -q
```
