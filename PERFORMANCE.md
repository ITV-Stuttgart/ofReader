# Raw field reading: 2026-10-28

These changes target reading and processing a simulation once. No parsed-field
cache is used. The input simulation was not modified. Benchmark scripts, baseline
source/builds, array references, profiles, JSON results and CSVs are under
`/tmp/pyof-parser-loop`; none are repository fixtures or committed artifacts.

## Workload and environment

The supplied CaseC1 Reynolds400 case has 665,856 Eulerian cells, approximately
660,000 particles per saved time and five nonzero saved times. The baseline is
ofReader `8793cf9f76257b31d6d95c9b647149a03e88e1db`, with PostProcessingOpenFOAM
`1be2b1332e12e444e6cad335313e489c9bb98d82`. Both reader extensions were built
with the same system Python 3.10 headers and GCC 11.4, using the default `-O2`
compiler settings. No new dependency was added.

Measurements used Python 3.10.12, NumPy 2.1.3, SciPy 1.14.1, mpi4py 4.0.1,
Cantera 3.1.0 and pandas 2.2.3 on an AMD Ryzen 7 5700G / Linux 6.8 machine.
`OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS` and `MKL_NUM_THREADS` were all `1`.
Parser comparisons were pinned to CPU 4; complete processing used the available
CPUs with one numeric-library thread. Module and extension paths are printed and
recorded in every benchmark. The existing checkout's Python 3.11 extension cannot
serve Python 3.10: build for the interpreter actually being tested.

## Bottlenecks and implementation

An initial compiled scalar read took about 12 ms, including approximately 10 ms in
the C scanner and under 1 ms in file I/O. Positions took about 56 ms: approximately
47 ms scanning, 4 ms reading and 4 ms copying coordinates out of a temporary
matrix. Header detection was insignificant on these files. Full processing also
spends substantial time computing binned moments and PDFs; parser gains do not
accelerate those calculations.

- Significant digits are scanned within a fixed mantissa capacity, two at a time,
  removing a capacity/leading-zero update from every digit. Existing correctly
  rounded conversion and its Python fallback remain in use.
- A specialized compiled positions scanner validates the complete numeric record
  but stores only its first three components. It carries component offsets across
  chunks and avoids both a full coordinate/addressing matrix and its output copy.
  Ordinary scalar/vector scanning is specialized separately to avoid paying for
  coordinate selection on each token.
- `MapParticleToPlane` loads plotting dependencies on demand. Its public class
  export remains available. This improves initial import cost and process memory;
  it is separate from numeric parsing.
- C parser errors now propagate. The previous retry through NumPy could accept
  malformed trailing tokens after the declared value count. Long decimal tokens
  and full signed 64-bit label limits are handled directly, preserving valid
  inputs that previously needed that retry.
- PostProcessingOpenFOAM avoids concatenating singleton particle-field lists.
  Multiple-cloud and decomposed ordering remain unchanged. This is an assembly
  improvement, separate from raw-file conversion.

Two eight-digit scanning experiments were rejected after real-file regressions.
Separate-process timings also showed large frequency/load drift, so the final
parser comparison alternates reader order within one process. Each extension is
loaded from its own recorded package path. Startup and memory are measured in
separate processes, where only one reader is loaded.

## Raw ASCII timings

Median milliseconds. Each first-read comparison advises clean-page eviction with
`POSIX_FADV_DONTNEED` immediately before reading. All seven reads per version
fetched at least the file's complete size according to `/proc/self/io`
`read_bytes` (9.25 / 33.53 / 9.20 / 39.96 / 35.44 / 52.31 MB respectively).
Warm figures are medians of 31 alternating reads per version. Timers exclude
validation, array persistence and import work. Eviction is advisory; these are
local filesystem observations, not guarantees about a cluster filesystem.

| Field | First read before | First read after | Warm before | Warm after |
|---|---:|---:|---:|---:|
| Eulerian T, scalar | 15.34 | 15.14 | 11.33 | 10.91 |
| Eulerian U, vector | 54.77 | 52.53 | 42.61 | 39.16 |
| Particle T, scalar | 15.68 | 15.15 | 11.78 | 11.14 |
| Particle positions | 70.68 | 61.84 | 55.60 | 46.96 |
| Particle toPos, vector | 59.70 | 55.15 | 44.81 | 40.38 |
| Particle coordinates | 106.59 | 90.80 | 86.54 | 71.27 |

The scalar gain is small. Positions improve about 13% on an uncached read and
16% with warm file pages. The coordinates file retains the baseline's behavior
of returning its first three components; this change does not reinterpret its
barycentric/topological record as Cartesian positions.

## Complete single-pass processing

Three fresh processes per version each processed all five saved times once.
Before each run, clean pages of the saved-time inputs were evicted. Each run
fetched approximately 1.478 GB of Eulerian and 1.388 GB of particle input from
storage. Static-coordinate caching was enabled as in the existing workflow;
parsed-field caching was disabled. Species, vectors, conditional statistics,
conditional pairs, RMS, PDFs, averages and random sampling were enabled.

| Measurement, seconds | Before, median (range) | After, median (range) |
|---|---:|---:|
| Eulerian constructor + processing | 5.34 (5.07–5.53) | 5.08 (5.04–5.24) |
| Lagrangian constructor + processing | 4.88 (4.80–5.09) | 4.46 (4.30–4.47) |
| Whole process, including imports and CSV writing | 12.23 (11.79–12.50) | 11.02 (11.02–11.12) |

CSV writing remained about 0.23 s per family. Whole-process improvement is about
10%, including initial import savings; it must not be attributed entirely to the
parser. Median complete-process peak RSS fell from 487.5 to 405.0 MiB.

## Memory

Fresh processes, one raw field read, no array comparison, output-array persistence
or repeated reads. RSS includes imports. The increment is relative to RSS after
imports, so it helps separate parser allocations from deferred plotting imports.

| Field | Before peak MiB | After peak MiB | Before read increment MiB | After read increment MiB |
|---|---:|---:|---:|---:|
| Scalar T | 167.8 | 82.1 | 9.5 | 9.4 |
| Vector U | 177.8 | 92.2 | 19.5 | 19.3 |
| Positions | 193.3 | 92.1 | 35.6 | 19.2 |
| Coordinates | 208.6 | 92.2 | 50.7 | 19.3 |

## Correctness and limits

All 420 supported fields at all five nonzero saved times match baseline shape,
dtype and SHA-256 of ordered array bytes, including positions, toPos, coordinates,
velocity, labels and scalar species. Twenty-five files are outside the baseline
reader's supported classes: five `phi` fields and twenty dictionaries. All 650
deterministic processing CSVs match byte-for-byte; random samples are excluded.
The inspected real-case validation driver also passed 70 independently recomputed
conditional mean/RMS, conditional-pair, averaged mean/RMS and PDF comparisons.

The reader suites pass 79 tests; five optional pyarrow tests are skipped because
pyarrow is absent. Coverage includes NumPy fallback, small chunks, empty/single
particle lists, trailing component counts, float32 destinations, binary formats,
uniform/nonuniform values, reconstructed/decomposed fields and malformed input.
The existing conversion stress test compares roughly 200,000 decimal tokens with
Python's float conversion, including signed zero and extreme exponents.
PostProcessingOpenFOAM passes all 163 tests in both the existing and pinned
dependency environments, including actual multi-rank parser-error aborts.

Gzip decompression, collated processor storage, MSB binary architecture and
surface/tensor field classes were not implemented by the baseline and are not
added here. Compression cache-fingerprint tests do not establish gzip support in
the raw reader. The real case is reconstructed and uses one cloud; decomposed
and multiple-cloud integration is tested with small actual files, not a supplied
decomposed production simulation. No cluster scaling claim is made.

## Reproduce this session

The temporary scripts are deliberately outside both repositories, as requested.
`compare_readers.py` accepts baseline and candidate repository roots and copies
the untouched baseline into a distinct package beneath its temporary output.
`benchmark_case.py` accepts a case and output folder; `--memory --field positions`
does one allocation measurement, while `--full --postprocessing REPO --repeat 1
--evict` measures a complete single pass. Always use a fresh output folder for
full processing. `run_experiments.py singlepass` records three fresh-process
baseline/candidate pairs; its local repository paths must be adjusted elsewhere.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLCONFIGDIR=/tmp/pyof-parser-loop/mpl MPLBACKEND=Agg
export PYTHONPATH=/home/itvsgs/OpenFOAM/itvsgs-v2406-int64/ofReader
/tmp/pyof-pinned-validation/bin/python /tmp/pyof-parser-loop/compare_readers.py \
  --before /tmp/pyof-parser-loop/baseline \
  --after "$PYTHONPATH" \
  --case /home/itvsgs/OpenFOAM/itvsgs-v2406-int64/PostProcessingOpenFOAM/SideStepping_Reynolds400_660k_1L1E_IndependentWiener \
  --output /tmp/pyof-parser-loop/recheck-paired
/tmp/pyof-pinned-validation/bin/python /tmp/pyof-parser-loop/run_experiments.py singlepass
```

Principal artifacts: `results/paired/results.json`,
`results/singlepass-final-{baseline,candidate}-{0,1,2}/`,
`results/{baseline,candidate}-memory-*/`, `results/*-field-hashes.json` and
`results/{baseline,candidate}-profile.prof`. Older trial and noisy CPU-0 results
remain separate and are not substituted for the paired measurements above.
