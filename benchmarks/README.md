# PFSS solve and field-line tracing benchmark

Run commands from the repository root. `benchmark_pfss.py` compares the direct
boundary-integral RK4 tracer with pfsspy's PFSS solve and the **Fortran**
streamtracer backend. The C++ pipeline is `magnetogram fieldline_trace`: a separate
scalar potential solve is not required. The existing `pfsspy_cr2077.py` custom-RK4
reference remains available for validation and is not the performance backend.

## Build and environment

Use a separate Python 3.11 environment. The pinned streamtracer 1.2.0 package
contains the Fortran implementation. Newer streamtracer releases can use Rust
even when their metadata or pfsspy wrapper calls them Fortran, so the backend
implementation must be checked. This source installation requires a Fortran
compiler and the compatible legacy build tooling below. The C++ build requires
a C++17 compiler, CMake, and zlib.

```sh
python3.11 -m venv .venv-benchmark-fortran
.venv-benchmark-fortran/bin/python -m pip install numpy==1.26.4 setuptools==59.8.0 wheel==0.48.0
.venv-benchmark-fortran/bin/python -m pip install streamtracer==1.2.0 --no-build-isolation
.venv-benchmark-fortran/bin/python -m pip install -r benchmarks/requirements.txt
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

On the tested Mac, gfortran 16 could not link using the selected Command Line
Tools SDK. The Fortran package built successfully with the installed Xcode
26.2 SDK and explicit linker flags. If the source build fails with an SDK/linker
error, replace its installation line with the equivalent below, using an SDK
that exists on your machine:

```sh
BENCHMARK_SDK=/Applications/Xcode.app/Contents/Developer/Platforms/MacOSX.platform/Developer/SDKs/MacOSX26.2.sdk
SDKROOT="$BENCHMARK_SDK" LDFLAGS="-L${BENCHMARK_SDK}/usr/lib -isysroot ${BENCHMARK_SDK}" \
  .venv-benchmark-fortran/bin/python -m pip install streamtracer==1.2.0 --no-build-isolation
```

The tested installation used `uv pip install --python
.venv-benchmark-fortran/bin/python --no-build-isolation streamtracer==1.2.0`
with those same environment variables; the pip command above uses the same
source-build configuration.

The harness sets OpenMP, BLAS, and Numba thread limits before numerical imports;
workers run sequentially in fresh processes. Each worker records requested
limits, loaded thread libraries, process wall time, and peak RSS. A requested
14-thread profile does not guarantee that streamtracer runs on 14 threads.
Preparation saves `environment.json` and a complete `requirements-freeze.txt`.

## Prepare identical boundaries and seeds

For a registered JSOC email, acquire the HMI polar-filled radial synoptic map for
the rotation containing 2024-05-08 through SunPy/Fido:

```sh
JSOC_EMAIL=your-registered-email@example.org .venv-benchmark-fortran/bin/python benchmark_pfss.py prepare \
  --download-hmi --outdir benchmarks/results
```

Alternatively, use an existing HMI download, including an extension-HDU or
compressed FITS image:

```sh
.venv-benchmark-fortran/bin/python benchmark_pfss.py prepare \
  --hmi-file /absolute/path/to/hmi.fits --outdir benchmarks/results
```

Without either HMI option, preparation uses `initial_data/cr2077.gz` and records
HMI as unavailable. `--gong-file` overrides that source. HMI network failures
are saved in `hmi_acquisition.json` and do not prevent preparing GONG. An HMI
file is accepted only after its rotation and header observation interval are
verified against the requested date; provenance includes the frozen record,
query/export metadata, source checksum, dimensions, and original header.
Acquisition and map generation are outside benchmark timing.

The default common ladder is `90x45,180x90,360x180` (longitude × latitude).
`--resolutions` changes it. `--hmi-resolutions` adds the default
`600x240,720x360,900x360,1200x480` HMI candidates. Each map is reduced directly
from its source by conservative overlap in longitude and sine latitude.
Nonfinite source values become zero; the equal-area mean is removed. GONG is
never upsampled. Both backends read the same float64, primary-HDU, gzipped,
canonical full-Sun CEA FITS artifact. Metadata records orientation, units,
removed mean, residual signed flux, and unsigned flux.

Preparation calculates memory before HMI acquisition. At `nrho=120`, the native
3600×1440 HMI retained-array estimate is about 56.2 GiB, before temporaries;
native computation is excluded from the default ladder. The initial worker
budget is

```text
24 * 8 * (nphi + 1) * (ntheta + 1) * (nrho + 1) + 1 GiB
```

Cases must fit below 60% of physical RAM and available RAM minus 2 GiB.
`--memory-limit GIB` adds a lower ceiling. Memory is rechecked before launch and
live process-tree RSS can terminate a worker. Excluded cases retain their
dimensions and status, and can become eligible when memory availability changes.
Preparation itself writes the small surface maps even for excluded volumetric
cases. Use a new output directory when changing the source or preparation
configuration; existing artifacts are checksum protected.

Seeds are one scrambled Sobol sequence (`seed=20772284`) uniform in spherical
area, in ordered Cartesian solar-radius units. Defaults use 3,072 seeds with
prefix milestones 192, 768, and 3,072. `--seed-milestones` controls preparation
and run prefixes; prepare at least the largest prefix to be run.

## Run and resume

```sh
.venv-benchmark-fortran/bin/python benchmark_pfss.py run \
  --outdir benchmarks/results --resume
```

Defaults are `nrho=120`, thread profiles `1,14`, three measured repetitions,
warm-up cases, 600 seconds per worker, and 3,600 seconds per invocation. Shared
small-seed comparisons are prioritized before cumulative and larger HMI cases;
backend order alternates deterministically across repetitions. Warm-ups are
excluded from summaries. Each fresh process can still incur first-call/JIT
initialization; the report records this instead of implying every worker is
already warm.

Useful controls are `--threads 1,14`, `--repetitions 3`, `--timeout 600`,
`--invocation-timeout 3600`, `--memory-limit 8`, `--datasets gong hmi`,
`--backends cpp pfsspy`, `--nrho 120`, `--seed-milestones 192,768,3072`, and
`--no-warmup`. Resume skips only completed workers with matching input,
settings, code/build, and environment fingerprints. Failed or interrupted
workers restart from their first seed; their earlier raw attempt remains in
`measurements.jsonl`. Completed batch checkpoints from interrupted workers
remain usable in the report.

A small invocation producing a usable GONG report is:

```sh
.venv-benchmark-fortran/bin/python benchmark_pfss.py prepare \
  --outdir benchmarks/results-quick --resolutions 90x45 \
  --seed-milestones 192
.venv-benchmark-fortran/bin/python benchmark_pfss.py run \
  --outdir benchmarks/results-quick --datasets gong --threads 1 \
  --seed-milestones 192 --repetitions 1 --timeout 600 \
  --invocation-timeout 900 --resume
```

For a larger HMI-only run after acquisition/preparation:

```sh
.venv-benchmark-fortran/bin/python benchmark_pfss.py run \
  --outdir benchmarks/results --datasets hmi --threads 1 \
  --seed-milestones 192 --repetitions 1 --invocation-timeout 1800 --resume
```

## Workload and timing

Both models use `R_ss=2.5` and seeds at radius 1.06. C++ uses its existing RK4
arithmetic and stopping rules, with footpoint radius 1.03, arc-length step
0.003481428, and 10,000 steps per direction. FortranTracer uses `step_size=0.5`
relative to its log-r grid spacing and 10,000 steps per direction, with native
photospheric/polar stopping rules. These step sizes and domains differ, so
timings do not establish equal accuracy.

The cached adapter constructs one VectorGrid per solved pfsspy field and reuses
it for all batches. Default milestones use batches of 192. Custom milestones
that are not divisible by 192 use their greatest common divisor with 192 to
allow matching C++ checkpoints; that changes the workload and is fingerprinted.
Separately measured cold public-API cases include ordinary
lazy field/grid construction and result conversion in their public trace time;
they are labelled and excluded from the prepared-grid plots.

Recorded stages are boundary load/preparation, solve, tracer/seed setup,
integration, coordinate/result conversion and diagnostics, and serialization.
At milestone K, cumulative computation is:

```text
T(K) = boundary + solve + tracer setup
     + integration through K + conversion through K
```

C++ solve is reported as “not required.” Serialization, imports, and other
process startup overhead are separate. JSONL checkpoints flush after completed
batches. Timeout limits are never used as measured durations; unfinished work
is explicitly listed. Peak RSS is sampled independently at 50 ms intervals,
with the Python worker also saving its OS high-water mark.

## Report and artifacts

`run` generates the report automatically. Regenerate it after validation or
accuracy diagnostics with:

```sh
.venv-benchmark-fortran/bin/python benchmark_pfss.py report --outdir benchmarks/results
```

`report.md`, `summary.csv`, and PNG/PDF figures show stage times versus pixel
count, cumulative solve-once T(K), integration throughput, and RSS, separated by
dataset and thread profile. Compare only matching numerical settings and
fingerprints. No speed crossover is inferred from unmeasured points.

`manifest.json` contains prepared/excluded cases and canonical-input provenance.
`runs/<case>/<fingerprint>/` contains configurations/namelists, logs, raw stage
checkpoints, `result.json`, per-seed termination diagnostics, and representative
paths. `measurements.jsonl` is the append-only history of attempted workers.
`validation.json` and `accuracy.json`, when generated, are included in the
report; absent checks remain explicitly incomplete. Generated directories and
the isolated environment are gitignored; original sources and the unrelated
plotting edit are preserved.

## Validation and sensitivity

```sh
.venv-benchmark-fortran/bin/python -m unittest discover -s tests -p test_benchmark_pfss.py -v
.venv-benchmark-fortran/bin/python benchmarks/validate_pfss.py --outdir benchmarks/results
```

The validation command accepts `--solver` and `--timeout` overrides, writes
`validation.json` plus synthetic artifacts/logs under `validation/`, and exits
nonzero if required checks fail. Checks cover analytic PFSS dipoles, asymmetric
pixel/coordinate orientation, cached/public tracer parity, ordinary versus
batched C++ arithmetic/serialization, and forced step-budget exhaustion. The
unit suite exercises control-flow behavior including timeout, memory gates,
download failure, and resume. Real-map accuracy and step/radial sensitivity are
separate from timed workers; use `accuracy_pfss.py --help` for its settings.

```sh
.venv-benchmark-fortran/bin/python benchmarks/accuracy_pfss.py \
  --outdir benchmarks/results
.venv-benchmark-fortran/bin/python benchmarks/accuracy_pfss.py \
  --outdir benchmarks/results --sensitivity --resume --threads 1 \
  --timeout 600 --invocation-timeout 1800
.venv-benchmark-fortran/bin/python benchmark_pfss.py report --outdir benchmarks/results
```

The first command compares representative paths from matching current timed
artifacts. The sensitivity command uses the first 24 Sobol seeds in the smallest
prepared case per dataset; repeated `--case gong_90x45 --case hmi_90x45` overrides
that selection. It runs C++ at its base/half step and FortranTracer at steps
0.5/0.25 for `nrho=60/120`, saving monitored workers in `accuracy_runs/` and
metrics in `accuracy.json`. `--memory-limit` adds a ceiling. Resume applies to
matching completed sensitivity workers.

Paths are split at the seed, clipped to connected portions above radius 1.03
and below 2.5, paired geometrically, and compared at equal arclength over the
shorter branch. Lengths and seed-anchor errors are reported. Directional
step-budget exhaustion excludes a seed even when its other direction escapes;
endpoint separation summaries use matching classifications. These diagnostics
measure sensitivity and agreement without asserting equal accuracy or using
either backend as ground truth.

See the generated JSON artifacts for exact settings and pass/fail scope. A
complete acceptance run requires verified HMI provenance,
a larger-than-GONG HMI comparison, both timing views, orientation/adapter/dipole
checks, and the 24-seed step/radial-resolution sensitivity study. A quick run
does not satisfy those full acceptance requirements.
