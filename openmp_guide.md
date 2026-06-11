# Parallelizing the direct sum with OpenMP (macOS)

A self-paced guide to adding shared-memory parallelism to
`PotentialModule::execute` using OpenMP, on a Mac. The goal is for *you* to do
each step and understand why it works — not to copy a finished patch.

By the end you'll be able to:

- explain why this particular loop is safe to parallelize,
- get OpenMP working with the macOS toolchain (the one genuinely fiddly part),
- wire it into CMake,
- verify it actually uses multiple cores, and
- measure the speed-up.

---

## 0. The target

The hot loop lives in `src/modules/potential_module.cpp`:

```cpp
void PotentialModule::execute(const RunConfig& cfg, SimState& state) {
    const int    N      = state.point_count;
    const double inv4pi = 1.0 / (4.0 * M_PI);

    for (int i = 0; i < N; ++i) {          // <-- outer loop: one target point
        double sum = 0.0;
        for (int j = 0; j < N; ++j) {      // <-- inner loop: sum over sources
            if (i == j) continue;
            sum += state.grad_r[j]
                   * green_function(state.x[j], state.y[j], state.z[j],
                                    state.x[i], state.y[i], state.z[i])
                   * state.areas[j];
        }
        state.potential[i] = inv4pi * sum; // <-- writes only to index i
    }
    state.solve_residual = 0.0;
}
```

This is an **O(N²)** double loop and the single most expensive thing the solver
does. It's the right (and only) place to start.

---

## 1. Why this loop is safe to parallelize

Before touching anything, convince yourself the parallelization is *correct*.
Parallel bugs (data races) are silent and non-deterministic, so the reasoning
matters more than the code.

Run through the three questions you should ask of **any** loop before
parallelizing the outer index `i`:

1. **Do iterations write to shared memory at overlapping locations?**
   Each iteration writes exactly one element: `state.potential[i]`. Different
   `i` → different element. No two threads ever touch the same slot. ✅

2. **Do iterations read memory that another iteration writes?**
   The inner loop reads `state.x/y/z/grad_r/areas` and `green_function` — all
   **read-only** here. Nothing the loop writes (`potential[i]`) is read back by
   another iteration. ✅

3. **Is there any state carried between iterations?**
   `sum` is declared *inside* the loop body, so each iteration (and so each
   thread) gets its own copy. No accumulator is shared. ✅

Because all three are clean, this is what's called **embarrassingly parallel**:
the iterations are fully independent and need no coordination. That's the best
possible case — you won't need locks, atomics, or reductions.

> Contrast: if `sum` had been declared *above* the loop, or if you parallelized
> the *inner* `j` loop (where every iteration updates the same `sum`), you'd
> have a race and would need a `reduction(+:sum)` clause. Keep this distinction
> in mind — it's the #1 OpenMP gotcha. We parallelize the **outer** loop
> precisely to avoid it.

---

## 2. Install an OpenMP runtime (the macOS-specific bit)

This is the one step that's annoying on a Mac, so it's worth understanding.

Apple ships a C++ compiler (`/usr/bin/clang++`, "Apple Clang") that **supports
the OpenMP pragmas but does not bundle the runtime library** (`libomp`) or
enable `-fopenmp` by default. So you install the runtime separately with
Homebrew:

```bash
brew install libomp
```

Note where it landed (you'll reference it if CMake can't auto-detect it):

```bash
brew --prefix libomp        # e.g. /opt/homebrew/opt/libomp on Apple Silicon
                            #      /usr/local/opt/libomp on Intel
```

You do **not** need to install GCC or LLVM. Apple Clang + Homebrew's `libomp`
is the standard, lightest setup.

---

## 3. Tell CMake to find and link OpenMP

Open `src/CMakeLists.txt`. You already link zlib there, so follow the same
pattern. The modern, portable way is the imported target `OpenMP::OpenMP_CXX`:

```cmake
find_package(OpenMP REQUIRED)

target_link_libraries(PotentialFieldSolver PUBLIC
    ZLIB::ZLIB
    OpenMP::OpenMP_CXX        # <-- add this
)
```

`find_package(OpenMP)` does three things behind the scenes: discovers the right
compile flag (on Apple Clang it's `-Xpreprocessor -fopenmp`, not plain
`-fopenmp`), finds `libomp`, and packages both into that one target. Linking the
target means you never hand-write those flags.

### If `find_package(OpenMP REQUIRED)` fails

Apple Clang sometimes doesn't advertise OpenMP, so CMake can't auto-detect it.
If you hit `Could NOT find OpenMP_CXX`, give it the Homebrew paths explicitly.
Add this **above** the `find_package` call:

```cmake
if(APPLE)
    execute_process(COMMAND brew --prefix libomp
                    OUTPUT_VARIABLE LIBOMP_PREFIX
                    OUTPUT_STRIP_TRAILING_WHITESPACE)
    set(OpenMP_CXX_FLAGS "-Xpreprocessor -fopenmp -I${LIBOMP_PREFIX}/include")
    set(OpenMP_CXX_LIB_NAMES "omp")
    set(OpenMP_omp_LIBRARY "${LIBOMP_PREFIX}/lib/libomp.dylib")
endif()
```

Then re-run the configure step. (Try the plain `find_package` first — on recent
CMake + libomp it often just works, and you won't need this block.)

---

## 4. Add the pragma

Now the actual parallelization — a single line. In `potential_module.cpp`, add
the OpenMP header at the top:

```cpp
#include <cmath>
#ifdef _OPENMP
#include <omp.h>
#endif
```

and put the directive directly above the **outer** loop:

```cpp
#pragma omp parallel for schedule(static)
for (int i = 0; i < N; ++i) {
    double sum = 0.0;
    ...
    state.potential[i] = inv4pi * sum;
}
```

What each piece means:

- **`#pragma omp parallel for`** — spawn a team of threads and split the
  iterations of the loop immediately below among them.
- **`schedule(static)`** — divide the `N` iterations into equal contiguous
  chunks, one per thread, decided up front. This is the cheapest scheduler and
  is exactly right here because every iteration costs the same (every `i` does
  the same N-element inner sum). *If* the per-iteration cost were uneven, you'd
  switch to `schedule(dynamic)` so idle threads grab more work — but that has
  overhead you don't need here.

### What about `private` / `shared`?

OpenMP applies sensible defaults that happen to be correct for this loop, so you
don't strictly need to spell them out — but you should know *why*:

- The loop index `i` is **automatically private** to each thread (the standard
  guarantees this for the parallelized loop variable).
- `sum` is declared **inside** the loop body, so it's automatically private too.
- Everything else (`N`, `inv4pi`, the `state` arrays) is **shared** and only
  read, which is safe.

If you want to be explicit and self-documenting (good habit), write:

```cpp
#pragma omp parallel for schedule(static) default(none) \
    shared(N, inv4pi, state)
```

`default(none)` forces you to classify every variable yourself — the compiler
errors if you forget one. It's a great training-wheels clause: it turns "I think
this is shared" into a checked fact.

---

## 5. Build

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

If configure succeeds and you see no `-fopenmp` warnings, the runtime is linked.

The `#ifdef _OPENMP` guard around `omp.h` means the file still compiles *without*
OpenMP (the pragma is just ignored by a non-OpenMP compiler, falling back to the
serial loop). That's a free portability win — keep it.

---

## 6. Verify it actually parallelizes

A pragma that silently did nothing would still compile and give correct answers,
just with no speed-up. Confirm threads are really being used.

**Control the thread count** with an environment variable — no recompile needed:

```bash
OMP_NUM_THREADS=1 ./build/executables/potential_solver namelists/solver/namelist_ico.txt
OMP_NUM_THREADS=8 ./build/executables/potential_solver namelists/solver/namelist_ico.txt
```

Use a big enough grid that the sum dominates — `icos_levels 6` (10 242 points)
or higher. Watch the `[potential] ... done in X ms` line the solver already
prints: it should drop substantially as you raise the thread count.

**Cross-check the core count** for your machine:

```bash
sysctl -n hw.physicalcpu     # physical cores
sysctl -n hw.logicalcpu      # logical (incl. hyperthreads, if any)
```

On Apple Silicon, note that not all cores are equal — there are performance (P)
and efficiency (E) cores, so don't expect perfectly linear scaling to the full
logical count.

---

## 7. Verify correctness didn't change

Parallelizing must not change the answer (beyond floating-point reordering).
You did the math in §1; now confirm empirically. The repo already has the
machinery: run a convergence study and check the error curve is unchanged from
the serial version.

```bash
./run_diagnostics.sh 6 ico data/convergence/check_omp
```

The L∞ / L2 numbers printed by `plot_convergence.py` should match your
pre-OpenMP run. Tiny differences in the last digits are expected and fine —
floating-point addition isn't associative, so summing in a different order
shifts rounding. Large differences mean a real bug (revisit §1).

> Want bitwise-identical output regardless of thread count? That requires an
> ordered reduction and costs performance — not worth it for a research solver.
> Reproducible-to-rounding is the right standard here.

---

## 8. Measure the speed-up

Use the timing harness that's already in the repo:

```bash
./run_timing_ico.sh 6 data/timing/omp 5
python plot/plot_timing.py data/timing/omp
```

Compare against a serial baseline by pinning one thread:

```bash
OMP_NUM_THREADS=1 ./run_timing_ico.sh 6 data/timing/serial 5
```

Compute **speed-up = serial_time / parallel_time**. Things to reason about when
you read the numbers:

- **Small N** (low levels) may get *slower* — thread-startup overhead dominates
  when there's little work. Parallelism pays off only once N is large.
- **Speed-up plateaus** below the core count: memory bandwidth, E-cores, and
  Amdahl's law (the serial parts — grid build, I/O — don't shrink).
- The `potential` module time is what should scale; total time won't scale as
  well because grid setup and output are still serial.

---

## 9. Where to go next (optional)

Once the basic version works, these are natural follow-ups to explore:

- **`collapse(2)`** — if the outer loop's `N` is smaller than your core count,
  `#pragma omp parallel for collapse(2)` flattens both loops into one iteration
  space. Not needed here (N ≫ cores) but good to know.
- **Reduction practice** — `state.solve_residual` is currently `0.0`. If you
  ever compute a real residual as a sum over all points, that *would* need
  `reduction(+:residual)`. It's the textbook exercise for the pattern you
  deliberately avoided in §1.
- **First touch / NUMA** — irrelevant on a single-socket Mac, but the next thing
  you'd learn for a cluster.

---

## Quick reference

| Task | Command / code |
|---|---|
| Install runtime | `brew install libomp` |
| Find libomp path | `brew --prefix libomp` |
| CMake link | `target_link_libraries(... OpenMP::OpenMP_CXX)` |
| The directive | `#pragma omp parallel for schedule(static)` |
| Set threads | `OMP_NUM_THREADS=8 ./...` |
| Core count | `sysctl -n hw.physicalcpu` |
| Serial baseline | `OMP_NUM_THREADS=1 ./...` |

**The one rule to remember:** parallelize the **outer** loop, keep the
accumulator (`sum`) **inside** the loop body, and you never need a reduction.
</content>
