# Kokkos Parallelization — Planning Notes

Things to look out for when porting the potential-field solver to
[Kokkos](https://kokkos.org) for performance-portable parallelism (CPU on
laptop / Great Lakes standard nodes, GPU on Great Lakes GPU nodes). Ordered by
how much each item shapes the code.

## 1. Data structures are the real migration — start here

This is ~80% of the work. Kokkos kernels operate on `Kokkos::View`, not
`std::vector` or raw arrays.

- Hot numerical arrays (potential, B_r, tangential components, residuals)
  become `Kokkos::View<double*>`. Host-only data (namelist parsing, FITS I/O,
  CSV output) stays as plain `std::vector` — only arrays touched by kernels
  need to move.
- **Layout matters for GPU.** `LayoutLeft` (column-major) gives coalesced
  access on GPU; `LayoutRight` is the CPU-friendly default. Prefer leaving
  layout unspecified and let Kokkos pick the right default per backend.
- **Host/device mirror pattern:** allocate device View → `create_mirror_view`
  → fill on host → `deep_copy` to device → run kernels → copy back for output.

**Cheapest thing to do today (pre-Kokkos):** keep field arrays as flat,
contiguous `std::vector<double>` with explicit indexing (SoA — not
`vector<vector<>>`, not arrays of structs). Then the swap to a View is nearly
mechanical. AoS→SoA refactors *after* the port are the painful part.

## 2. Backend model — extends the laptop-vs-HPC preset setup

The Kokkos backend (Serial / OpenMP / CUDA / HIP) is fixed **at Kokkos
build/configure time**, not runtime. Maps directly onto the existing
`CMakePresets.json` structure:

- **Laptop:** `OpenMP` (or `Serial`) backend.
- **Great Lakes standard nodes:** `OpenMP` backend, `Kokkos_ARCH_SKX=ON`
  (Kokkos's name for Skylake-AVX512 / Xeon Gold 6154 — its own arch flags,
  separate from our `CPU_ARCH`).
- **Great Lakes GPU nodes:** `CUDA` backend + GPU arch flag. Great Lakes GPU
  partition is NVIDIA V100 → `Kokkos_ARCH_VOLTA70=ON` (verify exact GPU before
  committing). CUDA backend compiles with Kokkos's `nvcc_wrapper` as the C++
  compiler.

Each becomes another configure preset (`hpc-gpu`, etc.). Two ways to integrate:

- **FetchContent / add_subdirectory** Kokkos into the tree — simplest,
  self-contained, builds Kokkos with the project.
- **`find_package(Kokkos)`** against a pre-built install / cluster module —
  faster rebuilds, standard on HPC (clusters often provide a Kokkos module, or
  build once into home dir).

Minimum C++ for Kokkos 4.x is C++17 — already required by this project.

## 3. Kernel and lambda constraints

`#pragma omp parallel for` loops become `Kokkos::parallel_for` /
`parallel_reduce` with `KOKKOS_LAMBDA`. Watch for:

- **Capture by value only.** `KOKKOS_LAMBDA` must `[=]`-capture. Capturing a
  `std::vector` or host pointer by reference and dereferencing on device is a
  crash/UB. Views are reference-counted handles — cheap to capture by value.
- **No host functions inside kernels** unless marked
  `KOKKOS_INLINE_FUNCTION` (expands to `__host__ __device__` on CUDA). Math
  helpers in `sphere_utils` etc. called inside loops need this annotation.
- **No I/O, no exceptions, no `std::` containers** inside kernels.
- **`green_function` and other math helpers** called inside the sum must be
  `KOKKOS_INLINE_FUNCTION` (see above).

## 4. Patterns specific to this solver

- **The potential solve is a direct O(N²) boundary-integral quadrature sum**
  (`PotentialModule::execute`): for each target vertex `i`, sum a Green's-
  function contribution over all source vertices `j`. There is **no iterative
  solver** — no convergence loop, no stencil sweeps. This dense all-pairs
  structure is ideal for parallelism (and especially GPU).
  - **CPU / simple port:** `Kokkos::parallel_for` over `i` (replacing the
    current `#pragma omp parallel for`), with the inner `j` sum as a plain
    serial loop accumulating into a thread-private `sum`. No atomics needed —
    each `i` writes only `potential[i]`.
  - **GPU performance:** the flat outer-only parallelism may underutilize the
    device. Consider hierarchical parallelism — `TeamPolicy` over `i` with a
    `parallel_reduce` (`TeamThreadRange`) over `j` — so both loops feed the
    GPU. Worth benchmarking the simple flat version first.
  - All source arrays (`x`, `y`, `z`, `grad_r`, `areas`) are read by every
    thread → keep them as contiguous Views; they're read-only in the kernel so
    no race concerns.
  - **Scaling note:** O(N²) is the dominant cost. If N grows large, the longer-
    term win is a fast summation method (tree/FMM, cf. the `fast-sphere-sums`
    subproject) rather than parallelism alone — but the dense kernel ports to
    Kokkos cleanly as a first step.
- **Icosahedral adjacency / tangential-field computation:** pure **gather** —
  each vertex `i` reads its neighbors (`state.neighbors[i]`), accumulates into
  local scalars, and writes only its own `grad_theta[i]` / `grad_phi[i]`. No
  scatter into neighbors, so **no atomics needed** — a straight
  `Kokkos::parallel_for` over `i`. The only thing to fix is the data structure:
  `state.neighbors` is currently a nested/ragged container; convert it to a
  flat CSR-style pair of Views (offsets + flattened indices) so it's
  device-accessible. Neighbor access is irregular memory on GPU but correct;
  CSR keeps it as fast as it can be.

## 5. Don't double-parallelize

With the OpenMP backend, **remove raw `#pragma omp` directives** from any
region Kokkos manages. Kokkos owns the thread pool; nesting its parallelism
inside manual pragmas causes oversubscription and contention. One parallelism
model per region.

## Initialization

`Kokkos::initialize()` / `Kokkos::finalize()` (or a `Kokkos::ScopeGuard`) wrap
`main()`. Interacts with MPI ordering if MPI is added later.

---

**Net:** before any Kokkos code, keep field arrays flat/contiguous/SoA and keep
host-only logic (I/O, parsing) cleanly separated from numerical kernels. That
makes the port incremental rather than a rewrite.
