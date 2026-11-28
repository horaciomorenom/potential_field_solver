# 3-Way PFSS Baseline Benchmark & Performance Roadmap

**Branch / Commit:** `main` (`eecb686`)  
**Hardware / Setup:** 14 requested OpenMP threads, GONG CR2077 canonical float64 CEA maps (`90×45`, `180×90`), $R_{\text{ss}} = 2.5$, `nrho = 120` (121 radial shells in $\log r$), scrambled Sobol seeds at $r = 1.06$ (`192` and `768` seed prefixes), `repetitions = 1`, `--no-warmup`, 180 s per-worker timeout.  
**Reproduce:**
```bash
.venv-benchmark-fortran/bin/python benchmark_pfss.py prepare \
  --outdir benchmarks/results-3way --resolutions 90x45,180x90 --seed-milestones 192,768

.venv-benchmark-fortran/bin/python benchmark_pfss.py run \
  --outdir benchmarks/results-3way --datasets gong \
  --backends cpp cpp_volume pfsspy --threads 14 \
  --seed-milestones 192,768 --repetitions 1 --no-warmup --timeout 180 --resume
```

---

## 1. Three Backends Compared

1. **`cpp` (direct boundary-integral trace):** `magnetogram → fieldline_trace` (`fieldline_eval_mode direct`). No volume solve; evaluates $\mathbf{B}$ directly via `eval_B` at every RK4 stage ($O(N)$ per stage, 4 evals/step).
2. **`cpp_volume` (3-D volume solve + interpolated trace):** `magnetogram → radial_grid → b_field → fieldline_trace` (`fieldline_eval_mode interp`). Evaluates $(B_r, B_\theta, B_\phi)$ once on a 121-shell $\log r$ mesh via `b_field`, then traces with RK4 + trilinear interpolation ($O(\log n_r + \log N_\theta)$ per stage).
3. **`pfsspy` + Fortran `streamtracer`:** Finite-difference / FFT-eigenmode PFSS solve on the same 121-shell $\log r$ mesh, followed by cached Fortran `streamtracer` integration.

---

## 2. Baseline Measurements

| Map | Backend | Seeds $K$ | Total $T(K)$ | Solve | Integration | Throughput | Peak RSS |
|---|---|---:|---:|---:|---:|---:|---:|
| **`90×45`** (`4,050` px) | `cpp` (direct) | 192 | `5.11 s` *(was `7.91 s`)* | — | `5.11 s` | `38 seeds/s` | **8 MiB** |
| **`90×45`** | `cpp` (direct) | 768 | `20.23 s` *(was `30.44 s`)* | — | `20.23 s` | `38 seeds/s` | **9 MiB** |
| **`90×45`** | **`cpp_volume`** | 192 | `12.62 s` | `12.61 s` | **`0.0016 s`** | **`123,000 seeds/s`** | **18 MiB** |
| **`90×45`** | **`cpp_volume`** | 768 | `12.58 s` | `12.57 s` | **`0.0057 s`** | **`135,000 seeds/s`** | **18 MiB** |
| **`90×45`** | `pfsspy` | 192 | `1.91 s` | `1.88 s` | `0.0198 s` | `9,700 seeds/s` | `510 MiB` |
| **`90×45`** | `pfsspy` | 768 | `1.94 s` | `1.88 s` | `0.0471 s` | `16,300 seeds/s` | `515 MiB` |
| **`180×90`** (`16,200` px) | `cpp` (direct) | 192 | `20.27 s` *(was `30.52 s`)* | — | `20.27 s` | `9.5 seeds/s` | **8 MiB** |
| **`180×90`** | `cpp` (direct) | 768 | `80.64 s` | — | `80.63 s` | `9.5 seeds/s` | **9 MiB** |
| **`180×90`** | **`cpp_volume`** | 192 / 768 | *timeout (>180 s)* | *>180 s* | — | — | — |
| **`180×90`** | `pfsspy` | 192 | `2.06 s` | `2.01 s` | `0.0377 s` | `5,100 seeds/s` | `763 MiB` |
| **`180×90`** | `pfsspy` | 768 | `2.29 s` | `2.14 s` | `0.1312 s` | `5,850 seeds/s` | `769 MiB` |

*(Pre-optimization `cpp` reference times from `benchmarks/results/report.md` prior to commits `91abd9c` and `116d685`.)*

---

## 3. Key Findings

1. **Immediate ~35% speedup on direct `cpp`:** Hoisting target radius/`r_hat` out of the inner $O(N)$ kernel loop (`91abd9c`) and reusing the accepted vertex's $\mathbf{B}$ as next step's `k1` (`116d685`) cut `90×45` (192 seeds) from `7.91 s` → **`5.11 s`** and `180×90` (192 seeds) from `30.52 s` → **`20.27 s`**.
2. **C++ interpolated tracing is already 8–12× faster than Fortran `streamtracer`:** On `90×45`, `cpp_volume` traces 768 seeds in **`5.7 ms`** (`135,000 seeds/s`) vs. `pfsspy`'s **`47.1 ms`** (`16,300 seeds/s`), crossing below direct `cpp` around ~460 seeds.
3. **28×–60× lower memory footprint:** `cpp_volume` uses **18 MiB** (vs. `pfsspy`'s **515 MiB** on `90×45`, climbing to **4 GiB** at `720×360` and OOM/memory-excluded at `1200×480`), and direct `cpp` uses **8–9 MiB**.
4. **Startup overhead:** C++ process startup is `0.03–0.05 s` vs. `pfsspy`'s `~1.8–2.4 s` Python/SunPy/Numba import + JIT overhead.
5. **100% of the remaining gap to `pfsspy` is the $O(n_r \cdot N^2 \cdot L)$ `b_field` volume solve** (`12.6 s` on `90×45`, `>180 s` on `180×90`).

---

## 4. Realistic Roadmap to Beat `pfsspy`

| Stage | Optimization | Expected Solve Speedup | Where It Beats `pfsspy` |
|---|---|---:|---|
| **1. Decouple PFSS correction ($l \le L$)** | Project $B_r$ onto $Y_{lm}$ ($l \le 43$) once in $O(L^2 N)$ (~ms) and evaluate the smooth PFSS remainder in $O(n_r L^2 N)$, leaving only the cheap open kernel `2/R + log(...)` in the $O(N^2)$ loop. | **~5–10×** (exact to machine precision) | Brings `90×45` `cpp_volume` to ~`1.5–2 s` (competitive with `pfsspy` total wall time). |
| **2. Treecode / FMM on the open kernel** *(cf. `fast-sphere-sums`)* | Reduces the open-kernel sum from $O(N^2)$ to $O(N \log N)$ or $O(N)$. | **10–100×+** at large $N$ | Wins at high-resolution HMI (`720×360` → `3600×1440`, where `pfsspy` OOMs), on non-lat-lon/icosahedral grids, and for sparse direct tracing (few seeds, no volume solve). |
| **3. Kokkos GPU port** *(see `kokkos.md`)* | Parallelizes the dense or treecode kernel on GPU (e.g., Great Lakes V100/A100). | **50–200×** over laptop CPU | Beats `pfsspy` across all resolutions on both solve and trace, while preserving 28× lower memory. |
