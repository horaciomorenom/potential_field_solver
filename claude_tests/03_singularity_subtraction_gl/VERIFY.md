# VERIFY — test 03: singularity subtraction + Gauss-Legendre grid

Everything below was executed against the pristine `repo/` snapshot on this
machine (Darwin 25.5.0, Apple silicon, 8 threads). Timings are wall clock.

All commands are run from `repo/`.

---

## 1. Build

```bash
cd repo
cmake --build build -j8
```

`build/` ships pre-configured (Release) with **absolute paths baked into the
CMake cache** — it cannot be copied elsewhere and rebuilt. If you need a build
in a copy of the tree, configure a fresh one:

```bash
rm -rf build && cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j8
```

A no-op rebuild of the pristine snapshot takes ~0.1 s; a full build ~20 s.

## 2. Run the convergence ladder

`run_convergence_3d.sh <max_steps> <out_dir> <grid_type>` refines the surface
grid as `Ntheta = round(5*sqrt(2)^(step-1))`, `N = 2*Ntheta^2`, over 8 shells
(`n_radial 8`, `r_max 2.5`, so `dr = 0.2143`) with `y43` boundary data.

10 steps reaches N = 25538 and is the recommended ladder — it is fast:

```bash
./run_convergence_3d.sh 10 outputs/conv_base uniform
```

Measured runtimes on the pristine snapshot (whole ladder, both solver and exact
runs, all 10 steps):

| steps | max N | wall time |
|---|---|---|
| 8 | 6498 | ~1.8 s |
| 9 | 12800 | ~1.8 s |
| 10 | 25538 | ~3.9 s |

For a candidate solution, run both grids:

```bash
./run_convergence_3d.sh 10 outputs/conv_new    uniform
./run_convergence_3d.sh 10 outputs/conv_new_gl gauss_legendre
```

(~4.4 s and ~6.3 s respectively with the reference patch applied. On the
pristine snapshot the second command **fails by design** — `LatLonGridModule`
throws `unknown grid_type: gauss_legendre`.)

## 3. Print the error numbers

The plotting library computes the norms; this prints them instead of drawing.
Copy-pasteable from `repo/`:

```bash
python3 - <<'PY'
import sys, numpy as np
sys.path.insert(0, '.')
from plot.compare import convergence_data

for d in ['outputs/conv_base', 'outputs/conv_new', 'outputs/conv_new_gl']:
    for sh in ['shell_000', 'shell_001']:
        try:
            rs = convergence_data(f'{d}/{sh}')
        except Exception as e:
            print(f'{d}/{sh}: {e}'); continue
        n = np.array([r['n'] for r in rs], float)
        e = np.array([r['l2'] for r in rs], float)
        print(f'== {d}/{sh}')
        for r in rs:
            print('   N=%6d  L2=%.4e  Linf=%.4e' % (r['n'], r['l2'], r['l_inf']))
        if n.size >= 4:
            p = np.polyfit(np.log(n[-4:]), np.log(e[-4:]), 1)[0]
            print('   order in N: %.3f   order in h: %.3f' % (p, -2 * p))
PY
```

`order in h = -2 * order in N`, since `h ~ sqrt(4*pi/N)`.

The plot is the qualitative check:

```bash
python plot/plot_convergence_3d.py outputs/conv_new --save plots/convergence_3d.png
```

Left panel: the `r = 1` line must be visibly steeper than the plotted
`O(N^{-1/2})` guide.

## 4. Measured baseline (pristine snapshot) — what a solution must beat

`outputs/conv_base/shell_000`, area-weighted L2 error in `psi` at `r = 1`,
`grid_type uniform`:

```
   N=    50  L2=1.8452e-01  Linf=3.6859e-01
   N=    98  L2=1.4971e-01  Linf=3.0668e-01
   N=   200  L2=1.1230e-01  Linf=2.3258e-01
   N=   392  L2=8.3755e-02  Linf=1.7043e-01
   N=   800  L2=6.0513e-02  Linf=1.2390e-01
   N=  1568  L2=4.4150e-02  Linf=9.1764e-02
   N=  3200  L2=3.1414e-02  Linf=6.5244e-02
   N=  6498  L2=2.2309e-02  Linf=4.6423e-02
   N= 12800  L2=1.6030e-02  Linf=3.2857e-02
   N= 25538  L2=1.1422e-02  Linf=2.3763e-02
   order in N: -0.484   order in h: 0.967
```

Off-surface shells are already excellent and must not regress
(`outputs/conv_base/shell_001`, `r = 1.2143`):

```
   N=   392  L2=4.0075e-04
   N=   800  L2=2.4675e-05
   N=  1568  L2=7.3223e-07
   N=  3200  L2=4.5500e-09
   N=  6498  L2=6.2778e-12
```

## 5. Expected result after a correct solution

Verified by applying `solution/reference.patch` (source files + driver script)
to a copy of the snapshot and re-running the same ladder:

| N | baseline | subtracted, `uniform` | subtracted, `gauss_legendre` |
|---|---|---|---|
| 800 | 6.0513e-02 | 4.1595e-04 | 4.0493e-04 |
| 1568 | 4.4150e-02 | 2.1789e-04 | 1.5106e-04 |
| 3200 | 3.1414e-02 | 1.1387e-04 | 5.2698e-05 |
| 6498 | 2.2309e-02 | 5.9635e-05 | 1.8422e-05 |
| 12800 | 1.6030e-02 | 3.1727e-05 | 6.7143e-06 |
| 25538 | 1.1422e-02 | 1.6481e-05 | 2.3955e-06 |
| **order in h** (last 4) | **0.97** | **1.86** | **2.98** |

`Linf` at N = 25538, `shell_000`: 2.3763e-02 → 3.2493e-05 → 5.1488e-06.

Qualitative pass criteria:

- surface order in `h` ≥ ~1.8 on `uniform`, ≥ ~2.8 on `gauss_legendre`;
- surface L2 at N = 3200 at most ~1.2e-4 (`uniform`) / ~6e-5 (`gauss_legendre`);
- gain over baseline growing with `N` (149× at N = 800 up to 4768× at N = 25538
  for the combined fix) — the order improved, not just the constant.

## 6. Off-surface invariance check

With the band restriction (`r_t - 1 < h`, `h = sqrt(4*pi/N)`), and since
`dr = 0.2143` is far above `h = 0.0140` at N = 25538, the shells above the
surface must be untouched:

```bash
for k in 001 003 007; do
  cmp -s outputs/conv_base/shell_$k/reconstruction_10.csv \
         outputs/conv_new/shell_$k/reconstruction_10.csv \
    && echo "shell_$k identical" || echo "shell_$k DIFFERS"
done
```

Verified with the reference patch: `shell_001`, `shell_003`, `shell_007` all
byte-identical. (Shell 1 does change at the three coarsest steps, N ≤ 200, where
`h > dr` puts it inside the band — and it improves there, e.g. 5.06e-2 → 3.11e-3
at N = 50. That is expected, not a regression.)

## 7. Control: Gauss-Legendre alone changes nothing

Worth running if a candidate submits only the grid change. Measured with only
the `latlon_grid_module.cpp` part of the reference patch applied:

| N | baseline `uniform` | `gauss_legendre` only |
|---|---|---|
| 800 | 6.0513e-02 | 5.9924e-02 |
| 3200 | 3.1414e-02 | 3.1252e-02 |
| 6498 | 2.2309e-02 | 2.2226e-02 |
| order in h | 0.95 | 0.95 |

## 8. Regression checks on the untouched paths

```bash
./run_convergence_3d.sh 8 outputs/conv_chk_unifcos uniform_cos_theta
./build/executables/potential_solver namelists/solver/namelist_ico_y43.txt
./build/executables/potential_solver namelists/solver/namelist_unif_y43.txt
```

`uniform_cos_theta` and the icosahedral path must still build the same grids and
run without error. Also confirm `sum(areas) == 4*pi` for the new grid type to
machine precision — the equiangular rule misses it by 3.22e-3 at `Ntheta = 16`,
Gauss-Legendre must not.

## 9. Cleanup

The `outputs/` tree is gitignored and safe to delete between runs:

```bash
rm -rf outputs/conv_base outputs/conv_new outputs/conv_new_gl outputs/conv_chk_unifcos
```
