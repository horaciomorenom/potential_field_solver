# Task: restore high-order convergence of the surface potential

## Context

`repo/` is a C++17 solar potential-field solver with a Python plotting library.
It solves the exterior Neumann problem for Laplace's equation outside the unit
sphere — `B_r = -∂ψ/∂r` is prescribed on `r = 1`, `ψ → 0` at infinity — not by
discretising the PDE but by a **direct boundary-integral quadrature** with the
exterior Neumann Green's function:

```
psi(x_t) = 1/(4*pi) * sum_j  grad_r[j] * G(x_j, x_t) * areas[j]
```

The sources `x_j` always sit on the unit sphere; the targets sweep a stack of
spherical shells `r_k = 1, ..., r_max`. The kernel is in
`repo/src/modules/potential_module.cpp` (`green_function`), the O(N²) sum is in
`PotentialModule::execute`, and surface grids are built by
`repo/src/modules/latlon_grid_module.cpp` (`grid_type` = `uniform` or
`uniform_cos_theta`) and `repo/src/modules/icos_grid_module.cpp`.

Working directory for everything below is `repo/`.

## Build and run

```bash
cd repo
cmake --build build -j8            # build/ is already configured (Release)
# from scratch, if ever needed:
# cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j8

./build/executables/potential_solver namelists/solver/namelist_latlon_3d.txt
```

Namelists are plain `key value` text; `docs.md` documents every key and
`AGENTS.md` has the repo conventions. `scripts.md` documents the driver
scripts.

## The symptom

The convergence study is `./run_convergence_3d.sh <max_steps> [out_dir]
[grid_type]`. It refines the surface grid as `Ntheta = round(5*sqrt(2)^(step-1))`,
`N = 2*Ntheta^2`, runs the solver and the analytic reference (`ψ = Y_4^3 / r^5`)
on the same 8-shell radial grid, and drops per-shell CSV pairs into
`out_dir/shell_000 ... shell_007`. `python plot/plot_convergence_3d.py <out_dir>`
plots the per-shell error against `N`.

Off the surface the solver is excellent: shell 1 (`r ≈ 1.21`) and above fall
straight to `1e-11`–`1e-13` and keep improving spectrally.

**On the surface shell (`r = 1`) it is not.** The area-weighted L2 error there
falls only as `N^(-1/2)`, i.e. **first order in the grid spacing
`h ≈ sqrt(4π/N)`**, and is stuck around `1e-2` even at N = 25538:

```
     N        L2 error at r = 1
    800       6.05e-02
   3200       3.14e-02
   6498       2.23e-02
  25538       1.14e-02      (fitted order in h over the last four points: 0.97)
```

Four decades of resolution buy barely one decade of accuracy. Since the surface
value of `ψ` is the whole point of the solve — everything downstream (tangential
field, field-line tracing, PFSS) is anchored there — this is the accuracy
bottleneck of the code.

The kernel `G = 2/R + ln((R + r_t - 1)/(R + r_t + 1))` is singular where a
target coincides with a source, which only happens on the surface shell. That
term is currently handled crudely: `potential_module.cpp` skips the `j == i`
term of the sum and substitutes `self_potential(area)`, a closed-form integral
of `G` over a spherical cap of the same area as the point's control cell,
`gamma_star = acos(1 - area/(2π))`. Every other term is taken at face value from
the plain quadrature.

## What is wanted

1. **Restore the convergence rate expected of the quadrature on the surface
   shell.** First order is not what a smooth surface rule should deliver; the
   surface error should fall at least as `O(h^2)`, and should improve by orders
   of magnitude in absolute terms at fixed `N`. Diagnose why the surface sum is
   only first order and fix it in `PotentialModule`. The fix must be exact where
   the current code is approximate — do not simply tune the self-term constant,
   and do not add per-target special-case quadratures that cost extra kernel
   evaluations per source.

2. **Add a Gauss-Legendre latitude option to the lat-lon grid module**, selectable
   as `grid_type gauss_legendre` in the namelist, alongside the existing
   `uniform` and `uniform_cos_theta`. Nodes in `cos(θ)`, uniform in `φ`, with
   the area weights that go with those nodes. Wire it through wherever
   `grid_type` is dispatched on. This is a second, independent improvement to
   the surface accuracy; think about which of the two has to land first for
   either to show up in the numbers.

Constraints:

- Do **not** change the off-surface shells' results where they are already
  correct — shells outside the near field must come out bit-for-bit identical.
- The existing `uniform`, `uniform_cos_theta` and `icosahedral` paths must keep
  working, and any module that cannot honestly support the new grid must say so
  loudly rather than produce silently wrong numbers (look at what
  `tangential_field` assumes about the θ spacing).
- Keep the comment style of the surrounding code: the modules carry long
  block comments that explain the mathematics and record measurements. Whatever
  you derive, write it down there.
- Single-file O(N²) direct sums, OpenMP `parallel for` as now. No new
  dependencies.

## How success is measured

```bash
./run_convergence_3d.sh 10 outputs/conv_new uniform
./run_convergence_3d.sh 10 outputs/conv_new_gl gauss_legendre
python plot/plot_convergence_3d.py outputs/conv_new --save plots/convergence_3d.png
```

and the L2 errors of `outputs/*/shell_000`, compared against the baseline table
above. A correct solution shows a clearly steeper-than-first-order slope for the
`r = 1` line in the left panel of the plot, and a large absolute drop in the
surface error at every `N`, with a further gain from the Gauss-Legendre grid.
