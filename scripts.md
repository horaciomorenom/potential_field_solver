# Convergence Scripts

These scripts run the solver at a sequence of increasing resolutions and produce
paired CSV files (reconstructed potential + exact potential) that the plotting
script uses to compute and display error norms.

---

## `run_convergence_ico.sh` — icosahedral grid

```
./run_convergence_ico.sh <max_levels> [output_dir]
```

| Argument | Default | Description |
|---|---|---|
| `max_levels` | required | Highest icosahedral refinement level to run |
| `output_dir` | `convergence_data` | Directory for CSV output |

Resolution is controlled by the `icos_levels` key in the namelist.
Point count follows `N = 10 · 4^(level−1) + 2`:

| Level | Points |
|---|---|
| 1 | 12 |
| 2 | 42 |
| 3 | 162 |
| 4 | 642 |
| 5 | 2 562 |
| 6 | 10 242 |

For each level the script patches `icos_levels` and `output_file` into
temporary copies of `namelists/solver/namelist_ico.txt` and `namelists/exact/namelist_exact_ico.txt`, runs the
solver twice, and writes:

```
<output_dir>/reconstruction_<level>.csv
<output_dir>/exact_<level>.csv
```

---

## `run_convergence_latlon.sh` — lat-lon grid

```
./run_convergence_latlon.sh <max_steps> [output_dir] [grid_type]
```

| Argument | Default | Description |
|---|---|---|
| `max_steps` | required | Number of resolution levels to run |
| `output_dir` | `convergence_data_latlon` | Directory for CSV output |
| `grid_type` | `uniform_cos_theta` | `uniform` or `uniform_cos_theta` |

Resolution is controlled by `point_count` in the namelist.
The grid has `Ntheta` rows and `Nphi = 2 · Ntheta` columns.
`Ntheta` grows as `round(5 · √2^(step−1))` so that `N = 2 · Ntheta²`
approximately doubles each step:

| Step | Ntheta | Nphi | N |
|---|---|---|---|
| 1 | 5 | 10 | 50 |
| 2 | 7 | 14 | 98 |
| 3 | 10 | 20 | 200 |
| 4 | 14 | 28 | 392 |
| 5 | 20 | 40 | 800 |
| 6 | 28 | 56 | 1 568 |
| 7 | 40 | 80 | 3 200 |
| 8 | 57 | 114 | 6 498 |
| 9 | 80 | 160 | 12 800 |

**Grid types**

- `uniform` — points spaced evenly in colatitude θ ∈ (0, π).
  Cell-centred rows at `θ_i = (i + ½) · π/Ntheta`.
  Area weight = `sin(θ_i) · Δθ · Δφ`.

- `uniform_cos_theta` — points spaced evenly in cos θ ∈ (−1, 1) (equal-area).
  Cell-centred rows at `cos θ_i = 1 − (i + ½) · 2/Ntheta`.
  Area weight = `Δ(cos θ) · Δφ` (constant for every cell, total = 4π exactly).

For each step the script patches `point_count`, `grid_type`, and `output_file`
into temporary copies of `namelists/solver/namelist_latlon.txt` and `namelists/exact/namelist_exact_latlon.txt`,
runs the solver twice, and writes:

```
<output_dir>/reconstruction_<step>.csv
<output_dir>/exact_<step>.csv
```

---

## `run_convergence_3d.sh` — full 3-D grid (Y₄³ ground truth)

```
./run_convergence_3d.sh <max_steps> [output_dir] [grid_type] [bc] [r_ss]
```

| Argument | Default | Description |
|---|---|---|
| `max_steps` | required | Number of **surface** resolution levels to run |
| `output_dir` | `outputs/convergence_data_3d` | Directory for CSV output |
| `grid_type` | `uniform` | `uniform`, `uniform_cos_theta` or `gauss_legendre` |
| `bc` | from the namelists (`y43`) | `boundary_conditions` override. Must be one the exact modules support: `dipole`, `tilted_dipole`, `y43` — `shifted_dipole` has no closed form under a source surface |
| `r_ss` | unset = open kernel | `source_surface_radius` override. Requires `r_max ≤ r_ss` |

Both overrides are substituted into the temporary namelists and recorded in
`run_info.txt`, so the committed Y₄³ reference namelists are never edited. A
PFSS dipole study on the equal-area grid is therefore:

```bash
./run_convergence_3d.sh 10 outputs/conv3d_pfss_dipole uniform_cos_theta dipole 2.5
```

Refines the surface exactly as `run_convergence_latlon.sh` does (same
`Ntheta = round(5·√2^(step−1))` ladder) while holding the radial grid fixed at
whatever `namelists/solver/namelist_latlon_3d.txt` specifies (`n_radial`,
`r_max`); the script errors out if the solver and exact namelists disagree on
those. Each step evaluates the boundary integral on every shell and, separately,
the exact ψ = Y₄³/r⁵ on the same shells.

Output is one subdirectory per shell, each already in the layout
`plot_convergence.py` expects, so a single shell can be plotted with the
existing tool:

```
<output_dir>/shell_000/{reconstruction_<step>.csv, exact_<step>.csv, run_info.txt}
<output_dir>/shell_001/…
<output_dir>/radii.txt      # "<k> <r_k>" per shell
<output_dir>/run_info.txt
```

---

## `plot/plot_convergence_3d.py` — 3-D convergence plot

```
python plot/plot_convergence_3d.py <data_dir> [--metric l2|l_inf] [--field FIELD]
                                   [--exclude-surface] [--exclude-outer] [--save FILE]
```

`--exclude-surface` drops the r = 1 shell and `--exclude-outer` the outermost
one. Both exist for the same reason: a shell that is *structurally exact* sits
flat on the roundoff floor at every resolution, and leaving it in compresses
ten-plus orders of empty axis into the panel. B_r is exact at r = 1, and under
a source surface ψ and both tangential components are exact at r = R_ss — so
the usual pairing is `--exclude-surface` for `grad_r` and `--exclude-outer` for
`potential` / `tangential`. The O(h²) guide is anchored on the outermost shell
that actually converges, so an exact shell can never anchor a rate line.

Reads a `run_convergence_3d.sh` directory and draws two panels — error vs
surface resolution with one line per shell, and error vs shell radius with one
line per resolution — plus a table to stdout. The two regimes it is built to
expose:

- **on the source surface** (r = 1) the kernel is singular; with singularity
  subtraction the rate is O(h²) on `uniform` and O(h³) on `gauss_legendre`
  (it was O(h) before that correction);
- **above the surface** the kernel is smooth, and the rate is set by the
  *quadrature rule*, not by the kernel: the two midpoint rules (`uniform`,
  `uniform_cos_theta`) both give a clean O(h²) on every shell, while
  `gauss_legendre` collapses to roundoff. Measured on PFSS dipole,
  N = 25538, B_r at r = 1.64: 7.5e-5 (`uniform_cos_theta`), 3.2e-5
  (`uniform`), 1.4e-15 (`gauss_legendre`).

> Do not read `uniform` vs `uniform_cos_theta` agreement as evidence that the
> grid is irrelevant — they agree because both are second-order rules. Only
> `gauss_legendre` separates quadrature order from the rest of the solver.

> Outer-shell floors are machine roundoff (~2·10⁻¹⁷), not print artefacts — the
> CSV carries full `max_digits10` precision. **Both** grids get there; what
> differs is how fast. At r = 2.5, `gauss_legendre` reaches roundoff by N ≈ 800
> whereas `uniform` needs N ≈ 51200 — 64× the points, and ~4000× the work since
> the sum is O(N²). Run the ladder to at least step 11-12 to see this; a study
> truncated at N = 3200 makes the `uniform` far field look like it has a floor
> near 10⁻¹³ when it is still converging.

---

## `plot/plot_convergence.py` — convergence plot

```
python plot/plot_convergence.py <data_dir> [--save FILE]
```

Scans `data_dir` for all `reconstruction_<tag>.csv` / `exact_<tag>.csv` pairs,
computes area-weighted L∞ and L2 errors at each resolution, prints a table,
and draws a log-log plot with O(N^−½) and O(N^−¹) reference slopes.
Works with output from either convergence script.

**Example end-to-end workflow**

```bash
# build
cmake -S src -B build && cmake --build build -j

# icosahedral, levels 1-6
./run_convergence_ico.sh 6 data/icos
python plot/plot_convergence.py data/icos --save icos_convergence.png

# lat-lon, steps 1-7, uniform-in-cos(theta)
./run_convergence_latlon.sh 7 data/latlon
python plot/plot_convergence.py data/latlon --save latlon_convergence.png

# lat-lon, steps 1-7, uniform-in-theta
./run_convergence_latlon.sh 7 data/latlon_uniform uniform
python plot/plot_convergence.py data/latlon_uniform --save latlon_uniform_convergence.png

# full 3-D grid (Y43), steps 1-7, all shells
./run_convergence_3d.sh 7 outputs/convergence_data_3d uniform
python plot/plot_convergence_3d.py outputs/convergence_data_3d --save plots/convergence_3d.png

# same, on the Gauss-Legendre grid (third order at r=1 rather than second)
./run_convergence_3d.sh 7 outputs/convergence_data_3d_gl gauss_legendre
python plot/plot_convergence_3d.py outputs/convergence_data_3d_gl --save plots/convergence_3d_gl.png
```

`gauss_legendre` needs no special casing: `b_field` differentiates the kernel
analytically, so it makes no assumption about row spacing. (The driver used to
strip the old finite-difference module from the pipeline on that grid.)
