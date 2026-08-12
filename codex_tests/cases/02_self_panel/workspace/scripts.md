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
```
