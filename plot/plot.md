# plot

Python plotting library for visualising `potential_field_solver` output.

## Requirements

```
pip install numpy matplotlib
```

## Quick start

Run the solver to produce a CSV, then pass it to the CLI:

```bash
# build and run
cmake -S . -B build && cmake --build build
./build/executables/potential_solver namelists/solver/namelist_ico.txt

# 3D scatter — plain grid points
python plot/plot_field.py outputs/solver/results.csv

# 3D scatter — coloured by a scalar field
python plot/plot_field.py outputs/solver/results.csv --field grad_r

# 2D filled-contour map (mollweide projection by default)
python plot/plot_field.py outputs/solver/results.csv --field potential --view 2d

# tangential magnetic field — B_theta and B_phi side by side
python plot/plot_field.py outputs/solver/results.csv --field tangential --view 2d
python plot/plot_field.py outputs/solver/results.csv --field tangential          # 3D pair

# full B vector — radial background + tangential arrows (2d) or 3D arrows
python plot/plot_field.py outputs/solver/results.csv --field quiver --view 2d
python plot/plot_field.py outputs/solver/results.csv --field quiver --density 32

# exact reference field — title prefixed with "Exact"
python plot/plot_field.py outputs/exact/exact_5.csv --field potential --view 2d --exact

# save to file instead of opening a window
python plot/plot_field.py outputs/solver/results.csv --field potential --view 2d --save fig

# convergence of B_r on the 3-D grid (one curve per shell; --field defaults to potential)
python plot/plot_convergence_3d.py outputs/convergence_data_3d --field grad_r
python plot/plot_convergence_3d.py outputs/convergence_data_3d --field grad_r \
       --save plots/convergence_3d_br.png

# tangential pair, surface shell dropped so the off-surface decay sets the scale
python plot/plot_convergence_3d.py outputs/convergence_data_3d \
       --field tangential --exclude-surface

# drop a structurally exact shell so it does not compress the scale:
#   B_r      is exact at r = 1      -> --exclude-surface
#   psi/Btan are exact at r = R_ss  -> --exclude-outer   (source-surface runs)
python plot/plot_convergence_3d.py outputs/conv3d_pfss_dipole --field grad_r \
       --exclude-surface
python plot/plot_convergence_3d.py outputs/conv3d_pfss_dipole --field tangential \
       --exclude-surface --exclude-outer

# magnetic field lines from the fieldline_trace module (colour: status | bmag | line)
python plot/plot_fieldlines.py outputs/solver/fieldlines_cr2077.csv
python plot/plot_fieldlines.py outputs/solver/fieldlines_cr2077.csv \
       --surface outputs/solver/results_cr2077_surface.csv --color bmag

# name the code that produced B in the title (for figures compared side by side)
python plot/plot_fieldlines.py outputs/solver/fieldlines_cr2077.csv \
       --source "potential_solver"

# two traces side by side in one figure, shared camera and scale, bare titles
python plot/plot_fieldlines_pair.py solver.csv pfsspy.csv \
       --labels "Boundary Integral Solver" "pfsspy" \
       --surface solver_surface.csv pfsspy_surface.csv --save plots/pair.png

# one run traces one seed mode; merge several into a combined set to plot at once
python plot/merge_fieldlines.py outputs/solver/fieldlines_mixed.csv \
       outputs/solver/fieldlines_grid.csv outputs/solver/fieldlines_flux.csv
```

`--save` chooses the format from the file extension. **Omit the extension** to
get the journal default: line / contour plots are written as **vector PDF**,
dense 3-D scatter plots as **600-dpi PNG** (see *Journal-ready styling* below).
Pass an explicit `.pdf`, `.png`, `.svg`, … to override.

## Comparing exact and computed results

Give `plot_field.py` **two** CSVs (exact first, computed second) and it plots
the point-wise deviation `<field>_computed − <field>_exact` along with L∞ and
L₂ error norms. The default field is `potential`; use `--field grad_theta` /
`grad_phi` to compare the tangential field against an
`exact_tangential_field` reference (when a tangential component is selected,
the combined deviation magnitude `sqrt(Δgrad_theta² + Δgrad_phi²)` is also
printed).

```bash
# generate ground-truth and computed results
./build/executables/potential_solver namelists/exact/namelist_exact_ico.txt   # → outputs/exact/exact_5.csv
./build/executables/potential_solver namelists/solver/namelist_ico.txt         # → outputs/solver/results.csv

# 3D sphere scatter coloured by deviation
python plot/plot_field.py outputs/exact/exact_5.csv outputs/solver/results.csv

# 2D map of deviation, signed-log colour scale
python plot/plot_field.py outputs/exact/exact_5.csv outputs/solver/results.csv --view 2d --log

# tangential-field deviation (theta component)
python plot/plot_field.py outputs/exact/exact_5.csv outputs/solver/results.csv --field grad_theta

# save figure
python plot/plot_field.py outputs/exact/exact_5.csv outputs/solver/results.csv --view 2d --save deviation.png
```

Error norms are also printed to stdout:

```
Deviation stats (potential):
  L_inf = ...
  L2    = ...
  mean  = ...
```

### `plot_field.py` flags

| Flag | Values | Default | Description |
|---|---|---|---|
| `--field` | `area` `potential` `grad_r` `grad_phi` `grad_theta` `tangential` `quiver` | _(uniform)_ / `potential` (2 CSVs) | Field to plot; `tangential` = B_theta & B_phi side by side, `quiver` = full B vector (1-CSV mode only) |
| `--view` | `2d` `3d` | `3d` | 2D map or 3D sphere scatter |
| `--cmap` | any [matplotlib colormap](https://matplotlib.org/stable/gallery/color/colormap_reference.html) | `RdBu_r` (`viridis` for 3D quiver) | Colormap |
| `--levels` | int | `20` | Contour levels (`--view 2d`, latlon projection only) |
| `--projection` | `latlon` `mollweide` `hammer` | `mollweide` | Map projection for `--view 2d` |
| `--density` | int | `24` | Arrow density for `--field quiver` |
| `--log` | flag | _(off)_ | 2-CSV mode: signed-log colour scale for the deviation |
| `--exact` | flag | _(off)_ | 1-CSV mode: prefix the title with "Exact" and drop the point count |
| `--grid` | string | _(none)_ | Grid type shown in the title (e.g. `icosahedral`, `uniform`) |
| `--bc` | string | _(none)_ | Boundary-condition / potential type shown in the title (e.g. `Dipole`) |
| `--save` | path | _(show window)_ | Save figure. No extension → PDF (2D) / PNG (3D); explicit extension overrides |

## Other CLI scripts

| Script | Input | Output |
|---|---|---|
| `plot_convergence.py <dir>` | `reconstruction_<n>.csv` / `exact_<n>.csv` pairs | L∞ / L₂ error vs N (log-log) |
| `plot_superimpose.py <dir>` | sub-dirs with `results/` folders | convergence curves for several grid types on shared axes |
| `plot_timing.py <dir>` | `summary.csv` + `run_info.txt` | total runtime + per-module breakdown (`--modules` filters) |
| `plot_scaling.py <dir>` | `threads_<n>/summary.csv` | strong-scaling speedup + parallel efficiency |

All of them accept `--save` with the same extension rules as `plot_field.py`.

---

## Module reference

### `loader.py` — `GridData`

```python
from plot.loader import load_grid

data = load_grid("results.csv")
data.x           # np.ndarray of x coords
data.y           # np.ndarray of y coords
data.z           # np.ndarray of z coords
data.area        # quadrature weights (sum ≈ 4π for unit sphere)
data.potential   # scalar potential ψ
data.grad_r      # radial component of grad(ψ)     — normal derivative ∂ψ/∂n
data.grad_phi    # azimuthal component of grad(ψ)  — longitude direction
data.grad_theta  # polar component of grad(ψ)       — co-latitude direction
data.n           # number of points
data.lon         # longitude in degrees [-180, 180] (computed lazily)
data.lat         # latitude  in degrees [ -90,  90] (computed lazily)
data.field("grad_r")  # access any field by name
```

### `metadata.py` — field metadata and run labels

Single source of truth for per-field display information and run labels.

```python
from plot.metadata import FIELDS, field_symbol, field_title, is_signed
from plot.metadata import read_run_info, build_title, GRID_LABELS

field_symbol("grad_r")   # '$B_r$'  (colorbar label)
is_signed("area")        # False    (non-negative → sequential colormap)
info  = read_run_info("results/")          # parse run_info.txt
title = build_title(info, "Convergence")   # human-readable figure title
```

### `sphere_plot.py` — plot functions

```python
from plot.sphere_plot import plot_grid_3d, plot_field_3d, plot_field_2d, plot_sphere_wireframe

# uniform-colour 3D scatter
fig, ax = plot_grid_3d(data)

# 3D scatter coloured by a scalar field
fig, ax = plot_field_3d(data, field="grad_r", cmap="plasma")

# 2D filled-contour map
fig, ax = plot_field_2d(data, field="potential", cmap="RdBu_r", levels=20)

# reference sphere only (add to an existing Axes3D)
plot_sphere_wireframe(ax, radius=1.0, alpha=0.15)
```

`plot_field_2d` converts `(x, y, z)` → `(lon, lat)`, builds a Delaunay triangulation with `matplotlib.tri`, and masks triangles that span more than 180° in longitude to suppress antimeridian seam artefacts.

All functions accept an optional `ax` argument to draw into an existing axes:

```python
import matplotlib.pyplot as plt

fig = plt.figure()
ax  = fig.add_subplot(111, projection="3d")

plot_sphere_wireframe(ax)
plot_field_3d(data, field="potential", ax=ax)
plt.show()
```

### `compare.py` — deviation functions

```python
from plot.compare import compute_deviation, deviation_stats, plot_deviation_3d, plot_deviation_2d

exact    = load_grid("exact_5.csv")
computed = load_grid("results.csv")

# point-wise array: computed.potential - exact.potential
dev = compute_deviation(exact, computed)

# error norms (area-weighted)
stats = deviation_stats(dev, exact.area)
# stats["l_inf"], stats["l2"], stats["mean"]

# 3D sphere scatter coloured by deviation
fig, ax, dev = plot_deviation_3d(exact, computed)

# 2D filled-contour map
fig, ax, dev = plot_deviation_2d(exact, computed, levels=30)
```

### `style.py` — publication styling

```python
from plot.style import (apply_style, save_figure, figsize, add_reference_slope,
                        WIDTH_1COL, WIDTH_2COL)

apply_style()                       # set journal rcParams (call once per script)

fig, ax = plt.subplots(figsize=figsize(WIDTH_1COL))   # column-width figure
add_reference_slope(ax, ns, errs[0], -0.5, label=r"$O(N^{-1/2})$")
save_figure(fig, "myfigure")        # -> myfigure.pdf (vector, embedded fonts)
```

### `cli.py` — shared CLI fragments

Common argparse options and the save-vs-show epilogue, so entry-point scripts
can't drift apart:

```python
from plot.cli import add_map_args, add_title_args, add_save_arg, finish

add_map_args(p)     # --view --cmap --levels --projection
add_title_args(p)   # --grid --bc --exact
add_save_arg(p)     # --save
...
finish(fig, args.save, raster=(args.view != "2d"))
```

---

## Journal-ready styling

All figures are styled for publication by a single module, `style.py`. Every
CLI entry-point calls `apply_style()` once at start-up, which pushes the
settings into matplotlib's global `rcParams` — so changing the look of *every*
plot means editing one file.

What the default style gives you:

| Aspect | Setting |
|---|---|
| **Text** | Matplotlib **mathtext** with the Computer Modern font set — matches a LaTeX manuscript without needing a LaTeX toolchain (`text.usetex` is off; see the comment in `STYLE` before enabling it) |
| **Fonts** | 9 pt base, sized for column-width figures; titles non-bold (descriptions belong in the caption) |
| **Colormaps** | Perceptually-uniform `viridis` (sequential) and `RdBu_r` (diverging); no `jet` |
| **Axes** | Top/right spines hidden, ticks pointing in, **no background grid** |
| **Vector output** | PDF with embedded fonts (`pdf.fonttype 42`) |
| **Raster output** | 600 dpi PNG |

### Sizing figures to a column width

Journals lay figures out at fixed widths; size each figure to a preset so the
saved PDF is used at 100 % scale and fonts come out at the intended point size:

```python
from plot.style import WIDTH_1COL, WIDTH_2COL, figsize   # 3.4 in / 7.0 in

fig, ax = plt.subplots(figsize=figsize(WIDTH_1COL))         # single column
fig, ax = plt.subplots(figsize=figsize(WIDTH_2COL, 0.42))   # full width, h/w=0.42
```

Adjust `WIDTH_1COL` / `WIDTH_2COL` in `style.py` to match your target journal's
author guidelines.

### Saving figures

Use `save_figure()` rather than `fig.savefig` so format and DPI are decided in
one place (it also creates the output directory if needed):

```python
from plot.style import save_figure

save_figure(fig, "convergence")              # -> convergence.pdf  (vector)
save_figure(fig, "sphere", raster=True)       # -> sphere.png       (600 dpi)
save_figure(fig, "map.png")                   # explicit extension is respected
```

When the path has no extension, `raster=False` (the default) writes PDF and
`raster=True` writes PNG. The CLI scripts set `raster` automatically from
`--view` (3D scatter → PNG, 2D maps and line plots → PDF).

---

## Adding a new visualisation

Add a function to `sphere_plot.py` that accepts a `GridData` and returns `(fig, ax)`:

```python
def plot_my_view(data: GridData, ax=None):
    fig, ax = _make_ax(ax)      # 3D  — or _make_ax_2d(ax) for a flat axes
    # ... your drawing code ...
    return fig, ax
```

Useful building blocks already in `sphere_plot.py`:

- `_draw_scalar_map(...)` — triangulated 2D map (projected or lat/lon) with colorbar
- `_symmetric_vlim(field, values)` — zero-centred colour limits for signed fields
- `_default_title(...)` — the standard `<Exact ><bc ><label> on <grid> grid (<n>)` title

Then:
1. Export it from `__init__.py`
2. Import it in `plot_field.py` and add a branch in `plot_single()` if it needs
   a CLI flag — declare any shared flags via `cli.py` helpers
