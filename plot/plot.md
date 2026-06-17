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
python plot/plot_grid.py outputs/solver/results.csv

# 3D scatter — coloured by a scalar field
python plot/plot_grid.py outputs/solver/results.csv --field grad_r

# 2D filled-contour lat/lon map
python plot/plot_grid.py outputs/solver/results.csv --field potential --view 2d

# tangential magnetic field — B_theta and B_phi side by side
python plot/plot_grid.py outputs/solver/results.csv --field tangential --view 2d
python plot/plot_grid.py outputs/solver/results.csv --field tangential          # 3D pair

# exact reference field — title prefixed with "Exact"
python plot/plot_grid.py outputs/exact/exact_5.csv --field potential --view 2d --exact

# save to file instead of opening a window
python plot/plot_grid.py outputs/solver/results.csv --field potential --view 2d --save fig
```

`--save` chooses the format from the file extension. **Omit the extension** to
get the journal default: line / contour plots are written as **vector PDF**,
dense 3-D scatter plots as **600-dpi PNG** (see *Journal-ready styling* below).
Pass an explicit `.pdf`, `.png`, `.svg`, … to override.

| Flag | Values | Default | Description |
|---|---|---|---|
| `--field` | `area` `potential` `grad_r` `grad_phi` `grad_theta` `tangential` | _(uniform)_ | Field to colour by; `tangential` = B_theta & B_phi side by side |
| `--view` | `2d` `3d` | `3d` | 2D lat/lon map or 3D sphere scatter |
| `--cmap` | any [matplotlib colormap](https://matplotlib.org/stable/gallery/color/colormap_reference.html) | `RdBu_r` (2d) / `viridis` (3d) | Colormap |
| `--levels` | int | `20` | Contour levels (`--view 2d` only) |
| `--save` | path | _(show window)_ | Save figure. No extension → PDF (2D) / PNG (3D); explicit extension overrides |
| `--exact` | flag | _(off)_ | Prefix the title with "Exact" and drop the point count from the title |
| `--grid` | string | _(none)_ | Grid type shown in the title (e.g. `icosahedral`, `uniform`); omit to leave the grid type out |

## Comparing exact and computed results

`plot_compare.py` loads two CSVs and plots the point-wise deviation
`<field>_computed − <field>_exact`, along with L∞ and L₂ error norms. The
default field is `potential`; use `--field grad_theta`/`grad_phi` to compare the
tangential field against an `exact_tangential_field` reference (when a
tangential component is selected, the combined deviation magnitude
`sqrt(Δgrad_theta² + Δgrad_phi²)` is also printed).

```bash
# generate ground-truth and computed results
./build/executables/potential_solver namelists/exact/namelist_exact_ico.txt   # → outputs/exact/exact_5.csv
./build/executables/potential_solver namelists/solver/namelist_ico.txt         # → outputs/solver/results.csv

# 3D sphere scatter coloured by deviation
python plot/plot_compare.py outputs/exact/exact_5.csv outputs/solver/results.csv

# 2D lat/lon filled-contour map of deviation
python plot/plot_compare.py outputs/exact/exact_5.csv outputs/solver/results.csv --view 2d

# tangential-field deviation (theta component)
python plot/plot_compare.py outputs/exact/exact_5.csv outputs/solver/results.csv --field grad_theta

# save figure
python plot/plot_compare.py outputs/exact/exact_5.csv outputs/solver/results.csv --view 2d --save deviation.png
```

| Flag | Values | Default | Description |
|---|---|---|---|
| `--field` | `potential` `grad_r` `grad_theta` `grad_phi` | `potential` | Field to compare |
| `--view` | `2d` `3d` | `3d` | 2D lat/lon map or 3D sphere scatter |
| `--cmap` | any matplotlib colormap | `RdBu_r` | Colormap |
| `--levels` | int | `20` | Contour levels (`--view 2d` only) |
| `--save` | path | _(show window)_ | Save figure. No extension → PDF (2D) / PNG (3D); explicit extension overrides |

Error norms are also printed to stdout:

```
Deviation stats:
  L_inf = ...
  L2    = ...
  mean  = ...
```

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
data.field("grad_r")  # access any field by name
```

### `sphere_plot.py` — plot functions

```python
from plot.sphere_plot import plot_grid_3d, plot_field_3d, plot_field_2d, plot_sphere_wireframe

# uniform-colour 3D scatter
fig, ax = plot_grid_3d(data)

# 3D scatter coloured by a scalar field
fig, ax = plot_field_3d(data, field="grad_r", cmap="plasma")

# 2D filled-contour lat/lon map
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

# 2D lat/lon filled-contour map
fig, ax, dev = plot_deviation_2d(exact, computed, levels=30)
```

### `style.py` — publication styling

```python
from plot.style import (apply_style, save_figure, figsize,
                        WIDTH_1COL, WIDTH_2COL)

apply_style()                       # set journal rcParams (call once per script)

fig, ax = plt.subplots(figsize=figsize(WIDTH_1COL))   # column-width figure
# ... draw ...
save_figure(fig, "myfigure")        # -> myfigure.pdf (vector, embedded fonts)
```

See *Journal-ready styling* below for the full list of knobs.

---

## Journal-ready styling

All figures are styled for publication by a single module, `style.py`. Every
CLI entry-point calls `apply_style()` once at start-up, which pushes the
settings into matplotlib's global `rcParams` — so changing the look of *every*
plot means editing one file.

What the default style gives you:

| Aspect | Setting |
|---|---|
| **Text** | Rendered with **LaTeX** (`text.usetex`), serif Computer Modern — matches a LaTeX manuscript's body text and equations |
| **Fonts** | 9 pt base, sized for column-width figures; titles non-bold (descriptions belong in the caption) |
| **Colormaps** | Perceptually-uniform `viridis` (sequential) and `RdBu_r` (diverging); no `jet` |
| **Axes** | Top/right spines hidden, ticks pointing in, **no background grid** |
| **Vector output** | PDF with embedded fonts (`pdf.fonttype 42` when LaTeX is off) |
| **Raster output** | 600 dpi PNG |

### LaTeX requirement and fallback

`text.usetex=True` needs a LaTeX toolchain (`latex` + `dvipng`, plus
`ghostscript`). If none is found, `apply_style()` **automatically falls back**
to matplotlib's built-in mathtext (Computer Modern look) and prints a warning —
plotting never crashes. Install on macOS with MacTeX / BasicTeX; on Debian/Ubuntu
with `texlive-latex-extra texlive-fonts-recommended dvipng cm-super`.

To turn LaTeX off permanently, set `"text.usetex": False` in `STYLE`.

### Sizing figures to a column width

Journals lay figures out at fixed widths; size each figure to a preset so the
saved PDF is used at 100 % scale and fonts come out at the intended point size:

```python
from style import WIDTH_1COL, WIDTH_2COL, figsize   # 3.4 in / 7.0 in

fig, ax = plt.subplots(figsize=figsize(WIDTH_1COL))         # single column
fig, ax = plt.subplots(figsize=figsize(WIDTH_2COL, 0.42))   # full width, h/w=0.42
```

Adjust `WIDTH_1COL` / `WIDTH_2COL` in `style.py` to match your target journal's
author guidelines.

### Saving figures

Use `save_figure()` rather than `fig.savefig` so format and DPI are decided in
one place:

```python
from style import save_figure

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

Then:
1. Export it from `__init__.py`
2. Import it in `plot_grid.py` and add a branch in `main()` if it needs a CLI flag
