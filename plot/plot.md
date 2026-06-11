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

# save to file instead of opening a window
python plot/plot_grid.py outputs/solver/results.csv --field potential --view 2d --save fig.png
```

| Flag | Values | Default | Description |
|---|---|---|---|
| `--field` | `area` `potential` `grad_r` `grad_phi` `grad_theta` | _(uniform)_ | Field to colour by |
| `--view` | `2d` `3d` | `3d` | 2D lat/lon map or 3D sphere scatter |
| `--cmap` | any [matplotlib colormap](https://matplotlib.org/stable/gallery/color/colormap_reference.html) | `RdBu_r` (2d) / `viridis` (3d) | Colormap |
| `--levels` | int | `20` | Contour levels (`--view 2d` only) |
| `--save` | path | _(show window)_ | Save figure to file |

## Comparing exact and computed results

`plot_compare.py` loads two CSVs and plots the point-wise deviation
`potential_computed − potential_exact`, along with L∞ and L₂ error norms.

```bash
# generate ground-truth and computed results
./build/executables/potential_solver namelists/exact/namelist_exact_ico.txt   # → outputs/exact/exact_5.csv
./build/executables/potential_solver namelists/solver/namelist_ico.txt         # → outputs/solver/results.csv

# 3D sphere scatter coloured by deviation
python plot/plot_compare.py outputs/exact/exact_5.csv outputs/solver/results.csv

# 2D lat/lon filled-contour map of deviation
python plot/plot_compare.py outputs/exact/exact_5.csv outputs/solver/results.csv --view 2d

# save figure
python plot/plot_compare.py outputs/exact/exact_5.csv outputs/solver/results.csv --view 2d --save deviation.png
```

| Flag | Values | Default | Description |
|---|---|---|---|
| `--view` | `2d` `3d` | `3d` | 2D lat/lon map or 3D sphere scatter |
| `--cmap` | any matplotlib colormap | `RdBu_r` | Colormap |
| `--levels` | int | `20` | Contour levels (`--view 2d` only) |
| `--save` | path | _(show window)_ | Save figure to file |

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
