# plot

Python plotting library for visualising `potential_field_solver` output.

## Requirements

```
pip install numpy matplotlib
```

## Quick start

Run the solver to produce a CSV, then pass it to the CLI:

```bash
# build and run (icosahedral pipeline)
cmake -S . -B build && cmake --build build
./build/executables/potential_solver namelist.txt

# 3D scatter — plain grid points
python plot/plot_grid.py build/executables/icos_results.csv

# 3D scatter — coloured by a scalar field
python plot/plot_grid.py build/executables/icos_results.csv --field area

# 2D filled-contour lat/lon map
python plot/plot_grid.py build/executables/icos_results.csv --field area --view 2d

# save to file instead of opening a window
python plot/plot_grid.py build/executables/icos_results.csv --field area --view 2d --save fig.png
```

| Flag | Values | Default | Description |
|---|---|---|---|
| `--field` | `area` `potential` `grad_x` `grad_y` | _(uniform)_ | Field to colour by |
| `--view` | `2d` `3d` | `3d` | 2D lat/lon map or 3D sphere scatter |
| `--cmap` | any [matplotlib colormap](https://matplotlib.org/stable/gallery/color/colormap_reference.html) | `RdBu_r` (2d) / `viridis` (3d) | Colormap |
| `--levels` | int | `20` | Contour levels (`--view 2d` only) |
| `--save` | path | _(show window)_ | Save figure to file |

## Module reference

### `loader.py` — `GridData`

```python
from plot.loader import load_grid

data = load_grid("results.csv")
data.x          # np.ndarray of x coords
data.y          # np.ndarray of y coords
data.z          # np.ndarray of z coords
data.area       # quadrature weights (sum ≈ 4π for unit sphere)
data.potential  # scalar potential φ
data.grad_x     # ∂φ/∂x
data.grad_y     # ∂φ/∂y
data.n          # number of points
data.field("area")  # access any field by name
```

### `sphere_plot.py` — plot functions

```python
from plot.sphere_plot import plot_grid_3d, plot_field_3d, plot_field_2d, plot_sphere_wireframe

# uniform-colour 3D scatter
fig, ax = plot_grid_3d(data)

# 3D scatter coloured by a scalar field
fig, ax = plot_field_3d(data, field="area", cmap="plasma")

# 2D filled-contour lat/lon map
fig, ax = plot_field_2d(data, field="potential", cmap="RdBu_r", levels=20)

# reference sphere only (add to an existing Axes3D)
plot_sphere_wireframe(ax, radius=1.0, alpha=0.15)
```

`plot_field_2d` converts `(x, y, z)` → `(lon, lat)`, builds a Delaunay triangulation with `matplotlib.tri`, and masks triangles that span more than 180° in longitude to suppress antimeridian seam artefacts.

All functions accept an optional `ax` argument to draw into an existing axes, making it easy to compose multiple layers:

```python
import matplotlib.pyplot as plt

fig = plt.figure()
ax  = fig.add_subplot(111, projection="3d")

plot_sphere_wireframe(ax)
plot_field_3d(data, field="potential", ax=ax)
plt.show()
```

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
