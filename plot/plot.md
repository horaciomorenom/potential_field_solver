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

# plot grid points
python plot/plot_grid.py build/executables/icos_results.csv

# colour by a scalar field
python plot/plot_grid.py build/executables/icos_results.csv --field area

# save to file instead of opening a window
python plot/plot_grid.py build/executables/icos_results.csv --field area --save fig.png
```

Available `--field` values: `area`, `potential`, `grad_x`, `grad_y`.
Available `--cmap` values: any [matplotlib colormap](https://matplotlib.org/stable/gallery/color/colormap_reference.html) (default: `viridis`).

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
from plot.sphere_plot import plot_grid_3d, plot_field_3d, plot_sphere_wireframe

# uniform-colour scatter
fig, ax = plot_grid_3d(data)

# scalar-field colourmap
fig, ax = plot_field_3d(data, field="area", cmap="plasma")

# reference sphere only (add to an existing Axes3D)
plot_sphere_wireframe(ax, radius=1.0, alpha=0.15)
```

All functions accept an optional `ax` argument to draw into an existing `Axes3D`, making it easy to compose multiple layers:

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
    fig, ax = _make_ax(ax)
    # ... your drawing code ...
    return fig, ax
```

Then export it from `__init__.py` and, if needed, wire it into the `--field` choices in `plot_grid.py`.
