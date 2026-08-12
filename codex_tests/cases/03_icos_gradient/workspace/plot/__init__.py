from .loader import load_grid
from .sphere_plot import (plot_grid_3d, plot_sphere_wireframe, plot_field_3d,
                          plot_field_2d, plot_tangential_2d, plot_tangential_3d,
                          plot_field_quiver_2d, plot_field_quiver_3d)
from .compare import compute_deviation, deviation_stats, plot_deviation_3d, plot_deviation_2d, convergence_data, plot_convergence
from .style import (apply_style, STYLE, SAVEFIG_KW, save_figure, figsize,
                    WIDTH_1COL, WIDTH_2COL, RASTER_DPI)
