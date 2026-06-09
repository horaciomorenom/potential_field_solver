"""Load solver output CSVs into numpy arrays."""
import numpy as np


class GridData:
    """Holds all field arrays from a solver output CSV."""

    def __init__(self, path: str):
        raw = np.genfromtxt(path, delimiter=",", names=True)
        # atleast_1d: genfromtxt returns 0-d arrays for a single-row CSV
        self.x         = np.atleast_1d(raw["x"])
        self.y         = np.atleast_1d(raw["y"])
        self.z         = np.atleast_1d(raw["z"])
        self.area      = np.atleast_1d(raw["area"])
        self.potential  = np.atleast_1d(raw["potential"])
        self.grad_r     = np.atleast_1d(raw["grad_r"])
        self.grad_phi   = np.atleast_1d(raw["grad_phi"])
        self.grad_theta = np.atleast_1d(raw["grad_theta"])
        self.n         = len(self.x)

    def field(self, name: str) -> np.ndarray:
        """Return any field array by column name."""
        return getattr(self, name)


def load_grid(path: str) -> GridData:
    return GridData(path)
