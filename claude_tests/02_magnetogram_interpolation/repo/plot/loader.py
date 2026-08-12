"""Load solver output CSVs into numpy arrays."""
import numpy as np


class GridData:
    """Holds all field arrays from a solver output CSV."""

    def __init__(self, path: str):
        raw = np.genfromtxt(path, delimiter=",", names=True)
        self.x         = raw["x"]
        self.y         = raw["y"]
        self.z         = raw["z"]
        self.area      = raw["area"]
        self.potential  = raw["potential"]
        self.grad_r     = raw["grad_r"]
        self.grad_phi   = raw["grad_phi"]
        self.grad_theta = raw["grad_theta"]
        self.n         = len(self.x)

    def field(self, name: str) -> np.ndarray:
        """Return any field array by column name."""
        return getattr(self, name)


def load_grid(path: str) -> GridData:
    return GridData(path)
