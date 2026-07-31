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
        self._lon = self._lat = self._r = None   # lazy lon/lat/r caches

    def field(self, name: str) -> np.ndarray:
        """Return any field array by column name."""
        return getattr(self, name)

    @property
    def lon(self) -> np.ndarray:
        """Longitude in degrees, range [-180, 180]."""
        if self._lon is None:
            self._lon = np.degrees(np.arctan2(self.y, self.x))
        return self._lon

    @property
    def r(self) -> np.ndarray:
        """Radius of each point. 1.0 for surface output, r_k for a 3-D shell."""
        if self._r is None:
            self._r = np.sqrt(self.x**2 + self.y**2 + self.z**2)
        return self._r

    @property
    def lat(self) -> np.ndarray:
        """Latitude in degrees, range [-90, 90].

        Normalised by the radius so shells written at r > 1 by the 3-D solver
        give the correct latitude, not arcsin of an out-of-range z.
        """
        if self._lat is None:
            self._lat = np.degrees(
                np.arcsin(np.clip(self.z / self.r, -1.0, 1.0)))
        return self._lat


def load_grid(path: str) -> GridData:
    return GridData(path)
