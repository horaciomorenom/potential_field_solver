"""
Shared helpers for reading run metadata and building human-readable labels.

Every CLI plotting script that needs ``run_info.txt`` or display labels
should import from here instead of defining its own copies.
"""
import os

# ---------------------------------------------------------------------------
# Label dictionaries
# ---------------------------------------------------------------------------

GRID_LABELS = {
    "icosahedral":       "Icosahedral grid",
    "uniform":           r"Lat-lon grid (uniform $\theta$)",
    "uniform_cos_theta": r"Lat-lon grid (uniform $\cos\theta$)",
}

GRID_LABELS_SHORT = {
    "icosahedral":       r"Icosahedral",
    "uniform":           r"Lat-lon (uniform $\theta$)",
    "uniform_cos_theta": r"Lat-lon (uniform $\cos\theta$)",
}

BC_LABELS = {
    "dipole":         "dipole",
    "shifted_dipole": "shifted dipole",
    "tilted_dipole":  "tilted dipole",
}

INTEGRATION_LABELS = {
    "direct_sum": "direct sum",
}


# ---------------------------------------------------------------------------
# run_info.txt reader
# ---------------------------------------------------------------------------

def read_run_info(data_dir: str) -> dict:
    """Read ``run_info.txt`` from *data_dir* and return a key-value dict."""
    path = os.path.join(data_dir, "run_info.txt")
    if not os.path.exists(path):
        return {}
    info: dict[str, str] = {}
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split(None, 1)
            if len(parts) == 2:
                info[parts[0]] = parts[1]
    return info


# ---------------------------------------------------------------------------
# Title builders
# ---------------------------------------------------------------------------

def build_title(info: dict, prefix: str, *, show_repeats: bool = False,
                show_integration: bool = False) -> str:
    """Build a human-readable figure title from a *run_info* dict.

    Parameters
    ----------
    info : dict
        Output of :func:`read_run_info`.
    prefix : str
        Leading word(s) for the title (e.g. ``"Convergence"`` or ``"Timing"``).
    show_repeats : bool
        Include the ``repeats`` field (useful for timing plots).
    show_integration : bool
        Include the ``integration_method`` field.
    """
    if not info:
        return prefix

    grid_str = GRID_LABELS.get(info.get("grid_type", ""),
                               info.get("grid_type", ""))
    bc_raw = info.get("boundary_conditions", "")
    bc_str = BC_LABELS.get(bc_raw, bc_raw)

    if "levels" in info:
        count_str = f"{info['levels']} levels"
    elif "steps" in info:
        count_str = f"{info['steps']} steps"
    else:
        count_str = ""

    parts: list[str] = [grid_str]

    if show_integration:
        integ_raw = info.get("integration_method", "")
        integ_str = INTEGRATION_LABELS.get(integ_raw, integ_raw)
        if integ_str:
            parts.append(integ_str)

    if count_str:
        parts.append(count_str)

    if bc_str:
        parts.append(bc_str + " BC")

    if show_repeats:
        parts.append(f"{info.get('repeats', '?')} repeats")

    parts = [p for p in parts if p]
    return prefix + " \u2014 " + ", ".join(parts) if parts else prefix
