"""
Shared metadata for the plotting package: per-field display information
(math symbols, signedness) and human-readable labels for run parameters.

Every module or CLI script that needs field symbols, ``run_info.txt``
contents, or display labels should import from here instead of defining
its own copies.
"""
import os

# ---------------------------------------------------------------------------
# Field metadata, keyed by CSV column name.
#   symbol : math symbol used for colorbar labels ('$...$')
#   sym    : bare LaTeX symbol (no '$'), for embedding in larger expressions
#   title  : longer descriptive label for plot titles (defaults to symbol)
#   signed : field can be positive or negative -> diverging colormap centred
#            on zero ('area' is non-negative)
# ---------------------------------------------------------------------------

FIELDS = {
    "potential":  {"symbol": r"$\Psi$",     "sym": r"\Psi",
                   "title": r"magnetic potential $\Psi$", "signed": True},
    "grad_r":     {"symbol": r"$B_r$",      "sym": r"B_r",      "signed": True},
    "grad_theta": {"symbol": r"$B_\theta$", "sym": r"B_\theta", "signed": True},
    "grad_phi":   {"symbol": r"$B_\phi$",   "sym": r"B_\phi",   "signed": True},
    "area":       {"symbol": "area",        "sym": "area",      "signed": False},
    # Not a CSV column: the combined tangential pair, measured as the magnitude
    # of the deviation vector sqrt(dB_theta^2 + dB_phi^2). Map plots dispatch
    # it to the two-panel path before ever asking for a colour scale, so
    # 'signed' only matters if some future single-panel view uses it.
    "tangential": {"symbol": r"$B_\mathrm{tan}$", "sym": r"B_\mathrm{tan}",
                   "title": r"tangential field $B_\mathrm{tan}$", "signed": True},
}

# The tangential magnetic-field components (B = -grad(psi); grad_theta /
# grad_phi are the tangential components), with their panel labels.
TANGENTIAL_FIELDS = (
    ("grad_theta", r"$B_\theta$"),
    ("grad_phi",   r"$B_\phi$"),
)


def field_symbol(field: str) -> str:
    """Math symbol for colorbar labels, falling back to the raw name."""
    return FIELDS.get(field, {}).get("symbol", field)


def field_sym(field: str) -> str:
    """Bare LaTeX symbol (no '$'), falling back to the raw name."""
    return FIELDS.get(field, {}).get("sym", field)


def field_title(field: str) -> str:
    """Descriptive title label, falling back to the math symbol."""
    meta = FIELDS.get(field, {})
    return meta.get("title", meta.get("symbol", field))


def is_signed(field: str) -> bool:
    """Whether the field is signed (should use a zero-centred colour scale)."""
    return FIELDS.get(field, {}).get("signed", False)


# ---------------------------------------------------------------------------
# Label dictionaries
# ---------------------------------------------------------------------------

GRID_LABELS_SHORT = {
    "icosahedral":       r"Icosahedral",
    "uniform":           r"Equiangular Lat-Lon",
    "uniform_cos_theta": r"Equal Area Lat-Lon",
}

GRID_LABELS = {k: v + " grid" for k, v in GRID_LABELS_SHORT.items()}

BC_LABELS = {
    "dipole":         "dipole",
    "shifted_dipole": "shifted dipole",
    "tilted_dipole":  "tilted dipole",
    "y43":            r"$Y_4^3$",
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
