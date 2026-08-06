#!/usr/bin/env bash
# run_convergence_3d.sh — convergence study for the potential on the full 3-D
# (radial x surface) grid, using the Y_4^3 spherical harmonic as ground truth.
#
# Usage:
#   ./run_convergence_3d.sh <max_steps> [output_dir] [grid_type] [bc] [r_ss]
#
# Arguments:
#   max_steps   number of surface-resolution levels to run (required)
#   output_dir  directory for CSV output (default: outputs/convergence_data_3d)
#   grid_type   "uniform" or "uniform_cos_theta" (default: uniform)
#   bc          boundary_conditions override (default: whatever the namelists
#               specify, i.e. y43). Must be one the exact modules support:
#               dipole, tilted_dipole, y43 -- shifted_dipole has no closed form
#               under a source surface.
#   r_ss        source_surface_radius override (default: unset = open kernel).
#               Requires r_max <= r_ss; radial_grid enforces this.
#
# The surface resolution is refined exactly as in run_convergence_latlon.sh
# (Ntheta = round(5*sqrt(2)^(step-1)), N = 2*Ntheta^2), while the radial grid
# (n_radial, r_max) is held fixed at whatever the 3-D namelists specify. Each
# run evaluates the boundary integral on every shell and, separately, the exact
# analytic solution psi = Y_4^3 / r^5 on the same shells.
#
# Output layout — one subdirectory per shell, each in exactly the format
# plot_convergence.py already expects:
#
#   <output_dir>/shell_000/{reconstruction_<step>.csv, exact_<step>.csv, run_info.txt}
#   <output_dir>/shell_001/...
#   <output_dir>/radii.txt      # "<k> <r_k>" per shell
#   <output_dir>/run_info.txt
#
# After this script completes, run:
#   python plot/plot_convergence_3d.py <output_dir> --save plots/convergence_3d.png
#
# and for a single shell the existing per-shell plotter still works:
#   python plot/plot_convergence.py <output_dir>/shell_003

set -euo pipefail

# ---------------------------------------------------------------------------
# Arguments
# ---------------------------------------------------------------------------
if [[ $# -lt 1 ]]; then
    echo "Usage: $0 <max_steps> [output_dir] [grid_type]" >&2
    exit 1
fi

MAX_STEPS=$1
OUT_DIR=${2:-"outputs/convergence_data_3d"}
GRID_TYPE=${3:-"uniform"}
BC_OVERRIDE=${4:-}
RSS=${5:-}

# ---------------------------------------------------------------------------
# Paths (all relative to the directory containing this script)
# ---------------------------------------------------------------------------
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
SOLVER="$SCRIPT_DIR/build/executables/potential_solver"
NL_RECON="$SCRIPT_DIR/namelists/solver/namelist_latlon_3d.txt"
NL_EXACT="$SCRIPT_DIR/namelists/exact/namelist_exact_latlon_3d.txt"
TMP_DIR=$(mktemp -d)

OUT_DIR="$(mkdir -p "$OUT_DIR" && cd "$OUT_DIR" && pwd)"

# ---------------------------------------------------------------------------
# Sanity checks
# ---------------------------------------------------------------------------
if [[ ! -x "$SOLVER" ]]; then
    echo "Error: solver not found at $SOLVER" >&2
    echo "       Run 'cmake --build build' first." >&2
    exit 1
fi
for nl in "$NL_RECON" "$NL_EXACT"; do
    [[ -f "$nl" ]] || { echo "Error: $nl not found." >&2; exit 1; }
done

trap 'rm -rf "$TMP_DIR"' EXIT

# ---------------------------------------------------------------------------
# Radial grid parameters come from the namelists and must agree between them
# ---------------------------------------------------------------------------
BC=${BC_OVERRIDE:-$(awk '/^boundary_conditions /{print $2}' "$NL_RECON")}
N_RADIAL=$(awk '/^n_radial /{print $2}' "$NL_RECON")
R_MAX=$(awk '/^r_max /{print $2}' "$NL_RECON")

N_RADIAL_E=$(awk '/^n_radial /{print $2}' "$NL_EXACT")
R_MAX_E=$(awk '/^r_max /{print $2}' "$NL_EXACT")
if [[ "$N_RADIAL" != "$N_RADIAL_E" || "$R_MAX" != "$R_MAX_E" ]]; then
    echo "Error: radial grids differ between namelists" >&2
    echo "       $NL_RECON: n_radial=$N_RADIAL r_max=$R_MAX" >&2
    echo "       $NL_EXACT: n_radial=$N_RADIAL_E r_max=$R_MAX_E" >&2
    exit 1
fi

echo "Solver:      $SOLVER"
echo "Output:      $OUT_DIR"
echo "Steps:       1 .. $MAX_STEPS"
echo "Grid type:   $GRID_TYPE"
echo "Boundary:    $BC"
if [[ -n "$RSS" ]]; then
    echo "Kernel:      PFSS, R_ss=$RSS"
else
    echo "Kernel:      open (psi -> 0 at infinity)"
fi
echo "Radial grid: n_radial=$N_RADIAL  r_max=$R_MAX"
echo ""

# Shell directories and the radius table
: > "$OUT_DIR/radii.txt"
for ((k = 0; k < N_RADIAL; k++)); do
    shell_dir=$(printf "%s/shell_%03d" "$OUT_DIR" "$k")
    mkdir -p "$shell_dir"
    r=$(python3 -c "
k, n, rmax = $k, $N_RADIAL, $R_MAX
print(1.0 if n == 1 else 1.0 + k * (rmax - 1.0) / (n - 1))")
    printf "%d %s\n" "$k" "$r" >> "$OUT_DIR/radii.txt"
    cat > "$shell_dir/run_info.txt" << EOF
grid_type $GRID_TYPE
steps $MAX_STEPS
boundary_conditions ${BC:-y43}
source_surface_radius ${RSS:-0}
radius $r
shell $k
EOF
done

cat > "$OUT_DIR/run_info.txt" << EOF
grid_type $GRID_TYPE
steps $MAX_STEPS
boundary_conditions ${BC:-y43}
source_surface_radius ${RSS:-0}
n_radial $N_RADIAL
r_max $R_MAX
EOF

# ---------------------------------------------------------------------------
# Run
# ---------------------------------------------------------------------------
for step in $(seq 1 "$MAX_STEPS"); do
    read -r ntheta n_pts <<< "$(python3 -c "
import math
ntheta = round(5 * math.sqrt(2) ** ($step - 1))
print(ntheta, 2 * ntheta * ntheta)
")"

    printf "  step %d  (Ntheta=%3d, Nphi=%3d, %6d points x %s shells)\n" \
           "$step" "$ntheta" "$((ntheta * 2))" "$n_pts" "$N_RADIAL"

    for kind in recon exact; do
        [[ $kind == recon ]] && nl="$NL_RECON" || nl="$NL_EXACT"
        sed -e "s/^point_count .*/point_count $n_pts/" \
            -e "s/^grid_type .*/grid_type $GRID_TYPE/" \
            -e "s/^boundary_conditions .*/boundary_conditions $BC/" \
            -e "/^source_surface_radius /d" \
            -e "s|^output_file .*|output_file $TMP_DIR/${kind}_${step}.csv|" \
            "$nl" > "$TMP_DIR/nl_${kind}_${step}.txt"

        # The key is absent from the base namelists (they are open-kernel), so
        # it is appended rather than substituted; the delete above keeps this
        # idempotent if that ever changes.
        if [[ -n "$RSS" ]]; then
            echo "source_surface_radius $RSS" >> "$TMP_DIR/nl_${kind}_${step}.txt"
        fi

        # No grid-type special casing: b_field differentiates the kernel
        # analytically, so it runs on Gauss-Legendre nodes too. The
        # finite-difference module this replaced assumed rows equispaced in
        # theta and had to be stripped from the pipeline on that grid.
        "$SOLVER" "$TMP_DIR/nl_${kind}_${step}.txt" > /dev/null
    done

    # Distribute the per-shell files into the per-shell directories under the
    # reconstruction_/exact_ names that convergence_data() looks for.
    for ((k = 0; k < N_RADIAL; k++)); do
        shell_dir=$(printf "%s/shell_%03d" "$OUT_DIR" "$k")
        suffix=$(printf "_r%03d.csv" "$k")
        mv "$TMP_DIR/recon_${step}${suffix}" \
           "$shell_dir/reconstruction_${step}.csv"
        mv "$TMP_DIR/exact_${step}${suffix}" \
           "$shell_dir/exact_${step}.csv"
    done
done

echo ""
echo "Done. To plot convergence across all shells:"
echo "  python plot/plot_convergence_3d.py $OUT_DIR --save plots/convergence_3d.png"
echo "For a single shell:"
echo "  python plot/plot_convergence.py $OUT_DIR/shell_000"
