#!/usr/bin/env bash
# run_convergence_latlon.sh — convergence study for the lat-lon grid.
#
# Usage:
#   ./run_convergence_latlon.sh <max_steps> [output_dir] [grid_type]
#
# Arguments:
#   max_steps   number of resolution levels to run (required)
#   output_dir  directory for CSV output (default: convergence_data_latlon)
#   grid_type   "uniform" or "uniform_cos_theta" (default: uniform_cos_theta)
#
# Grid dimensions: Ntheta rows, Nphi = 2*Ntheta columns (2:1 aspect ratio).
# Ntheta grows as round(5 * sqrt(2)^(step-1)) so N = 2*Ntheta^2 doubles each step.
#
#   step 1 ->    50 pts  (Ntheta= 5, Nphi= 10)
#   step 2 ->    98 pts  (Ntheta= 7, Nphi= 14)
#   step 3 ->   200 pts  (Ntheta=10, Nphi= 20)
#   step 4 ->   392 pts  (Ntheta=14, Nphi= 28)
#   step 5 ->   800 pts  (Ntheta=20, Nphi= 40)
#   step 6 ->  1568 pts  (Ntheta=28, Nphi= 56)
#   step 7 ->  3200 pts  (Ntheta=40, Nphi= 80)
#   step 8 ->  6498 pts  (Ntheta=57, Nphi=114)
#   step 9 -> 12800 pts  (Ntheta=80, Nphi=160)
#
# After this script completes, run:
#   python plot/plot_convergence.py <output_dir>

set -euo pipefail

# ---------------------------------------------------------------------------
# Arguments
# ---------------------------------------------------------------------------
if [[ $# -lt 1 ]]; then
    echo "Usage: $0 <max_steps> [output_dir] [grid_type]" >&2
    exit 1
fi

MAX_STEPS=$1
OUT_DIR=${2:-"convergence_data_latlon"}
GRID_TYPE=${3:-"uniform_cos_theta"}

# ---------------------------------------------------------------------------
# Paths (all relative to the directory containing this script)
# ---------------------------------------------------------------------------
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
SOLVER="$SCRIPT_DIR/build/executables/potential_solver"
NL_RECON="$SCRIPT_DIR/namelists/solver/namelist_latlon.txt"
NL_EXACT="$SCRIPT_DIR/namelists/exact/namelist_exact_latlon.txt"
TMP_DIR=$(mktemp -d)

# Resolve output dir relative to cwd, not script dir
OUT_DIR="$(mkdir -p "$OUT_DIR" && cd "$OUT_DIR" && pwd)"

# ---------------------------------------------------------------------------
# Sanity checks
# ---------------------------------------------------------------------------
if [[ ! -x "$SOLVER" ]]; then
    echo "Error: solver not found at $SOLVER" >&2
    echo "       Run 'cmake --build build' first." >&2
    exit 1
fi

if [[ ! -f "$NL_RECON" ]]; then
    echo "Error: $NL_RECON not found." >&2; exit 1
fi
if [[ ! -f "$NL_EXACT" ]]; then
    echo "Error: $NL_EXACT not found." >&2; exit 1
fi

trap 'rm -rf "$TMP_DIR"' EXIT

# ---------------------------------------------------------------------------
# Run
# ---------------------------------------------------------------------------

# Extract boundary_conditions from the reconstruction namelist
BC=$(grep "^boundary_conditions " "$NL_RECON" | awk '{print $2}')

# Write simulation metadata for plot_convergence.py
cat > "$OUT_DIR/run_info.txt" << EOF
grid_type $GRID_TYPE
steps $MAX_STEPS
boundary_conditions ${BC:-dipole}
EOF

echo "Solver:    $SOLVER"
echo "Output:    $OUT_DIR"
echo "Steps:     1 .. $MAX_STEPS"
echo "Grid type: $GRID_TYPE"
echo ""

for step in $(seq 1 "$MAX_STEPS"); do
    # Ntheta = round(5 * sqrt(2)^(step-1)),  N = 2 * Ntheta^2
    read -r ntheta n_pts <<< "$(python3 -c "
import math
ntheta = round(5 * math.sqrt(2) ** ($step - 1))
print(ntheta, 2 * ntheta * ntheta)
")"

    recon_csv="$OUT_DIR/reconstruction_${step}.csv"
    exact_csv="$OUT_DIR/exact_${step}.csv"

    printf "  step %d  (Ntheta=%3d, Nphi=%3d, %5d points)\n" \
           "$step" "$ntheta" "$((ntheta * 2))" "$n_pts"

    # Patch reconstruction namelist:
    #   point_count, grid_type, output_file
    sed -e "s/^point_count .*/point_count $n_pts/" \
        -e "s/^grid_type .*/grid_type $GRID_TYPE/" \
        -e "s|^output_file .*|output_file $recon_csv|" \
        "$NL_RECON" > "$TMP_DIR/nl_recon_${step}.txt"
    # Append point_count if the original namelist omits it
    if ! grep -q "^point_count " "$NL_RECON"; then
        echo "point_count $n_pts" >> "$TMP_DIR/nl_recon_${step}.txt"
    fi

    # Patch exact namelist:
    #   point_count (add if absent), grid_type, output_file
    sed -e "s/^point_count .*/point_count $n_pts/" \
        -e "s/^grid_type .*/grid_type $GRID_TYPE/" \
        -e "s|^output_file .*|output_file $exact_csv|" \
        "$NL_EXACT" > "$TMP_DIR/nl_exact_${step}.txt"
    if ! grep -q "^point_count " "$NL_EXACT"; then
        echo "point_count $n_pts" >> "$TMP_DIR/nl_exact_${step}.txt"
    fi

    "$SOLVER" "$TMP_DIR/nl_recon_${step}.txt" > /dev/null
    "$SOLVER" "$TMP_DIR/nl_exact_${step}.txt"  > /dev/null
done

echo ""
echo "Done. To plot convergence:"
echo "  python plot/plot_convergence.py $OUT_DIR"
