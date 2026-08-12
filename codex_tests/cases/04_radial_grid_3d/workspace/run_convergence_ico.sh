#!/usr/bin/env bash
# run_convergence.sh — generate reconstruction and exact-potential CSVs
# at icosahedral refinement levels 1..MAX_LEVELS.
#
# Usage:
#   ./run_convergence.sh <max_levels> [output_dir]
#
# Arguments:
#   max_levels   highest icosahedral refinement level to run (required)
#   output_dir   directory to write all CSVs into (default: convergence_data)
#
# Output (one pair per level):
#   <output_dir>/reconstruction_<n>.csv
#   <output_dir>/exact_<n>.csv
#
# After this script completes, run:
#   python plot/plot_convergence.py <output_dir>
#
# Point counts per level: 10*4^(level-1) + 2
#   level 1 ->    12 pts
#   level 2 ->    42 pts
#   level 3 ->   162 pts
#   level 4 ->   642 pts
#   level 5 -> 2 562 pts
#   level 6 -> 10 242 pts

set -euo pipefail

# ---------------------------------------------------------------------------
# Arguments
# ---------------------------------------------------------------------------
if [[ $# -lt 1 ]]; then
    echo "Usage: $0 <max_levels> [output_dir]" >&2
    exit 1
fi

MAX_LEVELS=$1
OUT_DIR=${2:-"convergence_data"}

# ---------------------------------------------------------------------------
# Paths (all relative to the directory containing this script)
# ---------------------------------------------------------------------------
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
SOLVER="$SCRIPT_DIR/build/executables/potential_solver"
NL_RECON="$SCRIPT_DIR/namelists/solver/namelist_ico.txt"
NL_EXACT="$SCRIPT_DIR/namelists/exact/namelist_exact_ico.txt"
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

# Remove temp dir on exit
trap 'rm -rf "$TMP_DIR"' EXIT

# ---------------------------------------------------------------------------
# Run
# ---------------------------------------------------------------------------

# Extract boundary_conditions from the reconstruction namelist
BC=$(grep "^boundary_conditions " "$NL_RECON" | awk '{print $2}')

# Write simulation metadata for plot_convergence.py
cat > "$OUT_DIR/run_info.txt" << EOF
grid_type icosahedral
levels $MAX_LEVELS
boundary_conditions ${BC:-dipole}
EOF

echo "Solver:    $SOLVER"
echo "Output:    $OUT_DIR"
echo "Levels:    1 .. $MAX_LEVELS"
echo ""

for level in $(seq 1 "$MAX_LEVELS"); do
    n_pts=$(python3 -c "print(10 * 4**(${level}-1) + 2)")
    recon_csv="$OUT_DIR/reconstruction_${level}.csv"
    exact_csv="$OUT_DIR/exact_${level}.csv"

    printf "  level %d  (%d points)\n" "$level" "$n_pts"

    # Patch icos_levels and output_file into a temp copy of each namelist
    sed -e "s/^icos_levels .*/icos_levels $level/" \
        -e "s|^output_file .*|output_file $recon_csv|" \
        "$NL_RECON" > "$TMP_DIR/nl_recon_${level}.txt"

    sed -e "s/^icos_levels .*/icos_levels $level/" \
        -e "s|^output_file .*|output_file $exact_csv|" \
        "$NL_EXACT" > "$TMP_DIR/nl_exact_${level}.txt"

    "$SOLVER" "$TMP_DIR/nl_recon_${level}.txt" > /dev/null
    "$SOLVER" "$TMP_DIR/nl_exact_${level}.txt"  > /dev/null
done

echo ""
echo "Done. To plot convergence:"
echo "  python plot/plot_convergence.py $OUT_DIR"
