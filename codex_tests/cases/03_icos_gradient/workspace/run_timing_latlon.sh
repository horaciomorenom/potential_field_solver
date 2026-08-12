#!/usr/bin/env bash
# run_timing_latlon.sh — benchmark solver runtime across lat-lon grid resolutions.
#
# Usage:
#   ./run_timing_latlon.sh <max_steps> [output_dir] [grid_type] [n_repeats]
#
# Arguments:
#   max_steps   number of resolution levels to run (required)
#   output_dir  directory for timing output (default: data/timing/latlon/results)
#   grid_type   "uniform" or "uniform_cos_theta" (default: uniform_cos_theta)
#   n_repeats   number of solver runs per step for averaging (default: 3)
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
#   python plot/plot_timing.py <output_dir>

set -euo pipefail

# ---------------------------------------------------------------------------
# Arguments
# ---------------------------------------------------------------------------
if [[ $# -lt 1 ]]; then
    echo "Usage: $0 <max_steps> [output_dir] [grid_type] [n_repeats]" >&2
    exit 1
fi

MAX_STEPS=$1
OUT_DIR=${2:-"data/timing/latlon/results"}
GRID_TYPE=${3:-"uniform_cos_theta"}
N_REPEATS=${4:-3}

# ---------------------------------------------------------------------------
# Paths (all relative to the directory containing this script)
# ---------------------------------------------------------------------------
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
SOLVER="$SCRIPT_DIR/build/executables/potential_solver"
NL_RECON="$SCRIPT_DIR/namelists/solver/namelist_latlon.txt"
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

# Remove temp dir on exit
trap 'rm -rf "$TMP_DIR"' EXIT

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

parse_timing() {
    local output="$1"
    local total_ms module_times=""

    total_ms=$(echo "$output" | grep "Total pipeline time:" | sed 's/.*Total pipeline time: \([0-9.e+-]*\) ms/\1/')

    while IFS= read -r line; do
        local ms
        ms=$(echo "$line" | sed 's/.*done in \([0-9.e+-]*\) ms.*/\1/')
        if [[ -n "$module_times" ]]; then
            module_times="${module_times}	${ms}"
        else
            module_times="$ms"
        fi
    done < <(echo "$output" | grep "done in [0-9]")

    echo "${total_ms}	${module_times}"
}

parse_module_names() {
    local output="$1"
    echo "$output" | grep -o '\[[^]]*\] \.\.\.' | sed 's/\[\([^]]*\)\] \.\.\./\1/' | tr '\n' '\t' | sed 's/\t$//'
}

# ---------------------------------------------------------------------------
# Run
# ---------------------------------------------------------------------------

# Extract metadata from the namelist
BC=$(grep "^boundary_conditions " "$NL_RECON" | awk '{print $2}')
INTEGRATION=$(grep "^integration_method " "$NL_RECON" | awk '{print $2}')

# Write simulation metadata
cat > "$OUT_DIR/run_info.txt" << EOF
grid_type $GRID_TYPE
steps $MAX_STEPS
repeats $N_REPEATS
boundary_conditions ${BC:-dipole}
integration_method ${INTEGRATION:-direct_sum}
EOF

echo "Solver:    $SOLVER"
echo "Output:    $OUT_DIR"
echo "Steps:     1 .. $MAX_STEPS"
echo "Grid type: $GRID_TYPE"
echo "Repeats:   $N_REPEATS"
echo ""

SUMMARY_LINES=()
HEADER_MODULES=""

for step in $(seq 1 "$MAX_STEPS"); do
    # Ntheta = round(5 * sqrt(2)^(step-1)),  N = 2 * Ntheta^2
    read -r ntheta n_pts <<< "$(python3 -c "
import math
ntheta = round(5 * math.sqrt(2) ** ($step - 1))
print(ntheta, 2 * ntheta * ntheta)
")"

    printf "  step %d  (Ntheta=%3d, Nphi=%3d, %5d points)\n" \
           "$step" "$ntheta" "$((ntheta * 2))" "$n_pts"

    # Patch namelist: point_count, grid_type, output to /dev/null
    sed -e "s/^point_count .*/point_count $n_pts/" \
        -e "s/^grid_type .*/grid_type $GRID_TYPE/" \
        -e "s|^output_file .*|output_file /dev/null|" \
        "$NL_RECON" > "$TMP_DIR/nl_timing_${step}.txt"
    # Append point_count if the original namelist omits it
    if ! grep -q "^point_count " "$NL_RECON"; then
        echo "point_count $n_pts" >> "$TMP_DIR/nl_timing_${step}.txt"
    fi

    RAW_LINES=()
    for run in $(seq 1 "$N_REPEATS"); do
        output=$("$SOLVER" "$TMP_DIR/nl_timing_${step}.txt" 2>&1)

        if [[ -z "$HEADER_MODULES" ]]; then
            HEADER_MODULES=$(parse_module_names "$output")
        fi

        timing=$(parse_timing "$output")
        RAW_LINES+=("$run	$timing")
        printf "    run %d: %s ms (total)\n" "$run" "$(echo "$timing" | cut -f1)"
    done

    # Write per-step CSV
    {
        header="run,total_ms"
        IFS=$'\t' read -ra mod_names <<< "$HEADER_MODULES"
        for mod in "${mod_names[@]}"; do
            header="${header},${mod}_ms"
        done
        echo "$header"

        for raw in "${RAW_LINES[@]}"; do
            echo "$raw" | tr '\t' ','
        done
    } > "$OUT_DIR/timing_${step}.csv"

    # Compute mean and std for summary
    SUMMARY_LINES+=("$(python3 -c "
import sys, math

lines = []
for raw in sys.argv[1:]:
    parts = raw.split('\t')
    vals = [float(x) for x in parts[1:]]
    lines.append(vals)

n = len(lines)
ncols = len(lines[0])
means = [sum(lines[r][c] for r in range(n)) / n for c in range(ncols)]
stds  = [math.sqrt(sum((lines[r][c] - means[c])**2 for r in range(n)) / n) for c in range(ncols)]

parts = ['$step', '$n_pts']
for c in range(ncols):
    parts.append(f'{means[c]:.4f}')
    parts.append(f'{stds[c]:.4f}')
print(','.join(parts))
" "${RAW_LINES[@]}")")

done

# Write summary.csv
{
    header="level,n_points,mean_total_ms,std_total_ms"
    IFS=$'\t' read -ra mod_names <<< "$HEADER_MODULES"
    for mod in "${mod_names[@]}"; do
        header="${header},mean_${mod}_ms,std_${mod}_ms"
    done
    echo "$header"

    for line in "${SUMMARY_LINES[@]}"; do
        echo "$line"
    done
} > "$OUT_DIR/summary.csv"

echo ""
echo "Done. Results in $OUT_DIR"
echo "  summary.csv      — mean/std timing per level"
echo "  timing_<n>.csv   — per-run timing data"
echo ""
echo "To plot:"
echo "  python plot/plot_timing.py $OUT_DIR"
