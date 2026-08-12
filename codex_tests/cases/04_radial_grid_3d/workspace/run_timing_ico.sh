#!/usr/bin/env bash
# run_timing_ico.sh — benchmark solver runtime across icosahedral refinement levels.
#
# Usage:
#   ./run_timing_ico.sh <max_levels> [output_dir] [n_repeats]
#
# Arguments:
#   max_levels   highest icosahedral refinement level to run (required)
#   output_dir   directory to write timing data into (default: data/timing/icosahedral/results)
#   n_repeats    number of solver runs per level for averaging (default: 3)
#
# Output:
#   <output_dir>/timing_<n>.csv   — per-run timing for level n
#   <output_dir>/summary.csv      — one row per level with mean/std timing
#   <output_dir>/run_info.txt     — metadata
#
# Point counts per level: 10*4^(level-1) + 2
#   level 1 ->    12 pts
#   level 2 ->    42 pts
#   level 3 ->   162 pts
#   level 4 ->   642 pts
#   level 5 -> 2 562 pts
#   level 6 -> 10 242 pts
#
# After this script completes, run:
#   python plot/plot_timing.py <output_dir>

set -euo pipefail

# ---------------------------------------------------------------------------
# Arguments
# ---------------------------------------------------------------------------
if [[ $# -lt 1 ]]; then
    echo "Usage: $0 <max_levels> [output_dir] [n_repeats]" >&2
    exit 1
fi

MAX_LEVELS=$1
OUT_DIR=${2:-"data/timing/icosahedral/results"}
N_REPEATS=${3:-3}

# ---------------------------------------------------------------------------
# Paths (all relative to the directory containing this script)
# ---------------------------------------------------------------------------
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
SOLVER="$SCRIPT_DIR/build/executables/potential_solver"
NL_RECON="$SCRIPT_DIR/namelists/solver/namelist_ico.txt"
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

# Parse solver stdout and print tab-separated: total_ms mod1_ms mod2_ms ...
# The output module may print extra text between "[output] ..." and "done in",
# so we grep for "done in" lines independently of module name lines.
parse_timing() {
    local output="$1"
    local total_ms module_times=""

    total_ms=$(echo "$output" | grep "Total pipeline time:" | sed 's/.*Total pipeline time: \([0-9.e+-]*\) ms/\1/')

    # Each "done in X.XXX ms" line corresponds to one module (in order)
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

# Extract module names from solver stdout — look for [name] lines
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
grid_type icosahedral
levels $MAX_LEVELS
repeats $N_REPEATS
boundary_conditions ${BC:-dipole}
integration_method ${INTEGRATION:-direct_sum}
EOF

echo "Solver:    $SOLVER"
echo "Output:    $OUT_DIR"
echo "Levels:    1 .. $MAX_LEVELS"
echo "Repeats:   $N_REPEATS"
echo ""

# We'll collect summary data and write summary.csv at the end
SUMMARY_LINES=()
HEADER_MODULES=""

for level in $(seq 1 "$MAX_LEVELS"); do
    n_pts=$(python3 -c "print(10 * 4**(${level}-1) + 2)")

    printf "  level %d  (%d points)\n" "$level" "$n_pts"

    # Patch icos_levels and redirect output to /dev/null
    sed -e "s/^icos_levels .*/icos_levels $level/" \
        -e "s|^output_file .*|output_file /dev/null|" \
        "$NL_RECON" > "$TMP_DIR/nl_timing_${level}.txt"

    # Collect per-run timings
    RAW_LINES=()
    for run in $(seq 1 "$N_REPEATS"); do
        output=$("$SOLVER" "$TMP_DIR/nl_timing_${level}.txt" 2>&1)

        # On first run of first level, grab module names for CSV headers
        if [[ -z "$HEADER_MODULES" ]]; then
            HEADER_MODULES=$(parse_module_names "$output")
        fi

        timing=$(parse_timing "$output")
        RAW_LINES+=("$run	$timing")
        printf "    run %d: %s ms (total)\n" "$run" "$(echo "$timing" | cut -f1)"
    done

    # Write per-level CSV: run, total_ms, module1_ms, module2_ms, ...
    {
        # Build header
        header="run,total_ms"
        IFS=$'\t' read -ra mod_names <<< "$HEADER_MODULES"
        for mod in "${mod_names[@]}"; do
            header="${header},${mod}_ms"
        done
        echo "$header"

        for raw in "${RAW_LINES[@]}"; do
            echo "$raw" | tr '\t' ','
        done
    } > "$OUT_DIR/timing_${level}.csv"

    # Compute mean and std for summary using python
    SUMMARY_LINES+=("$(python3 -c "
import sys, math

lines = []
for raw in sys.argv[1:]:
    parts = raw.split('\t')
    # parts: run, total_ms, mod1_ms, mod2_ms, ...
    vals = [float(x) for x in parts[1:]]  # skip run number
    lines.append(vals)

n = len(lines)
ncols = len(lines[0])
means = [sum(lines[r][c] for r in range(n)) / n for c in range(ncols)]
stds  = [math.sqrt(sum((lines[r][c] - means[c])**2 for r in range(n)) / n) for c in range(ncols)]

# Output: level, n_points, mean_total, std_total, mean_mod1, std_mod1, ...
parts = ['$level', '$n_pts']
for c in range(ncols):
    parts.append(f'{means[c]:.4f}')
    parts.append(f'{stds[c]:.4f}')
print(','.join(parts))
" "${RAW_LINES[@]}")")

done

# Write summary.csv
{
    # Build header: level,n_points,mean_total_ms,std_total_ms,mean_<mod>_ms,std_<mod>_ms,...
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
