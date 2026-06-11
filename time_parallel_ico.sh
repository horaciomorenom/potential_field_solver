#!/usr/bin/env bash
# time_parallel_ico.sh — benchmark solver thread-scaling across icosahedral levels.
#
# Usage:
#   ./time_parallel_ico.sh <max_levels> <max_threads> [output_dir] [n_repeats]
#
# Arguments:
#   max_levels   highest icosahedral refinement level to run (required)
#   max_threads  highest thread count to test (required)
#   output_dir   directory to write timing data into (default: data/timing/parallel/results)
#   n_repeats    number of solver runs per (threads, level) for averaging (default: 3)
#
# Thread counts: starting from 1 (serial), the count is doubled until it reaches
#   max_threads. If max_threads is not a power of two, it is included as a final
#   point (e.g. max_threads=6 -> 1, 2, 4, 6).
#
# Output layout (each threads_<n>/ dir is a drop-in for plot/plot_timing.py):
#   <output_dir>/threads_<n>/summary.csv     — mean/std timing per level
#   <output_dir>/threads_<n>/timing_<l>.csv  — per-run timing for level l
#   <output_dir>/threads_<n>/run_info.txt    — metadata for that thread count
#   <output_dir>/run_info.txt                — top-level metadata (thread list)
#
# Point counts per level: 10*4^(level-1) + 2
#
# After this script completes, plot with:
#   python plot/plot_scaling.py <output_dir>            # speedup / efficiency vs threads
#   python plot/plot_timing.py  <output_dir>/threads_8  # time vs N for one thread count

set -euo pipefail

# ---------------------------------------------------------------------------
# Arguments
# ---------------------------------------------------------------------------
if [[ $# -lt 2 ]]; then
    echo "Usage: $0 <max_levels> <max_threads> [output_dir] [n_repeats]" >&2
    exit 1
fi

MAX_LEVELS=$1
MAX_THREADS=$2
OUT_DIR=${3:-"data/timing/parallel/results"}
N_REPEATS=${4:-3}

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

# Extract module names from solver stdout — look for [name] ... lines
parse_module_names() {
    local output="$1"
    echo "$output" | grep -o '\[[^]]*\] \.\.\.' | sed 's/\[\([^]]*\)\] \.\.\./\1/' | tr '\n' '\t' | sed 's/\t$//'
}

# Build the doubling thread schedule (1 2 4 ... up to MAX_THREADS, inclusive).
thread_schedule() {
    local t=1
    while [[ "$t" -lt "$MAX_THREADS" ]]; do
        echo "$t"
        t=$((t * 2))
    done
    echo "$MAX_THREADS"   # always include the cap exactly (deduped below if power of 2)
}

# ---------------------------------------------------------------------------
# Run
# ---------------------------------------------------------------------------

# Extract metadata from the namelist
BC=$(grep "^boundary_conditions " "$NL_RECON" | awk '{print $2}')
INTEGRATION=$(grep "^integration_method " "$NL_RECON" | awk '{print $2}')

# Deduplicate the thread schedule (avoids a doubled final entry when
# MAX_THREADS is a power of two).
THREAD_LIST=$(thread_schedule | awk '!seen[$0]++' | sort -n | uniq)

echo "Solver:    $SOLVER"
echo "Output:    $OUT_DIR"
echo "Levels:    1 .. $MAX_LEVELS"
echo "Threads:   $(echo "$THREAD_LIST" | tr '\n' ' ')"
echo "Repeats:   $N_REPEATS"
echo ""

# Top-level metadata describing the whole sweep
cat > "$OUT_DIR/run_info.txt" << EOF
grid_type icosahedral
levels $MAX_LEVELS
repeats $N_REPEATS
boundary_conditions ${BC:-dipole}
integration_method ${INTEGRATION:-direct_sum}
thread_list $(echo "$THREAD_LIST" | tr '\n' ' ' | sed 's/ $//')
EOF

HEADER_MODULES=""

for num_threads in $THREAD_LIST; do
    echo "=== threads: $num_threads ==="

    THREAD_DIR="$OUT_DIR/threads_${num_threads}"
    mkdir -p "$THREAD_DIR"

    # Per-thread metadata, compatible with plot/plot_timing.py
    cat > "$THREAD_DIR/run_info.txt" << EOF
grid_type icosahedral
levels $MAX_LEVELS
repeats $N_REPEATS
boundary_conditions ${BC:-dipole}
integration_method ${INTEGRATION:-direct_sum}
threads $num_threads
EOF

    SUMMARY_LINES=()

    for level in $(seq 1 "$MAX_LEVELS"); do
        n_pts=$(python3 -c "print(10 * 4**(${level}-1) + 2)")
        printf "  level %d  (%d points)\n" "$level" "$n_pts"

        sed -e "s/^icos_levels .*/icos_levels $level/" \
            -e "s|^output_file .*|output_file /dev/null|" \
            "$NL_RECON" > "$TMP_DIR/nl_t${num_threads}_l${level}.txt"

        RAW_LINES=()
        for run in $(seq 1 "$N_REPEATS"); do
            output=$(OMP_NUM_THREADS=$num_threads "$SOLVER" "$TMP_DIR/nl_t${num_threads}_l${level}.txt" 2>&1)

            if [[ -z "$HEADER_MODULES" ]]; then
                HEADER_MODULES=$(parse_module_names "$output")
            fi

            timing=$(parse_timing "$output")
            RAW_LINES+=("$run	$timing")
            printf "    run %d: %s ms (total)\n" "$run" "$(echo "$timing" | cut -f1)"
        done

        # Per-level CSV: run, total_ms, module1_ms, ...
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
        } > "$THREAD_DIR/timing_${level}.csv"

        # Mean/std summary row for this level
        SUMMARY_LINES+=("$(python3 -c "
import sys, math

lines = []
for raw in sys.argv[1:]:
    parts = raw.split('\t')
    vals = [float(x) for x in parts[1:]]  # skip run number
    lines.append(vals)

n = len(lines)
ncols = len(lines[0])
means = [sum(lines[r][c] for r in range(n)) / n for c in range(ncols)]
stds  = [math.sqrt(sum((lines[r][c] - means[c])**2 for r in range(n)) / n) for c in range(ncols)]

parts = ['$level', '$n_pts']
for c in range(ncols):
    parts.append(f'{means[c]:.4f}')
    parts.append(f'{stds[c]:.4f}')
print(','.join(parts))
" "${RAW_LINES[@]}")")
    done

    # summary.csv for this thread count — same schema as run_timing_ico.sh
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
    } > "$THREAD_DIR/summary.csv"
done

echo ""
echo "Done. Results in $OUT_DIR"
echo "  threads_<n>/summary.csv   — mean/std timing per level for n threads"
echo ""
echo "To plot:"
echo "  python plot/plot_scaling.py $OUT_DIR"
echo "  python plot/plot_timing.py  $OUT_DIR/threads_${MAX_THREADS}"
