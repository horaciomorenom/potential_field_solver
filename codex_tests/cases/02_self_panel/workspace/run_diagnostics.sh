#!/usr/bin/env bash
# run_diagnostics.sh — run convergence and generate all diagnostic plots
# for a given boundary-conditions directory.
#
# Usage:
#   ./run_diagnostics.sh <max_levels> <grid_type> <base_dir>
#
# Arguments:
#   max_levels   highest refinement level to run (required)
#   grid_type    grid type: ico | latlon_unif | latlon_cos (required)
#   base_dir     base directory for this BC set, e.g. data/convergence/shifted_dipole
#
# Creates:
#   <base_dir>/results/   — CSV output from the solver
#   <base_dir>/plots/     — PNG diagnostic plots
#
# Examples:
#   ./run_diagnostics.sh 7 ico          data/convergence/shifted_dipole
#   ./run_diagnostics.sh 9 latlon_unif  data/convergence/shifted_dipole
#   ./run_diagnostics.sh 9 latlon_cos   data/convergence/shifted_dipole

set -euo pipefail

if [[ $# -lt 3 ]]; then
    echo "Usage: $0 <max_levels> <grid_type> <base_dir>" >&2
    echo "  grid_type: ico | latlon_unif | latlon_cos" >&2
    exit 1
fi

MAX_LEVELS=$1
GRID_TYPE=$2
BASE_DIR=$3

case "$GRID_TYPE" in
    ico)            RUNNER="run_convergence_ico.sh";    LATLON_SUBTYPE="" ;;
    latlon_unif)    RUNNER="run_convergence_latlon.sh"; LATLON_SUBTYPE="uniform" ;;
    latlon_cos)     RUNNER="run_convergence_latlon.sh"; LATLON_SUBTYPE="uniform_cos_theta" ;;
    *)
        echo "Error: grid_type must be 'ico', 'latlon_unif', or 'latlon_cos', got '$GRID_TYPE'" >&2
        exit 1
        ;;
esac
RESULTS_DIR="$BASE_DIR/results"
PLOTS_DIR="$BASE_DIR/plots"

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"

mkdir -p "$RESULTS_DIR" "$PLOTS_DIR"

echo "==> Running convergence [$GRID_TYPE] (levels 1..$MAX_LEVELS) -> $RESULTS_DIR"
if [[ -n "$LATLON_SUBTYPE" ]]; then
    "$SCRIPT_DIR/$RUNNER" "$MAX_LEVELS" "$RESULTS_DIR" "$LATLON_SUBTYPE"
else
    "$SCRIPT_DIR/$RUNNER" "$MAX_LEVELS" "$RESULTS_DIR"
fi

echo ""
echo "==> Generating plots -> $PLOTS_DIR"

EXACT_CSV="$RESULTS_DIR/exact_${MAX_LEVELS}.csv"
RECON_CSV="$RESULTS_DIR/reconstruction_${MAX_LEVELS}.csv"

echo "  error_3d.png"
python "$SCRIPT_DIR/plot/plot_compare.py" \
    "$EXACT_CSV" "$RECON_CSV" \
    --save "$PLOTS_DIR/error_3d.png" \
    --view 3d \
    --projection mollweide

echo "  error_2d.png"
python "$SCRIPT_DIR/plot/plot_compare.py" \
    "$EXACT_CSV" "$RECON_CSV" \
    --save "$PLOTS_DIR/error_2d.png" \
    --view 2d \
    --projection mollweide

echo "  convergence.png"
python "$SCRIPT_DIR/plot/plot_convergence.py" \
    "$RESULTS_DIR" \
    --save "$PLOTS_DIR/convergence.png"

echo ""
echo "Done. Plots written to $PLOTS_DIR"
