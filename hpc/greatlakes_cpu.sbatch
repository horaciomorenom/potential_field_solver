#!/bin/bash
#SBATCH --job-name=pfs-kokkos-omp
#SBATCH --account=YOUR_ACCOUNT          # <-- replace with your U-M Great Lakes Slurm account
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=36
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail

mkdir -p logs

# ---------------------------------------------------------------------------
# 1. Load U-M Great Lakes modules
# ---------------------------------------------------------------------------
module purge
module load gcc/11.2.0 cmake/3.26.3 python/3.11

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-36}"
export OMP_PROC_BIND=spread
export OMP_PLACES=threads

echo "=== Node & CPU Info ==="
hostname
lscpu | grep -E "Model name|CPU\(s\):" || true
echo "OMP_NUM_THREADS=${OMP_NUM_THREADS}"

# ---------------------------------------------------------------------------
# 2. Configure & build Kokkos OpenMP (Skylake-SP)
# ---------------------------------------------------------------------------
BUILD_DIR="build-hpc-omp"
cmake --preset hpc-kokkos-omp
cmake --build "${BUILD_DIR}" -j "${OMP_NUM_THREADS}"

# ---------------------------------------------------------------------------
# 3. Verify all 13 CTest suites
# ---------------------------------------------------------------------------
echo "=== Running CTest on CPU OpenMP ==="
ctest --test-dir "${BUILD_DIR}" --output-on-failure

# ---------------------------------------------------------------------------
# 4. Run Kokkos OpenMP vs pfsspy benchmark
# ---------------------------------------------------------------------------
PYTHON_BIN="${PYTHON_BIN:-python3}"
if [ -x ".venv-benchmark-fortran/bin/python" ]; then
  PYTHON_BIN=".venv-benchmark-fortran/bin/python"
fi

OUTDIR="benchmarks/results_gl_omp_${SLURM_JOB_ID:-local}"
SOLVER_BIN="${BUILD_DIR}/executables/potential_solver"
GONG_RES="${GONG_RES:-90x45,180x90,360x180}"
SEEDS="${SEEDS:-192,768,3072}"
REPS="${REPS:-3}"

echo "=== Preparing benchmark inputs in ${OUTDIR} ==="
"${PYTHON_BIN}" benchmark_pfss.py prepare \
  --outdir "${OUTDIR}" \
  --resolutions "${GONG_RES}" \
  --seed-milestones "${SEEDS}"

echo "=== Running Kokkos OpenMP (cpp, cpp_volume) vs pfsspy ==="
"${PYTHON_BIN}" benchmark_pfss.py run \
  --outdir "${OUTDIR}" \
  --solver-bin "${SOLVER_BIN}" \
  --threads "${OMP_NUM_THREADS}" \
  --repetitions "${REPS}" \
  --seed-milestones "${SEEDS}" \
  --backends cpp cpp_volume pfsspy

echo "=== Generating report ==="
"${PYTHON_BIN}" benchmark_pfss.py report --outdir "${OUTDIR}"
echo "Done! Report written to ${OUTDIR}/report.md"
