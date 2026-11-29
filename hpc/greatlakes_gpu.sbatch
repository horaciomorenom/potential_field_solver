#!/bin/bash
#SBATCH --job-name=pfs-kokkos-gpu
#SBATCH --account=YOUR_ACCOUNT          # <-- replace with your U-M Great Lakes Slurm account
#SBATCH --partition=gpu                 # V100 nodes (use spgpu + Kokkos_ARCH_AMPERE80=ON for A40/A100)
#SBATCH --gpus=1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail

mkdir -p logs

# ---------------------------------------------------------------------------
# 1. Load U-M Great Lakes modules
# ---------------------------------------------------------------------------
module purge
module load gcc/11.2.0 cuda/12.1.1 cmake/3.26.3 python/3.11

echo "=== Node & GPU Info ==="
hostname
nvidia-smi
echo "SLURM_CPUS_PER_TASK=${SLURM_CPUS_PER_TASK:-8}"

# ---------------------------------------------------------------------------
# 2. Configure & build Kokkos CUDA (Volta V100)
# ---------------------------------------------------------------------------
BUILD_DIR="build-hpc-cuda"
KOKKOS_VERSION="4.5.01"
KOKKOS_SRC="${BUILD_DIR}/_deps/kokkos-src"

# Ensure nvcc_wrapper is available (from system Kokkos module or Kokkos source)
if ! command -v nvcc_wrapper >/dev/null 2>&1; then
  if [ ! -x "${KOKKOS_SRC}/bin/nvcc_wrapper" ]; then
    echo "Fetching Kokkos ${KOKKOS_VERSION} for nvcc_wrapper..."
    mkdir -p "${BUILD_DIR}/_deps"
    git clone --depth 1 --branch "${KOKKOS_VERSION}" \
      https://github.com/kokkos/kokkos.git "${KOKKOS_SRC}"
  fi
  export PATH="${PWD}/${KOKKOS_SRC}/bin:${PATH}"
fi

# Adjust Kokkos_ARCH_VOLTA70 -> Kokkos_ARCH_AMPERE80 if running on A100/spgpu
cmake --preset hpc-kokkos-cuda \
  -DCMAKE_CXX_COMPILER="$(command -v nvcc_wrapper)" \
  -DFETCHCONTENT_SOURCE_DIR_KOKKOS="${PWD}/${KOKKOS_SRC}"

cmake --build "${BUILD_DIR}" -j "${SLURM_CPUS_PER_TASK:-8}"

# ---------------------------------------------------------------------------
# 3. Verify all 13 CTest suites on GPU
# ---------------------------------------------------------------------------
echo "=== Running CTest on GPU ==="
ctest --test-dir "${BUILD_DIR}" --output-on-failure

# ---------------------------------------------------------------------------
# 4. Run Kokkos CUDA vs pfsspy benchmark
# ---------------------------------------------------------------------------
PYTHON_BIN="${PYTHON_BIN:-python3}"
if [ -x ".venv-benchmark-fortran/bin/python" ]; then
  PYTHON_BIN=".venv-benchmark-fortran/bin/python"
fi

OUTDIR="benchmarks/results_gl_cuda_${SLURM_JOB_ID:-local}"
SOLVER_BIN="${BUILD_DIR}/executables/potential_solver"
GONG_RES="${GONG_RES:-90x45,180x90,360x180}"
SEEDS="${SEEDS:-192,768,3072}"
REPS="${REPS:-3}"

echo "=== Preparing benchmark inputs in ${OUTDIR} ==="
"${PYTHON_BIN}" benchmark_pfss.py prepare \
  --outdir "${OUTDIR}" \
  --resolutions "${GONG_RES}" \
  --seed-milestones "${SEEDS}"

echo "=== Running Kokkos CUDA (cpp, cpp_volume) vs pfsspy ==="
"${PYTHON_BIN}" benchmark_pfss.py run \
  --outdir "${OUTDIR}" \
  --solver-bin "${SOLVER_BIN}" \
  --threads "${SLURM_CPUS_PER_TASK:-8}" \
  --repetitions "${REPS}" \
  --seed-milestones "${SEEDS}" \
  --backends cpp cpp_volume pfsspy

echo "=== Generating report ==="
"${PYTHON_BIN}" benchmark_pfss.py report --outdir "${OUTDIR}"
echo "Done! Report written to ${OUTDIR}/report.md"
