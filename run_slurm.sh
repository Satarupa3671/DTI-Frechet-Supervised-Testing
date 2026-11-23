#!/bin/bash
#SBATCH --job-name=dti_simulations
#SBATCH --output=dti_%A_%a.log
#SBATCH --error=dti_%A_%a.err
#SBATCH --array=1-6%1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=40
#SBATCH --mem=320gb
#SBATCH --time=2-20:00:00

# Submit from the repository root. Each array task gets 40 CPUs by default;
# at most one task runs at a time, protecting shared competitor summaries.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit with sbatch from the repository root}"
# On HiPerGator, load R. A different site can set R_MODULE to its module name;
# if Rscript is already on PATH and no module command exists, use that R.
if type module >/dev/null 2>&1; then
  module load "${R_MODULE:-R}"
fi
command -v Rscript >/dev/null || { echo "Rscript is not on PATH" >&2; exit 1; }
export SIM_CORES="${SIM_CORES:-${SLURM_CPUS_PER_TASK:-40}}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 BLAS_NUM_THREADS=1 R_NUM_THREADS=1
Rscript --vanilla run_simulations.R full "${SLURM_ARRAY_TASK_ID:?Missing array task ID}"
