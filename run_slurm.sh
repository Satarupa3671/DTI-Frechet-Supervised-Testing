#!/bin/bash
#SBATCH --job-name=dti_simulations
#SBATCH --output=dti_%A_%a.log
#SBATCH --error=dti_%A_%a.err
#SBATCH --array=1-6%1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=40
#SBATCH --mem=320gb
#SBATCH --time=2-20:00:00
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=bhattacharjee.sa@ufl.edu

# Submit from the repository root. Six sequential array jobs each get 40 CPUs;
# they use separate study outputs and never compete for the same allocation.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit with sbatch from the repository root}"
module load R
export SIM_CORES="${SIM_CORES:-${SLURM_CPUS_PER_TASK:-40}}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 BLAS_NUM_THREADS=1 R_NUM_THREADS=1
Rscript --vanilla run_simulations.R full "${SLURM_ARRAY_TASK_ID:?Missing array task ID}"
