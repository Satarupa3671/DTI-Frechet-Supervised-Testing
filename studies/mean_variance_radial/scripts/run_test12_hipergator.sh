#!/bin/bash
# Submit from the extracted package root: sbatch scripts/run_test12_hipergator.sh
# Each array task runs one object study. %1 runs them sequentially, using at
# most 40 allocated CPU cores at a time, not 120 cores simultaneously.
#SBATCH --job-name=dti_test12
#SBATCH --output=test12_%A_%a.log
#SBATCH --error=test12_%A_%a.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=40
#SBATCH --mem=320gb
#SBATCH --time=2-20:00:00
#SBATCH --array=1-3%1
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=bhattacharjee.sa@ufl.edu

set -euo pipefail

# SLURM executes a copied script, so its temporary script directory is not the
# package directory. Submission from the package root is the default contract.
study_root="${T12_PACKAGE_ROOT:-${SLURM_SUBMIT_DIR:-.}}"
cd "$study_root"
if [[ ! -f R/run_test12_sensitivity.R ]]; then
    echo "Submit from the extracted package root, or set T12_PACKAGE_ROOT." >&2
    exit 1
fi

# Exported user settings override defaults. The R entry point rejects requests
# for more workers than SLURM allocated. Threaded BLAS remains single-threaded
# inside every R worker to prevent 40-by-40 oversubscription.
export T12_MODE="${T12_MODE:-full}"
export T12_REPS="${T12_REPS:-1000}"
export SIM_CORES="${SIM_CORES:-${SLURM_CPUS_PER_TASK:-40}}"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export BLAS_NUM_THREADS=1
export R_NUM_THREADS=1

module load R
objects=(wasserstein spd composition)
array_index="${SLURM_ARRAY_TASK_ID:-1}"
if [[ "$array_index" -lt 1 || "$array_index" -gt 3 ]]; then
    echo "SLURM_ARRAY_TASK_ID must be 1, 2, or 3." >&2
    exit 1
fi
object="${objects[$((array_index - 1))]}"
echo "Starting ${object}; workers=${SIM_CORES}; repetitions=${T12_REPS}; mode=${T12_MODE}"
date
Rscript --vanilla R/run_test12_sensitivity.R "$object"
date
echo "Completed ${object}. SLURM will send the configured END notification."
