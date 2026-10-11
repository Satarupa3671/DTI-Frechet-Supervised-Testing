#!/bin/bash
# Submit from the package root: sbatch scripts/run_composition_hipergator.sh
# This job runs only the compositional mean-variance/radial study.
#SBATCH --job-name=dti_compfast
#SBATCH --output=compfast_%j.log
#SBATCH --error=compfast_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=40
#SBATCH --mem=320gb
#SBATCH --time=2-20:00:00
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=bhattacharjee.sa@ufl.edu

set -euo pipefail

study_root="${T12_PACKAGE_ROOT:-${SLURM_SUBMIT_DIR:-.}}"
cd "$study_root"
if [[ ! -f R/run_test12_sensitivity.R ]]; then
    echo "Submit from the extracted package root, or set T12_PACKAGE_ROOT." >&2
    exit 1
fi

export T12_MODE="${T12_MODE:-full}"
export T12_REPS="${T12_REPS:-200}"
export SIM_CORES="${SIM_CORES:-${SLURM_CPUS_PER_TASK:-40}}"
export T12_BATCH_SIZE="${T12_BATCH_SIZE:-40}"
export T12_EXPORT_SECONDS="${T12_EXPORT_SECONDS:-300}"
export T12_EXPORT_TASKS="${T12_EXPORT_TASKS:-1000}"
export T12_FAST_BACKEND="${T12_FAST_BACKEND:-native}"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export BLAS_NUM_THREADS=1
export R_NUM_THREADS=1
export GOTO_NUM_THREADS=1

module load R
echo "Starting composition; workers=${SIM_CORES}; repetitions=${T12_REPS}; backend=${T12_FAST_BACKEND}"
date
if [[ -f R/check_environment.R ]]; then
    Rscript --vanilla R/check_environment.R composition
fi
if [[ -f R/run_compositional_fast.R ]]; then
    Rscript --vanilla R/run_compositional_fast.R
else
    Rscript --vanilla R/run_test12_sensitivity.R composition
fi
date
echo "Completed composition. SLURM will send the configured END notification."
