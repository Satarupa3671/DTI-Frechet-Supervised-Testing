#!/bin/bash
# Small end-to-end check, not a power experiment. No SLURM is needed locally.
set -euo pipefail
study_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$study_root"
export T12_MODE=smoke
export T12_REPS="${T12_REPS:-2}"
export SIM_CORES="${SIM_CORES:-2}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 BLAS_NUM_THREADS=1 R_NUM_THREADS=1
Rscript --vanilla R/run_test12_sensitivity.R all
