#!/bin/bash
# A small compositional execution check; not a scientific power experiment.
set -euo pipefail
study_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$study_root"
export T12_MODE=smoke
export T12_REPS="${T12_REPS:-2}"
export SIM_CORES="${SIM_CORES:-2}"
export T12_FAST_BACKEND="${T12_FAST_BACKEND:-native}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 BLAS_NUM_THREADS=1 R_NUM_THREADS=1
Rscript --vanilla R/run_compositional_fast.R
