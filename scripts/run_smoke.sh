#!/usr/bin/env bash
# Run small examples from one common entry point, never changing saved examples.
set -euo pipefail
REPO_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
SELECTION="${1:-all}"
case "${SELECTION}" in
  all|three_tests|mean_variance_radial|compositional_fast) ;;
  *) echo "Choose all, three_tests, mean_variance_radial or compositional_fast." >&2; exit 64 ;;
esac
export SIM_CORES="${SIM_CORES:-2}"
if [[ "${SELECTION}" == "all" || "${SELECTION}" == "three_tests" ]]; then
  (
    cd "${REPO_DIR}/studies/three_tests"
    export DTI_OUTPUT_ROOT="${DTI_OUTPUT_ROOT:-${REPO_DIR}/runs/smoke/three_tests}"
    bash scripts/run_smoke_local.sh
  )
fi
if [[ "${SELECTION}" == "all" || "${SELECTION}" == "mean_variance_radial" ]]; then
  (
    cd "${REPO_DIR}/studies/mean_variance_radial"
    export T12_MODE=smoke T12_REPS="${T12_REPS:-2}"
    export T12_OUTPUT_ROOT="${T12_OUTPUT_ROOT:-${REPO_DIR}/runs/smoke/mean_variance_radial}"
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
    export VECLIB_MAXIMUM_THREADS=1 BLAS_NUM_THREADS=1 R_NUM_THREADS=1
    Rscript --vanilla R/run_test12_sensitivity.R wasserstein
    Rscript --vanilla R/run_test12_sensitivity.R spd
  )
fi
if [[ "${SELECTION}" == "all" || "${SELECTION}" == "compositional_fast" ]]; then
  (
    cd "${REPO_DIR}/studies/compositional_fast"
    export T12_OUTPUT_ROOT="${T12_OUTPUT_ROOT:-${REPO_DIR}/runs/smoke/compositional_fast}"
    bash scripts/run_smoke.sh
  )
fi
echo "Smoke runs completed. Saved examples under examples/smoke were not changed."
