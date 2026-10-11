#!/bin/bash

set -euo pipefail

PACKAGE_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "${PACKAGE_DIR}"

export DTI_SIM_MODE=smoke
if [[ -z "${SIM_CORES:-}" ]]; then
  # Keep local validation modest, while avoiding an invalid request for two
  # workers on a one-core machine or constrained container.
  DETECTED_CORES=1
  if command -v Rscript >/dev/null 2>&1; then
    DETECTED_CORES="$(Rscript --vanilla -e 'value <- parallel::detectCores(logical = FALSE); if (length(value) != 1L || is.na(value) || value < 1L) value <- 1L; cat(as.integer(value))' 2>/dev/null || printf '1')"
  elif command -v getconf >/dev/null 2>&1; then
    DETECTED_CORES="$(getconf _NPROCESSORS_ONLN 2>/dev/null || printf '1')"
  elif command -v sysctl >/dev/null 2>&1; then
    DETECTED_CORES="$(sysctl -n hw.ncpu 2>/dev/null || printf '1')"
  fi
  if ! [[ "${DETECTED_CORES}" =~ ^[1-9][0-9]*$ ]]; then
    DETECTED_CORES=1
  fi
  if (( DETECTED_CORES > 1 )); then
    export SIM_CORES=2
  else
    export SIM_CORES=1
  fi
else
  export SIM_CORES
fi
export SIM_TASKS_PER_WORKER=1
export DTI_OUTPUT_ROOT="${DTI_OUTPUT_ROOT:-${PACKAGE_DIR}/results}"
export COMPETITOR_REFERENCE_DRAWS=199
export COMPETITOR_PERMUTATIONS=99
# A smoke run validates the current code, not an older checkpoint that may
# have been bundled with an earlier package revision.
export RESET_SIM_CHECKPOINT="${RESET_SIM_CHECKPOINT:-1}"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export BLAS_NUM_THREADS=1

LOCK_PARENT="${DTI_OUTPUT_ROOT}/.simulation_locks"
CURRENT_LOCK=""
cleanup_lock() {
  if [[ -n "${CURRENT_LOCK}" ]]; then
    rmdir -- "${CURRENT_LOCK}" 2>/dev/null || true
  fi
}
trap cleanup_lock EXIT HUP INT TERM

acquire_smoke_lock() {
  local geometry="$1"
  local requested_lock="${LOCK_PARENT}/smoke_${geometry}.lock"
  mkdir -p "${LOCK_PARENT}"
  case "${requested_lock}" in
    "${LOCK_PARENT}"/*) ;;
    *)
      echo "Refusing an unsafe lock target: ${requested_lock}" >&2
      return 64
      ;;
  esac
  if [[ "${RESET_SIM_LOCK:-0}" == "1" && -d "${requested_lock}" ]]; then
    if ! rmdir -- "${requested_lock}"; then
      echo "Could not remove the exact stale-lock target ${requested_lock}." >&2
      return 75
    fi
  fi
  if ! mkdir -- "${requested_lock}"; then
    echo "A smoke run for ${geometry} is already active or left a stale lock: ${requested_lock}" >&2
    echo "After confirming no job is running, rerun with RESET_SIM_LOCK=1." >&2
    return 75
  fi
  CURRENT_LOCK="${requested_lock}"
}

for geometry in wasserstein spd compositional; do
  case "${geometry}" in
    wasserstein)
      core="R/wasserstein_intrinsic_rigorous_final.R"
      benchmark_geometry="wasserstein"
      ;;
    spd)
      core="R/spd_log_cholesky_intrinsic_rigorous_final.R"
      benchmark_geometry="spd"
      ;;
    compositional)
      core="R/compositional_sphere_intrinsic_rigorous_final.R"
      benchmark_geometry="composition"
      ;;
  esac
  echo "Smoke-testing ${geometry}."
  acquire_smoke_lock "${benchmark_geometry}"
  Rscript --vanilla "${core}"
  Rscript --vanilla R/run_competitor_benchmarks.R "${benchmark_geometry}"
  cleanup_lock
  CURRENT_LOCK=""
done

Rscript --vanilla tests/test_competitor_outputs.R
