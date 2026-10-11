#!/bin/bash
#SBATCH --job-name=dtti_compare
#SBATCH --output=slurm_%A_%a.out
#SBATCH --error=slurm_%A_%a.err
#SBATCH --array=1-3%1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=40
#SBATCH --mem=320gb
#SBATCH --time=2-20:00:00
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=bhattacharjee.sa@ufl.edu

set -euo pipefail

# Submit this file from the unpacked package root:
#   sbatch scripts/run_hipergator_40cores.sh
# The three array tasks are throttled to one at a time.  Each geometry therefore
# receives 40 workers and a separate wall-time allowance without launching
# three 40-worker R processes on the same node.
PACKAGE_DIR="${DTI_PACKAGE_DIR:-${SLURM_SUBMIT_DIR}}"
cd "${PACKAGE_DIR}"

# The environment is authoritative.  This production launcher defaults to the
# manuscript configuration, while an explicitly supplied environment can
# select another supported mode for debugging.
export DTI_SIM_MODE="${DTI_SIM_MODE:-full}"
export SIM_CORES="${SIM_CORES:-${SLURM_CPUS_PER_TASK:-40}}"
export SIM_TASKS_PER_WORKER="${SIM_TASKS_PER_WORKER:-1}"
export FULL_REJECTION_REPS="${FULL_REJECTION_REPS:-1000}"
export FULL_PROFILE_REPS="${FULL_PROFILE_REPS:-100}"
export FULL_CLASSIFICATION_REPS="${FULL_CLASSIFICATION_REPS:-100}"
export DTI_OUTPUT_ROOT="${DTI_OUTPUT_ROOT:-${PACKAGE_DIR}/results}"
export DTI_COMPETITOR_OUTDIR="${DTI_COMPETITOR_OUTDIR:-${DTI_OUTPUT_ROOT}/competitors_${DTI_SIM_MODE}}"
export COMPETITOR_REFERENCE_DRAWS="${COMPETITOR_REFERENCE_DRAWS:-1200}"
export COMPETITOR_PERMUTATIONS="${COMPETITOR_PERMUTATIONS:-999}"
export DTI_X_DESIGNS="${DTI_X_DESIGNS:-balanced,imbalanced}"

case "${DTI_SIM_MODE}" in
  full|fast|smoke) ;;
  *)
    echo "DTI_SIM_MODE must be one of full, fast, or smoke; received '${DTI_SIM_MODE}'." >&2
    exit 64
    ;;
esac

if ! [[ "${SIM_CORES}" =~ ^[1-9][0-9]*$ ]]; then
  echo "SIM_CORES must be a positive integer; received '${SIM_CORES}'." >&2
  exit 64
fi
if [[ -n "${SLURM_CPUS_PER_TASK:-}" ]] && (( SIM_CORES > SLURM_CPUS_PER_TASK )); then
  echo "SIM_CORES=${SIM_CORES} exceeds SLURM_CPUS_PER_TASK=${SLURM_CPUS_PER_TASK}." >&2
  exit 64
fi

# A non-full run is useful for a software check, but cannot be mistaken for
# the requested production analysis without an explicit opt-in.
if [[ "${DTI_SIM_MODE}" != "full" && "${ALLOW_NONFULL_RUN:-0}" != "1" ]]; then
  echo "Refusing DTI_SIM_MODE=${DTI_SIM_MODE} in the production launcher." >&2
  echo "Use DTI_SIM_MODE=full for the manuscript run, or set ALLOW_NONFULL_RUN=1 for a diagnostic run." >&2
  exit 64
fi
if [[ "${DTI_SIM_MODE}" == "full" && "${COMPETITOR_REFERENCE_DRAWS}" != "1200" ]]; then
  echo "Warning: full manuscript configuration uses COMPETITOR_REFERENCE_DRAWS=1200; received ${COMPETITOR_REFERENCE_DRAWS}." >&2
fi

# One BLAS thread per Monte Carlo worker prevents 40 forked workers from each
# starting an additional multithreaded numerical kernel.
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export BLAS_NUM_THREADS=1

module purge
module load R

# Some module stacks reset threaded-library variables.  Reassert one numerical
# thread per forked Monte Carlo worker after loading R.
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export BLAS_NUM_THREADS=1

case "${SLURM_ARRAY_TASK_ID}" in
  1)
    geometry="wasserstein"
    core_script="R/wasserstein_intrinsic_rigorous_final.R"
    ;;
  2)
    geometry="spd"
    core_script="R/spd_log_cholesky_intrinsic_rigorous_final.R"
    ;;
  3)
    geometry="composition"
    core_script="R/compositional_sphere_intrinsic_rigorous_final.R"
    ;;
  *)
    echo "Unexpected SLURM_ARRAY_TASK_ID=${SLURM_ARRAY_TASK_ID}" >&2
    exit 2
    ;;
esac

# The lock covers both the supplied core simulation and the comparison driver.
# mkdir is atomic on the shared filesystem.  A second submission for the same
# mode and geometry exits rather than sharing output files with the first.
LOCK_PARENT="${DTI_OUTPUT_ROOT}/.simulation_locks"
RUN_LOCK="${LOCK_PARENT}/${DTI_SIM_MODE}_${geometry}.lock"
mkdir -p "${LOCK_PARENT}"
case "${RUN_LOCK}" in
  "${LOCK_PARENT}"/*) ;;
  *)
    echo "Refusing an unsafe lock target: ${RUN_LOCK}" >&2
    exit 64
    ;;
esac
if [[ "${RESET_SIM_LOCK:-0}" == "1" && -d "${RUN_LOCK}" ]]; then
  # rmdir only removes this exact, empty lock directory; it cannot erase a
  # running job's files or an output directory.
  if ! rmdir -- "${RUN_LOCK}"; then
    echo "Could not remove the exact stale-lock target ${RUN_LOCK}. It is not empty or is in use." >&2
    exit 75
  fi
fi
if ! mkdir -- "${RUN_LOCK}"; then
  echo "A run for mode=${DTI_SIM_MODE}, geometry=${geometry} is already active or left a stale lock:" >&2
  echo "  ${RUN_LOCK}" >&2
  echo "After confirming no job is running, resubmit with RESET_SIM_LOCK=1." >&2
  exit 75
fi
cleanup_lock() {
  rmdir -- "${RUN_LOCK}" 2>/dev/null || true
}
trap cleanup_lock EXIT HUP INT TERM

# Task 1 begins a new array pass.  Remove only the aggregate completion marker
# after its geometry lock has been acquired; geometry checkpoints remain
# available for a safe resume.
if [[ "${SLURM_ARRAY_TASK_ID}" == "1" ]]; then
  mkdir -p "${DTI_COMPETITOR_OUTDIR}"
  rm -f "${DTI_COMPETITOR_OUTDIR}/RUN_COMPLETED" \
        "${DTI_COMPETITOR_OUTDIR}/RUN_PARTIAL"
fi

echo "Starting ${geometry} at $(date) on $(hostname) with ${SIM_CORES} workers."

if [[ "${SKIP_PROPOSED:-0}" != "1" ]]; then
  Rscript --vanilla "${core_script}"
else
  echo "SKIP_PROPOSED=1: retaining any existing proposed-method results."
fi

if [[ "${SKIP_COMPETITORS:-0}" != "1" ]]; then
  Rscript --vanilla R/run_competitor_benchmarks.R "${geometry}"
else
  echo "SKIP_COMPETITORS=1: competitor benchmark was not run."
fi

echo "Completed ${geometry} at $(date)."
