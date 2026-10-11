#!/usr/bin/env bash
# Requires completed full-run summaries; smoke examples are not a substitute.
set -euo pipefail
REPO_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
OUTPUT_DIR="${1:-${REPO_DIR}/publication/manuscript_assets/comparisons}"
if [[ ! -f "${REPO_DIR}/publication/processed/full_operating_characteristics.csv" ]]; then
  echo "Full results are not bundled. Complete the runs and build the report first." >&2
  exit 66
fi
Rscript --vanilla "${REPO_DIR}/R/manuscript_figures/make_main_wasserstein_interpretation.R" "${REPO_DIR}" "${OUTPUT_DIR}"
Rscript --vanilla "${REPO_DIR}/R/manuscript_figures/make_supplement_object_interpretation.R" "${REPO_DIR}" "${OUTPUT_DIR}"
Rscript --vanilla "${REPO_DIR}/R/manuscript_figures/make_main_wasserstein_size_power.R" "${REPO_DIR}" "${OUTPUT_DIR}"
