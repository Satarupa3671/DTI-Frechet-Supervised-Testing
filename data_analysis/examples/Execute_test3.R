
# =============================================================================
# Test III: Three-Group Angular Homogeneity Test
# =============================================================================
#
# Purpose:
#   Execute Test III on the preprocessed ADNI diffusion tensor dataset
#   using whole-field log-Cholesky geometry, angular features, and
#   covariate-based nearest-neighbour selection.
#
# Implementation: data_analysis/R/Test3.R
# Input data:     data.adni.final_removed.Rda
#
# Analysis settings:
#   - Evaluate homogeneity using the selected covariate profile and
#     groupwise nearest-neighbour samples.
#   - Use the default probe construction and spectral inference settings
#     defined in Test3.R.
#
# Output:
#   Whole-field test results, pointwise results, and selected neighbours.
#
# Note:
#   Any random seeds used internally are determined by the defaults in
#   Test3.R unless explicitly overridden.
#
# Run from the repository root directory, which contains the data_analysis/ folder,
# with the input dataset placed in the current working directory.
# =============================================================================

source("data_analysis/R/Test3.R")

load("data.adni.final_removed.Rda")

fit <- run_adni_test3(data_adni)

fit$whole_field
fit$pointwise
fit$neighbours
