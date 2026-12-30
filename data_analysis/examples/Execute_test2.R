# =============================================================================
# Test II: Residual-Distribution Homogeneity Test
# =============================================================================
#
# Purpose:
#   Execute Test II on the preprocessed ADNI diffusion tensor dataset to
#   compare standardized residual distributions across three groups under
#   the log-Cholesky metric.
#
# Implementation: data_analysis/R/Test2.R
# Input data:     data.adni.final_removed.Rda
#
# Analysis settings:
#   - Groups: CI (101), CN (29), and AD (39).
#   - Exclude the 18th covariate column from the regression design.
#   - Use the Kolmogorov-Smirnov (KS) version of the test.
#   - Use the default simulation settings specified in Test2.R,
#     including random seed 1234.
#
# Output:
#   Observed KS-based test statistic and simulation-based p-value.
#
# Run from the repository root directory, which contains the data_analysis/ folder,
# with the input dataset placed in the current working directory.
# =============================================================================

source("data_analysis/R/Test2.R")
load("data.adni.final_removed.Rda")

X <- as.matrix(data_adni$cova[, -18, drop = FALSE])

result <- frechet_residual_test(
  tensors = data_adni$resp_all_voxels,
  covariates = X,
  groups = rep(c("CI", "CN", "AD"), c(101, 29, 39)),
  test = "KS"
)

result$statistic
result$p_value