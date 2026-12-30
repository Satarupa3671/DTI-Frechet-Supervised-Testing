
# =============================================================================
# Test I: Covariate-Adjusted Frechet Mean-Variance Homogeneity Test
# =============================================================================
#
# Purpose:
#   Execute Test I on the preprocessed ADNI diffusion tensor dataset to assess
#   homogeneity of conditional Frechet means and variances across three groups.
#
# Implementation: data_analysis/R/Test1.R
# Input data:     data.adni.final_removed.Rda
#
# Analysis settings:
#   - Groups: CI (101), CN (29), and AD (39).
#   - Exclude the 18th covariate column from the regression design.
#   - Select the observed covariate profile corresponding to the 10th
#     percentile of the Frobenius norms of the full covariate rows.
#   - Use the selected subject index in the influence-variance calculation.
#
# Output:
#   Combined mean-variance test statistic and associated p-value,
#   together with the component statistics.
#
# Run from the repository root directory, which contains the data_analysis/ folder,
# with the input dataset placed in the current working directory.
# =============================================================================


source("data_analysis/R/Test1.R")

load("data.adni.final_removed.Rda")

# Select the 10th-percentile covariate profile
norm_vec <- sapply(
  seq_len(nrow(data_adni$cova)),
  function(i) norm(as.matrix(data_adni$cova[i, ]), "F")
)

index <- ceiling(0.1 * length(norm_vec))
i <- which(norm_vec == sort(norm_vec)[index])[1L]

X <- as.matrix(data_adni$cova[, -18, drop = FALSE])

result <- frechet_mv_test(
  tensors = data_adni$resp_all_voxels,
  covariates = X,
  groups = rep(c("CI", "CN", "AD"), c(101, 29, 39)),
  profile = X[i, ],
  profile_subject_index = i
)

print(result)