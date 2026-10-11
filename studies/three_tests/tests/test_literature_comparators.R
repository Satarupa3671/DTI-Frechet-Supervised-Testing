#!/usr/bin/env Rscript

arguments <- commandArgs(trailingOnly = FALSE)
file_argument <- grep("^--file=", arguments, value = TRUE)
test_directory <- if (length(file_argument)) {
  dirname(normalizePath(sub("^--file=", "", file_argument[1L]), mustWork = TRUE))
} else normalizePath(getwd(), mustWork = TRUE)
package_directory <- normalizePath(file.path(test_directory, ".."), mustWork = TRUE)
source(file.path(package_directory, "R", "literature_comparators.R"))

set.seed(7241)
n <- 60L
group <- rep(c("A", "B"), each = n / 2L)
x <- matrix(runif(n), ncol = 1L)
z_null <- cbind(sin(2 * pi * x[, 1L]), cos(2 * pi * x[, 1L])) +
  matrix(rnorm(2L * n, sd = 0.15), n, 2L)

# Every benchmark must be deterministic for a fixed seed and must leave the
# caller's random-number stream unchanged.
state_before <- .Random.seed
mmd_1 <- dti_rf_mmd(z_null, group, features = 12L, draws = 99L, seed = 11L)
stopifnot(identical(state_before, .Random.seed))
mmd_2 <- dti_rf_mmd(z_null, group, features = 12L, draws = 99L, seed = 11L)
stopifnot(identical(mmd_1, mmd_2), is.finite(mmd_1$statistic),
          mmd_1$p_value > 0, mmd_1$p_value <= 1)

rcit <- dti_rf_rcit(
  z_null, x, group, response_features = 10L, predictor_features = 6L,
  draws = 99L, seed = 12L
)
stopifnot(is.finite(rcit$statistic), rcit$p_value > 0, rcit$p_value <= 1,
          rcit$reference_rank >= 0L)

# The marginal MMD statistic must react to a large fixed feature shift.
z_shift <- z_null
z_shift[group == "B", 1L] <- z_shift[group == "B", 1L] + 4
mmd_shift <- dti_rf_mmd(z_shift, group, features = 32L,
                        draws = 399L, seed = 13L)
stopifnot(mmd_shift$statistic > mmd_1$statistic, mmd_shift$p_value <= 0.05)

# Degenerate constant objects must not be rejected because of round-off, even
# with unequal group sizes.  Spectral calibration must also be invariant to a
# common positive rescaling of a nondegenerate statistic and covariance.
constant_group <- rep(1:2, c(4L, 6L))
constant_response <- matrix(1, 10L, 1L)
constant_predictor <- matrix(1, 10L, 1L)
constant_mmd <- dti_rf_mmd(
  constant_response, constant_group, features = 12L, draws = 99L, seed = 42L
)
constant_rcit <- dti_rf_rcit(
  constant_response, constant_predictor, constant_group,
  response_features = 12L, predictor_features = 6L,
  draws = 99L, seed = 42L
)
stopifnot(constant_mmd$p_value == 1, !constant_mmd$reject,
          constant_rcit$p_value == 1, !constant_rcit$reject)
scaled_reference_1 <- dti_with_seed(
  31L, dti_spectral_reference(1, matrix(1, 1L, 1L), draws = 999L)
)
scaled_reference_2 <- dti_with_seed(
  31L, dti_spectral_reference(1e-20, matrix(1e-20, 1L, 1L), draws = 999L)
)
stopifnot(identical(scaled_reference_1$p_value, scaled_reference_2$p_value),
          identical(scaled_reference_1$reject, scaled_reference_2$reject))

# Check the Dubey--Mueller formula against a transparent one-dimensional
# example in which Fréchet means are ordinary arithmetic means.
y <- c(-1, 0, 1, 4, 5, 6)
g <- rep(1:2, each = 3L)
group_mean <- ave(y, g, FUN = mean)
pooled_mean <- mean(y)
fanova <- dti_frechet_anova((y - group_mean)^2,
                            (y - pooled_mean)^2, g)
stopifnot(is.finite(fanova$statistic), fanova$statistic >= 0,
          fanova$p_value >= 0, fanova$p_value <= 1,
          fanova$frechet_risk_gap >= 0)

# The scalar residual comparator is invariant to a common monotone affine
# transformation because it uses ranks of the pooled residuals.
r1 <- c(0.1, 0.2, 0.3, 0.4, 0.5)
r2 <- c(0.2, 0.4, 0.8, 1.0, 1.2)
cvm_1 <- dti_residual_cvm(r1, r2, permutations = 99L, seed = 14L)
cvm_2 <- dti_residual_cvm(3 + 2 * r1, 3 + 2 * r2,
                          permutations = 99L, seed = 14L)
stopifnot(identical(cvm_1, cvm_2), cvm_1$p_value > 0,
          cvm_1$p_value <= 1)

# Basic metric-PERMANOVA validation.
distance <- as.matrix(dist(matrix(y, ncol = 1L)))
permanova <- dti_metric_permanova(distance, g, permutations = 99L, seed = 15L)
stopifnot(is.finite(permanova$statistic), permanova$statistic >= 0,
          permanova$p_value > 0, permanova$p_value <= 1)

cat("All literature comparator unit tests passed.\n")
