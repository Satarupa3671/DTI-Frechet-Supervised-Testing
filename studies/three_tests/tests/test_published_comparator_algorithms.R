# Mathematical tests for published RCIT/HBE and covariate-adjusted dbRDA.
# No large simulation is run. Optional installed-package comparisons use the
# authors' RCIT and momentchi2 implementations without installing anything.
argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
directory <- dirname(normalizePath(sub("^--file=", "", argument[1L])))
source(file.path(dirname(directory), "R", "run_competitor_benchmarks.R"))

# HBE is exact for equal positive eigenvalues and preserves common scaling.
for (rank in c(1L, 3L, 8L)) {
  covariance <- diag(2.5, rank)
  reference <- dti_hbe_reference(4.2, covariance)
  stopifnot(isTRUE(all.equal(reference$p_value,
    stats::pchisq(4.2 / 2.5, rank, lower.tail = FALSE), tolerance = 1e-13)))
}
lambda <- c(0.2, 1, 2.1, 4)
hbe <- dti_hbe_reference(9.3, diag(lambda))
hbe_scaled <- dti_hbe_reference(9.3e-100, diag(lambda * 1e-100))
stopifnot(isTRUE(all.equal(hbe$p_value, hbe_scaled$p_value, tolerance = 1e-13)))
if (requireNamespace("momentchi2", quietly = TRUE)) {
  stopifnot(isTRUE(all.equal(hbe$p_value, 1 - momentchi2::hbe(lambda, 9.3), tolerance = 1e-12)))
}

# Reconstruct RCIT's covariance statistic from independent base calculations.
set.seed(817L)
n <- 120L
X <- matrix(runif(n), ncol = 1L)
group <- rep(1:2, each = n / 2L)
Z <- cbind(sin(2 * pi * X[, 1L]) + rnorm(n, sd = 0.2), rnorm(n))
seed <- 41L
result <- dti_rf_rcit(Z, X, group, seed = seed)
normalized <- function(A) as.matrix(scale(A))
feature <- function(A, count) {
  bandwidth <- median(as.numeric(dist(A)))
  if (!is.finite(bandwidth) || bandwidth == 0) bandwidth <- 1
  set.seed(seed)
  W <- matrix(rnorm(count * ncol(A)), count, ncol(A)) / bandwidth
  set.seed(seed)
  phase <- runif(count, 0, 2 * pi)
  normalized(t(sqrt(2) * cos(W %*% t(A) + phase)))
}
Fx <- feature(normalized(matrix(group, ncol = 1L)), 5L)
Fy <- feature(cbind(normalized(Z), normalized(X)), 5L)
Fz <- feature(normalized(X), 100L)
inverse <- chol2inv(chol(cov(Fz) + diag(1e-10, 100L)))
cross_covariance <- cov(Fx, Fy) - cov(Fx, Fz) %*% inverse %*% cov(Fz, Fy)
expected <- n * sum(cross_covariance^2)
stopifnot(isTRUE(all.equal(result$statistic, expected, tolerance = 2e-6)),
          result$reference_draws == 0L,
          result$response_features == 5L, result$predictor_features == 100L)
if (requireNamespace("RCIT", quietly = TRUE)) {
  original <- RCIT::RCIT(matrix(group, ncol = 1L), Z, X,
                         approx = "hbe", num_f = 100L, num_f2 = 5L, seed = seed)
  stopifnot(isTRUE(all.equal(result$statistic, as.numeric(original$Sta), tolerance = 2e-6)),
            isTRUE(all.equal(result$p_value, as.numeric(original$p), tolerance = 2e-6)))
}

# In one dimension the dbRDA pseudo-F equals a nested ordinary-regression F.
set.seed(512L)
x <- runif(90L); g <- rep(1:2, each = 45L)
y <- 2 + x + 0.6 * (g == 2L) + 1.1 * x * (g == 2L) + rnorm(90L)
basis <- cbind(x, x^2)
reduced_design <- cbind(1, basis)
full_design <- cbind(reduced_design, reduced_design * as.numeric(g == 2L))
reduced <- lm.fit(reduced_design, y)
full <- lm.fit(full_design, y)
df_test <- full$rank - reduced$rank
df_residual <- length(y) - full$rank
rss_reduced <- sum(reduced$residuals^2)
rss_full <- sum(full$residuals^2)
expected_F <- (rss_reduced - rss_full) / df_test / (rss_full / df_residual)
seed <- 619L; permutations <- 99L
actual <- dti_adjusted_dbrda(matrix(y, ncol = 1L), basis, g, permutations, seed = seed)
stopifnot(isTRUE(all.equal(actual$statistic, expected_F, tolerance = 1e-10)))

# Explicit Freedman--Lane samples use fitted reduced means plus permuted
# reduced residuals, then refit BOTH models. Compare every decision to that
# direct computation, rather than reusing the optimized projection formula.
set.seed(seed)
reference <- replicate(permutations, {
  permuted_y <- reduced$fitted.values + sample(reduced$residuals)
  r0 <- lm.fit(reduced_design, permuted_y)
  r1 <- lm.fit(full_design, permuted_y)
  (sum(r0$residuals^2) - sum(r1$residuals^2)) / df_test /
    (sum(r1$residuals^2) / df_residual)
})
expected_p <- (1 + sum(reference >= expected_F)) / (permutations + 1)
stopifnot(identical(actual$p_value, expected_p))

# Orthogonal response changes and common distance scaling leave dbRDA unchanged.
set.seed(21L)
response <- cbind(y, x + rnorm(length(y)))
rotation <- qr.Q(qr(matrix(c(1, 2, 3, -1), 2L)))
a <- dti_adjusted_dbrda(response, basis, g, 99L, seed = 18L)
b <- dti_adjusted_dbrda(7 * response %*% rotation, basis, g, 99L, seed = 18L)
stopifnot(isTRUE(all.equal(a$statistic, b$statistic, tolerance = 1e-11)),
          identical(a$p_value, b$p_value))

# FULL defaults and user overrides are read at call time, not forced by source.
local({
  variables <- c(
    "DTI_SIM_MODE", "FULL_REJECTION_REPS", "COMPETITOR_PERMUTATIONS",
    "DTI_X_DESIGNS"
  )
  old <- Sys.getenv(variables, unset = NA_character_)
  on.exit(for (name in variables) {
    if (is.na(old[name])) Sys.unsetenv(name) else
      do.call(Sys.setenv, setNames(list(old[name]), name))
  })
  Sys.setenv(DTI_SIM_MODE = "full")
  Sys.unsetenv(c(
    "FULL_REJECTION_REPS", "COMPETITOR_PERMUTATIONS", "DTI_X_DESIGNS"
  ))
  cfg <- dti_benchmark_configuration()
  stopifnot(
    cfg$repetitions == 1000L,
    cfg$dbrda_permutations == 999L,
    identical(cfg$x_designs, c("balanced", "imbalanced")),
    cfg$imbalanced_n == 300L
  )
  # The core scripts use size index 1 for their separate imbalanced-predictor
  # experiment.  Balanced m=300 is the fourth element of the size grid.
  stopifnot(
    dti_task_n_index(300L, "imbalanced", cfg) == 1L,
    dti_task_n_index(300L, "balanced", cfg) == 4L
  )
  for (geometry in c("wasserstein", "spd", "composition")) {
    expected <- dti_simulation_seed(
      geometry, "confounding", "imbalanced", 1L, 1L, 1L, stream = 0L
    )
    actual <- dti_simulation_seed(
      geometry, "confounding", "imbalanced",
      dti_task_n_index(300L, "imbalanced", cfg), 1L, 1L, stream = 0L
    )
    stopifnot(identical(actual, expected))
  }
  Sys.setenv(FULL_REJECTION_REPS = "211", COMPETITOR_PERMUTATIONS = "59")
  cfg <- dti_benchmark_configuration()
  stopifnot(cfg$repetitions == 211L, cfg$dbrda_permutations == 59L)
})
interval <- dti_wilson_interval(c(0, 1000), c(1000, 1000))
stopifnot(interval[1L, "upper"] > 0, interval[2L, "lower"] < 1)
stopifnot(dti_benchmark_truth("Frechet ANOVA", "null", "imbalanced", "spd") == "different estimand",
          dti_benchmark_truth("mean/variance", "radial", "balanced", "spd") == "null")
reporting_fixture <- data.frame(
  x_design = c("balanced", "balanced", "imbalanced", "imbalanced"),
  n_eval_per_group = c(300L, 400L, 300L, 400L)
)
reporting_cfg <- list(n_seq = c(50L, 100L, 200L, 300L, 400L),
                      imbalanced_n = 300L)
reporting_rows <- dti_primary_reporting_rows(reporting_fixture, reporting_cfg)
stopifnot(
  nrow(reporting_rows) == 2L,
  identical(reporting_rows$x_design, c("balanced", "imbalanced")),
  identical(reporting_rows$n_eval_per_group, c(400L, 300L))
)
cat("PASS: RCIT covariance equation, HBE moments, dbRDA nested F, exact residual-permutation decisions, invariance, Wilson intervals and configuration.\n")
