# Numerical equivalence and invariant checks for the optional native sphere
# backend.  These checks compare against the immutable R optimizer, including
# mixed signed weights, every start family, precomputed audit distances, and a
# full nuisance-curve fit.

t12_fast_test_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
t12_fast_test_file <- if (length(t12_fast_test_argument)) {
  normalizePath(sub("^--file=", "", t12_fast_test_argument[1L]),
                mustWork = TRUE)
} else {
  tryCatch(
    normalizePath(sys.frame(1L)$ofile, mustWork = TRUE),
    error = function(error) normalizePath("tests/test_fast_sphere.R",
                                          mustWork = TRUE)
  )
}
t12_fast_test_root <- dirname(dirname(t12_fast_test_file))
source(file.path(t12_fast_test_root, "R", "test12_methods.R"), local = TRUE)
source(file.path(t12_fast_test_root, "R", "test12_generators.R"), local = TRUE)

t12_fast_test_cfg <- list(
  mode = "smoke", alpha = 0.05, gaussian_draws = 39L,
  bridge_draws = 199L, bridge_intervals = 256L,
  permutations = 39L, x_grid = c(0.25, 0.50, 0.75)
)
t12_fast_test_core <- t12_load_core(
  "composition", t12_fast_test_root, t12_fast_test_cfg,
  file.path(tempdir(), "t12-fast-sphere-test-bootstrap")
)
stopifnot(identical(t12_fast_test_core$.t12_fast_backend, "native-c"),
          is.character(t12_fast_test_core$.t12_fast_source_md5),
          nzchar(t12_fast_test_core$.t12_fast_source_md5),
          is.function(t12_fast_test_core$.t12_legacy_signed_frechet_mean_sphere))

t12_fast_native <- t12_fast_test_core$signed_frechet_mean_sphere
t12_fast_legacy <-
  t12_fast_test_core$.t12_legacy_signed_frechet_mean_sphere
stopifnot(identical(formals(t12_fast_native), formals(t12_fast_legacy)))

t12_make_positive_sphere <- function(n, seed, concentration = 1) {
  set.seed(seed)
  Y <- matrix(stats::rgamma(3L * n, shape = concentration), n, 3L)
  Y / sqrt(rowSums(Y^2))
}

t12_assert_optimizer_agreement <- function(Y, w, start = NULL,
                                           use_precomputed = TRUE,
                                           point_tolerance = 3e-7,
                                           diagnostic_tolerance = 2e-8) {
  net_d2 <- if (use_precomputed) {
    acos(t12_fast_test_core$clip01(
      Y %*% t(t12_fast_test_core$SIGNED_OPTIMIZER_AUDIT_NET)
    ))^2
  } else NULL
  expected <- t12_fast_legacy(
    Y, w, start = start, precomputed_net_d2 = net_d2
  )
  observed <- t12_fast_native(
    Y, w, start = start, precomputed_net_d2 = net_d2
  )
  observed_again <- t12_fast_native(
    Y, w, start = start, precomputed_net_d2 = net_d2
  )
  expected_diagnostics <- attr(expected, "optimizer_diagnostics")
  observed_diagnostics <- attr(observed, "optimizer_diagnostics")

  stopifnot(abs(sum(observed^2) - 1) < 2e-14,
            all(observed > 0), identical(observed, observed_again),
            sqrt(sum((expected - observed)^2)) <= point_tolerance,
            t12_fast_test_core$sphere_distance(expected, observed) <=
              point_tolerance,
            identical(names(expected_diagnostics), names(observed_diagnostics)))
  scale <- pmax(1, abs(expected_diagnostics))
  stopifnot(all(abs(expected_diagnostics - observed_diagnostics) <=
                  diagnostic_tolerance * scale))

  normalized_w <- as.numeric(w) / sum(w)
  direct_objective <- t12_fast_test_core$signed_frechet_objective(
    observed, Y, normalized_w
  )
  direct_stationarity <- t12_fast_test_core$l2_norm(colSums(
    t12_fast_test_core$sphere_log_matrix(observed, Y) * normalized_w
  ))
  stopifnot(abs(direct_objective - observed_diagnostics[["objective"]]) <=
              2e-11 * max(1, abs(direct_objective)),
            abs(direct_stationarity -
                  observed_diagnostics[["stationarity_norm"]]) <=
              2e-8 * max(1, direct_stationarity),
            observed_diagnostics[["objective_excess_over_fixed_net"]] <=
              2e-10)
  invisible(observed)
}

# Positive weights exercise both ordinary intrinsic Frechet starts used when
# no warm start is supplied.
Y_positive <- t12_make_positive_sphere(75L, 61001L, concentration = 3)
weights_positive <- seq_len(nrow(Y_positive))^1.3
t12_assert_optimizer_agreement(Y_positive, weights_positive,
                               use_precomputed = FALSE)

# Petersen--Mueller-style signed weights with both signs, first with the full
# no-warm-start family and then with the exact warm-start branch used along the
# nuisance curve.
set.seed(61002L)
weights_signed <- stats::rnorm(nrow(Y_positive), sd = 0.035)
weights_signed <- weights_signed - mean(weights_signed) +
  1 / nrow(Y_positive)
stopifnot(any(weights_signed < 0), any(weights_signed > 0),
          abs(sum(weights_signed) - 1) < 1e-12)
cold_solution <- t12_assert_optimizer_agreement(
  Y_positive, weights_signed, use_precomputed = TRUE
)
t12_assert_optimizer_agreement(
  Y_positive, weights_signed, start = cold_solution,
  use_precomputed = TRUE
)

# A negative raw weight sum is legal in the legacy routine: normalization by
# that sum reverses signs and yields normalized weights summing to one.
t12_assert_optimizer_agreement(
  Y_positive, -weights_signed, start = Y_positive[17L, ],
  use_precomputed = FALSE
)

# Near-coincident observations target the theta < 1e-12 logarithm branch and
# guard against acos/normalization roundoff regressions.
anchor <- c(sqrt(0.34), sqrt(0.33), sqrt(0.33))
anchor <- anchor / sqrt(sum(anchor^2))
Y_near <- matrix(anchor, 24L, 3L, byrow = TRUE)
for (i in seq_len(nrow(Y_near))) {
  perturbation <- 2e-13 * c(i - 12.5, 6.5 - i / 2, 6 - i / 2)
  perturbation <- perturbation - sum(perturbation * anchor) * anchor
  Y_near[i, ] <- anchor + perturbation
  Y_near[i, ] <- Y_near[i, ] / sqrt(sum(Y_near[i, ]^2))
}
weights_near <- rep(1 / nrow(Y_near), nrow(Y_near))
t12_assert_optimizer_agreement(
  Y_near, weights_near, point_tolerance = 3e-8,
  diagnostic_tolerance = 3e-9
)

# Invalid near-zero signed sums and incompatible cached distances must fail in
# both implementations rather than silently changing the estimand.
stopifnot(inherits(try(t12_fast_native(Y_positive, rep(0, nrow(Y_positive))),
                       silent = TRUE), "try-error"))
bad_net <- matrix(0, nrow(Y_positive), 2L)
stopifnot(inherits(try(t12_fast_native(
  Y_positive, weights_positive, precomputed_net_d2 = bad_net
), silent = TRUE), "try-error"))

# R's summation precision is platform dependent (extended on some systems).
# Whatever sum() regards as a nonzero cancellation residual must be treated the
# same way by the native normalizer.  max_iter=0 isolates input normalization
# and deterministic start/objective handling from the deliberately extreme
# scale of these weights.
Y_cancel <- Y_positive[1:3, , drop = FALSE]
w_cancel <- c(1e16, 1, -1e16)
legacy_cancel <- try(t12_fast_legacy(
  Y_cancel, w_cancel, start = Y_cancel[1, ], max_iter = 0L
), silent = TRUE)
native_cancel <- try(t12_fast_native(
  Y_cancel, w_cancel, start = Y_cancel[1, ], max_iter = 0L
), silent = TRUE)
stopifnot(identical(inherits(legacy_cancel, "try-error"),
                    inherits(native_cancel, "try-error")))

# End-to-end nuisance curve: same generated sample, grid, spherical solutions,
# stationarity/net diagnostics, and radial-scale curve.  Timing is recorded for
# diagnostics but deliberately not asserted because CI contention is external
# to numerical correctness.
effects <- t12_effect_grid()
effect <- effects[
  effects$target == 2L & effects$family == "null", , drop = FALSE
][1L, , drop = FALSE]
training <- t12_generate(t12_fast_test_core, "composition", 180L, effect,
                         seed = 61003L)
one_group <- training[
  training$group == levels(training$group)[1L], , drop = FALSE
]
grid <- seq(0, 1, length.out = 13L)
t12_fast_test_core$signed_frechet_mean_sphere <- t12_fast_legacy
legacy_time <- system.time(
  legacy_fit <- t12_fast_test_core$fit_training_group(one_group, grid)
)[["elapsed"]]
t12_fast_test_core$signed_frechet_mean_sphere <- t12_fast_native
native_time <- system.time(
  native_fit <- t12_fast_test_core$fit_training_group(one_group, grid)
)[["elapsed"]]
curve_distance <- vapply(seq_along(grid), function(j) {
  t12_fast_test_core$sphere_distance(legacy_fit$mu[j, ],
                                     native_fit$mu[j, ])
}, numeric(1L))
curve_euclidean_error <- sqrt(rowSums((legacy_fit$mu - native_fit$mu)^2))
stopifnot(max(curve_distance) <= 3e-7,
          max(curve_euclidean_error) <= 3e-7,
          max(abs(legacy_fit$rho - native_fit$rho)) <= 2e-8,
          abs(legacy_fit$optimizer_max_stationarity -
                native_fit$optimizer_max_stationarity) <= 2e-8,
          abs(legacy_fit$optimizer_max_net_excess -
                native_fit$optimizer_max_net_excess) <= 2e-9)
message(sprintf(
  "Fast sphere test timing (non-binding): legacy %.3fs, native %.3fs (%.2fx).",
  legacy_time, native_time, legacy_time / max(native_time, 1e-6)
))
