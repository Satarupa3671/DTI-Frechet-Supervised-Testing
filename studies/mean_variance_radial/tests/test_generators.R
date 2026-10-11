#!/usr/bin/env Rscript

# Focused base-R tests for the prespecified Test 1/2 generators.

arguments <- commandArgs(trailingOnly = FALSE)
file_argument <- grep("^--file=", arguments, value = TRUE)
test_file <- if (length(file_argument)) {
  normalizePath(sub("^--file=", "", file_argument[1L]), mustWork = TRUE)
} else {
  normalizePath("tests/test_generators.R", mustWork = TRUE)
}
study_dir <- dirname(dirname(test_file))
source(file.path(study_dir, "R", "test12_generators.R"), local = FALSE)

assert_true <- function(value, message) {
  if (!isTRUE(value)) stop(message, call. = FALSE)
}

assert_equal <- function(observed, expected, tolerance = 0,
                         message = "Values differ.") {
  ok <- isTRUE(all.equal(observed, expected, tolerance = tolerance,
                         check.attributes = TRUE))
  if (!ok) stop(message, call. = FALSE)
}

assert_error <- function(code, pattern = NULL) {
  error <- tryCatch({ force(code); NULL }, error = identity)
  if (is.null(error)) stop("Expected an error, but none was raised.", call. = FALSE)
  if (!is.null(pattern) && !grepl(pattern, conditionMessage(error), fixed = TRUE)) {
    stop("Error did not contain the expected text: ", pattern, call. = FALSE)
  }
  invisible(error)
}

make_wasserstein_core <- function() {
  core <- new.env(parent = baseenv())
  core$M <- 201L
  core$u_grid <- (seq_len(core$M) - 0.5) / core$M
  core$w_grid <- rep(1 / core$M, core$M)
  w_inner <- function(a, b) sum(core$w_grid * a * b)
  normalize_l2 <- function(v) {
    v <- v - sum(core$w_grid * v)
    v / sqrt(sum(core$w_grid * v^2))
  }
  core$v1 <- normalize_l2(sin(2 * pi * core$u_grid))
  v2_raw <- normalize_l2(sin(4 * pi * core$u_grid))
  core$v2 <- v2_raw - w_inner(v2_raw, core$v1) * core$v1
  core$v2 <- core$v2 / sqrt(w_inner(core$v2, core$v2))
  core$e3 <- rep(1, core$M)
  core$e4 <- core$u_grid - 0.5
  for (direction in list(core$e3, core$v1, core$v2)) {
    core$e4 <- core$e4 - w_inner(core$e4, direction) * direction
  }
  core$e4 <- core$e4 / sqrt(w_inner(core$e4, core$e4))
  core$DGM_FILLER_AMPLITUDE <- 0.04
  core$base_quantile <- function(x) {
    loc <- 1.50 * x + 0.25 * sin(2 * pi * x)
    slope <- 18.0 + 0.50 * cos(2 * pi * x)
    shape1 <- 0.16 * sin(2 * pi * x)
    shape2 <- 0.10 * cos(2 * pi * x)
    as.numeric(loc + slope * (core$u_grid - 0.5) +
                 shape1 * core$v1 + shape2 * core$v2)
  }
  core$sigma_base <- function(x) 0.20 + 0.03 * sin(2 * pi * x)^2
  core$assert_quantile_matrix <- function(Q, label = "Q") {
    if (!is.matrix(Q) || ncol(Q) != core$M ||
        min(apply(Q, 1L, function(z) min(diff(z)))) < -1e-8) {
      stop(label, " is not a matrix of monotone quantiles.")
    }
    invisible(TRUE)
  }
  core
}

make_spd_core <- function() {
  core <- new.env(parent = baseenv())
  core$Q <- 6L
  bump <- function(x, center, width = 0.18) exp(-((x - center) / width)^2)
  core$lc_mean_basis <- function(x) {
    x <- as.numeric(x)
    cbind(Intercept = 1, x = x, b25 = bump(x, 0.25),
          b50 = bump(x, 0.50), b75 = bump(x, 0.75))
  }
  coefficient <- rbind(
    c( 0.08,  0.22, -0.06,  0.05,  0.10),
    c(-0.05,  0.10,  0.05, -0.02,  0.04),
    c( 0.03, -0.06,  0.02,  0.08, -0.03),
    c( 0.18,  0.18,  0.08,  0.00, -0.03),
    c( 0.02,  0.10, -0.03,  0.10,  0.04),
    c(-0.16,  0.07,  0.02, -0.03,  0.09)
  )
  core$mu0_lc_matrix <- function(x) core$lc_mean_basis(x) %*% t(coefficient)
  core$sigma_group <- function(x, group, scenario) {
    0.24 + 0.025 * bump(x, 0.50) + 0.015 * x
  }
  core$lc_to_spd <- function(z) {
    L <- matrix(0, 3L, 3L)
    L[2L, 1L] <- z[1L]
    L[3L, 1L] <- z[2L]
    L[3L, 2L] <- z[3L]
    diag(L) <- exp(z[4:6])
    L %*% t(L)
  }
  core$spd_to_lc <- function(S) {
    L <- t(chol(S))
    c(L[2L, 1L], L[3L, 1L], L[3L, 2L], log(diag(L)))
  }
  core
}

wasserstein_core <- make_wasserstein_core()
spd_core <- make_spd_core()
sphere_core <- new.env(parent = baseenv())

# The six legacy snapshots are immutable inputs, not executable dependencies.
legacy_expected <- c(
  compositional_sphere_intrinsic_rigorous_final.R = "fc1fefc48f036952efc83803b17d8ebe",
  intrinsic_limit_critical_values.R = "375084bacfcb75b356f1b0cdf6069266",
  literature_comparators.R = "154da52da553227481684a73c4f5812b",
  simulation_design_helpers.R = "9a306d8c888783fe02ff666d7a0b3220",
  spd_log_cholesky_intrinsic_rigorous_final.R = "8122eb042ec33ed0ada4a42972fa1818",
  wasserstein_intrinsic_rigorous_final.R = "8bf912cc9c8cba44731678730ecff386"
)
legacy_paths <- file.path(study_dir, "R", "legacy", names(legacy_expected))
assert_true(all(file.exists(legacy_paths)), "One or more legacy snapshots are missing.")
legacy_observed <- unname(tools::md5sum(legacy_paths))
assert_equal(legacy_observed, unname(legacy_expected),
             message = "A legacy snapshot was modified.")

# Grid audit: one null per target and exactly 22 prespecified cells.
grid <- t12_effect_grid()
assert_true(nrow(grid) == 22L, "The effect grid must have 22 rows.")
assert_true(identical(grid$effect_id, seq_len(22L)), "effect_id is not unique/sequential.")
assert_true(sum(grid$target == 1L) == 9L && sum(grid$target == 2L) == 13L,
            "The target-specific grid sizes are incorrect.")
assert_true(all(table(grid$target[grid$is_null]) == 1L),
            "Each target must have exactly one common null.")
assert_equal(grid$delta[grid$family == "risk"], c(0.025, 0.05, 0.10, 0.20))
assert_equal(grid$lambda[grid$family == "location"], c(0.10, 0.20, 0.40, 0.80))
assert_equal(sort(unique(grid$width_fraction[grid$target == 2L & !grid$is_null])),
             c(0.20, 0.40, 0.50))
assert_true(!any(grepl("test3|directional|angle", grid$family)),
            "Test 3 must not enter the sensitivity grid.")

# Exact radial density, moments, CDF, KS, and CvM identities.
for (effect_id in grid$effect_id[grid$target == 2L & !grid$is_null]) {
  row <- grid[grid$effect_id == effect_id, , drop = FALSE]
  segments <- .t12_radial_segments(row$eta, row$width_fraction)
  mass <- sum(segments$probability)
  mean_s <- sum(segments$probability * (segments$left + segments$right) / 2)
  second_s <- sum(segments$density *
                    (segments$right^3 - segments$left^3) / 3)
  moments <- t12_analytical_moments(row)
  assert_true(min(segments$density) >= 0, "The radial density became negative.")
  assert_equal(mass, 1, tolerance = 2e-15, message = "Radial mass is not one.")
  assert_equal(mean_s, 1, tolerance = 2e-15, message = "E(S) is not one.")
  assert_equal(second_s, moments$expected_S2[2L], tolerance = 2e-15,
               message = "The analytical second moment is incorrect.")

  a <- 0.30
  h <- a * row$width_fraction
  breakpoints <- c(1 - a, 1 - 2 * h, 1 - h, 1, 1 + h, 1 + 2 * h, 1 + a)
  cdf_at_breaks <- t12_radial_cdf(breakpoints, row, group = 2L)
  assert_true(all(diff(cdf_at_breaks) >= -1e-15), "The radial CDF is not monotone.")
  assert_equal(cdf_at_breaks[c(1L, length(cdf_at_breaks))], c(0, 1),
               tolerance = 2e-15, message = "The radial CDF has wrong endpoints.")
  separation <- attr(moments, "cdf_separation")
  dense <- seq(1 - a, 1 + a, length.out = 20001L)
  difference <- t12_radial_cdf(dense, row, 2L) -
    t12_radial_cdf(dense, row, 1L)
  assert_equal(max(abs(difference)), unname(separation["ks"]), tolerance = 2e-8,
               message = "The exact KS separation is incorrect.")
  cvm_numeric <- sum((head(difference, -1L)^2 + tail(difference, -1L)^2) / 2) /
    (length(dense) - 1L)
  assert_equal(cvm_numeric, unname(separation["cvm"]), tolerance = 1e-6,
               message = "The exact CvM separation is incorrect.")
}

# RNG preservation and deterministic replay.
original_kind <- RNGkind()
RNGkind(kind = "L'Ecuyer-CMRG", normal.kind = "Box-Muller",
        sample.kind = "Rejection")
set.seed(918273)
changed_kind <- RNGkind()
state_before <- .Random.seed
null1 <- grid[grid$target == 1L & grid$is_null, , drop = FALSE]
w_a <- t12_generate(wasserstein_core, "wasserstein", 12L, null1, seed = 501L)
assert_equal(.Random.seed, state_before, message = "t12_generate changed caller RNG state.")
assert_equal(RNGkind(), changed_kind, message = "t12_generate changed caller RNGkind.")
do.call(RNGkind, as.list(original_kind))
if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
  rm(".Random.seed", envir = .GlobalEnv)
}
w_b <- t12_generate(wasserstein_core, "W", 12L, null1, seed = 501L)
assert_true(!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE),
            "t12_generate created caller RNG state when none existed.")
assert_equal(w_a, w_b, message = "A fixed seed did not reproduce Wasserstein data.")
assert_true(attr(w_a, "t12_design")$seed == 501L, "The seed was not recorded.")

# Exact legacy response formats plus representative invariant checks.
expected_w_names <- c("x", "group", "g", "Q", "radial", "theta",
                      "filler3", "filler4", "alternative", "n_per_group",
                      "imbalanced_x")
assert_equal(names(w_a), expected_w_names, message = "Wasserstein format changed.")
assert_equal(levels(w_a$group), c("Group 1", "Group 2"))
assert_true(t12_check_invariants(w_a, wasserstein_core)$all_pass,
            "Wasserstein null invariants failed.")

risk_max <- grid[grid$family == "risk" & grid$delta == 0.20, , drop = FALSE]
location_max <- grid[grid$family == "location" & grid$lambda == 0.80, , drop = FALSE]
radial_broad_max <- grid[grid$family == "radial_broad" & grid$eta == 1, , drop = FALSE]

w_risk <- t12_generate(wasserstein_core, "wasserstein", 24L, risk_max, 502L)
w_location <- t12_generate(wasserstein_core, "wasserstein", 24L, location_max, 503L)
w_radial <- t12_generate(wasserstein_core, "wasserstein", 24L, radial_broad_max, 504L)
for (object in list(w_risk, w_location, w_radial)) {
  assert_true(t12_check_invariants(object, wasserstein_core)$all_pass,
              "A Wasserstein alternative invariant failed.")
}
w_oracle <- attr(w_risk, "oracle")
take2 <- w_risk$g == 2L
assert_equal(w_oracle$sigma[take2]^2,
             w_oracle$sigma0[take2]^2 + 0.20 * 0.215^2,
             tolerance = 2e-15, message = "Wasserstein risk formula changed.")
assert_true(grepl("not S", w_oracle$note, fixed = TRUE),
            "The Wasserstein filler norm caveat is not documented.")

spd_risk <- t12_generate(spd_core, "spd", 24L, risk_max, 601L)
spd_location <- t12_generate(spd_core, "SPD", 24L, location_max, 602L)
spd_radial <- t12_generate(spd_core, "spd", 24L, radial_broad_max, 603L)
expected_spd_names <- c("id", "group", "x", paste0("z", 1:6))
assert_equal(names(spd_risk), expected_spd_names, message = "SPD format changed.")
for (object in list(spd_risk, spd_location, spd_radial)) {
  assert_true(t12_check_invariants(object, spd_core)$all_pass,
              "An SPD invariant failed.")
  Z <- as.matrix(object[, paste0("z", 1:6)])
  roundtrip_error <- max(vapply(seq_len(nrow(Z)), function(i) {
    max(abs(spd_core$spd_to_lc(spd_core$lc_to_spd(Z[i, ])) - Z[i, ]))
  }, numeric(1L)))
  assert_true(roundtrip_error < 1e-12, "The SPD coordinate round trip failed.")
}
spd_oracle <- attr(spd_risk, "oracle")
take2 <- spd_risk$group == "2"
assert_equal(spd_oracle$sigma[take2]^2,
             spd_oracle$sigma0[take2]^2 + 0.20 * 0.26^2,
             tolerance = 2e-15, message = "SPD risk formula changed.")

sphere_risk <- t12_generate(sphere_core, "sphere", 24L, risk_max, 701L)
sphere_location <- t12_generate(sphere_core, "composition", 24L, location_max, 702L)
sphere_radial <- t12_generate(sphere_core, "sphere", 24L, radial_broad_max, 703L)
expected_sphere_names <- c("group", "x", "y1", "y2", "y3", "p1", "p2", "p3")
assert_equal(names(sphere_risk), expected_sphere_names, message = "Sphere format changed.")
for (object in list(sphere_risk, sphere_location, sphere_radial)) {
  assert_true(t12_check_invariants(object, sphere_core)$all_pass,
              "A sphere/composition invariant failed.")
}
sphere_oracle <- attr(sphere_risk, "oracle")
assert_equal(unique(sphere_oracle$sigma[sphere_risk$group == "Group 2"]),
             0.105 * sqrt(1.20), tolerance = 2e-15,
             message = "Sphere risk formula changed.")
assert_true(sphere_oracle$maximum_possible_residual_radius < 0.14,
            "The spherical residual radius bound failed.")

# All 22 cells generate successfully in all geometries, without selecting or
# rerunning cells.  Small n keeps this a unit test rather than a study run.
for (i in seq_len(nrow(grid))) {
  for (specification in list(
    list(core = wasserstein_core, geometry = "wasserstein"),
    list(core = spd_core, geometry = "spd"),
    list(core = sphere_core, geometry = "sphere")
  )) {
    generated <- t12_generate(specification$core, specification$geometry,
                              3L, grid[i, , drop = FALSE], seed = 8000L + 10L * i)
    check <- t12_check_invariants(generated, specification$core)
    assert_true(check$all_pass,
                paste("Invariant failure in effect", i, specification$geometry))
    assert_true(!isTRUE(attr(generated, "t12_design")$selected_or_tuned),
                "A generated cell was marked selected/tuned.")
  }
}

# Complete conditional squared losses remain in the existing flat-geometry
# design spans.  These checks use population formulas, not generated outcomes.
x_check <- seq(0.001, 0.999, length.out = 1001L)
w_raw_basis <- function(x) cbind(
  1, x, sin(2 * pi * x), cos(2 * pi * x), x^2,
  x * sin(2 * pi * x), x * cos(2 * pi * x),
  sin(4 * pi * x), cos(4 * pi * x), cos(8 * pi * x)
)
w_design <- w_raw_basis(x_check)
w_weight <- wasserstein_core$w_grid
omega_w <- wasserstein_core$base_quantile(0.37) + 0.11 * wasserstein_core$v2
for (row in list(risk_max, location_max)) {
  mean_w <- t(vapply(x_check, wasserstein_core$base_quantile,
                     numeric(wasserstein_core$M)))
  sigma2_w <- wasserstein_core$sigma_base(x_check)^2
  if (row$family == "risk") sigma2_w <- sigma2_w + row$delta * 0.215^2
  if (row$family == "location") {
    mean_w <- mean_w + row$lambda * 0.215 *
      matrix(wasserstein_core$e3, nrow(mean_w), ncol(mean_w), byrow = TRUE)
  }
  loss <- rowSums((mean_w - matrix(omega_w, nrow(mean_w), ncol(mean_w),
                                    byrow = TRUE))^2 *
                    matrix(w_weight, nrow(mean_w), ncol(mean_w), byrow = TRUE)) +
    sigma2_w
  fitted <- qr.fitted(qr(w_design), loss)
  assert_true(max(abs(loss - fitted)) < 2e-10,
              "A Wasserstein conditional loss left the existing basis span.")
}

spd_mean <- spd_core$mu0_lc_matrix(x_check)
spd_sigma2 <- spd_core$sigma_group(x_check, 1L, "null")^2
spd_design <- cbind(spd_core$lc_mean_basis(x_check),
                    null_offset = rowSums(spd_mean^2) + spd_sigma2)
omega_spd <- c(0.1, -0.1, 0.05, 0.2, 0, -0.1)
for (row in list(risk_max, location_max)) {
  mean_spd <- spd_mean
  sigma2 <- spd_sigma2
  if (row$family == "risk") sigma2 <- sigma2 + row$delta * 0.26^2
  if (row$family == "location") mean_spd[, 4L] <- mean_spd[, 4L] + row$lambda * 0.26
  loss <- rowSums((mean_spd - matrix(omega_spd, nrow(mean_spd), 6L,
                                      byrow = TRUE))^2) + sigma2
  fitted <- qr.fitted(qr(spd_design), loss)
  assert_true(max(abs(loss - fitted)) < 2e-10,
              "An SPD conditional loss left the existing basis span.")
}

# Truth labels keep target, estimand, and applicability distinct.
w_flat_risk <- t12_truth("wasserstein", "adjusted_dbrda", risk_max)
spd_flat_risk <- t12_truth("spd", "adjusted_dbrda", risk_max)
sphere_extrinsic_risk <- t12_truth("sphere", "adjusted_dbrda", risk_max)
assert_equal(w_flat_risk$truth, "null")
assert_equal(spd_flat_risk$applicability, "not_fair_power_claim")
assert_equal(sphere_extrinsic_risk$truth, "alternative")
assert_equal(sphere_extrinsic_risk$estimand, "different")
assert_equal(t12_truth("sphere", "adjusted_dbrda", radial_broad_max)$truth,
             "alternative")
assert_equal(t12_truth("spd", "adjusted_dbrda", radial_broad_max)$truth,
             "null")
assert_equal(t12_truth("spd", "proposed_test1", location_max)$label, "alternative")
assert_equal(t12_truth("sphere", "residual_cvm", radial_broad_max)$label,
             "alternative")

# Invalid, altered, or off-grid rows are rejected before generation.
altered <- risk_max
altered$delta <- 0.123
assert_error(t12_generate(spd_core, "spd", 5L, altered, 99L), "prespecified delta")
assert_error(t12_generate(spd_core, "spd", 0L, risk_max, 99L),
             "positive integer")
assert_error(t12_generate(spd_core, "spd", 1.5, risk_max, 99L),
             "positive integer")
assert_error(t12_generate(spd_core, "spd", 5L, risk_max, -1L),
             "non-negative integer")
assert_error(t12_generate(spd_core, "spd", 5L, risk_max, 2.5),
             "non-negative integer")
assert_error(t12_generate(spd_core, "spd", 5L, risk_max,
                          .Machine$integer.max + 1),
             "non-negative integer")

cat("All Test 1/2 generator tests passed.\n")
