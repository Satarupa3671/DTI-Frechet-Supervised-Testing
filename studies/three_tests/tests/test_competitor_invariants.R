# Focused mathematical/integration checks.  Does not run production simulations.
argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
test_directory <- dirname(normalizePath(sub("^--file=", "", argument[1L])))
source(file.path(dirname(test_directory), "R", "run_competitor_benchmarks.R"))

assert_error <- function(expression) {
  stopifnot(inherits(try(force(expression), silent = TRUE), "try-error"))
}

# Explicit-seed wrappers restore both the state and the algorithm, including
# when the expression fails.  Helpers must not perturb future DGM observations.
set.seed(8001L)
previous <- .Random.seed; previous_kind <- RNGkind()
invisible(dti_with_seed(42L, stats::rnorm(10L)))
stopifnot(identical(previous, .Random.seed), identical(previous_kind, RNGkind()))
assert_error(dti_with_seed(42L, stop("intentional test")))
stopifnot(identical(previous, .Random.seed))

# Every supported full-design comparator stream has a distinct integer seed.
seed_grid <- expand.grid(
  geometry = c("wasserstein", "spd", "composition"),
  x_design = c("balanced", "imbalanced"), n_index = seq_len(5L),
  scenario_index = seq_len(4L), replicate = seq_len(1000L),
  method_index = seq_len(3L), stringsAsFactors = FALSE
)
benchmark_seeds <- mapply(
  dti_comparator_seed, seed_grid$geometry, seed_grid$x_design,
  seed_grid$n_index, seed_grid$scenario_index, seed_grid$replicate,
  seed_grid$method_index
)
stopifnot(length(unique(benchmark_seeds)) == nrow(seed_grid),
          all(benchmark_seeds > 0L),
          all(benchmark_seeds <= .Machine$integer.max))

# A rank-zero Gaussian reference is a point mass at zero.  The plus-one tail
# rule rejects a positive observed statistic but cannot reject an observed zero.
zero_reference <- dti_with_seed(42L, dti_spectral_reference(0, matrix(0, 2, 2), 39L))
stopifnot(zero_reference$p_value == 1, !zero_reference$reject,
          zero_reference$reference_rank == 0L)
positive_reference <- dti_with_seed(42L, dti_spectral_reference(1, matrix(0, 2, 2), 39L))
stopifnot(positive_reference$p_value == 1 / 40, positive_reference$reject)
assert_error(dti_spectral_reference(0, diag(c(1, -1)), 39L))
assert_error(dti_rf_mmd(matrix(NA_real_, 8, 2), rep(1:2, each = 4L)))

# Reconstruct the supplied two-group Frechet-ANOVA formula from its primitives
# on a small scalar Euclidean fixture, rather than mirroring the implementation.
Y <- c(-1, 0, 2, 3, 4, 8); group <- rep(1:2, each = 3L)
own_squared <- c((Y[1:3] - mean(Y[1:3]))^2, (Y[4:6] - mean(Y[4:6]))^2)
pooled_squared <- (Y - mean(Y))^2
V <- c(mean(own_squared[1:3]), mean(own_squared[4:6]))
sigma2 <- c(mean(own_squared[1:3]^2) - V[1]^2,
            mean(own_squared[4:6]^2) - V[2]^2)
F <- mean(pooled_squared) - mean(V)
U <- 0.25 * (V[1] - V[2])^2 / prod(sigma2)
expected <- 6 * U / sum(0.5 / sigma2) + 6 * F^2 / sum(0.25 * sigma2)
actual <- dti_frechet_anova(own_squared, pooled_squared, group)
stopifnot(isTRUE(all.equal(actual$statistic, expected)),
          isTRUE(all.equal(actual$p_value, stats::pchisq(expected, 1, lower.tail = FALSE))))
degenerate <- dti_frechet_anova(rep(0, 6), rep(0, 6), group)
stopifnot(is.na(degenerate$p_value), is.na(degenerate$reject))

# Classical residual CvM integrates the right-continuous CDF difference against
# the pooled empirical distribution, so ties must give the same direct result.
r1 <- c(0, 1, 1); r2 <- c(1, 2, 3)
pooled <- c(r1, r2)
direct_cvm <- 3 * 3 / 6 * mean((stats::ecdf(r1)(pooled) - stats::ecdf(r2)(pooled))^2)
actual_cvm <- dti_residual_cvm(r1, r2, permutations = 19L, seed = 32L)
stopifnot(isTRUE(all.equal(actual_cvm$statistic, direct_cvm)))

# The memory-light Wasserstein RNG replay must generate exactly the same
# evaluation sample as the supplied train-then-evaluate generator.  This is a
# bit-for-bit invariant, not an approximate distributional check.
wasserstein_core <- dti_load_geometry_core("wasserstein")
for (scenario_index in seq_along(c("null", "mean_risk", "radial", "directional"))) {
  scenario <- c("null", "mean_risk", "radial", "directional")[scenario_index]
  for (imbalanced in c(FALSE, TRUE)) {
    replay_seed <- 811000L + 1000L * scenario_index + as.integer(imbalanced)
    expected_eval <- dti_with_seed(replay_seed, wasserstein_core$simulate_train_eval(
      7L, scenario, imbalanced_x = imbalanced, seed = replay_seed
    )$eval, kind = "L'Ecuyer-CMRG")
    replayed_eval <- dti_with_seed(replay_seed, {
      dti_consume_wasserstein_training_rng(
        wasserstein_core$training_size(7L), scenario,
        imbalanced_x = imbalanced
      )
      wasserstein_core$simulate_wasserstein(
        7L, scenario, imbalanced_x = imbalanced
      )
    }, kind = "L'Ecuyer-CMRG")
    stopifnot(identical(expected_eval, replayed_eval))
  }
}

# New shared data seeds reproduce the core evaluation observations bit-for-bit,
# with the same L'Ecuyer-CMRG algorithm. Comparator randomness uses other stages
# and cannot advance the DGM state.
for (geometry in c("wasserstein", "spd", "composition")) {
  core <- dti_load_geometry_core(geometry)
  scenarios <- c("null", "mean_risk", "radial", "directional")
  for (scenario_index in seq_along(scenarios)) {
    for (design in c("balanced", "imbalanced")) {
      stage <- if (design == "balanced") "size_power" else "confounding"
      seed <- dti_simulation_seed(geometry, stage, design, n_index = 2L,
                                  scenario = scenario_index, replicate = 7L)
      scenario <- scenarios[scenario_index]
      expected <- dti_with_seed(seed, switch(geometry,
        wasserstein = core$simulate_train_eval(9L, scenario, imbalanced_x = design == "imbalanced", seed = seed)$eval,
        spd = core$make_spd_data(9L, scenario, x_mode = design),
        composition = core$simulate_compositional_data(9L, scenario, design)
      ), kind = "L'Ecuyer-CMRG")
      actual <- dti_generate_evaluation(core, geometry, 9L, scenario, 7L, design, n_index = 2L)
      stopifnot(identical(actual$data, expected), identical(actual$seed, seed))
    }
  }
}

# Geometry adapters preserve the original W2/log-Cholesky distance convention;
# sphere RF kernels are explicitly labelled extrinsic, whereas ANOVA is intrinsic.
for (geometry in c("wasserstein", "spd", "composition")) {
  core <- dti_load_geometry_core(geometry)
  generated <- dti_generate_evaluation(core, geometry, 20L, "null", 1L)
  adapter <- dti_geometry_adapter(generated$data, geometry)
  stopifnot(nrow(adapter$Z) == 40L, nrow(adapter$X) == 40L,
            all(is.finite(adapter$Z)))
  if (geometry == "wasserstein") stopifnot(isTRUE(all.equal(
    sum((adapter$Z[1, ] - adapter$Z[2, ])^2),
    mean((generated$data$Q[1, ] - generated$data$Q[2, ])^2))))
  if (geometry == "spd") stopifnot(isTRUE(all.equal(
    core$spd_to_lc(core$lc_to_spd(adapter$Z[1, ])), unname(adapter$Z[1, ]))))
  if (geometry == "composition") stopifnot(grepl("extrinsic chordal", adapter$embedding))
  first <- dti_rf_rcit(adapter$Z, adapter$X, adapter$group, draws = 39L, seed = 77L)
  second <- dti_rf_rcit(adapter$Z, adapter$X, adapter$group, draws = 39L, seed = 77L)
  stopifnot(identical(first, second), first$p_value >= 0,
            first$p_value <= 1, first$reject == (first$p_value <= 0.05))
  mmd <- dti_rf_mmd(adapter$Z, adapter$group, draws = 39L, seed = 78L)
  stopifnot(mmd$p_value >= 1 / 40, mmd$p_value <= 1,
            mmd$reject == (mmd$p_value <= 0.05))
  anova <- dti_geometry_frechet_anova(adapter, geometry, core)
  stopifnot(is.finite(anova$statistic), is.finite(anova$p_value))
}
cat("PASS: comparator RNG, spectral tails, geometry, Frechet ANOVA, residual CvM, deterministic RF decisions.\n")
