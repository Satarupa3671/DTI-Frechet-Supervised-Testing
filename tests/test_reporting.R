#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args[grepl("^--file=", args)])
this_file <- if (length(file_arg)) normalizePath(file_arg[[1L]]) else normalizePath("tests/test_reporting.R")
bundle_root <- dirname(dirname(this_file))

# Sourcing must define the API without running the command-line entry point.
source(file.path(bundle_root, "R", "report_simulations.R"), local = .GlobalEnv)
stopifnot(is.function(collect_and_report_simulations), is.function(report_cli_main))

expect_true <- function(x, label) {
  if (!isTRUE(x)) stop("FAILED: ", label, call. = FALSE)
}

expect_equal <- function(x, y, label, tolerance = 1e-12) {
  okay <- isTRUE(all.equal(x, y, tolerance = tolerance, check.attributes = FALSE))
  if (!okay) stop("FAILED: ", label, "\n", paste(capture.output(all.equal(x, y)), collapse = "\n"), call. = FALSE)
}

expect_error <- function(expr, pattern, label) {
  got <- tryCatch({ force(expr); NULL }, error = identity)
  if (is.null(got) || !grepl(pattern, conditionMessage(got))) stop("FAILED: ", label, call. = FALSE)
}

expect_equal(standard_test(c("mean/variance", "residual", "angle-based")),
             c("Mean–variance", "Radial", "Angular"), "canonical proposed-test labels")
expect_equal(standard_method(c("adjusted_dbrda", "residual_cvm"), c("x", "y")),
             c("Adjusted dbRDA", "Same-score CvM"), "canonical method labels")

w0 <- wilson_interval(0, 1000)
w1 <- wilson_interval(1000, 1000)
expect_true(w0[[1L]] == 0 && w0[[2L]] > 0, "Wilson interval is informative at zero")
expect_true(w1[[2L]] == 1 && w1[[1L]] < 1, "Wilson interval is informative at one")

binary <- data.frame(group = "a", reject = c(TRUE, FALSE, NA), stringsAsFactors = FALSE)
bs <- summarize_binary(binary, "group")
expect_equal(bs$applicable_count, 2L, "valid denominator")
expect_equal(bs$missing_count, 1L, "missing applicability count")
expect_equal(bs$rejection_probability, 0.5, "rejection estimate")
expect_equal(bs$mcse, sqrt(0.25 / 2), "binomial MCSE")

state_grid <- new_report_state(TRUE)
planned <- expand.grid(cell = c("a", "b"), replicate = 1:3, stringsAsFactors = FALSE)
assert_exact_grid(state_grid, planned[-1L, ], planned, c("cell", "replicate"), "fixture", "exact_grid")
expect_true(any(state_grid$findings$check_id == "exact_grid"), "wholly missing planned row is detected")
state_p <- new_report_state(TRUE)
audit_p_values(state_p, data.frame(p_value = NaN, reject = TRUE), "fixture", "fixture", require_complete = TRUE)
expect_true(any(state_p$findings$check_id == "complete_test_outcomes"), "NaN p-value with rejection is invalid")

classification <- data.frame(group = "a", error = c(0.1, 0.2, 0.4))
cs <- summarize_classification(classification, "group")
expect_equal(cs$mcse, stats::sd(classification$error) / sqrt(3),
             "classification uses sd(error)/sqrt(R)")

runtime_fixture <- data.frame(source_id = "s", study_id = "st", geometry = "spd", target = "test2",
                              method = "proposed_test2", method_display = "Radial",
                              timing_scope = "proposed fit and reference", n_eval_per_group = 50,
                              method_seconds = c(1, 2, 3), stringsAsFactors = FALSE)
rt <- summarize_runtime(runtime_fixture)
expect_equal(rt$median_seconds, 2, "runtime median")
expect_equal(rt$mcse_mean_seconds, stats::sd(1:3) / sqrt(3), "runtime mean MCSE")
expect_true(grepl("No standalone speed claim", rt$scope_caveat), "runtime scope caveat retained")

fake_row <- data.frame(source_id = "fixture", study_id = "full", geometry = "spd",
                       kind = "full_proposed", path = "fixture", stringsAsFactors = FALSE)
state <- new_report_state(TRUE)
repeated <- expand.grid(scenario = "null", n_eval_per_group = 50, replicate = 1:2,
                        test = c("mean/variance", "residual", "angle-based"),
                        stringsAsFactors = FALSE)
repeated$residual_cvm_statistic <- rep(c(1.2, 2.3), each = 3)
repeated$residual_cvm_p_value <- rep(c(0.4, 0.01), each = 3)
repeated$residual_cvm_reject <- rep(c(FALSE, TRUE), each = 3)
# expand.grid orders the replicate index fastest; set by key to avoid relying on row order.
for (r in 1:2) {
  ii <- repeated$replicate == r
  repeated$residual_cvm_statistic[ii] <- c(1.2, 2.3)[r]
  repeated$residual_cvm_p_value[ii] <- c(0.4, 0.01)[r]
  repeated$residual_cvm_reject[ii] <- c(FALSE, TRUE)[r]
}
verify_repeated_residual(state, repeated, fake_row)
expect_true(!nrow(state$findings), "equal repeated CvM values pass")
bad <- repeated
bad$residual_cvm_p_value[1L] <- 0.9
verify_repeated_residual(state, bad, fake_row)
expect_true(any(state$findings$check_id == "residual_cvm_repetition"),
            "unequal repeated CvM values are detected")

profile <- expand.grid(scenario = c("radial", "directional"), x = seq(0.1, 0.9, length.out = 41),
                       test = "residual", stringsAsFactors = FALSE)
profile$q25 <- ifelse(profile$scenario == "radial", 0.8, 0.7)
profile$median <- ifelse(profile$scenario == "radial", 1.0, 0.9)
profile$q75 <- ifelse(profile$scenario == "radial", 1.2, 1.1)
state2 <- new_report_state(TRUE)
collapsed <- collapse_profiles(state2, profile, fake_row)
expect_equal(nrow(collapsed), 2L, "constant global profiles collapse once per scenario")
expect_true(all(is.na(collapsed$x)), "collapsed global profiles have no artificial x coordinate")
expect_true(all(grepl("IQR", collapsed$scope)), "profile scope labels IQR, not CI")
expect_true(!nrow(state2$findings), "valid constant global profiles produce no findings")
bad_profile <- profile
bad_profile$median[which(bad_profile$scenario == "radial")[1L]] <- 99
state_bad_profile <- new_report_state(TRUE)
invisible(collapse_profiles(state_bad_profile, bad_profile, fake_row))
expect_true(any(state_bad_profile$findings$check_id == "global_profile_repetition"),
            "nonconstant global profile is detected")

# Paired uncertainty must be computed from replicate-level differences, not from
# independent binomial standard errors.  The fixture includes discordant pairs.
pair_fixture <- do.call(rbind, lapply(1:4, function(r) {
  common <- data.frame(
    geometry = "spd", target = "test2", effect_id = 2, effect_label = "radial_0.5",
    family = "radial_local", effect_strength = 0.5, n_eval_per_group = 50,
    replicate = r, evaluation_seed = 100 + r, task_id = sprintf("t%02d", r),
    score_pairing_md5 = "abc", score_pairing_verified = TRUE,
    population_truth = "alternative", population_estimand = "same",
    population_applicability = "primary", population_label = "alternative",
    applicability = "fixture paired method", stringsAsFactors = FALSE
  )
  prop <- common; prop$method <- "proposed_test2"; prop$reject <- c(TRUE, TRUE, FALSE, FALSE)[r]
  comp <- common; comp$method <- "residual_cvm"; comp$reject <- c(FALSE, TRUE, TRUE, FALSE)[r]
  rbind(prop, comp)
}))
state3 <- new_report_state(TRUE)
paired <- pair_sensitivity(state3, pair_fixture, fake_row)
d <- c(1, 0, -1, 0)
expect_equal(paired$difference_proposed_minus_comparator, mean(d), "paired difference")
expect_equal(paired$paired_mcse, stats::sd(d) / sqrt(length(d)), "paired MCSE")
expect_equal(paired$proposed_only_reject, 1L, "proposed-only discordance")
expect_equal(paired$comparator_only_reject, 1L, "comparator-only discordance")
expect_true(!nrow(state3$findings), "verified shared-score exact join passes")
pair_bad <- pair_fixture
pair_bad$score_pairing_md5[pair_bad$method == "residual_cvm"] <- "different"
state4 <- new_report_state(TRUE)
invisible(pair_sensitivity(state4, pair_bad, fake_row))
expect_true(any(state4$findings$check_id == "shared_fitted_scores"), "unequal fitted-score hashes are detected")

expect_equal(parse_cli(c("--root", "/tmp/example", "--strict", "false"))$strict,
             FALSE, "safe CLI logical parsing")
expect_error(parse_cli(c("--bogus", "x")), "Unknown CLI", "unknown CLI option rejected")
expect_error(validate_output_dir(bundle_root, bundle_root, character()), "Unsafe output", "bundle root cannot be an output directory")

cat("All reporting unit tests passed.\n")
