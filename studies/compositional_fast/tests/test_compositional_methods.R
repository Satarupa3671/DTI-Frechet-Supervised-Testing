# Base-R checks for the isolated Test 1/Test 2 method layer.

t12_test_file <- tryCatch(
  normalizePath(sys.frame(1L)$ofile, mustWork = TRUE),
  error = function(error) normalizePath("tests/test_compositional_methods.R", mustWork = TRUE)
)
t12_project_root <- dirname(dirname(t12_test_file))
source(file.path(t12_project_root, "R", "test12_methods.R"), local = TRUE)
source(file.path(t12_project_root, "R", "test12_generators.R"), local = TRUE)

# Public test names and their aliases do not replace stable machine IDs.
stopifnot(t12_target("Mean-variance") == "test1",
          t12_target("mean variance") == "test1",
          t12_target("Radial") == "test2",
          t12_test_label(1) == "Mean-variance",
          t12_test_label(2) == "Radial")

t12_test_cfg <- list(
  mode = "smoke", alpha = 0.05, gaussian_draws = 39L,
  bridge_draws = 199L, bridge_intervals = 256L,
  permutations = 39L, x_grid = c(0.25, 0.50, 0.75)
)
t12_test_seeds <- list(
  test1_reference = 910001L,
  comparator = 910002L,
  bridge_reference = 910003L,
  training = 910004L
)
t12_bootstrap_root <- file.path(tempdir(), "t12-method-bootstrap")

t12_extract_legacy_function <- function(path, name, pattern) {
  lines <- readLines(path, warn = FALSE)
  marker <- grep(pattern, lines)
  stopifnot(length(marker) == 1L)
  expressions <- parse(text = lines[seq_len(marker - 1L)])
  for (expression in expressions) {
    if (identical(t12_assignment_name(expression), name)) {
      value <- expression[[3L]]
      if (is.call(value) && identical(value[[1L]], as.name("function"))) {
        return(eval(value, envir = new.env(parent = baseenv())))
      }
    }
  }
  stop("Cannot extract legacy function: ", name)
}

t12_assert_finite_pair <- function(result) {
  stopifnot(is.data.frame(result), nrow(result) == 2L)
  stopifnot(all(c("method", "statistic", "p_value", "reject",
                  "applicability") %in% names(result)))
  stopifnot(all(is.finite(result$statistic)))
  stopifnot(all(is.finite(result$p_value)))
  stopifnot(all(result$p_value >= 0 & result$p_value <= 1))
  stopifnot(all(!is.na(result$reject)))
  stopifnot(all(is.finite(result$method_seconds)),
            all(result$method_seconds >= 0),
            all(result$method_fit_finite))
}

legacy_directory <- t12_legacy_directory(t12_project_root)
mode_names <- c("DTI_SIM_MODE", "SMOKE_SIM", "FAST_SIM", "FULL_SIM",
                "DTI_OUTPUT_ROOT", "SIM_CORES")
mode_before <- Sys.getenv(mode_names, unset = NA_character_)

cores <- setNames(lapply("composition", function(g) {
  t12_load_core(g, t12_project_root, t12_test_cfg,
                file.path(t12_bootstrap_root, g))
}), "composition")

mode_after <- Sys.getenv(mode_names, unset = NA_character_)
stopifnot(identical(unname(mode_before), unname(mode_after)))

# Loaded method functions must be byte-for-byte structural copies of their
# definitions in the immutable snapshot (environments deliberately differ).
function_checks <- list(
  wasserstein = c("mv_test_prepare", "mv_gaussian_reference",
                  "residual_process_prepare", "dti_adjusted_dbrda",
                  "dti_residual_cvm"),
  spd = c("mv_test_analysis", "fit_honest_residuals",
          "residual_stat_components", "dti_adjusted_dbrda",
          "dti_residual_cvm"),
  composition = c("mv_inference", "summarize_test1_gaussian_reference",
                  "residual_inference", "fit_training_group",
                  "dti_adjusted_dbrda", "dti_residual_cvm")
)
function_checks <- function_checks[names(cores)]
for (geometry in names(function_checks)) {
  core <- cores[[geometry]]
  core_path <- core$.t12_source_path
  for (name in function_checks[[geometry]]) {
    source_path <- if (name %in% c("dti_adjusted_dbrda", "dti_residual_cvm")) {
      file.path(legacy_directory, "literature_comparators.R")
    } else core_path
    source_pattern <- if (identical(source_path, core_path)) {
      t12_main_driver_pattern(geometry)
    } else "a^" # no driver marker in the helper; append a synthetic one below
    if (!identical(source_path, core_path)) {
      helper_lines <- readLines(source_path, warn = FALSE)
      temporary <- tempfile(fileext = ".R")
      writeLines(c(helper_lines, "# Main driver"), temporary)
      source_path <- temporary
      source_pattern <- "^# Main driver$"
    }
    legacy_fun <- t12_extract_legacy_function(source_path, name, source_pattern)
    if (exists("temporary", inherits = FALSE) &&
        identical(source_path, temporary) && file.exists(temporary)) {
      unlink(temporary)
      rm(temporary)
    }
    preserved <- core$.t12_original_methods[[name]]
    if (is.null(preserved)) preserved <- core[[name]]
    stopifnot(identical(formals(preserved), formals(legacy_fun)))
    stopifnot(identical(body(preserved), body(legacy_fun)))
    # Accelerated implementations retain the same callable interface. Their
    # numerical equivalence is checked separately against these definitions.
    stopifnot(identical(formals(core[[name]]), formals(legacy_fun)))
  }
}

# Any accidental Test 3 call fails immediately.
angle_names <- list(
  wasserstein = c("angle_test_prepare", "angle_spectral_reference"),
  spd = c("angle_test_analysis"),
  composition = c("angle_robustness_inference")
)
angle_names <- angle_names[names(cores)]
angle_originals <- list()
for (geometry in names(angle_names)) {
  angle_originals[[geometry]] <- mget(angle_names[[geometry]],
                                      envir = cores[[geometry]], inherits = FALSE)
  for (name in angle_names[[geometry]]) {
    assign(name, local({
      label <- name
      function(...) stop("Test 3 function invoked: ", label)
    }), envir = cores[[geometry]])
  }
}
for (geometry in names(cores)) {
  core <- cores[[geometry]]
  t12_warm_bridge(core, geometry, t12_test_cfg,
                  t12_test_seeds$bridge_reference)
  n_eval <- if (geometry == "wasserstein") 14L else 10L
  n_train <- as.integer(ceiling(n_eval^1.6))
  effect_grid <- t12_effect_grid()
  effect1 <- effect_grid[
    effect_grid$target == 1L & effect_grid$family == "location", , drop = FALSE
  ][1L, , drop = FALSE]
  effect2 <- effect_grid[
    effect_grid$target == 2L & effect_grid$family == "radial_local", , drop = FALSE
  ][2L, , drop = FALSE]
  evaluation1 <- t12_generate(core, geometry, n_eval, effect1, 920001L)
  evaluation2 <- t12_generate(core, geometry, n_eval, effect2, 920002L)
  training <- t12_generate(core, geometry, n_train, effect2, 920003L)
  stopifnot(t12_check_invariants(evaluation1, core)$all_pass,
            t12_check_invariants(evaluation2, core)$all_pass,
            t12_check_invariants(training, core)$all_pass)

  test1 <- t12_run_pair(core, geometry, "test1", evaluation1, NULL,
                        t12_test_cfg, t12_test_seeds)
  test2 <- t12_run_pair(core, geometry, "test2", evaluation2, training,
                        t12_test_cfg, t12_test_seeds)
  t12_assert_finite_pair(test1)
  t12_assert_finite_pair(test2)
  stopifnot(identical(test1$method,
                      c("proposed_test1", "adjusted_dbrda")))
  stopifnot(identical(test2$method,
                      c("proposed_test2", "residual_cvm")))
  stopifnot(all(test1$test_name == "Mean-variance"),
            all(test2$test_name == "Radial"),
            test1$method_label[1L] == "Mean-variance",
            test2$method_label[1L] == "Radial")
  pairing <- attr(test2, "score_pairing")
  stopifnot(is.list(pairing), isTRUE(pairing$identical),
            identical(pairing$proposed_score_md5,
                      pairing$comparator_score_md5),
            identical(pairing$comparator_refit, FALSE))
  stopifnot(all(test2$score_pairing_verified),
            !any(test2$comparator_refit_scores),
            all(test2$n_train_per_group == n_train),
            !any(test2$nuisance_rate_override))
  if (geometry == "composition") {
    stopifnot(all(is.finite(test1$optimizer_max_stationarity)),
              all(is.finite(test1$optimizer_max_net_excess)),
              all(is.finite(test2$optimizer_max_stationarity)),
              all(is.finite(test2$optimizer_max_net_excess)),
              identical(unique(test1$optimizer_certified), FALSE),
              identical(unique(test2$optimizer_certified), FALSE))
  }
}

for (geometry in names(angle_originals)) {
  list2env(angle_originals[[geometry]], envir = cores[[geometry]])
}

message("test_compositional_methods.R: all isolated-method checks passed.")
