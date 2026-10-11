# Small executable parallel/resume and original-schema merge checks.
argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
directory <- dirname(normalizePath(sub("^--file=", "", argument[1L])))
source(file.path(dirname(directory), "R", "run_competitor_benchmarks.R"))
local({
  temporary <- tempfile("dti-benchmark-tests-")
  dir.create(temporary)
  on.exit(unlink(temporary, recursive = TRUE), add = TRUE)
  variables <- c("DTI_SIM_MODE", "COMPETITOR_REFERENCE_DRAWS", "RESET_SIM_CHECKPOINT",
                 "DTI_OUTPUT_ROOT", "DTI_PROPOSED_ROOT")
  old <- Sys.getenv(variables, unset = NA_character_)
  on.exit({
    for (name in variables) {
      if (is.na(old[name])) Sys.unsetenv(name) else
        do.call(Sys.setenv, setNames(list(old[name]), name))
    }
  }, add = TRUE)
  Sys.setenv(DTI_SIM_MODE = "smoke", COMPETITOR_REFERENCE_DRAWS = "39",
             RESET_SIM_CHECKPOINT = "0")
  cfg <- dti_benchmark_configuration()
  stopifnot(cfg$spectral_draws == 39L)
  cfg$n_seq <- 20L; cfg$repetitions <- 1L
  comparison <- list()
  for (geometry in c("wasserstein", "spd", "composition")) {
    serial_directory <- file.path(temporary, paste0(geometry, "-serial"))
    parallel_directory <- file.path(temporary, paste0(geometry, "-parallel"))
    dir.create(serial_directory); dir.create(parallel_directory)
    serial <- dti_run_geometry(geometry, cfg, 1L, serial_directory)
    parallel <- dti_run_geometry(geometry, cfg, 2L, parallel_directory)
    stopifnot(identical(serial, parallel), nrow(serial) == 16L)
    checkpoint <- file.path(parallel_directory, paste0(geometry, "_checkpoint.rds"))
    state <- readRDS(checkpoint)
    state$results <- state$results[-c(1L, 2L)]
    dti_atomic_rds(state, checkpoint)
    recovered <- dti_run_geometry(geometry, cfg, 2L, parallel_directory)
    stopifnot(identical(serial, recovered))
    state <- readRDS(checkpoint)
    state$signature$configuration$alpha <- 0.1
    dti_atomic_rds(state, checkpoint)
    stopifnot(inherits(try(dti_run_geometry(geometry, cfg, 1L, parallel_directory),
                          silent = TRUE), "try-error"))
    Sys.setenv(RESET_SIM_CHECKPOINT = "1")
    reset <- dti_run_geometry(geometry, cfg, 2L, parallel_directory)
    Sys.setenv(RESET_SIM_CHECKPOINT = "0")
    stopifnot(identical(serial, reset))
    comparison[[geometry]] <- serial
  }
  raw <- do.call(rbind, comparison)
  summaries <- dti_summarize_competitors(raw)
  proposed_root <- file.path(temporary, "original-fixture")
  original_names <- c(wasserstein = "wasserstein_theorem_aligned",
                      spd = "spd_log_cholesky_positive_control",
                      composition = "compositional_sphere_positive_control")
  script_names <- c(wasserstein = "wasserstein_intrinsic_rigorous_final.R",
                    spd = "spd_log_cholesky_intrinsic_rigorous_final.R",
                    composition = "compositional_sphere_intrinsic_rigorous_final.R")
  for (geometry in names(original_names)) {
    run_directory <- file.path(
      proposed_root, paste0(original_names[geometry], "_smoke_output")
    )
    tables <- file.path(run_directory, "tables")
    dir.create(tables, recursive = TRUE)
    original <- data.frame(n_eval_per_group = 20L, scenario = "null",
                           test = c("mean/variance", "residual", "angle-based"),
                           rejection_probability = c(0.05, 0.04, 0.06),
                           mc_se = 0.01, replicate_count = 1L)
    utils::write.csv(original, file.path(tables, "empirical_size_and_power.csv"), row.names = FALSE)
    residual <- data.frame(n_eval_per_group = 20L, scenario = "null",
                           test = "residual CvM permutation",
                           rejection_probability = 0.05, mc_se = 0.01,
                           replicate_count = 1L)
    utils::write.csv(residual, file.path(tables, "residual_cvm_comparator_summary.csv"), row.names = FALSE)
    manifest <- data.frame(
      field = c("script_md5", "run_mode", "B_evaluation", "evaluation_size_grid",
                "simulation_design_helper_md5", "comparison_helper_md5",
                "limiting_law_helper_md5", "RNG_kind"),
      value = c(
        unname(tools::md5sum(file.path(dirname(directory), "R", script_names[geometry]))),
        "smoke", "1", "20",
        unname(tools::md5sum(file.path(dirname(directory), "R", c(
          "simulation_design_helpers.R", "literature_comparators.R", "intrinsic_limit_critical_values.R")))),
        "L'Ecuyer-CMRG,Inversion,Rejection"
      ),
      stringsAsFactors = FALSE
    )
    utils::write.csv(manifest, file.path(run_directory, "run_manifest.csv"),
                     row.names = FALSE)
    writeLines(c("status=complete", "run_mode=smoke"),
               file.path(run_directory, "RUN_COMPLETED"))
  }
  Sys.unsetenv("DTI_PROPOSED_ROOT")
  Sys.setenv(DTI_OUTPUT_ROOT = proposed_root)
  merged <- dti_merge_proposed(summaries, cfg, temporary)
  stopifnot(sum(merged$benchmark_family == "proposed procedure") == 9L,
            sum(merged$benchmark_family == "same fitted metric residuals") == 3L,
            nrow(merged) == nrow(summaries) + 12L,
            file.exists(file.path(temporary, "empirical_size_and_power_with_competitors.csv")),
            file.exists(file.path(temporary, "comparison_table.tex")),
            file.exists(file.path(temporary, "figure_competitor_comparison.png")),
            file.exists(file.path(temporary, "figure_comparison_mean_regression.png")),
            file.exists(file.path(temporary, "figure_comparison_residual_distribution.png")),
            file.exists(file.path(temporary, "figure_comparison_conditional_distribution.png")),
            file.exists(file.path(temporary, "figure_null_rejection.png")),
            all(c("truth_status", "wilson_lower", "wilson_upper") %in% names(merged)))
  comparison_latex <- paste(
    readLines(file.path(temporary, "comparison_table.tex"), warn = FALSE),
    collapse = "\n"
  )
  stopifnot(
    grepl("Truth status", comparison_latex, fixed = TRUE),
    grepl("95\\% Wilson interval", comparison_latex, fixed = TRUE),
    grepl("alternative", comparison_latex, fixed = TRUE),
    identical(
      dti_method_truth_label("mean/variance", "null"),
      "mean/variance [null]"
    ),
    identical(
      unname(dti_method_truth_colours(
        data.frame(method = "mean/variance", method_truth = "mean/variance [null]"),
        c("mean/variance" = "#0072B2")
      )),
      "#0072B2"
    )
  )
  cat("PASS: serial/two-worker equivalence, interrupted resume, signature rejection/reset, reference override, proposed/residual merge.\n")
})
