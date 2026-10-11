#!/usr/bin/env Rscript

# Focused renderer checks: evaluate only the relevant function definitions from
# each simulation file, never the simulation itself.
arguments <- commandArgs(trailingOnly = FALSE)
file_argument <- grep("^--file=", arguments, value = TRUE)
test_directory <- if (length(file_argument)) {
  dirname(normalizePath(sub("^--file=", "", file_argument[1L]), mustWork = TRUE))
} else normalizePath(getwd(), mustWork = TRUE)
package_directory <- normalizePath(file.path(test_directory, ".."), mustWork = TRUE)

load_function <- function(path, name, environment) {
  expressions <- as.list(parse(path))
  matches <- vapply(expressions, function(expression) {
    is.call(expression) && identical(as.character(expression[[1L]]), "<-") &&
      identical(as.character(expression[[2L]]), name)
  }, logical(1L))
  if (sum(matches) != 1L) stop("Could not isolate function ", name, " in ", path)
  eval(expressions[[which(matches)]], envir = environment)
}

scenarios <- c("null", "mean_risk", "radial", "directional")
tests <- c("mean/variance", "residual", "angle-based")
fixture <- expand.grid(
  scenario = scenarios, test = tests,
  KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
)
fixture$rejection_probability <- 0.2
fixture$mc_se <- 0.04
fixture$ci_lower <- 0.10
fixture$ci_upper <- 0.30
fixture$truth_status <- ifelse(
  fixture$scenario == "null" |
    (fixture$test == "mean/variance" & fixture$scenario != "mean_risk") |
    (fixture$test == "residual" & fixture$scenario != "radial"),
  "null", "alternative"
)

assert_report <- function(path) {
  output <- paste(readLines(path, warn = FALSE), collapse = "\n")
  stopifnot(
    grepl("truth status", output, fixed = TRUE),
    grepl("95\\% Wilson", output, fixed = TRUE),
    grepl("null: 0.200 [0.100, 0.300]", output, fixed = TRUE),
    grepl("alternative: 0.200 [0.100, 0.300]", output, fixed = TRUE),
    grepl("null rejection rates", output, fixed = TRUE),
    grepl("alternative rejection rates", output, fixed = TRUE)
  )
}

local({
  temporary <- tempfile("dti-operating-report-")
  dir.create(temporary)
  on.exit(unlink(temporary, recursive = TRUE), add = TRUE)

  wasserstein_environment <- new.env(parent = globalenv())
  wasserstein_file <- file.path(package_directory, "R", "wasserstein_intrinsic_rigorous_final.R")
  load_function(wasserstein_file, "latex_row", wasserstein_environment)
  load_function(wasserstein_file, "write_operating_table", wasserstein_environment)
  wasserstein_environment$TABDIR <- temporary
  wasserstein <- fixture
  wasserstein$n_eval_per_group <- 24L
  wasserstein$N_train_per_group <- 96L
  wasserstein_environment$write_operating_table(wasserstein)
  assert_report(file.path(temporary, "wasserstein_operating_characteristics_table.tex"))

  spd_environment <- new.env(parent = globalenv())
  spd_file <- file.path(package_directory, "R", "spd_log_cholesky_intrinsic_rigorous_final.R")
  load_function(spd_file, "write_spd_operating_table", spd_environment)
  spd_environment$TABDIR <- temporary
  spd <- fixture
  spd$n_per_group <- 24L
  spd$n_train_per_group_test2 <- 96L
  utils::write.csv(spd, file.path(temporary, "empirical_size_and_power.csv"), row.names = FALSE)
  spd_environment$write_spd_operating_table()
  assert_report(file.path(temporary, "spd_operating_characteristics_table.tex"))

  composition_environment <- new.env(parent = globalenv())
  composition_file <- file.path(package_directory, "R", "compositional_sphere_intrinsic_rigorous_final.R")
  load_function(composition_file, "latex_backslash", composition_environment)
  load_function(composition_file, "extract_one_row", composition_environment)
  load_function(composition_file, "write_compositional_operating_table", composition_environment)
  composition_environment$TABDIR <- temporary
  composition_environment$ANGLE_TEST_LABEL <- "angle-based"
  composition_environment$REUSE_TRAINING_BANKS <- FALSE
  composition <- fixture
  composition$n_per_group <- 24L
  composition$n_train_per_group <- 96L
  utils::write.csv(composition, file.path(temporary, "empirical_size_and_power.csv"), row.names = FALSE)
  composition_environment$write_compositional_operating_table()
  assert_report(file.path(temporary, "compositional_operating_characteristics_table.tex"))
})

cat("PASS: operating-characteristics renderers expose truth status and 95% Wilson intervals.\n")
