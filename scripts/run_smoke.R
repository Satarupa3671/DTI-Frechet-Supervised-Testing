# Run each simulation script in a temporary directory with its built-in smoke
# configuration, then retain the generated results in a new rerun directory.
# The publication scripts themselves are not edited and remain in FULL mode.

arguments <- commandArgs(trailingOnly = TRUE)
names <- c("wasserstein", "spd", "compositional")
if (length(arguments) > 0L) {
  if (any(!arguments %in% names)) {
    stop("Choose any of: ", paste(names, collapse = ", "))
  }
  names <- unique(arguments)
}

script_argument <- grep("^--file=", commandArgs(trailingOnly = FALSE),
                        value = TRUE)
if (length(script_argument) != 1L) {
  stop("Run this file with Rscript.")
}
runner <- normalizePath(sub("^--file=", "", script_argument), mustWork = TRUE)
repository <- dirname(dirname(runner))
simulation_directory <- file.path(repository, "simulations")
run_id <- paste0(format(Sys.time(), "%Y%m%d-%H%M%S"), "-", Sys.getpid())
result_directory <- file.path(repository, "results", "smoke_reruns", run_id)
dir.create(result_directory, recursive = TRUE, showWarnings = FALSE)

scripts <- c(
  wasserstein = "wasserstein_intrinsic_rigorous_final.R",
  spd = "spd_log_cholesky_intrinsic_rigorous_final.R",
  compositional = "compositional_sphere_intrinsic_rigorous_final.R"
)
outputs <- c(
  wasserstein = "wasserstein_theorem_aligned_smoke_output",
  spd = "spd_log_cholesky_positive_control_smoke_output",
  compositional = "compositional_sphere_positive_control_smoke_output"
)

for (name in names) {
  temporary_directory <- tempfile(paste0("dti-", name, "-smoke-"))
  if (!dir.create(temporary_directory)) {
    stop("Could not create temporary directory: ", temporary_directory)
  }
  source_script <- file.path(simulation_directory, scripts[[name]])
  source_helper <- file.path(simulation_directory,
                             "intrinsic_limit_critical_values.R")
  if (!file.exists(source_script) || !file.exists(source_helper)) {
    stop("Missing simulation script or shared helper for ", name)
  }
  on.exit(unlink(temporary_directory, recursive = TRUE), add = TRUE)
  if (!file.copy(source_helper, temporary_directory)) {
    stop("Could not copy shared helper for ", name)
  }

  source_text <- readLines(source_script, warn = FALSE)
  full_line <- 'FULL_SIM = "1"'
  smoke_line <- 'SMOKE_SIM = "0"'
  if (sum(grepl(full_line, source_text, fixed = TRUE)) != 1L ||
      sum(grepl(smoke_line, source_text, fixed = TRUE)) != 1L) {
    stop("Expected exactly one publication-mode setting in ", source_script)
  }
  source_text <- sub(full_line, 'FULL_SIM = "0"', source_text,
                     fixed = TRUE)
  source_text <- sub(smoke_line, 'SMOKE_SIM = "1"', source_text,
                     fixed = TRUE)
  temporary_script <- file.path(temporary_directory, scripts[[name]])
  writeLines(source_text, temporary_script, useBytes = TRUE)

  log_file <- file.path(result_directory, paste0(name, "_smoke_run.log"))
  message("Running ", name, " smoke simulation; log: ", log_file)
  previous_directory <- setwd(temporary_directory)
  status <- tryCatch(
    system2(file.path(R.home("bin"), "Rscript"),
            args = c("--vanilla", shQuote(temporary_script)),
            stdout = log_file, stderr = log_file,
            env = "SIM_CORES=1"),
    finally = setwd(previous_directory)
  )
  generated <- file.path(temporary_directory, outputs[[name]])
  if (!identical(status, 0L) ||
      !file.exists(file.path(generated, "RUN_COMPLETED"))) {
    stop(name, " smoke simulation failed; inspect ", log_file)
  }
  destination <- file.path(result_directory, outputs[[name]])
  if (dir.exists(destination)) {
    stop("Destination already exists; move it before rerunning: ", destination)
  }
  if (!file.copy(generated, result_directory, recursive = TRUE)) {
    stop("Could not retain smoke results for ", name)
  }
  if (!file.exists(file.path(destination, "RUN_COMPLETED"))) {
    stop("Smoke results were copied without their completion marker: ", name)
  }
  unlink(temporary_directory, recursive = TRUE)
  message("Saved ", name, " smoke results to ", destination)
}
