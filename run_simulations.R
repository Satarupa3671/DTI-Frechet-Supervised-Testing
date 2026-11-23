#!/usr/bin/env Rscript
# One entry point for the six simulation jobs used in the paper.
# Each statistical driver runs in a separate R process; no method is rewritten.

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 2L || !length(args) || !args[1L] %in% c("smoke", "full")) {
    stop("Usage: Rscript --vanilla run_simulations.R smoke|full [1|2|3|4|5|6|all]")
  }
  mode <- args[1L]
  selection <- if (length(args) == 2L) args[2L] else "all"
  if (!selection %in% c(as.character(1:6), "all")) stop("Choose stage 1-6 or all.")
  stages <- if (selection == "all") 1:6 else as.integer(selection)
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  root <- dirname(normalizePath(sub("^--file=", "", file_arg[1L]), mustWork = TRUE))
  rscript <- file.path(R.home("bin"), "Rscript")
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2 first.")

  # Respect an explicit worker setting; otherwise use the Slurm allocation,
  # or at most two local workers. Each worker uses one BLAS/OpenMP thread.
  allocated <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "0")))
  if (is.na(allocated) || allocated < 0L) stop("Invalid SLURM_CPUS_PER_TASK.")
  physical <- parallel::detectCores(logical = FALSE)
  if (is.na(physical) || physical < 1L) physical <- 1L
  default_workers <- if (allocated > 0L) allocated else min(2L, physical)
  workers <- suppressWarnings(as.numeric(Sys.getenv("SIM_CORES", as.character(default_workers))))
  if (!is.finite(workers) || workers < 1L || workers != floor(workers) || workers > 1024L) {
    stop("SIM_CORES must be an integer between 1 and 1024.")
  }
  if (allocated > 0L && workers > allocated) stop("SIM_CORES exceeds the Slurm allocation.")
  if (.Platform$OS.type == "windows" && workers > 1L) stop("On Windows set SIM_CORES=1.")
  Sys.setenv(SIM_CORES = as.character(workers), OMP_NUM_THREADS = "1",
             OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
             VECLIB_MAXIMUM_THREADS = "1", BLAS_NUM_THREADS = "1", R_NUM_THREADS = "1")
  output <- file.path(root, "results", mode)
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  output <- normalizePath(output, mustWork = TRUE)

  # Environment values supplied by the caller override numerical defaults.
  set_default <- function(name, value) {
    if (!nzchar(Sys.getenv(name, ""))) do.call(Sys.setenv, setNames(list(as.character(value)), name))
  }
  set_default("SIM_TASKS_PER_WORKER", 1L)
  set_default("COMPETITOR_REFERENCE_DRAWS", if (mode == "full") 1200L else 199L)
  set_default("COMPETITOR_PERMUTATIONS", if (mode == "full") 999L else 99L)
  Sys.setenv(DTI_SIM_MODE = mode, T12_MODE = mode,
             DTI_OUTPUT_ROOT = file.path(output, "three_tests"),
             DTI_COMPETITOR_OUTDIR = file.path(output, "three_tests", paste0("competitors_", mode)))
  labels <- c("Wasserstein: three tests and competitors", "SPD: three tests and competitors",
              "Composition: three tests and competitors", "Wasserstein: mean-variance/radial sensitivity",
              "SPD: mean-variance/radial sensitivity", "Composition: fast mean-variance/radial sensitivity")
  geometry <- c("wasserstein", "spd", "composition")
  files <- c("wasserstein_intrinsic_rigorous_final.R", "spd_log_cholesky_intrinsic_rigorous_final.R",
             "compositional_sphere_intrinsic_rigorous_final.R")
  run <- function(relative, arguments = character()) {
    message("Running ", relative, if (length(arguments)) paste0(" ", paste(arguments, collapse = " ")))
    status <- system2(rscript, c("--vanilla", shQuote(file.path(root, relative)), shQuote(arguments)))
    if (status != 0L) stop("Driver failed (exit ", status, "): ", relative)
  }
  for (stage in stages) {
    # Atomic directory creation prevents simultaneous writes to one stage.
    lock <- file.path(output, paste0(".stage_", stage, ".lock"))
    if (!dir.create(lock, showWarnings = FALSE)) {
      stop("Stage already running or stale lock exists: ", lock,
           ". Remove this empty lock only after confirming no job is running.")
    }
    tryCatch({
      message("Stage ", stage, "/6: ", labels[stage], "; mode=", mode, "; workers=", workers)
      if (stage <= 3L) {
        run(file.path("R", files[stage]))
        run("R/run_competitor_benchmarks.R", geometry[stage])
      } else {
        fast <- stage == 6L
        Sys.setenv(T12_OUTPUT_ROOT = file.path(output, "sensitivity"))
        script <- if (fast) "run_compositional_sensitivity.R" else "run_mean_variance_radial.R"
        run(file.path("R", script), geometry[stage - 3L])
      }
      # A driver can return normally after a deliberately partial run.
      # Require its completion marker before declaring a stage finished.
      if (stage <= 3L) {
        object_names <- c("wasserstein_theorem_aligned", "spd_log_cholesky_positive_control",
                   "compositional_sphere_positive_control")
        suffix <- if (mode == "full") "_output" else "_smoke_output"
        markers <- c(file.path(output, "three_tests", paste0(object_names[stage], suffix),
                               "RUN_COMPLETED"),
                     file.path(output, "three_tests", paste0("competitors_", mode),
                               geometry[stage], "RUN_COMPLETED"))
        complete <- all(file.exists(markers)) && all(vapply(markers, function(path)
          any(readLines(path, warn = FALSE) == "status=complete"), logical(1L)))
      } else {
        markers <- file.path(output, "sensitivity", geometry[stage - 3L], "COMPLETE.rds")
        complete <- file.exists(markers)
      }
      if (!complete) stop("Stage ", stage, " is incomplete. Resume it with the same settings; ",
                           "remove T12_TASK_LIMIT if it was set. Expected marker(s): ",
                           paste(markers, collapse = ", "))
      message("Finished stage ", stage, ". Results: ", output)
    }, finally = unlink(lock, recursive = TRUE))
  }
}

if (sys.nframe() == 0L) main()
