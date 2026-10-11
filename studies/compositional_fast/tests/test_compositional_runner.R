# End-to-end serial/parallel reproducibility, checkpoint resume, mismatch
# refusal, and explicit failure handling. Temporary results are not packaged.
source("R/test12_methods.R")
source("R/test12_generators.R")
source("R/run_test12_sensitivity.R")
package_root <- normalizePath(getwd())
runner <- file.path(package_root, "R", "run_test12_sensitivity.R")
rscript <- file.path(R.home("bin"), "Rscript")
test_backend <- Sys.getenv("T12_RUNNER_TEST_BACKEND", "native")
stopifnot(test_backend %in% c("native", "reference"))
serial <- tempfile("t12-serial-")
parallel <- tempfile("t12-parallel-")
dir.create(serial); dir.create(parallel)
run <- function(output, workers, reps = 2L, task_limit = 0L) {
  log <- tempfile("t12-test-log-", fileext = ".txt")
  status <- system2(rscript, c("--vanilla", shQuote(runner), "composition"),
    env = c(paste0("T12_OUTPUT_ROOT=", shQuote(output)), "T12_MODE=smoke",
            paste0("T12_REPS=", reps), paste0("SIM_CORES=", workers),
            "SLURM_CPUS_PER_TASK=0", "T12_BATCH_SIZE=5",
            paste0("T12_TASK_LIMIT=", task_limit), paste0("T12_FAST_BACKEND=", test_backend),
            "T12_EXPORT_SECONDS=1", "T12_EXPORT_TASKS=1",
            "OMP_NUM_THREADS=1", "OPENBLAS_NUM_THREADS=1", "MKL_NUM_THREADS=1"),
    stdout = log, stderr = log)
  if (status != 0L && reps == 2L) {
    stop(paste(readLines(log, warn = FALSE), collapse = "\n"))
  }
  list(status = status, log = log)
}
stopifnot(run(serial, 1, task_limit = 5L)$status == 0L)
partial <- read.csv(file.path(serial, "composition", "paired_raw_results.csv"))
stopifnot(nrow(partial) == 10L, all(partial$run_status == "PARTIAL"),
          file.exists(file.path(serial, "composition", "PARTIAL.rds")),
          !file.exists(file.path(serial, "composition", "COMPLETE.rds")))
stopifnot(run(serial, 2)$status == 0L, run(parallel, 2)$status == 0L)
for (g in "composition") {
  first <- read.csv(file.path(serial, g, "paired_raw_results.csv"))
  second <- read.csv(file.path(parallel, g, "paired_raw_results.csv"))
  deterministic <- setdiff(names(first), c("method_seconds", "proposed_seconds",
                                           "comparator_seconds"))
  stopifnot(identical(first[deterministic], second[deterministic]),
            nrow(first) == 24L,
            file.exists(file.path(serial, g, "COMPLETE.rds")),
            !file.exists(file.path(serial, g, "PARTIAL.rds")),
            all(first$run_status == "COMPLETE"),
            all(first$score_pairing_verified[first$target == "test2"]))
}
files <- list.files(file.path(serial, "composition", "checkpoints"), "[.]rds$",
                     recursive = TRUE,
                     full.names = TRUE)
before <- tools::md5sum(files)
stopifnot(run(serial, 2)$status == 0L, identical(before, tools::md5sum(files)))
manifest_path <- file.path(serial, "composition", "manifest.rds")
before_manifest <- tools::md5sum(manifest_path)
mismatch <- suppressWarnings(run(serial, 2, reps = 3L))
stopifnot(mismatch$status != 0L,
          identical(before_manifest, tools::md5sum(manifest_path)),
          any(grepl("Resume refused", readLines(mismatch$log, warn = FALSE))))

Sys.setenv(T12_MODE = "smoke", T12_REPS = "2", SIM_CORES = "1",
           SLURM_CPUS_PER_TASK = "0", T12_FAST_BACKEND = test_backend)
cfg <- t12_configuration()
effects <- t12_effects_for_mode(cfg)
task <- t12_task_grid(cfg, effects)[1L, , drop = FALSE]
generator <- t12_generate
t12_generate <- function(...) stop("deliberate validation failure")
failed <- t12_one_task(task, effects, cfg, "composition", NULL)
t12_generate <- generator
stopifnot(identical(failed$ok, FALSE), is.null(failed$rows),
          grepl("deliberate validation failure", failed$error))

# Read-only recovery keeps every available row but uses only a complete,
# outcome-independent replicate prefix for the balanced export.
recovery_source_root <- tempfile("t12-recovery-source-")
recovery_source <- file.path(recovery_source_root, "composition")
dir.create(file.path(recovery_source, "checkpoints", "tasks"), recursive = TRUE)
file.copy(file.path(serial, "composition", "manifest.rds"), recovery_source)
task_files <- list.files(file.path(serial, "composition", "checkpoints", "tasks"),
                         "[.]rds$", full.names = TRUE)
rep1 <- task_files[grepl("r00001[.]rds$", task_files)]
rep2 <- task_files[grepl("r00002[.]rds$", task_files)][1L]
stopifnot(length(rep1) == 6L, length(rep2) == 1L,
          all(file.copy(c(rep1, rep2),
                        file.path(recovery_source, "checkpoints", "tasks"))))
recovery_output <- tempfile("t12-recovery-output-")
exporter <- file.path(package_root, "R", "export_test12_checkpoints.R")
recovery_status <- system2(rscript, c("--vanilla", shQuote(exporter),
  shQuote(recovery_source), shQuote(recovery_output), "--balanced", "--reps=1"))
stopifnot(recovery_status == 0L)
recovered <- file.path(recovery_output, "composition")
all_raw <- read.csv(file.path(recovered,
                              "all_available_PARTIAL_paired_raw_results.csv"))
balanced_raw <- read.csv(file.path(recovered,
                                   "balanced_prefix_paired_raw_results.csv"))
balanced_manifest <- readRDS(file.path(recovered, "balanced_recovery_manifest.rds"))
stopifnot(nrow(all_raw) == 14L, all(all_raw$run_status == "PARTIAL"),
          nrow(balanced_raw) == 12L,
          all(balanced_raw$run_status == "BALANCED_COMPLETE"),
          balanced_manifest$largest_complete_contiguous_prefix == 1L,
          balanced_manifest$exported_balanced_repetitions == 1L)
guard_log <- tempfile("t12-recovery-guard-", fileext = ".txt")
guard_status <- suppressWarnings(system2(rscript, c("--vanilla", shQuote(exporter),
  shQuote(recovery_source), shQuote(recovery_source_root), "--balanced"),
  stdout = guard_log, stderr = guard_log))
stopifnot(guard_status != 0L,
          !file.exists(file.path(recovery_source,
                                 "all_available_PARTIAL_paired_raw_results.csv")))
message("test_compositional_runner.R: serial/parallel identity, partial resume labels, strict resume, failure, and balanced recovery checks passed.")
