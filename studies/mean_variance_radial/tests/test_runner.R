# End-to-end serial/parallel reproducibility, checkpoint resume, mismatch
# refusal, and explicit failure handling. Temporary results are not packaged.
source("R/test12_methods.R")
source("R/test12_generators.R")
source("R/run_test12_sensitivity.R")
package_root <- normalizePath(getwd())
runner <- file.path(package_root, "R", "run_test12_sensitivity.R")
rscript <- file.path(R.home("bin"), "Rscript")
serial <- tempfile("t12-serial-")
parallel <- tempfile("t12-parallel-")
dir.create(serial); dir.create(parallel)
run <- function(output, workers, reps = 2L) {
  log <- tempfile("t12-test-log-", fileext = ".txt")
  status <- system2(rscript, c("--vanilla", shQuote(runner), "all"),
    env = c(paste0("T12_OUTPUT_ROOT=", shQuote(output)), "T12_MODE=smoke",
            paste0("T12_REPS=", reps), paste0("SIM_CORES=", workers),
            "SLURM_CPUS_PER_TASK=0", "T12_BATCH_SIZE=5",
            "OMP_NUM_THREADS=1", "OPENBLAS_NUM_THREADS=1", "MKL_NUM_THREADS=1"),
    stdout = log, stderr = log)
  if (status != 0L && reps == 2L) {
    stop(paste(readLines(log, warn = FALSE), collapse = "\n"))
  }
  list(status = status, log = log)
}
stopifnot(run(serial, 1)$status == 0L, run(parallel, 2)$status == 0L)
for (g in c("wasserstein", "spd", "composition")) {
  first <- read.csv(file.path(serial, g, "paired_raw_results.csv"))
  second <- read.csv(file.path(parallel, g, "paired_raw_results.csv"))
  deterministic <- setdiff(names(first), c("method_seconds", "proposed_seconds",
                                           "comparator_seconds"))
  stopifnot(identical(first[deterministic], second[deterministic]),
            nrow(first) == 24L,
            file.exists(file.path(serial, g, "COMPLETE.rds")),
            all(first$score_pairing_verified[first$target == "test2"]))
}
files <- list.files(serial, "^batch_[0-9]+[.]rds$", recursive = TRUE,
                     full.names = TRUE)
before <- tools::md5sum(files)
stopifnot(run(serial, 2)$status == 0L, identical(before, tools::md5sum(files)))
manifest_path <- file.path(serial, "wasserstein", "manifest.rds")
before_manifest <- tools::md5sum(manifest_path)
mismatch <- suppressWarnings(run(serial, 2, reps = 3L))
stopifnot(mismatch$status != 0L,
          identical(before_manifest, tools::md5sum(manifest_path)),
          any(grepl("Resume refused", readLines(mismatch$log, warn = FALSE))))

Sys.setenv(T12_MODE = "smoke", T12_REPS = "2", SIM_CORES = "1",
           SLURM_CPUS_PER_TASK = "0")
cfg <- t12_configuration()
effects <- t12_effects_for_mode(cfg)
task <- t12_task_grid(cfg, effects)[1L, , drop = FALSE]
generator <- t12_generate
t12_generate <- function(...) stop("deliberate validation failure")
failed <- t12_one_task(task, effects, cfg, "wasserstein", NULL)
t12_generate <- generator
stopifnot(identical(failed$ok, FALSE), is.null(failed$rows),
          grepl("deliberate validation failure", failed$error))
message("test_runner.R: serial/parallel equality, resume, mismatch refusal, and failure checks passed.")
