# End-to-end smoke runner for one of the three simulation scripts.
# It creates a temporary copy with SMOKE mode selected, leaving the publication
# script and all existing result directories unchanged.
arguments <- commandArgs(trailingOnly=TRUE)
if (length(arguments)!=1L) stop("Supply exactly one simulation-script path.")
source_path <- normalizePath(arguments[1L],mustWork=TRUE)
source_directory <- dirname(source_path)
script_name <- basename(source_path)
sentinel_directory <- switch(script_name,
  wasserstein_intrinsic_rigorous_final.R="wasserstein_theorem_aligned_smoke_output",
  spd_log_cholesky_intrinsic_rigorous_final.R="spd_log_cholesky_positive_control_smoke_output",
  compositional_sphere_intrinsic_rigorous_final.R="compositional_sphere_positive_control_smoke_output",
  stop("Unknown simulation script."))

temporary_directory <- tempfile("simulation-smoke-")
dir.create(temporary_directory)
on.exit(unlink(temporary_directory,recursive=TRUE,force=TRUE),add=TRUE)
file.copy(file.path(source_directory,"intrinsic_limit_critical_values.R"),
          temporary_directory,overwrite=TRUE)
file.copy(file.path(source_directory,"literature_comparators.R"),
          temporary_directory,overwrite=TRUE)
file.copy(file.path(source_directory,"simulation_design_helpers.R"),
          temporary_directory,overwrite=TRUE)

temporary_script <- file.path(temporary_directory,script_name)
file.copy(source_path, temporary_script, overwrite = TRUE)

old_directory <- setwd(temporary_directory)
on.exit(setwd(old_directory),add=TRUE)
output <- system2(file.path(R.home("bin"),"Rscript"),
                  shQuote(temporary_script),
                  env = c("DTI_SIM_MODE=smoke", "SIM_CORES=1",
                          "COMPETITOR_PERMUTATIONS=19",
                          "OMP_NUM_THREADS=1", "OPENBLAS_NUM_THREADS=1",
                          "MKL_NUM_THREADS=1"),
                  stdout=TRUE,stderr=TRUE)
status <- attr(output,"status")
if (is.null(status)) status <- 0L
if (status!=0L) {
  writeLines(tail(output,100L)); stop("Smoke execution failed with status ",status)
}
sentinel <- file.path(temporary_directory,sentinel_directory,"RUN_COMPLETED")
if (!file.exists(sentinel)) {
  writeLines(tail(output,100L)); stop("The completion sentinel was not written.")
}
cat("PASS:",script_name,"completed an isolated end-to-end smoke run.\n")
