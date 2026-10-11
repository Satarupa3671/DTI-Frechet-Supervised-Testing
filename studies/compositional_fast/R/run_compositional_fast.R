#!/usr/bin/env Rscript
# Compositional-only entry point: uses the intrinsic square-root-sphere geometry.
# The shared runner supplies deterministic task seeds, independent nuisance
# training, 40 persistent SLURM workers, checkpoints, summaries and figures.
argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (!length(argument)) {
  stop("Run with Rscript --vanilla R/run_compositional_fast.R.")
}
root <- dirname(dirname(normalizePath(sub("^--file=", "", argument[1L]),
                                     mustWork = TRUE)))
source(file.path(root, "R", "run_test12_sensitivity.R"))
t12_main(root, geometry_override = "composition")
