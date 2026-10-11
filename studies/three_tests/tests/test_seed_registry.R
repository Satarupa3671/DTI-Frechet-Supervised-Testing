#!/usr/bin/env Rscript

# Collision check for the complete coordinate boundaries and for all 1,000
# replicate values within the largest publication cell.  This test does not
# generate responses.
arguments <- commandArgs(trailingOnly = FALSE)
file_argument <- grep("^--file=", arguments, value = TRUE)
test_directory <- if (length(file_argument)) {
  dirname(normalizePath(sub("^--file=", "", file_argument[1L]),
                        mustWork = TRUE))
} else normalizePath(getwd(), mustWork = TRUE)
package_directory <- normalizePath(file.path(test_directory, ".."),
                                   mustWork = TRUE)
source(file.path(package_directory, "R", "simulation_design_helpers.R"))

boundary_registry <- dti_seed_registry(
  geometries = c("wasserstein", "spd", "composition"),
  stages = c("validity", "pointwise", "profile", "size_power",
             "classification", "confounding", "competitor",
             "null_reference"),
  designs = c("balanced", "imbalanced"),
  n_indices = seq_len(5L),
  scenarios = seq_len(5L),
  replicates = c(1L, 1000L),
  streams = 0:15
)

replicate_registry <- dti_seed_registry(
  geometries = "composition",
  stages = "size_power",
  designs = "balanced",
  n_indices = 5L,
  scenarios = 4L,
  replicates = 2:999,
  streams = 0:15
)
registry_seeds <- c(boundary_registry$seed, replicate_registry$seed)

stopifnot(
  !anyDuplicated(registry_seeds),
  all(registry_seeds > 0L),
  all(registry_seeds <= .Machine$integer.max)
)

# Fixed coordinates reproduce exactly, and changing any one coordinate changes
# the seed.  These assertions protect the mixed-radix ordering from accidental
# edits that still happen to pass a smaller collision grid.
baseline <- dti_simulation_seed("wasserstein", "size_power", "balanced",
                                2L, 3L, 17L, 4L)
stopifnot(
  baseline == dti_simulation_seed("wasserstein", "size_power", "balanced",
                                  2L, 3L, 17L, 4L),
  length(unique(c(
    baseline,
    dti_simulation_seed("spd", "size_power", "balanced", 2L, 3L, 17L, 4L),
    dti_simulation_seed("wasserstein", "profile", "balanced", 2L, 3L, 17L, 4L),
    dti_simulation_seed("wasserstein", "size_power", "imbalanced", 2L, 3L, 17L, 4L),
    dti_simulation_seed("wasserstein", "size_power", "balanced", 3L, 3L, 17L, 4L),
    dti_simulation_seed("wasserstein", "size_power", "balanced", 2L, 4L, 17L, 4L),
    dti_simulation_seed("wasserstein", "size_power", "balanced", 2L, 3L, 18L, 4L),
    dti_simulation_seed("wasserstein", "size_power", "balanced", 2L, 3L, 17L, 5L)
  ))) == 8L
)

interval <- dti_wilson_interval(c(0L, 50L, 1000L), rep(1000L, 3L))
stopifnot(
  all(interval[, "lower"] >= 0),
  all(interval[, "upper"] <= 1),
  interval[1L, "upper"] > 0,
  interval[3L, "lower"] < 1,
  interval[2L, "lower"] < 0.05,
  interval[2L, "upper"] > 0.05
)

cat("PASS: publication-scale seed registry is injective and Wilson intervals are valid.\n")
