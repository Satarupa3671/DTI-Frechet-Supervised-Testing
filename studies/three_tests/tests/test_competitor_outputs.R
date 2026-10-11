#!/usr/bin/env Rscript

arguments <- commandArgs(trailingOnly = FALSE)
file_argument <- grep("^--file=", arguments, value = TRUE)
test_directory <- if (length(file_argument)) {
  dirname(normalizePath(sub("^--file=", "", file_argument[1L]), mustWork = TRUE))
} else normalizePath(getwd(), mustWork = TRUE)
package_directory <- normalizePath(file.path(test_directory, ".."), mustWork = TRUE)
output_root <- Sys.getenv("DTI_OUTPUT_ROOT", file.path(package_directory, "results"))

directories <- c(
  wasserstein = "wasserstein_theorem_aligned_smoke_output",
  spd = "spd_log_cholesky_positive_control_smoke_output",
  compositional = "compositional_sphere_positive_control_smoke_output"
)

core_scripts <- c(
  wasserstein = "wasserstein_intrinsic_rigorous_final.R",
  spd = "spd_log_cholesky_intrinsic_rigorous_final.R",
  compositional = "compositional_sphere_intrinsic_rigorous_final.R"
)
helper_fields <- c(
  limiting_law_helper_md5 = "intrinsic_limit_critical_values.R",
  comparison_helper_md5 = "literature_comparators.R",
  simulation_design_helper_md5 = "simulation_design_helpers.R"
)

for (geometry in names(directories)) {
  table_directory <- file.path(output_root, directories[[geometry]], "tables")
  core_required <- file.path(table_directory, c(
    "empirical_size_and_power.csv",
    "residual_cvm_comparator_summary.csv"
  ))
  comparison_directory <- file.path(
    output_root, "competitors_smoke",
    if (geometry == "compositional") "composition" else geometry
  )
  comparison_required <- file.path(comparison_directory, c(
    "competitor_summary.csv",
    "empirical_size_and_power_with_competitors.csv"
  ))
  required <- c(core_required, comparison_required)
  missing <- required[!file.exists(required)]
  if (length(missing)) {
    stop(geometry, " smoke output is missing: ", paste(missing, collapse = ", "))
  }
  for (path in required) {
    value <- read.csv(path, stringsAsFactors = FALSE)
    if (!nrow(value)) stop("Empty output: ", path)
    probability_columns <- intersect(
      c("p_value", "rejection_probability", "mc_se"), names(value)
    )
    for (column in probability_columns) {
      if (any(!is.finite(value[[column]]))) {
        stop("Non-finite ", column, " in ", path)
      }
    }
  }

  run_directory <- file.path(output_root, directories[[geometry]])
  manifest_path <- file.path(run_directory, "run_manifest.csv")
  completion_path <- file.path(run_directory, "RUN_COMPLETED")
  if (!file.exists(manifest_path) || !file.exists(completion_path)) {
    stop("Missing core manifest or completion marker in ", run_directory)
  }
  completion <- readLines(completion_path, warn = FALSE)
  if (!any(completion == "status=complete")) {
    stop("Core output is not marked complete: ", run_directory)
  }
  manifest <- read.csv(manifest_path, stringsAsFactors = FALSE)
  manifest_value <- function(field) {
    value <- manifest$value[manifest$field == field]
    if (length(value) != 1L) stop("Missing or duplicate manifest field: ", field)
    as.character(value)
  }
  expected_script_hash <- unname(tools::md5sum(file.path(
    package_directory, "R", core_scripts[[geometry]]
  )))
  if (!identical(manifest_value("script_md5"), expected_script_hash)) {
    stop("Stale core script hash in ", manifest_path)
  }
  for (field in names(helper_fields)) {
    expected_hash <- unname(tools::md5sum(file.path(
      package_directory, "R", helper_fields[[field]]
    )))
    if (!identical(manifest_value(field), expected_hash)) {
      stop("Stale ", field, " in ", manifest_path)
    }
  }
}

# Comparator completion is code- and configuration-sensitive.  Validate every
# geometry against the configuration stored in its own current manifest.
source(file.path(package_directory, "R", "run_competitor_benchmarks.R"))
comparison_root <- file.path(output_root, "competitors_smoke")
for (geometry in c("wasserstein", "spd", "composition")) {
  manifest_path <- file.path(
    comparison_root, geometry, "benchmark_manifest.rds"
  )
  if (!file.exists(manifest_path)) {
    stop("Missing comparator manifest: ", manifest_path)
  }
  cfg <- readRDS(manifest_path)$configuration
  if (!dti_geometry_completion_valid(geometry, comparison_root, cfg)) {
    stop("Stale or incomplete comparator smoke output for ", geometry)
  }
}

cat("All smoke-output completeness checks passed.\n")
