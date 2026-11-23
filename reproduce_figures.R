#!/usr/bin/env Rscript
# Collect completed studies and reproduce all paper figures/tables in one file.
# The following sections retain the original reporting and display routines.


# ======================================================================
# Completed-result collection and uncertainty summaries
# ======================================================================
#!/usr/bin/env Rscript

# Deterministic reporting for completed simulation outputs.  This file reads
# existing results only: it contains no simulation, resampling, or random-number
# generation.  Base R performs data validation and aggregation; ggplot2 is used
# only for publication graphics.

report_abort <- function(...) stop(sprintf(...), call. = FALSE)

trim_character <- function(x) trimws(as.character(x))

parse_registry_logical <- function(x, field = "include_primary") {
  z <- tolower(trim_character(x))
  out <- rep(NA, length(z))
  out[z %in% c("true", "t", "1", "yes", "y")] <- TRUE
  out[z %in% c("false", "f", "0", "no", "n")] <- FALSE
  if (anyNA(out)) report_abort("Registry column '%s' contains an invalid logical value.", field)
  out
}

assert_columns <- function(x, required, label) {
  missing <- setdiff(required, names(x))
  if (length(missing)) {
    report_abort("%s is missing required column(s): %s", label, paste(missing, collapse = ", "))
  }
  invisible(TRUE)
}

is_absolute_path <- function(path) grepl("^(/|[A-Za-z]:[/\\\\])", path)

safe_source_path <- function(bundle_root, relative_path) {
  relative_path <- trim_character(relative_path)
  if (!nzchar(relative_path) || is_absolute_path(relative_path)) {
    report_abort("Registry paths must be nonempty and relative to bundle_root: '%s'.", relative_path)
  }
  components <- strsplit(gsub("\\\\", "/", relative_path), "/", fixed = FALSE)[[1L]]
  if (any(components %in% c("..", ""))) {
    report_abort("Unsafe registry path: '%s'.", relative_path)
  }
  root <- normalizePath(bundle_root, mustWork = TRUE)
  candidate <- file.path(root, relative_path)
  if (!file.exists(candidate)) report_abort("Registered source does not exist: %s", candidate)
  resolved <- normalizePath(candidate, mustWork = TRUE)
  prefix <- paste0(root, .Platform$file.sep)
  if (!identical(resolved, root) && !startsWith(resolved, prefix)) {
    report_abort("Registered source resolves outside bundle_root: %s", relative_path)
  }
  resolved
}

new_report_state <- function(strict, bundle_root = NULL) {
  e <- new.env(parent = emptyenv())
  e$strict <- isTRUE(strict)
  e$bundle_root <- bundle_root
  e$findings <- data.frame(
    severity = character(), check_id = character(), source_id = character(),
    message = character(), stringsAsFactors = FALSE
  )
  e$inventory <- data.frame(
    source_id = character(), study_id = character(), geometry = character(), kind = character(),
    registered_path = character(), file = character(), md5 = character(), bytes = numeric(),
    row_count = integer(), column_count = integer(), stringsAsFactors = FALSE
  )
  e
}

add_finding <- function(state, severity, check_id, source_id, message) {
  state$findings <- rbind(state$findings, data.frame(
    severity = severity, check_id = check_id, source_id = source_id,
    message = message, stringsAsFactors = FALSE
  ))
  invisible(FALSE)
}

check_condition <- function(state, condition, check_id, source_id, message,
                            severity = "error") {
  if (!isTRUE(condition)) add_finding(state, severity, check_id, source_id, message)
  invisible(isTRUE(condition))
}

record_file <- function(state, row, path, data = NULL) {
  full <- normalizePath(path, mustWork = TRUE)
  recorded_file <- full
  if (!is.null(state$bundle_root)) {
    root <- normalizePath(state$bundle_root, mustWork = TRUE)
    prefix <- paste0(root, .Platform$file.sep)
    if (startsWith(full, prefix)) recorded_file <- substring(full, nchar(prefix) + 1L)
  }
  already <- state$inventory$source_id == row$source_id & state$inventory$file == recorded_file
  if (any(already)) return(invisible(full))
  size <- unname(file.info(full)$size)
  nr <- nc <- NA_integer_
  if (!is.null(data)) {
    nr <- nrow(data)
    nc <- ncol(data)
  } else if (grepl("\\.csv$", full, ignore.case = TRUE)) {
    nr <- max(0L, length(readLines(full, warn = FALSE)) - 1L)
  }
  state$inventory <- rbind(state$inventory, data.frame(
    source_id = row$source_id, study_id = row$study_id, geometry = row$geometry,
    kind = row$kind, registered_path = row$path, file = recorded_file,
    md5 = unname(tools::md5sum(full)), bytes = size, row_count = nr,
    column_count = nc, stringsAsFactors = FALSE
  ))
  invisible(full)
}

read_tracked_csv <- function(state, row, path, ...) {
  if (!file.exists(path)) report_abort("Missing required input for source '%s': %s", row$source_id, path)
  x <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE, ...)
  record_file(state, row, path, x)
  x
}

coerce_reject <- function(x, label) {
  if (is.logical(x)) return(x)
  z <- tolower(trim_character(x))
  out <- rep(NA, length(z))
  out[z %in% c("true", "t", "1", "yes")] <- TRUE
  out[z %in% c("false", "f", "0", "no")] <- FALSE
  out[is.na(x) | z == ""] <- NA
  if (any(is.na(out) & !is.na(x) & z != "")) report_abort("Invalid rejection indicator in %s.", label)
  out
}

standard_test <- function(x) {
  z <- tolower(trim_character(x))
  out <- trim_character(x)
  out[z %in% c("mean/variance", "mean-variance", "mean–variance", "proposed_test1")] <- "Mean–variance"
  out[z %in% c("residual", "radial", "proposed_test2")] <- "Radial"
  out[z %in% c("angle-based", "angular")] <- "Angular"
  out[z %in% c("residual cvm permutation", "same-score cvm", "residual_cvm")] <- "Same-score CvM"
  out[z %in% c("unadjusted energy")] <- "Unadjusted energy"
  out
}

standard_method <- function(method, method_label = NULL) {
  base <- if (is.null(method_label)) trim_character(method) else trim_character(method_label)
  z <- tolower(trim_character(method))
  base[z %in% c("proposed_test1", "mean/variance", "mean-variance", "mean–variance")] <- "Mean–variance"
  base[z %in% c("proposed_test2", "residual", "radial")] <- "Radial"
  base[z %in% c("angle-based", "angular")] <- "Angular"
  base[z %in% c("residual_cvm", "residual cvm permutation")] <- "Same-score CvM"
  base[z %in% c("adjusted_dbrda", "covariate-adjusted dbrda")] <- "Adjusted dbRDA"
  base[z %in% c("frechet anova", "fréchet anova")] <- "Fréchet ANOVA"
  base
}

standard_scenario <- function(x) {
  z <- trim_character(x)
  z[z == "mean_risk"] <- "Mean-risk"
  z[z == "directional"] <- "Directional"
  z[z == "radial"] <- "Radial"
  z[z == "null"] <- "Null"
  z
}

# Reproduce the documented mixed-radix data-stream registry without sourcing or
# executing a simulation program.  Stream zero is the shared DGM stream.
expected_data_seed <- function(geometry, design, n_eval_per_group, scenario, replicate) {
  g <- match(geometry, c("wasserstein", "spd", "composition"))
  stage <- ifelse(design == "balanced", 4L, 6L) # size_power, confounding
  d <- match(design, c("balanced", "imbalanced"))
  n_index <- ifelse(design == "imbalanced", 1L,
                    match(as.integer(n_eval_per_group), c(50L, 100L, 200L, 300L, 400L)))
  s <- match(as.character(scenario), c("null", "mean_risk", "radial", "directional"))
  if (anyNA(cbind(g, d, n_index, s)) || any(replicate < 1L | replicate > 10000L)) {
    report_abort("Invalid coordinate supplied to the mixed-radix seed audit.")
  }
  as.integer(100000000 + ((((((g - 1) * 8 + (stage - 1)) * 2 + (d - 1)) * 8 +
    (n_index - 1)) * 5 + (s - 1)) * 10000 + (as.integer(replicate) - 1)) * 16)
}

split_indices <- function(data, group_cols) {
  if (!nrow(data)) return(list())
  key_parts <- lapply(data[group_cols], function(z) {
    z <- as.character(z)
    z[is.na(z)] <- "<NA>"
    z
  })
  key <- do.call(paste, c(key_parts, sep = "\034"))
  split(seq_len(nrow(data)), key, drop = TRUE)
}

wilson_interval <- function(successes, trials, level = 0.95) {
  if (!is.finite(successes) || !is.finite(trials) || trials <= 0) return(c(NA_real_, NA_real_))
  z <- stats::qnorm(1 - (1 - level) / 2)
  p <- successes / trials
  den <- 1 + z^2 / trials
  center <- (p + z^2 / (2 * trials)) / den
  half <- z * sqrt(p * (1 - p) / trials + z^2 / (4 * trials^2)) / den
  lower <- if (successes == 0) 0 else max(0, center - half)
  upper <- if (successes == trials) 1 else min(1, center + half)
  c(lower, upper)
}

# Summarize rejection probabilities with the valid, method-specific denominator.
# Wilson intervals remain nondegenerate at zero and one; mcse is the binomial
# Monte Carlo standard error for the actual number of applicable replications.
summarize_binary <- function(data, group_cols, reject_col = "reject") {
  groups <- split_indices(data, group_cols)
  rows <- lapply(groups, function(ii) {
    g <- data[ii, , drop = FALSE]
    r <- coerce_reject(g[[reject_col]], reject_col)
    valid <- !is.na(r)
    n_valid <- sum(valid)
    k <- sum(r[valid])
    p <- if (n_valid) k / n_valid else NA_real_
    ci <- wilson_interval(k, n_valid)
    head <- g[1L, group_cols, drop = FALSE]
    cbind(head, data.frame(
      replicate_count = nrow(g), applicable_count = n_valid,
      missing_count = nrow(g) - n_valid, reject_count = k,
      rejection_probability = p,
      mcse = if (n_valid) sqrt(p * (1 - p) / n_valid) else NA_real_,
      ci_lower = ci[1L], ci_upper = ci[2L], stringsAsFactors = FALSE
    ))
  })
  if (!length(rows)) return(data.frame())
  rownames_out <- do.call(rbind, rows)
  rownames(rownames_out) <- NULL
  rownames_out
}

# Classification errors are replicate-level continuous losses.  Their Monte
# Carlo uncertainty is sd(error)/sqrt(R), never a pooled Bernoulli formula.
summarize_classification <- function(data, group_cols) {
  groups <- split_indices(data, group_cols)
  rows <- lapply(groups, function(ii) {
    g <- data[ii, , drop = FALSE]
    v <- g$error[is.finite(g$error)]
    cbind(g[1L, group_cols, drop = FALSE], data.frame(
      replicate_count = length(v), mean_error = mean(v),
      mcse = if (length(v) > 1L) stats::sd(v) / sqrt(length(v)) else NA_real_,
      stringsAsFactors = FALSE
    ))
  })
  out <- do.call(rbind, rows); rownames(out) <- NULL; out
}

# Runtime summaries describe recorded timing scopes only.  They are not speed
# ratios: Test 2 proposed timing includes nuisance fitting whereas the
# same-score CvM comparator timing does not.
summarize_runtime <- function(data) {
  group_cols <- c("source_id", "study_id", "geometry", "target", "method", "method_display",
                  "timing_scope", "n_eval_per_group")
  groups <- split_indices(data, group_cols)
  rows <- lapply(groups, function(ii) {
    g <- data[ii, , drop = FALSE]
    z <- as.numeric(g$method_seconds)
    z <- z[is.finite(z) & z >= 0]
    cbind(g[1L, group_cols, drop = FALSE], data.frame(
      replicate_count = length(z), mean_seconds = if (length(z)) mean(z) else NA_real_,
      median_seconds = if (length(z)) stats::median(z) else NA_real_,
      q25_seconds = if (length(z)) unname(stats::quantile(z, 0.25, names = FALSE)) else NA_real_,
      q75_seconds = if (length(z)) unname(stats::quantile(z, 0.75, names = FALSE)) else NA_real_,
      sd_seconds = if (length(z) > 1L) stats::sd(z) else NA_real_,
      mcse_mean_seconds = if (length(z) > 1L) stats::sd(z) / sqrt(length(z)) else NA_real_,
      scope_caveat = "Descriptive within-scope timing only; proposed Test 2 includes nuisance fitting while same-score CvM does not. No standalone speed claim.",
      stringsAsFactors = FALSE
    ))
  })
  out <- do.call(rbind, rows); rownames(out) <- NULL; out
}

bind_rows_union <- function(xs) {
  xs <- Filter(function(x) !is.null(x) && nrow(x), xs)
  if (!length(xs)) return(data.frame())
  all_names <- unique(unlist(lapply(xs, names), use.names = FALSE))
  xs <- lapply(xs, function(x) {
    missing <- setdiff(all_names, names(x))
    for (nm in missing) x[[nm]] <- NA
    x[all_names]
  })
  out <- do.call(rbind, xs); rownames(out) <- NULL; out
}

assert_unique <- function(state, data, keys, source_id, check_id) {
  if (!nrow(data)) return(invisible(TRUE))
  key <- do.call(paste, c(lapply(data[keys], function(z) ifelse(is.na(z), "<NA>", as.character(z))), sep = "\034"))
  check_condition(state, !anyDuplicated(key), check_id, source_id,
                  sprintf("Duplicate rows for key: %s", paste(keys, collapse = ", ")))
}

audit_p_values <- function(state, data, source_id, label, alpha = 0.05, require_complete = FALSE) {
  p <- suppressWarnings(as.numeric(data$p_value))
  r <- coerce_reject(data$reject, label)
  valid_p <- !is.na(p) & is.finite(p) & p >= 0 & p <= 1
  check_condition(state, all(is.na(p) | valid_p),
                  "finite_p_values", source_id,
                  sprintf("%s has nonfinite or out-of-range p-values.", label))
  check_condition(state, !any(xor(valid_p, !is.na(r))), "p_reject_missingness", source_id,
                  sprintf("%s has p-values and rejection indicators with inconsistent missingness.", label))
  if (require_complete) {
    check_condition(state, all(valid_p & !is.na(r)), "complete_test_outcomes", source_id,
                    sprintf("%s requires finite p-values and nonmissing rejection indicators for every row.", label))
  }
  mismatch <- (valid_p & !is.na(r)) & ((p <= alpha) != r)
  check_condition(state, !any(mismatch), "reject_p_consistency", source_id,
                  sprintf("%s has rejection indicators inconsistent with p <= %.3g.", label, alpha))
  invisible(TRUE)
}

assert_exact_grid <- function(state, data, expected, keys, source_id, check_id) {
  actual_key <- do.call(paste, c(lapply(data[keys], as.character), sep = "\034"))
  expected_key <- do.call(paste, c(lapply(expected[keys], as.character), sep = "\034"))
  okay <- !anyDuplicated(actual_key) && length(actual_key) == length(expected_key) &&
    setequal(actual_key, expected_key)
  check_condition(state, okay, check_id, source_id,
                  sprintf("Observed rows do not equal the prespecified grid over %s.", paste(keys, collapse = ", ")))
  invisible(okay)
}

validate_registry <- function(bundle_root) {
  # Default inputs are embedded so no separate configuration folder is needed.
  # An optional source_registry.csv in the root can relocate completed results.
  candidates <- c(file.path(bundle_root, "source_registry.csv"),
                  file.path(bundle_root, "config", "source_registry.csv"))
  existing <- candidates[file.exists(candidates)]
  if (length(existing)) {
    registry_path <- existing[1L]
    registry <- utils::read.csv(registry_path, stringsAsFactors = FALSE, check.names = FALSE)
  } else {
    registry_path <- file.path(bundle_root, "reproduce_figures.R")
    registry <- utils::read.csv(text = 'source_id,study_id,geometry,kind,path,include_primary,notes\nfull_wasserstein,three_test_full,wasserstein,full_proposed,results/full/three_tests/wasserstein_theorem_aligned_output,TRUE,Completed Wasserstein three-test study\nfull_spd,three_test_full,spd,full_proposed,results/full/three_tests/spd_log_cholesky_positive_control_output,TRUE,Completed log-Cholesky SPD three-test study\nfull_composition,three_test_full,composition,full_proposed,results/full/three_tests/compositional_sphere_positive_control_output,TRUE,Completed spherical compositional three-test study\nfull_competitors,three_test_full,all,full_competitors,results/full/three_tests/competitors_full/competitor_raw.csv,TRUE,Completed aggregate competitor study\nsensitivity_wasserstein,test12_v1,wasserstein,sensitivity,results/full/sensitivity/wasserstein/paired_raw_results.csv,TRUE,Completed Wasserstein sensitivity\nsensitivity_spd,test12_v1,spd,sensitivity,results/full/sensitivity/spd/paired_raw_results.csv,TRUE,Completed SPD sensitivity\nsensitivity_composition,test12_v2_fast,composition,sensitivity,results/full/sensitivity/composition/paired_raw_results.csv,TRUE,Completed native compositional sensitivity',
                               stringsAsFactors = FALSE, check.names = FALSE)
  }
  needed <- c("source_id", "study_id", "geometry", "kind", "path", "include_primary", "notes")
  assert_columns(registry, needed, "source_registry.csv")
  registry <- registry[needed]
  for (nm in setdiff(needed, "include_primary")) registry[[nm]] <- trim_character(registry[[nm]])
  registry$include_primary <- parse_registry_logical(registry$include_primary)
  if (any(!nzchar(registry$source_id)) || anyDuplicated(registry$source_id)) {
    report_abort("source_id must be nonempty and unique in source_registry.csv.")
  }
  included <- registry[registry$include_primary, , drop = FALSE]
  if (!nrow(included)) report_abort("The registry has no include_primary sources.")
  allowed <- c("full_proposed", "full_competitors", "sensitivity")
  if (any(!included$kind %in% allowed)) {
    report_abort("Unsupported primary registry kind(s): %s", paste(unique(included$kind[!included$kind %in% allowed]), collapse = ", "))
  }
  forbidden <- grepl("(^|[/_])(smoke|demo|partial)([/_.]|$)", tolower(included$path))
  if (any(forbidden)) report_abort("Primary registry includes smoke/demo/partial output: %s", paste(included$source_id[forbidden], collapse = ", "))
  resolved <- vapply(included$path, function(p) safe_source_path(bundle_root, p), character(1L))
  if (anyDuplicated(resolved)) report_abort("Primary registry points to duplicate source paths.")
  included$resolved_path <- resolved
  attr(included, "registry_path") <- registry_path
  included
}

validate_output_dir <- function(bundle_root, output_dir, registered_sources) {
  candidate <- normalizePath(output_dir, mustWork = FALSE)
  root <- normalizePath(bundle_root, mustWork = TRUE)
  # Protect both the earlier collection layout and this code-only layout.
  # Optional directories need not exist before any full simulation has run.
  protected <- c(file.path(root, c("three_tests", "sensitivity", "composition", "reporting", "smoke_outputs",
                                  "packages", "studies", "examples", "config",
                                   "R", "scripts", "tests", "docs")), registered_sources)
  overlaps <- vapply(protected, function(p) {
    p <- normalizePath(p, mustWork = FALSE)
    identical(candidate, p) || startsWith(candidate, paste0(p, .Platform$file.sep)) ||
      startsWith(p, paste0(candidate, .Platform$file.sep))
  }, logical(1L))
  if (identical(candidate, root) || any(overlaps)) {
    report_abort("Unsafe output directory overlaps the bundle or a registered/protected input: %s", candidate)
  }
  candidate
}

truth_lookup <- function(summary, source_id) {
  assert_columns(summary, c("scenario", "test", "truth_status"), paste0(source_id, " empirical summary"))
  out <- unique(summary[c("scenario", "test", "truth_status")])
  key <- paste(out$scenario, out$test, sep = "\034")
  if (anyDuplicated(key)) report_abort("Source '%s' has conflicting method-specific truth statuses.", source_id)
  out
}

verify_repeated_residual <- function(state, raw, row) {
  cols <- c("residual_cvm_statistic", "residual_cvm_p_value", "residual_cvm_reject")
  assert_columns(raw, c("scenario", "n_eval_per_group", "replicate", "test", cols), paste0(row$source_id, " size_power_raw"))
  groups <- split_indices(raw, c("scenario", "n_eval_per_group", "replicate"))
  okay <- vapply(groups, function(ii) {
    g <- raw[ii, , drop = FALSE]
    if (length(unique(standard_test(g$test))) != 3L) return(FALSE)
    all(vapply(cols, function(nm) length(unique(ifelse(is.na(g[[nm]]), "<NA>", as.character(g[[nm]])))) == 1L, logical(1L)))
  }, logical(1L))
  check_condition(state, all(okay), "residual_cvm_repetition", row$source_id,
                  "Residual CvM columns are not exactly repeated across the three proposed-test rows for every replicate; collapse would be unsafe.")
  invisible(all(okay))
}

collapse_profiles <- function(state, profile, row) {
  profile$test <- standard_test(profile$test)
  if (!"scope" %in% names(profile)) profile$scope <- ifelse(profile$test == "Radial", "global", "predictor-specific")
  radial <- profile[profile$test == "Radial", , drop = FALSE]
  other <- profile[profile$test != "Radial", , drop = FALSE]
  if (nrow(radial)) {
    groups <- split_indices(radial, c("scenario", "test"))
    collapsed <- lapply(groups, function(ii) {
      g <- radial[ii, , drop = FALSE]
      vals <- c("q25", "median", "q75")
      constant <- all(vapply(vals, function(v) length(unique(g[[v]])) == 1L, logical(1L)))
      check_condition(state, constant, "global_profile_repetition", row$source_id,
                      "A radial profile repeated over predictor x is not constant and cannot be collapsed to one global display.")
      g <- g[1L, , drop = FALSE]
      g$x <- NA_real_
      g$scope <- "global residual law; IQR across replicates (not a confidence interval)"
      g
    })
    radial <- do.call(rbind, collapsed)
  }
  out <- rbind(other, radial)
  out$source_id <- row$source_id; out$study_id <- row$study_id; out$geometry <- row$geometry
  out$scenario <- standard_scenario(out$scenario)
  out[c("source_id", "study_id", "geometry", setdiff(names(out), c("source_id", "study_id", "geometry")))]
}

collect_diagnostics <- function(state, row, directory) {
  table_dir <- file.path(directory, "tables")
  if (!dir.exists(table_dir)) return(data.frame())
  files <- list.files(table_dir, pattern = "\\.csv$", full.names = TRUE)
  keep <- grepl("check|diagnostic|rejection_evidence|training_evaluation|validity|moment|mixture|null_overlay", basename(files), ignore.case = TRUE)
  files <- files[keep]
  xs <- lapply(files, function(f) {
    x <- read_tracked_csv(state, row, f)
    x$source_table <- basename(f)
    x$source_id <- row$source_id; x$study_id <- row$study_id; x$geometry <- row$geometry
    x[c("source_id", "study_id", "geometry", "source_table", setdiff(names(x), c("source_id", "study_id", "geometry", "source_table")))]
  })
  bind_rows_union(xs)
}

# Read one completed proposed-method study and normalize its three inferential
# tests, same-score residual comparator, profiles, and ancillary diagnostics.
collect_full_proposed <- function(state, row) {
  directory <- row$resolved_path
  sentinel <- file.path(directory, "RUN_COMPLETED")
  check_condition(state, file.exists(sentinel), "completion_sentinel", row$source_id,
                  "RUN_COMPLETED is missing from a registered full proposed-method output.")
  if (file.exists(sentinel)) record_file(state, row, sentinel)
  manifest_path <- file.path(directory, "run_manifest.csv")
  manifest <- read_tracked_csv(state, row, manifest_path)
  assert_columns(manifest, c("field", "value"), paste0(row$source_id, " run_manifest"))
  run_mode <- manifest$value[manifest$field == "run_mode"]
  check_condition(state, length(run_mode) == 1L && run_mode == "full", "full_run_mode", row$source_id,
                  "Registered full proposed-method source does not declare run_mode=full.")
  raw_path <- file.path(directory, "tables", "size_power_raw.csv")
  raw <- read_tracked_csv(state, row, raw_path)
  assert_columns(raw, c("scenario", "test", "replicate", "n_eval_per_group", "p_value", "reject"), paste0(row$source_id, " size_power_raw"))
  verify_repeated_residual(state, raw, row)
  raw$reject <- coerce_reject(raw$reject, row$source_id)
  audit_p_values(state, raw, row$source_id, "proposed tests", require_complete = TRUE)
  raw$source_id <- row$source_id; raw$study_id <- row$study_id; raw$geometry <- row$geometry
  raw$design <- "balanced"; raw$method <- standard_test(raw$test); raw$test <- raw$method
  raw$scenario_raw <- raw$scenario; raw$scenario <- standard_scenario(raw$scenario)
  summary_source <- read_tracked_csv(state, row, file.path(directory, "tables", "empirical_size_and_power.csv"))
  lookup <- truth_lookup(summary_source, row$source_id)
  lookup$scenario <- standard_scenario(lookup$scenario); lookup$test <- standard_test(lookup$test)
  raw <- merge(raw, lookup, by = c("scenario", "test"), all.x = TRUE, sort = FALSE)
  check_condition(state, !anyNA(raw$truth_status), "truth_status_join", row$source_id,
                  "Some proposed-method rows lack a method-specific truth status.")
  key <- c("study_id", "source_id", "geometry", "design", "scenario", "n_eval_per_group", "replicate", "method")
  assert_unique(state, raw, key, row$source_id, "unique_proposed_replicates")
  expected_full <- expand.grid(
    scenario = c("Null", "Mean-risk", "Radial", "Directional"),
    n_eval_per_group = c(50L, 100L, 200L, 300L, 400L),
    method = c("Mean–variance", "Radial", "Angular"), replicate = seq_len(1000L),
    stringsAsFactors = FALSE
  )
  assert_exact_grid(state, raw, expected_full, c("scenario", "n_eval_per_group", "method", "replicate"),
                    row$source_id, "full_exact_prespecified_grid")
  proposed_summary <- summarize_binary(raw, c("source_id", "study_id", "geometry", "design", "scenario", "test", "method", "truth_status", "n_eval_per_group"))
  proposed_summary$evidence_set <- "proposed"

  cvm <- read_tracked_csv(state, row, file.path(directory, "tables", "residual_cvm_comparator_raw.csv"))
  assert_columns(cvm, c("scenario", "replicate", "n_eval_per_group", "residual_cvm_p_value", "residual_cvm_reject"), paste0(row$source_id, " residual comparator"))
  cvm$p_value <- cvm$residual_cvm_p_value; cvm$reject <- coerce_reject(cvm$residual_cvm_reject, row$source_id)
  audit_p_values(state, cvm, row$source_id, "same-score residual CvM", require_complete = TRUE)
  cvm$source_id <- row$source_id; cvm$study_id <- row$study_id; cvm$geometry <- row$geometry
  cvm$design <- "balanced"; cvm$scenario <- standard_scenario(cvm$scenario)
  cvm$test <- "Radial"; cvm$method <- "Same-score CvM"
  radial_truth <- lookup[lookup$test == "Radial", c("scenario", "truth_status")]
  cvm <- merge(cvm, radial_truth, by = "scenario", all.x = TRUE, sort = FALSE)
  assert_unique(state, cvm, c("study_id", "source_id", "geometry", "design", "scenario", "n_eval_per_group", "replicate", "method"), row$source_id, "unique_residual_comparator")
  expected_cvm <- expand.grid(scenario = c("Null", "Mean-risk", "Radial", "Directional"),
                              n_eval_per_group = c(50L, 100L, 200L, 300L, 400L),
                              method = "Same-score CvM", replicate = seq_len(1000L), stringsAsFactors = FALSE)
  assert_exact_grid(state, cvm, expected_cvm, c("scenario", "n_eval_per_group", "method", "replicate"),
                    row$source_id, "residual_cvm_exact_prespecified_grid")
  repeated_cvm <- raw[raw$method == "Mean–variance",
                      c("scenario", "n_eval_per_group", "replicate", "residual_cvm_statistic", "residual_cvm_p_value", "residual_cvm_reject")]
  companion_cvm <- cvm[c("scenario", "n_eval_per_group", "replicate", "residual_cvm_statistic", "residual_cvm_p_value", "residual_cvm_reject")]
  repeated_cvm <- repeated_cvm[order(repeated_cvm$scenario, repeated_cvm$n_eval_per_group, repeated_cvm$replicate), ]
  companion_cvm <- companion_cvm[order(companion_cvm$scenario, companion_cvm$n_eval_per_group, companion_cvm$replicate), ]
  rownames(repeated_cvm) <- rownames(companion_cvm) <- NULL
  check_condition(state, isTRUE(all.equal(repeated_cvm, companion_cvm, tolerance = 0, check.attributes = FALSE)),
                  "residual_cvm_companion_equality", row$source_id,
                  "Companion residual_cvm_comparator_raw.csv does not exactly equal the deduplicated repeated CvM columns in size_power_raw.csv.")
  cvm_summary <- summarize_binary(cvm, c("source_id", "study_id", "geometry", "design", "scenario", "test", "method", "truth_status", "n_eval_per_group"))
  cvm_summary$evidence_set <- "same-score comparator"

  profiles <- read_tracked_csv(state, row, file.path(directory, "tables", "evidence_profiles.csv"))
  profiles <- collapse_profiles(state, profiles, row)
  class_raw <- read_tracked_csv(state, row, file.path(directory, "tables", "classification_error_raw.csv"))
  assert_columns(class_raw, c("scenario", "classifier", "error", "replicate"), paste0(row$source_id, " classification"))
  class_raw$source_id <- row$source_id; class_raw$study_id <- row$study_id; class_raw$geometry <- row$geometry
  class_raw$scenario <- standard_scenario(class_raw$scenario); class_raw$classifier <- standard_test(class_raw$classifier)
  check_condition(state, all(is.finite(class_raw$error) & class_raw$error >= 0 & class_raw$error <= 1),
                  "classification_finite_unit_interval", row$source_id, "Classification errors must be finite and in [0,1].")
  expected_class <- expand.grid(scenario = c("Mean-risk", "Radial", "Directional"),
                                classifier = c("Mean–variance", "Radial", "Angular"), replicate = seq_len(100L), stringsAsFactors = FALSE)
  assert_exact_grid(state, class_raw, expected_class, c("scenario", "classifier", "replicate"),
                    row$source_id, "classification_exact_grid")
  class_summary <- summarize_classification(class_raw, c("source_id", "study_id", "geometry", "scenario", "classifier", "n_train_per_group", "n_test_per_group"))

  conf <- read_tracked_csv(state, row, file.path(directory, "tables", "confounding_check_raw.csv"))
  assert_columns(conf, c("scenario", "test", "replicate", "p_value", "reject"), paste0(row$source_id, " confounding"))
  conf$reject <- coerce_reject(conf$reject, row$source_id); audit_p_values(state, conf, row$source_id, "confounding checks", require_complete = TRUE)
  conf$source_id <- row$source_id; conf$study_id <- row$study_id; conf$geometry <- row$geometry
  conf$scenario <- standard_scenario(conf$scenario); conf$method <- standard_test(conf$test)
  expected_conf <- expand.grid(scenario = c("Null", "Mean-risk", "Radial", "Directional"),
                               method = c("Mean–variance", "Radial", "Angular", "Unadjusted energy"),
                               replicate = seq_len(1000L), stringsAsFactors = FALSE)
  assert_exact_grid(state, conf, expected_conf, c("scenario", "method", "replicate"),
                    row$source_id, "confounding_exact_grid")
  conf_summary_source <- read_tracked_csv(state, row, file.path(directory, "tables", "confounding_check_summary.csv"))
  c_truth <- unique(conf_summary_source[c("scenario", "test", "truth_status")])
  c_truth$scenario <- standard_scenario(c_truth$scenario); c_truth$method <- standard_test(c_truth$test); c_truth$test <- NULL
  conf <- merge(conf, c_truth, by = c("scenario", "method"), all.x = TRUE, sort = FALSE)
  conf_summary <- summarize_binary(conf, c("source_id", "study_id", "geometry", "scenario", "method", "truth_status"))
  diagnostics <- collect_diagnostics(state, row, directory)
  manifest$value[manifest$field == "output_directory"] <- row$path
  manifest$value[manifest$field == "completion_sentinel"] <- file.path(row$path, "RUN_COMPLETED")
  machine_path <- grepl("^(/blue/|/Users/|[A-Za-z]:[/\\\\])", manifest$value)
  if (any(machine_path)) {
    subdir <- ifelse(grepl("checkpoint", manifest$field[machine_path], ignore.case = TRUE), "checkpoints",
                     ifelse(grepl("file", manifest$field[machine_path], ignore.case = TRUE), "tables", ""))
    manifest$value[machine_path] <- mapply(function(d, b) file.path(row$path, d, b),
                                           subdir, basename(manifest$value[machine_path]), USE.NAMES = FALSE)
  }
  manifest$source_id <- row$source_id; manifest$study_id <- row$study_id; manifest$geometry <- row$geometry
  manifest <- manifest[c("source_id", "study_id", "geometry", "field", "value")]
  figure_files <- list.files(file.path(directory, "figures"), pattern = "\\.(png|pdf)$", full.names = TRUE, ignore.case = TRUE)
  figure_index <- if (length(figure_files)) do.call(rbind, lapply(figure_files, function(f) {
    record_file(state, row, f)
    data.frame(source_id = row$source_id, study_id = row$study_id, geometry = row$geometry,
               figure_file = basename(f), source_path = file.path(row$path, "figures", basename(f)),
               md5 = unname(tools::md5sum(f)), stringsAsFactors = FALSE)
  })) else data.frame()
  list(raw = raw, residual_raw = cvm, operating = rbind(proposed_summary, cvm_summary),
       profiles = profiles, classification = class_summary, confounding = conf_summary,
       diagnostics = diagnostics, manifest = manifest, figure_index = figure_index)
}

# Normalize the single authoritative aggregate competitor CSV.  Design remains
# explicit so the n=300 imbalanced audit cells are never pooled with the full
# balanced grid.
collect_competitors <- function(state, row) {
  path <- row$resolved_path
  x <- read_tracked_csv(state, row, path)
  assert_columns(x, c("geometry", "x_design", "scenario", "n_eval_per_group", "replicate", "method", "truth_status", "p_value", "reject", "applicability"), paste0(row$source_id, " competitor_raw"))
  assert_columns(x, c("data_seed", "paired_with_proposed"), paste0(row$source_id, " competitor pairing metadata"))
  check_condition(state, all(!is.na(x$paired_with_proposed) & x$paired_with_proposed),
                  "competitor_paired_flag", row$source_id, "Every full competitor row must assert paired_with_proposed=TRUE.")
  expected_seed <- expected_data_seed(x$geometry, x$x_design, x$n_eval_per_group, x$scenario, x$replicate)
  check_condition(state, all(as.integer(x$data_seed) == expected_seed), "competitor_data_seed_registry", row$source_id,
                  "Competitor data_seed does not match the documented mixed-radix proposed-data stream.")
  sentinel <- file.path(dirname(path), "RUN_COMPLETED")
  check_condition(state, file.exists(sentinel), "completion_sentinel", row$source_id,
                  "RUN_COMPLETED is missing beside the aggregate competitor CSV.")
  if (file.exists(sentinel)) record_file(state, row, sentinel)
  benchmark_rows <- lapply(c("wasserstein", "spd", "composition"), function(g) {
    f <- file.path(dirname(path), g, "benchmark_manifest.rds")
    check_condition(state, file.exists(f), "competitor_benchmark_manifest", row$source_id,
                    sprintf("Missing benchmark manifest for %s.", g))
    if (!file.exists(f)) return(NULL)
    m <- readRDS(f); record_file(state, row, f)
    data.frame(geometry = g, core_md5 = unname(m$code_md5[["core"]]),
               design_md5 = unname(m$code_md5[["design"]]),
               driver_md5 = unname(m$code_md5[["driver"]]), stringsAsFactors = FALSE)
  })
  benchmark_audit <- do.call(rbind, benchmark_rows)
  x$reject <- coerce_reject(x$reject, row$source_id); audit_p_values(state, x, row$source_id, "full competitors")
  x$source_id <- row$source_id; x$study_id <- row$study_id; x$design <- trim_character(x$x_design)
  x$scenario <- standard_scenario(x$scenario); x$method <- standard_method(x$method)
  x$test <- "Contextual comparator"
  keys <- c("study_id", "source_id", "geometry", "design", "scenario", "n_eval_per_group", "replicate", "method")
  assert_unique(state, x, keys, row$source_id, "unique_competitor_replicates")
  balanced <- expand.grid(geometry = c("wasserstein", "spd", "composition"), design = "balanced",
                          scenario = c("Null", "Mean-risk", "Radial", "Directional"),
                          n_eval_per_group = c(50L, 100L, 200L, 300L, 400L),
                          method = c("Adjusted dbRDA", "Fréchet ANOVA", "Random-feature MMD", "RCIT (published HBE)"),
                          replicate = seq_len(1000L), stringsAsFactors = FALSE)
  imbalanced <- expand.grid(geometry = c("wasserstein", "spd", "composition"), design = "imbalanced",
                            scenario = c("Null", "Mean-risk", "Radial", "Directional"), n_eval_per_group = 300L,
                            method = c("Adjusted dbRDA", "Fréchet ANOVA", "Random-feature MMD", "RCIT (published HBE)"),
                            replicate = seq_len(1000L), stringsAsFactors = FALSE)
  assert_exact_grid(state, x, rbind(balanced, imbalanced),
                    c("geometry", "design", "scenario", "n_eval_per_group", "method", "replicate"),
                    row$source_id, "competitor_exact_prespecified_grid")
  op_groups <- c("source_id", "study_id", "geometry", "design", "scenario", "test", "method", "truth_status", "benchmark_family", "null_hypothesis", "proposed_target", "n_eval_per_group")
  op <- summarize_binary(x, op_groups)
  app <- aggregate(applicability ~ source_id + study_id + geometry + design + scenario + test + method + truth_status + benchmark_family + null_hypothesis + proposed_target + n_eval_per_group,
                   x, function(z) paste(sort(unique(z)), collapse = "; "))
  op <- merge(op, app, by = op_groups, all.x = TRUE, sort = FALSE)
  op$evidence_set <- "competitor"
  combined_path <- file.path(dirname(path), "empirical_size_and_power_with_competitors.csv")
  combined <- read_tracked_csv(state, row, combined_path)
  assert_columns(combined, c("geometry", "x_design", "scenario", "method", "truth_status"), "authoritative combined comparison")
  check_condition(state, nrow(combined) == 576L, "combined_576_cells", row$source_id,
                  "Authoritative combined comparison must contain 576 summary cells.")
  combined_truth <- unique(combined[c("geometry", "x_design", "scenario", "method", "truth_status")])
  names(combined_truth)[names(combined_truth) == "x_design"] <- "design"
  combined_truth$scenario <- standard_scenario(combined_truth$scenario)
  combined_truth$method <- standard_method(combined_truth$method)
  list(raw = x, operating = op, benchmark_audit = benchmark_audit, combined_truth = combined_truth)
}

collect_full_paired_differences <- function(state, proposed_raw, residual_raw, competitor_raw, manifests, benchmark_audit) {
  if (!nrow(proposed_raw) || !nrow(competitor_raw)) return(data.frame())
  script_hash <- manifests[manifests$field == "script_md5", c("geometry", "value")]
  names(script_hash)[2L] <- "script_md5"
  hash_check <- merge(script_hash, benchmark_audit, by = "geometry", all = TRUE)
  check_condition(state, nrow(hash_check) == 3L && all(hash_check$script_md5 == hash_check$core_md5),
                  "full_pairing_core_hash", "full_competitors",
                  "Competitor benchmark core hashes do not match the registered proposed-study scripts.")
  seed_geometries <- c("spd", "composition")
  proposed_seed <- unique(proposed_raw[proposed_raw$geometry %in% seed_geometries,
    c("geometry", "design", "scenario", "n_eval_per_group", "replicate", "data_seed")])
  competitor_seed <- unique(competitor_raw[competitor_raw$geometry %in% seed_geometries & competitor_raw$design == "balanced",
    c("geometry", "design", "scenario", "n_eval_per_group", "replicate", "data_seed")])
  seed_join <- merge(proposed_seed, competitor_seed,
                     by = c("geometry", "design", "scenario", "n_eval_per_group", "replicate"),
                     suffixes = c("_proposed", "_competitor"), all = TRUE)
  check_condition(state, nrow(seed_join) == nrow(proposed_seed) && !anyNA(seed_join) &&
                    all(seed_join$data_seed_proposed == seed_join$data_seed_competitor),
                  "full_pairing_stored_data_seed", "full_competitors",
                  "Stored SPD/composition proposed and competitor data seeds are not exactly equal.")
  p <- proposed_raw[c("geometry", "design", "scenario", "n_eval_per_group", "replicate", "method", "truth_status", "reject")]
  names(p)[names(p) == "method"] <- "proposed_method"
  names(p)[names(p) == "truth_status"] <- "proposed_truth_status"
  names(p)[names(p) == "reject"] <- "proposed_reject"
  c <- competitor_raw[competitor_raw$design == "balanced",
                      c("geometry", "design", "scenario", "n_eval_per_group", "replicate", "method", "truth_status", "reject", "null_hypothesis", "proposed_target")]
  names(c)[names(c) == "method"] <- "competitor_method"
  names(c)[names(c) == "truth_status"] <- "competitor_truth_status"
  names(c)[names(c) == "reject"] <- "competitor_reject"
  keys <- c("geometry", "design", "scenario", "n_eval_per_group", "replicate")
  m <- merge(p, c, by = keys, all = FALSE, sort = FALSE)
  expected_rows <- nrow(p) * 4L
  check_condition(state, nrow(m) == expected_rows, "full_pairing_exact_join", "full_competitors",
                  "Full proposed and competitor rows do not form the expected exact replicate join.")
  m$difference <- as.integer(m$proposed_reject) - as.integer(m$competitor_reject)
  groups <- split_indices(m, c("geometry", "design", "scenario", "n_eval_per_group", "proposed_method", "proposed_truth_status", "competitor_method", "competitor_truth_status", "null_hypothesis", "proposed_target"))
  out <- lapply(groups, function(ii) {
    g <- m[ii, , drop = FALSE]; valid <- !is.na(g$proposed_reject) & !is.na(g$competitor_reject)
    d <- g$difference[valid]
    cbind(g[1L, c("geometry", "design", "scenario", "n_eval_per_group", "proposed_method", "proposed_truth_status", "competitor_method", "competitor_truth_status", "null_hypothesis", "proposed_target"), drop = FALSE],
          data.frame(replicate_count = nrow(g), paired_applicable_count = length(d), paired_missing_count = nrow(g) - length(d),
                     difference_proposed_minus_competitor = if (length(d)) mean(d) else NA_real_,
                     paired_mcse = if (length(d) > 1L) stats::sd(d) / sqrt(length(d)) else NA_real_,
                     proposed_only_reject = sum(d == 1L), competitor_only_reject = sum(d == -1L),
                     pairing_basis = "matching benchmark core MD5 plus exact geometry/design/scenario/size/replicate join",
                     stringsAsFactors = FALSE))
  })
  ans <- do.call(rbind, out); rownames(ans) <- NULL
  radial <- proposed_raw[proposed_raw$method == "Radial",
                         c("geometry", "design", "scenario", "n_eval_per_group", "replicate", "truth_status", "reject")]
  names(radial)[names(radial) == "truth_status"] <- "proposed_truth_status"
  names(radial)[names(radial) == "reject"] <- "proposed_reject"
  cvm <- residual_raw[c("geometry", "design", "scenario", "n_eval_per_group", "replicate", "truth_status", "reject")]
  names(cvm)[names(cvm) == "truth_status"] <- "competitor_truth_status"
  names(cvm)[names(cvm) == "reject"] <- "competitor_reject"
  rc <- merge(radial, cvm, by = c("geometry", "design", "scenario", "n_eval_per_group", "replicate"), all = TRUE, sort = FALSE)
  check_condition(state, nrow(rc) == nrow(radial) && !anyNA(rc$proposed_reject) && !anyNA(rc$competitor_reject),
                  "full_same_score_exact_join", "full_proposed", "Radial and same-score CvM rows do not form a complete exact join.")
  rc$difference <- as.integer(rc$proposed_reject) - as.integer(rc$competitor_reject)
  rc_groups <- split_indices(rc, c("geometry", "design", "scenario", "n_eval_per_group", "proposed_truth_status", "competitor_truth_status"))
  rc_out <- lapply(rc_groups, function(ii) {
    g <- rc[ii, , drop = FALSE]; d <- g$difference
    data.frame(geometry = g$geometry[1L], design = g$design[1L], scenario = g$scenario[1L],
               n_eval_per_group = g$n_eval_per_group[1L], proposed_method = "Radial",
               proposed_truth_status = g$proposed_truth_status[1L], competitor_method = "Same-score CvM",
               competitor_truth_status = g$competitor_truth_status[1L], null_hypothesis = "equal laws of the same fitted metric residual scores",
               proposed_target = "Radial residual-law comparison", replicate_count = nrow(g),
               paired_applicable_count = length(d), paired_missing_count = 0L,
               difference_proposed_minus_competitor = mean(d), paired_mcse = stats::sd(d) / sqrt(length(d)),
               proposed_only_reject = sum(d == 1L), competitor_only_reject = sum(d == -1L),
               pairing_basis = "exact replicate join on verified shared fitted metric residual scores", stringsAsFactors = FALSE)
  })
  bind_rows_union(list(ans, do.call(rbind, rc_out)))
}

pair_sensitivity <- function(state, x, row) {
  results <- list()
  for (target in unique(x$target)) {
    d <- x[x$target == target, , drop = FALSE]
    proposed_code <- if (target == "test1") "proposed_test1" else if (target == "test2") "proposed_test2" else NA_character_
    comparator_code <- if (target == "test1") "adjusted_dbrda" else if (target == "test2") "residual_cvm" else NA_character_
    if (is.na(proposed_code)) {
      add_finding(state, "error", "known_sensitivity_target", row$source_id, paste("Unknown sensitivity target:", target))
      next
    }
    p <- d[d$method == proposed_code, , drop = FALSE]
    c <- d[d$method == comparator_code, , drop = FALSE]
    join <- c("task_id", "geometry", "target", "effect_id", "effect_label", "family", "effect_strength", "n_eval_per_group", "replicate", "evaluation_seed")
    meta <- c("population_truth", "population_estimand", "population_applicability", "population_label", "applicability")
    pp_extra <- c(join, "reject", meta, "method")
    cc_extra <- c(join, "reject", meta, "method")
    if (target == "test2") {
      pp_extra <- c(pp_extra, "score_pairing_md5", "score_pairing_verified")
      cc_extra <- c(cc_extra, "score_pairing_md5", "score_pairing_verified")
    }
    pp <- p[pp_extra]
    m <- merge(pp, c[cc_extra], by = join, suffixes = c("_proposed", "_comparator"), all = TRUE, sort = FALSE)
    complete <- nrow(m) == nrow(p) && nrow(m) == nrow(c) && !anyNA(m$reject_proposed) && !anyNA(m$reject_comparator)
    check_condition(state, complete, "exact_paired_join", row$source_id,
                    sprintf("Sensitivity %s rows do not form an exact one-to-one join on task, effect, size, replicate, and evaluation seed.", target))
    if (target == "test2" && nrow(m)) {
      verified <- !is.na(m$score_pairing_verified_proposed) & m$score_pairing_verified_proposed &
        !is.na(m$score_pairing_verified_comparator) & m$score_pairing_verified_comparator &
        nzchar(m$score_pairing_md5_proposed) &
        m$score_pairing_md5_proposed == m$score_pairing_md5_comparator
      check_condition(state, all(verified), "shared_fitted_scores", row$source_id,
                      "Test 2 paired differences lack verified shared-fitted-score hashes.")
    }
    if (!nrow(m)) next
    m$difference <- as.integer(coerce_reject(m$reject_proposed, "paired proposed")) - as.integer(coerce_reject(m$reject_comparator, "paired comparator"))
    pair_meta <- paste0(meta, "_proposed")
    comp_meta <- paste0(meta, "_comparator")
    group_cols <- c("geometry", "target", "effect_id", "effect_label", "family", "effect_strength", "n_eval_per_group", pair_meta, comp_meta)
    groups <- split_indices(m, group_cols)
    out <- lapply(groups, function(ii) {
      g <- m[ii, , drop = FALSE]; dd <- g$difference
      cbind(g[1L, group_cols, drop = FALSE], data.frame(
        replicate_count = length(dd), difference_proposed_minus_comparator = mean(dd),
        paired_mcse = if (length(dd) > 1L) stats::sd(dd) / sqrt(length(dd)) else NA_real_,
        proposed_only_reject = sum(dd == 1L), comparator_only_reject = sum(dd == -1L),
        concordant_reject = sum(coerce_reject(g$reject_proposed, "paired") & coerce_reject(g$reject_comparator, "paired")),
        concordant_nonreject = sum(!coerce_reject(g$reject_proposed, "paired") & !coerce_reject(g$reject_comparator, "paired")),
        pairing_basis = if (target == "test2") "exact task/evaluation-seed join and verified shared fitted-score MD5" else "exact task/evaluation-seed join on paired proposed-method inputs",
        stringsAsFactors = FALSE
      ))
    })
    out <- do.call(rbind, out); out$source_id <- row$source_id; out$study_id <- row$study_id
    results[[target]] <- out[c("source_id", "study_id", setdiff(names(out), c("source_id", "study_id")))]
  }
  bind_rows_union(results)
}

# Sensitivity studies are separate studies. Counts are checked within source,
# and source/study identifiers stay in every normalized output so the common
# cross-geometry presentation never pools replicate-level results.
collect_sensitivity <- function(state, row) {
  path <- row$resolved_path
  x <- read_tracked_csv(state, row, path)
  needed <- c(
    "geometry", "target", "test_name", "method", "method_label", "p_value",
    "reject", "applicability", "n_eval_per_group", "method_seconds",
    "timing_scope", "score_pairing_md5", "score_pairing_verified",
    "population_truth", "population_estimand", "population_applicability",
    "population_label", "effect_id", "family", "effect_strength", "delta",
    "lambda", "eta", "width_fraction", "is_null", "effect_label", "task_id",
    "n_index", "replicate", "mode", "evaluation_seed"
  )
  assert_columns(x, needed, paste0(row$source_id, " paired_raw_results"))
  sentinel <- file.path(dirname(path), "COMPLETE.rds")
  check_condition(state, file.exists(sentinel), "completion_sentinel", row$source_id,
                  "COMPLETE.rds is missing beside sensitivity paired_raw_results.csv.")
  manifest_path <- file.path(dirname(path), "manifest.rds")
  check_condition(state, file.exists(manifest_path), "sensitivity_manifest", row$source_id,
                  "manifest.rds is missing beside sensitivity results.")
  manifest <- if (file.exists(manifest_path)) readRDS(manifest_path) else NULL
  complete <- if (file.exists(sentinel)) readRDS(sentinel) else NULL
  if (file.exists(sentinel)) record_file(state, row, sentinel)
  if (file.exists(manifest_path)) record_file(state, row, manifest_path)
  if (!is.null(manifest) && !is.null(complete)) {
    check_condition(state, identical(manifest$fingerprint, complete$fingerprint), "sensitivity_fingerprint", row$source_id,
                    "Manifest and COMPLETE fingerprints differ.")
    check_condition(state, identical(as.integer(complete$paired_tasks), as.integer(nrow(manifest$definition$tasks))),
                    "sensitivity_complete_task_count", row$source_id, "COMPLETE paired-task count differs from the manifest task grid.")
    check_condition(state, identical(as.integer(complete$method_rows), as.integer(nrow(x))),
                    "sensitivity_complete_row_count", row$source_id, "COMPLETE method-row count differs from paired_raw_results.csv.")
  }
  x$reject <- coerce_reject(x$reject, row$source_id); audit_p_values(state, x, row$source_id, "sensitivity", require_complete = TRUE)
  check_condition(state, all(x$mode == "full"), "sensitivity_full_mode", row$source_id,
                  "Sensitivity source contains non-full rows.")
  x$source_id <- row$source_id; x$study_id <- row$study_id
  x$test <- standard_test(x$test_name); x$method_display <- standard_method(x$method, x$method_label)
  keys <- c("study_id", "source_id", "geometry", "target", "effect_id", "n_eval_per_group", "replicate", "method")
  assert_unique(state, x, keys, row$source_id, "unique_sensitivity_replicates")
  per_task <- table(x$task_id)
  check_condition(state, length(per_task) > 0L && all(per_task == 2L), "two_methods_per_task", row$source_id,
                  "Sensitivity output must contain exactly the expected two methods per paired task.")
  if (!is.null(manifest)) {
    tasks <- manifest$definition$tasks
    assert_columns(tasks, c("effect_id", "n_index", "replicate", "n_per_group", "task_id"), paste0(row$source_id, " manifest tasks"))
    observed_tasks <- unique(x[c("effect_id", "n_index", "replicate", "n_eval_per_group", "task_id")])
    names(observed_tasks)[names(observed_tasks) == "n_eval_per_group"] <- "n_per_group"
    assert_exact_grid(state, observed_tasks, tasks, c("effect_id", "n_index", "replicate", "n_per_group", "task_id"),
                      row$source_id, "sensitivity_exact_manifest_tasks")
    check_condition(state, length(unique(tasks$effect_id)) == 22L && length(unique(tasks$n_index)) == 5L,
                    "sensitivity_22_by_5_design", row$source_id, "Sensitivity manifest must contain 22 effects and five sample sizes.")
    expected_repetitions <- if (identical(row$geometry, "composition")) 200L else 1000L
    observed_replicates <- sort(unique(as.integer(tasks$replicate)))
    check_condition(
      state,
      identical(observed_replicates, seq_len(expected_repetitions)) &&
        nrow(tasks) == 22L * 5L * expected_repetitions,
      "sensitivity_publication_repetitions", row$source_id,
      sprintf(
        "Full %s sensitivity output must contain replicates 1 through %d in every one of the 22-by-5 design cells.",
        row$geometry, expected_repetitions
      )
    )
    check_condition(state, all(x$geometry == row$geometry) && identical(manifest$definition$geometry, row$geometry),
                    "sensitivity_geometry_identity", row$source_id,
                    "Registry, manifest, and paired-result geometries must agree exactly.")
    effect_cols <- c("effect_id", "target", "family", "effect_strength", "delta", "lambda", "eta", "width_fraction", "is_null", "effect_label")
    observed_effects <- unique(x[effect_cols])
    expected_effects <- manifest$definition$effects[effect_cols]
    expected_effects$target <- paste0("test", expected_effects$target)
    observed_effects <- observed_effects[order(observed_effects$effect_id), ]; expected_effects <- expected_effects[order(expected_effects$effect_id), ]
    rownames(observed_effects) <- rownames(expected_effects) <- NULL
    check_condition(state, isTRUE(all.equal(observed_effects, expected_effects, tolerance = 0, check.attributes = FALSE)),
                    "sensitivity_effect_metadata", row$source_id,
                    "Sensitivity effect metadata differs from manifest$definition$effects.")
  }
  op <- summarize_binary(x, c("source_id", "study_id", "geometry", "target", "test", "method", "method_display", "population_truth", "population_estimand", "population_applicability", "population_label", "applicability", "effect_id", "effect_label", "family", "effect_strength", "is_null", "n_eval_per_group"))
  paired <- pair_sensitivity(state, x, row)
  runtime <- summarize_runtime(x)
  list(raw = x, operating = op, paired = paired, runtime = runtime)
}

atomic_write_csv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(pattern = ".report-", tmpdir = dirname(path), fileext = ".csv")
  utils::write.csv(x, tmp, row.names = FALSE, na = "")
  if (!file.rename(tmp, path)) report_abort("Could not atomically write %s", path)
  invisible(path)
}

atomic_write_lines <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(pattern = ".report-", tmpdir = dirname(path), fileext = ".txt")
  writeLines(x, tmp, useBytes = TRUE)
  if (!file.rename(tmp, path)) report_abort("Could not atomically write %s", path)
  invisible(path)
}

latex_escape <- function(x) {
  x <- ifelse(is.na(x), "", as.character(x))
  map_one <- function(s) {
    chars <- strsplit(s, "", fixed = TRUE)[[1L]]
    repl <- vapply(chars, function(ch) switch(ch,
      "\\" = "\\textbackslash{}", "#" = "\\#", "$" = "\\$", "%" = "\\%",
      "&" = "\\&", "_" = "\\_", "{" = "\\{", "}" = "\\}",
      "~" = "\\textasciitilde{}", "^" = "\\textasciicircum{}", ch), character(1L))
    paste(repl, collapse = "")
  }
  vapply(x, map_one, character(1L), USE.NAMES = FALSE)
}

format_table_value <- function(x) {
  if (is.numeric(x)) return(ifelse(is.na(x), "", formatC(x, digits = 4, format = "fg", flag = "#")))
  if (is.logical(x)) return(ifelse(is.na(x), "", ifelse(x, "TRUE", "FALSE")))
  as.character(x)
}

write_latex_table <- function(x, path, caption, label, longtable = FALSE) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  shown <- as.data.frame(lapply(x, format_table_value), stringsAsFactors = FALSE)
  names(shown) <- names(x)
  shown[] <- lapply(shown, latex_escape)
  align <- paste(vapply(x, function(z) if (is.numeric(z)) "r" else "l", character(1L)), collapse = "")
  if (longtable) {
    lines <- c(sprintf("\\begin{longtable}{%s}", align),
               sprintf("\\caption{%s}\\label{%s}\\\\", latex_escape(caption), label), "\\toprule")
  } else {
    lines <- c("\\begin{table}[t]", "\\centering", sprintf("\\caption{%s}", latex_escape(caption)),
               sprintf("\\label{%s}", label), sprintf("\\begin{tabular}{%s}", align), "\\toprule")
  }
  lines <- c(lines, paste(latex_escape(names(shown)), collapse = " & "), "\\\\", "\\midrule")
  if (nrow(shown)) {
    body <- apply(shown, 1L, function(z) paste0(paste(z, collapse = " & "), " \\\\"))
    lines <- c(lines, body)
  }
  lines <- c(lines, "\\bottomrule", if (longtable) "\\end{longtable}" else c("\\end{tabular}", "\\end{table}"))
  writeLines(lines, path, useBytes = TRUE)
  invisible(path)
}

publication_theme <- function() {
  ggplot2::theme_bw(base_size = 13) +
    ggplot2::theme(legend.position = "bottom", legend.text = ggplot2::element_text(size = 10),
                   legend.title = ggplot2::element_text(size = 11), strip.text = ggplot2::element_text(size = 11),
                   panel.grid.minor = ggplot2::element_blank())
}

publication_pdf_device <- function() {
  if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else grDevices::pdf
}

method_palette <- c(
  "Mean–variance" = "#0072B2", "Radial" = "#D55E00", "Angular" = "#009E73",
  "Same-score CvM" = "#CC79A7", "Adjusted dbRDA" = "#E69F00",
  "Fréchet ANOVA" = "#56B4E9", "Random-feature MMD" = "#000000",
  "RCIT (published HBE)" = "#7A4EAB"
)

save_both <- function(plot, stem, width, height) {
  ggplot2::ggsave(paste0(stem, ".png"), plot, width = width, height = height, dpi = 320, bg = "white")
  ggplot2::ggsave(paste0(stem, ".pdf"), plot, width = width, height = height,
                  device = publication_pdf_device(), bg = "white")
}

method_shapes <- c(
  "Mean–variance" = 16, "Radial" = 17, "Angular" = 15, "Same-score CvM" = 18,
  "Adjusted dbRDA" = 8, "Fréchet ANOVA" = 3, "Random-feature MMD" = 4,
  "RCIT (published HBE)" = 7
)

targeted_wasserstein <- function(op) {
  x <- op[op$geometry == "wasserstein" & op$design == "balanced", , drop = FALSE]
  keep <- (x$scenario == "Null") |
    (x$scenario == "Mean-risk" & x$method %in% c("Mean–variance", "Fréchet ANOVA", "Adjusted dbRDA")) |
    (x$scenario == "Radial" & x$method %in% c("Radial", "Same-score CvM", "RCIT (published HBE)", "Random-feature MMD")) |
    (x$scenario == "Directional" & x$method %in% c("Angular", "RCIT (published HBE)", "Random-feature MMD"))
  x[keep, , drop = FALSE]
}

make_figures <- function(full_op, sens_op, paired, classification, confounding, profiles, figure_dir) {
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
  scenario_levels <- c("Null", "Mean-risk", "Radial", "Directional")
  full_op$scenario <- factor(full_op$scenario, levels = scenario_levels)
  full_op$geometry_display <- factor(full_op$geometry,
    levels = c("wasserstein", "spd", "composition"), labels = c("Wasserstein", "SPD", "Composition"))
  confounding$scenario <- factor(confounding$scenario, levels = scenario_levels)
  confounding$geometry_display <- factor(confounding$geometry,
    levels = c("wasserstein", "spd", "composition"), labels = c("Wasserstein", "SPD", "Composition"))
  classification$scenario <- factor(classification$scenario, levels = scenario_levels)
  classification$geometry_display <- factor(classification$geometry,
    levels = c("wasserstein", "spd", "composition"), labels = c("Wasserstein", "SPD", "Composition"))
  profiles$scenario <- factor(profiles$scenario, levels = scenario_levels)
  proposed_w <- full_op[full_op$geometry == "wasserstein" & full_op$evidence_set == "proposed" & full_op$design == "balanced", , drop = FALSE]
  p1 <- ggplot2::ggplot(proposed_w, ggplot2::aes(n_eval_per_group, rejection_probability, color = method, shape = method)) +
    ggplot2::geom_hline(yintercept = 0.05, linetype = 3, color = "grey40") +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = ci_lower, ymax = ci_upper), width = 6, alpha = 0.45) +
    ggplot2::geom_line(linewidth = 0.85) + ggplot2::geom_point(size = 2.4) +
    ggplot2::facet_wrap(~scenario, nrow = 2) + ggplot2::scale_color_manual(values = method_palette) +
    ggplot2::scale_shape_manual(values = method_shapes) +
    ggplot2::labs(x = "Evaluation observations per group", y = "Rejection probability",
                  color = "Proposed test", shape = "Proposed test") + publication_theme()
  save_both(p1, file.path(figure_dir, "main_wasserstein_three_tests_size_power"), 9, 7)

  tw <- targeted_wasserstein(full_op)
  tw$plot_method <- tw$method
  tw$plot_method[tw$plot_method == "RCIT (published HBE)"] <- "RCIT-HBE"
  tw$plot_method[tw$plot_method == "Random-feature MMD"] <- "RF-MMD"
  compact_palette <- c(method_palette, "RCIT-HBE" = method_palette[["RCIT (published HBE)"]],
                       "RF-MMD" = method_palette[["Random-feature MMD"]])
  compact_shapes <- c(method_shapes, "RCIT-HBE" = method_shapes[["RCIT (published HBE)"]],
                      "RF-MMD" = method_shapes[["Random-feature MMD"]])
  p2 <- ggplot2::ggplot(tw, ggplot2::aes(n_eval_per_group, rejection_probability, color = plot_method,
                                         shape = plot_method, linetype = truth_status)) +
    ggplot2::geom_hline(yintercept = 0.05, linetype = 3, color = "grey40") +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = ci_lower, ymax = ci_upper), width = 6, alpha = 0.35) +
    ggplot2::geom_line(linewidth = 0.8) + ggplot2::geom_point(size = 2.2) +
    ggplot2::facet_wrap(~scenario, nrow = 2) + ggplot2::scale_color_manual(values = compact_palette) +
    ggplot2::scale_shape_manual(values = compact_shapes) +
    ggplot2::labs(x = "Evaluation observations per group", y = "Rejection probability",
                  color = "Method", shape = "Method", linetype = "Method-specific truth",
                  caption = "RCIT-HBE denotes the published finite-feature HBE approximation; RF-MMD denotes random-feature MMD.\nMethods may target different nulls.") + publication_theme() +
    ggplot2::guides(color = ggplot2::guide_legend(nrow = 2, byrow = TRUE),
                    shape = ggplot2::guide_legend(nrow = 2, byrow = TRUE),
                    linetype = ggplot2::guide_legend(nrow = 2, byrow = TRUE)) +
    ggplot2::theme(legend.box = "vertical", legend.key.width = grid::unit(1.1, "cm"),
                   legend.spacing.y = grid::unit(0.05, "cm"))
  save_both(p2, file.path(figure_dir, "main_wasserstein_targeted_competitors"), 10, 9)

  supp <- full_op[full_op$design == "balanced", , drop = FALSE]
  p3 <- ggplot2::ggplot(supp, ggplot2::aes(n_eval_per_group, rejection_probability, color = method, shape = method)) +
    ggplot2::geom_hline(yintercept = 0.05, linetype = 3, color = "grey55") +
    ggplot2::geom_line(linewidth = 0.6) + ggplot2::geom_point(size = 1.6) +
    ggplot2::facet_grid(geometry_display ~ scenario, labeller = ggplot2::label_value) +
    ggplot2::scale_color_manual(values = method_palette) +
    ggplot2::scale_shape_manual(values = method_shapes) +
    ggplot2::labs(x = "Evaluation observations per group", y = "Rejection probability",
                  color = "Method", shape = "Method",
                  caption = "Methods may target different null hypotheses; consult method-specific truth and applicability in the tables.") + publication_theme()
  save_both(p3, file.path(figure_dir, "supplement_all_geometries_all_methods"), 16, 11)

  imbalanced <- full_op[full_op$design == "imbalanced", , drop = FALSE]
  if (nrow(imbalanced)) {
    pi <- ggplot2::ggplot(imbalanced, ggplot2::aes(scenario, rejection_probability, color = method, shape = method)) +
      ggplot2::geom_hline(yintercept = 0.05, linetype = 3, color = "grey45") +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = ci_lower, ymax = ci_upper), width = 0.12, alpha = 0.4,
                             position = ggplot2::position_dodge(width = 0.35)) +
      ggplot2::geom_point(size = 2.1, position = ggplot2::position_dodge(width = 0.35)) +
      ggplot2::facet_wrap(~geometry_display, nrow = 1) +
      ggplot2::scale_color_manual(values = c(method_palette, "Unadjusted energy" = "#999999")) +
      ggplot2::scale_shape_manual(values = c(method_shapes, "Unadjusted energy" = 6)) +
      ggplot2::labs(x = "Scenario", y = "Rejection probability at n=300",
                    color = "Method", shape = "Method",
                    caption = "Imbalanced-design audit; methods retain distinct estimands and method-specific truth statuses in the companion table.") + publication_theme()
    save_both(pi, file.path(figure_dir, "supplement_imbalanced_all_methods"), 14, 5.5)
  }

  null_full <- full_op[full_op$design == "balanced" & full_op$scenario == "Null", , drop = FALSE]
  pnull <- ggplot2::ggplot(null_full, ggplot2::aes(n_eval_per_group, rejection_probability, color = method, shape = method)) +
    ggplot2::geom_hline(yintercept = 0.05, linetype = 3, color = "grey35") +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = ci_lower, ymax = ci_upper), width = 5, alpha = 0.4) +
    ggplot2::geom_line(linewidth = 0.7) + ggplot2::geom_point(size = 2) +
    ggplot2::facet_wrap(~geometry_display, nrow = 1) + ggplot2::scale_color_manual(values = method_palette) +
    ggplot2::scale_shape_manual(values = method_shapes) +
    ggplot2::labs(x = "Evaluation observations per group", y = "Null rejection probability",
                  color = "Method", shape = "Method") + publication_theme()
  save_both(pnull, file.path(figure_dir, "supplement_common_null_calibration"), 15, 5.5)

  if (nrow(sens_op)) {
    sens_op$geometry <- factor(sens_op$geometry, levels = c("wasserstein", "spd", "composition"))
    sens_op$geometry_display <- factor(sens_op$geometry,
      levels = c("wasserstein", "spd", "composition"), labels = c("Wasserstein", "SPD", "Composition"))
    for (target in c("test1", "test2")) {
      d <- sens_op[sens_op$target == target & !sens_op$is_null, , drop = FALSE]
      if (!nrow(d)) next
      if (target == "test2") {
        width <- ifelse(is.na(d$effect_label), "", sub(".*w([0-9.]+).*", "\\1", d$effect_label))
        d$effect_series <- ifelse(grepl("radial_local", d$family), paste0("Local radial (width ", width, ")"), "Broad radial")
      } else d$effect_series <- ifelse(d$family == "location", "Location", "Risk")
      d$geometry_display <- factor(d$geometry, levels = c("wasserstein", "spd", "composition"),
                                   labels = c("Wasserstein", "SPD", "Composition"))
      p <- ggplot2::ggplot(d, ggplot2::aes(effect_strength, rejection_probability, color = method_display,
                                           shape = method_display, linetype = factor(n_eval_per_group),
                                           group = interaction(method_display, n_eval_per_group))) +
        ggplot2::geom_line(linewidth = 0.75) + ggplot2::geom_point(size = 1.9) +
        ggplot2::facet_grid(geometry_display ~ effect_series, scales = "free_x", labeller = ggplot2::label_value) +
        ggplot2::scale_color_manual(values = method_palette) +
        ggplot2::scale_shape_manual(values = method_shapes) +
        ggplot2::labs(x = "Prespecified effect strength", y = "Rejection probability",
                      color = "Method", shape = "Method", linetype = "n per group") + publication_theme()
      nm <- if (target == "test1") "supplement_t12_mean_variance_sensitivity" else "supplement_t12_radial_sensitivity"
      save_both(p, file.path(figure_dir, nm), 15, 9)
    }
    snull <- sens_op[sens_op$is_null, , drop = FALSE]
    psn <- ggplot2::ggplot(snull, ggplot2::aes(n_eval_per_group, rejection_probability, color = method_display, shape = method_display)) +
      ggplot2::geom_hline(yintercept = 0.05, linetype = 3, color = "grey35") +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = ci_lower, ymax = ci_upper), width = 5, alpha = 0.4) +
      ggplot2::geom_line(linewidth = 0.75) + ggplot2::geom_point(size = 2) +
      ggplot2::facet_grid(geometry_display ~ test, labeller = ggplot2::label_value) +
      ggplot2::scale_color_manual(values = method_palette) + ggplot2::scale_shape_manual(values = method_shapes) +
      ggplot2::labs(x = "Evaluation observations per group", y = "Null rejection probability",
                    color = "Method", shape = "Method") + publication_theme()
    save_both(psn, file.path(figure_dir, "supplement_t12_null_calibration"), 13, 8)
  }
  if (nrow(paired)) {
    pd <- paired[!grepl("null", paired$effect_label), , drop = FALSE]
    width <- ifelse(grepl("radial_local", pd$family), sub(".*w([0-9.]+).*", "\\1", pd$effect_label), "")
    pd$effect_series <- ifelse(pd$family == "location", "Location",
      ifelse(pd$family == "risk", "Risk",
        ifelse(pd$family == "radial_broad", "Broad radial",
          paste0("Local radial (width ", width, ")"))))
    pd$target_display <- ifelse(pd$target == "test1", "Mean–variance", "Radial")
    pd$geometry_display <- c(wasserstein = "Wasserstein", spd = "SPD", composition = "Composition")[pd$geometry]
    pp <- ggplot2::ggplot(pd, ggplot2::aes(effect_strength, difference_proposed_minus_comparator,
                                           color = target_display, shape = target_display,
                                           linetype = factor(n_eval_per_group),
                                           group = interaction(target_display, n_eval_per_group, effect_series))) +
      ggplot2::geom_hline(yintercept = 0, linetype = 3, color = "grey40") +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = difference_proposed_minus_comparator - 1.96 * paired_mcse,
                                         ymax = difference_proposed_minus_comparator + 1.96 * paired_mcse),
                             width = 0.02, alpha = 0.3) +
      ggplot2::geom_line(linewidth = 0.65) + ggplot2::geom_point(size = 1.8) +
      ggplot2::facet_grid(geometry_display ~ effect_series, scales = "free_x", labeller = ggplot2::label_value) +
      ggplot2::labs(x = "Prespecified effect strength", y = "Paired rejection-rate difference",
                    color = "Target", shape = "Target", linetype = "n per group") + publication_theme()
    save_both(pp, file.path(figure_dir, "supplement_t12_paired_differences"), 15, 8)
  }
  if (nrow(classification)) {
    pc <- ggplot2::ggplot(classification, ggplot2::aes(scenario, mean_error, color = classifier, shape = classifier)) +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = pmax(0, mean_error - 1.96 * mcse), ymax = pmin(1, mean_error + 1.96 * mcse)), width = 0.15) +
      ggplot2::geom_point(size = 2.4) + ggplot2::facet_wrap(~geometry_display, nrow = 1) +
      ggplot2::scale_color_manual(values = method_palette) + ggplot2::scale_shape_manual(values = method_shapes) +
      ggplot2::labs(x = "Scenario", y = "Held-out classification error", color = "Feature", shape = "Feature") + publication_theme()
    save_both(pc, file.path(figure_dir, "supplement_classification_diagnostics"), 13, 5)
  }
  if (nrow(confounding)) {
    pconf <- ggplot2::ggplot(confounding, ggplot2::aes(scenario, rejection_probability, color = method, shape = method)) +
      ggplot2::geom_hline(yintercept = 0.05, linetype = 3, color = "grey40") +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = ci_lower, ymax = ci_upper), width = 0.15, alpha = 0.5) +
      ggplot2::geom_point(size = 2.4) + ggplot2::facet_wrap(~geometry_display, nrow = 1) +
      ggplot2::scale_color_manual(values = c(method_palette, "Unadjusted energy" = "#999999")) +
      ggplot2::scale_shape_manual(values = c(method_shapes, "Unadjusted energy" = 6)) +
      ggplot2::labs(x = "Scenario", y = "Rejection probability", color = "Method", shape = "Method") + publication_theme()
    save_both(pconf, file.path(figure_dir, "supplement_confounding_diagnostics"), 14, 5)
  }
  if (nrow(profiles)) {
    profiles$plot_x <- ifelse(is.na(profiles$x), 0.5, profiles$x)
    profiles$geometry_display <- factor(profiles$geometry,
      levels = c("wasserstein", "spd", "composition"), labels = c("Wasserstein", "SPD", "Composition"))
    profiles$test <- factor(profiles$test, levels = c("Mean–variance", "Radial", "Angular"))
    profiles$panel <- interaction(profiles$geometry_display, profiles$test, sep = " — ", lex.order = TRUE)
    local_profiles <- profiles[!is.na(profiles$x), , drop = FALSE]
    global_profiles <- profiles[is.na(profiles$x), , drop = FALSE]
    pr <- ggplot2::ggplot(profiles, ggplot2::aes(plot_x, median, color = scenario, group = scenario)) +
      ggplot2::geom_hline(yintercept = 1, linetype = 3, color = "grey45") +
      ggplot2::geom_ribbon(data = local_profiles, ggplot2::aes(ymin = q25, ymax = q75, fill = scenario), alpha = 0.15, color = NA) +
      ggplot2::geom_line(data = local_profiles, linewidth = 0.75) +
      ggplot2::geom_errorbar(data = global_profiles, ggplot2::aes(ymin = q25, ymax = q75), width = 0.03) +
      ggplot2::geom_point(data = global_profiles, size = 2.5) +
      ggplot2::facet_wrap(~panel, ncol = 3, scales = "free_y", labeller = ggplot2::label_value) +
      ggplot2::labs(x = "Predictor value (global radial summary shown once at 0.5)", y = "Median evidence ratio",
                    color = "Scenario", fill = "Scenario") + publication_theme()
    save_both(pr, file.path(figure_dir, "supplement_evidence_profiles"), 14, 9)
  }
  invisible(TRUE)
}

select_main_table <- function(full_op) {
  x <- targeted_wasserstein(full_op)
  x <- x[x$n_eval_per_group == max(x$n_eval_per_group), , drop = FALSE]
  x <- x[order(match(x$scenario, c("Null", "Mean-risk", "Radial", "Directional")), x$method), ]
  x[c("study_id", "scenario", "method", "truth_status", "replicate_count", "reject_count", "rejection_probability", "mcse", "ci_lower", "ci_upper")]
}

export_object_manuscript_figures <- function(result, output_dir) {
  index <- result$figure_index
  assert_columns(index, c("source_id", "geometry", "figure_file", "source_path", "md5"),
                 "source figure index")
  tags <- c(wasserstein = "wass", spd = "spd", composition = "comp")
  index <- index[index$geometry %in% names(tags), , drop = FALSE]
  required <- list(
    wasserstein = c(
      "figure1a_wasserstein_mean_risk_quantiles.png",
      "figure1b_radial_residual_cdfs.png",
      "figure1c_angle_cap_contrasts.png"
    ),
    spd = c(
      "figure1a_spd_mean_risk_ellipses.png",
      "figure1b_radial_residual_cdfs.png",
      "figure1c_direction_clouds.png"
    ),
    composition = c(
      "figure1a_compositional_mean_risk_simplex.png",
      "figure1b_radial_residual_cdfs.png",
      "figure1c_direction_clouds.png"
    )
  )
  for (geometry in names(required)) {
    available <- index$figure_file[index$geometry == geometry]
    missing <- setdiff(required[[geometry]], available)
    if (length(missing)) {
      report_abort(
        "Completed %s output is missing manuscript figure(s): %s",
        geometry, paste(missing, collapse = ", ")
      )
    }
  }
  map <- lapply(seq_len(nrow(index)), function(i) {
    row <- index[i, , drop = FALSE]
    source <- safe_source_path(result$bundle_root, row$source_path)
    relative <- file.path(tags[[row$geometry]], "figures", row$figure_file)
    destination <- file.path(output_dir, "manuscript_assets", relative)
    dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
    copied <- file.copy(source, destination, overwrite = TRUE, copy.mode = TRUE)
    if (!isTRUE(copied)) report_abort("Could not export manuscript figure: %s", destination)
    data.frame(
      source_id = row$source_id, geometry = row$geometry, asset_type = "core figure",
      source_path = row$source_path, manuscript_relative_path = relative,
      md5 = unname(tools::md5sum(destination)), stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, map)
  rownames(out) <- NULL
  out
}

write_outputs <- function(result, output_dir) {
  processed <- file.path(output_dir, "processed")
  audits <- file.path(output_dir, "audits")
  tables <- file.path(output_dir, "tables")
  figures <- file.path(output_dir, "figures")
  for (d in c(processed, audits, tables, figures)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  atomic_write_csv(result$proposed_raw, file.path(processed, "full_proposed_raw_normalized.csv"))
  atomic_write_csv(result$residual_raw, file.path(processed, "same_score_cvm_raw_normalized.csv"))
  atomic_write_csv(result$competitor_raw, file.path(processed, "competitor_raw_normalized.csv"))
  atomic_write_csv(result$sensitivity_raw, file.path(processed, "sensitivity_raw_normalized.csv"))
  atomic_write_csv(result$full_operating, file.path(processed, "full_operating_characteristics.csv"))
  atomic_write_csv(result$sensitivity_operating, file.path(processed, "sensitivity_operating_characteristics.csv"))
  atomic_write_csv(result$paired, file.path(processed, "sensitivity_paired_differences.csv"))
  atomic_write_csv(result$runtime, file.path(processed, "sensitivity_runtime_summary.csv"))
  atomic_write_csv(result$full_paired, file.path(processed, "full_paired_differences.csv"))
  atomic_write_csv(result$profiles, file.path(processed, "evidence_profiles.csv"))
  atomic_write_csv(result$classification, file.path(processed, "classification_summary.csv"))
  atomic_write_csv(result$confounding, file.path(processed, "confounding_summary.csv"))
  atomic_write_csv(result$diagnostics, file.path(processed, "numerical_diagnostics.csv"))
  atomic_write_csv(result$manifests, file.path(audits, "proposed_run_manifests.csv"))
  atomic_write_csv(result$benchmark_audit, file.path(audits, "competitor_benchmark_pairing_hashes.csv"))
  atomic_write_csv(result$inventory, file.path(audits, "source_inventory.csv"))
  atomic_write_csv(result$findings, file.path(audits, "validation_findings.csv"))
  atomic_write_csv(result$registry_snapshot, file.path(audits, "source_registry_snapshot.csv"))
  atomic_write_csv(result$figure_index, file.path(audits, "source_figure_index.csv"))
  manuscript_map <- export_object_manuscript_figures(result, output_dir)
  atomic_write_csv(manuscript_map, file.path(audits, "manuscript_asset_map.csv"))
  session_lines <- c(sprintf("ggplot2 version: %s", as.character(utils::packageVersion("ggplot2"))),
                     "", capture.output(utils::sessionInfo()))
  atomic_write_lines(session_lines, file.path(audits, "report_session_info.txt"))
  atomic_write_csv(data.frame(status = if (any(result$findings$severity == "error")) "completed_with_validation_errors" else "strict_validation_passed",
                              validation_errors = sum(result$findings$severity == "error"), stringsAsFactors = FALSE),
                   file.path(audits, "report_status.csv"))

  main <- select_main_table(result$full_operating)
  atomic_write_csv(main, file.path(tables, "main_wasserstein_compact_comparison.csv"))
  main_tex <- main
  names(main_tex) <- c("Study", "Scenario", "Method", "Truth", "R", "Rejects", "Rate", "MCSE", "Lower", "Upper")
  write_latex_table(main_tex, file.path(tables, "main_wasserstein_compact_comparison.tex"),
                    "Wasserstein rejection probabilities at the largest evaluation size. Truth status is method-specific; intervals are Wilson 95% intervals.",
                    "tab:sim-wasserstein-main", FALSE)
  full_table <- result$full_operating[c("source_id", "study_id", "geometry", "design", "scenario", "method", "truth_status", "n_eval_per_group", "replicate_count", "applicable_count", "missing_count", "reject_count", "rejection_probability", "mcse", "ci_lower", "ci_upper")]
  atomic_write_csv(full_table, file.path(tables, "supplement_full_operating_characteristics.csv"))
  full_tex <- transform(full_table, CI = sprintf("[%.3f, %.3f]", ci_lower, ci_upper))
  full_tex <- full_tex[c("geometry", "design", "scenario", "method", "truth_status", "n_eval_per_group", "applicable_count", "rejection_probability", "mcse", "CI")]
  names(full_tex) <- c("Geometry", "Design", "Scenario", "Method", "Truth", "n", "R", "Rate", "MCSE", "Wilson 95% CI")
  write_latex_table(full_tex, file.path(tables, "supplement_full_operating_characteristics.tex"),
                    "Complete full-study operating characteristics. Method-specific truth statuses and applicable denominators are retained.",
                    "tab:sim-full-supplement", TRUE)
  sens_table <- result$sensitivity_operating[c("source_id", "study_id", "geometry", "test", "method_display", "population_label", "effect_label", "n_eval_per_group", "replicate_count", "applicable_count", "missing_count", "reject_count", "rejection_probability", "mcse", "ci_lower", "ci_upper")]
  atomic_write_csv(sens_table, file.path(tables, "supplement_t12_sensitivity.csv"))
  sens_tex <- transform(sens_table, CI = sprintf("[%.3f, %.3f]", ci_lower, ci_upper))
  sens_tex <- sens_tex[c("study_id", "geometry", "test", "method_display", "population_label", "effect_label", "n_eval_per_group", "applicable_count", "rejection_probability", "mcse", "CI")]
  names(sens_tex) <- c("Study", "Geometry", "Test", "Method", "Truth", "Effect", "n", "R", "Rate", "MCSE", "Wilson 95% CI")
  write_latex_table(sens_tex, file.path(tables, "supplement_t12_sensitivity.tex"),
                    "Test 1--2 sensitivity results across the three object geometries. Each rate and Monte Carlo uncertainty estimate uses its source-specific replication denominator.",
                    "tab:sim-t12-supplement", TRUE)
  atomic_write_csv(result$classification, file.path(tables, "supplement_classification.csv"))
  write_latex_table(result$classification, file.path(tables, "supplement_classification.tex"),
                    "Ancillary held-out classification errors. Monte Carlo standard errors are sd(error)/sqrt(R).",
                    "tab:sim-classification", TRUE)
  atomic_write_csv(result$confounding, file.path(tables, "supplement_confounding.csv"))
  write_latex_table(result$confounding, file.path(tables, "supplement_confounding.tex"),
                    "Covariate-confounding checks with method-specific truth status.", "tab:sim-confounding", TRUE)
  atomic_write_csv(result$profiles, file.path(tables, "supplement_evidence_profiles.csv"))
  write_latex_table(result$profiles, file.path(tables, "supplement_evidence_profiles.tex"),
                    "Evidence profiles. q25--q75 is an interquartile range across replicates, not a confidence interval; global radial profiles appear once per scenario.",
                    "tab:sim-profiles", TRUE)
  atomic_write_csv(result$runtime, file.path(tables, "supplement_sensitivity_runtime.csv"))
  runtime_tex <- result$runtime[c("geometry", "target", "method_display", "n_eval_per_group",
                                  "replicate_count", "median_seconds", "q25_seconds", "q75_seconds")]
  names(runtime_tex) <- c("Geometry", "Target", "Method", "n", "R", "Median sec", "Q1 sec", "Q3 sec")
  write_latex_table(runtime_tex, file.path(tables, "supplement_sensitivity_runtime.tex"),
                    "Descriptive recorded runtimes by method-specific timing scope. Proposed Test 2 includes nuisance fitting whereas same-score CvM does not; these summaries do not support a standalone speed claim.",
                    "tab:sim-runtime", TRUE)
  write_publication_table_views(result, output_dir)
  make_figures(result$full_operating, result$sensitivity_operating, result$paired,
               result$classification, result$confounding, result$profiles, figures)
  main_dirs <- c(file.path(output_dir, "main", "figures"), file.path(output_dir, "main", "tables"))
  supp_dirs <- c(file.path(output_dir, "supplement", "figures"), file.path(output_dir, "supplement", "tables"))
  for (d in c(main_dirs, supp_dirs)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  main_figures <- list.files(figures, pattern = "^main_", full.names = TRUE)
  supp_figures <- list.files(figures, pattern = "^supplement_", full.names = TRUE)
  main_tables <- list.files(tables, pattern = "^main_", full.names = TRUE)
  supp_tables <- list.files(tables, pattern = "^supplement_", full.names = TRUE)
  if (length(main_figures)) file.copy(main_figures, main_dirs[1L], overwrite = TRUE)
  if (length(supp_figures)) file.copy(supp_figures, supp_dirs[1L], overwrite = TRUE)
  if (length(main_tables)) file.copy(main_tables, main_dirs[2L], overwrite = TRUE)
  if (length(supp_tables)) file.copy(supp_tables, supp_dirs[2L], overwrite = TRUE)
  invisible(output_dir)
}

#' Collect, validate, normalize, and report completed simulation outputs.
#'
#' @param bundle_root Root of the portable simulation bundle.  All data sources
#'   must match the embedded registry or an optional root source_registry.csv.
#' @param output_dir Destination for processed data, audits, figures, and tables.
#' @param strict If TRUE, any validation error prevents publication output.
#' @return Invisibly, a list containing normalized data frames and output path.
collect_and_report_simulations <- function(bundle_root,
                                           output_dir = file.path(bundle_root, "publication"),
                                           strict = TRUE) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) report_abort("Package 'ggplot2' is required for publication figures.")
  bundle_root <- normalizePath(bundle_root, mustWork = TRUE)
  registry <- validate_registry(bundle_root)
  output_dir <- validate_output_dir(bundle_root, output_dir, registry$resolved_path)
  state <- new_report_state(strict, bundle_root)
  registry_path <- attr(registry, "registry_path")
  registry_md5 <- unname(tools::md5sum(registry_path))
  proposed <- list(); competitors <- list(); sensitivity <- list()
  for (i in seq_len(nrow(registry))) {
    row <- registry[i, , drop = FALSE]
    if (row$kind == "full_proposed") proposed[[row$source_id]] <- collect_full_proposed(state, row)
    if (row$kind == "full_competitors") competitors[[row$source_id]] <- collect_competitors(state, row)
    if (row$kind == "sensitivity") sensitivity[[row$source_id]] <- collect_sensitivity(state, row)
  }
  needed_geometries <- c("wasserstein", "spd", "composition")
  proposed_geometries <- unique(unlist(lapply(proposed, function(z) z$raw$geometry), use.names = FALSE))
  check_condition(state, all(needed_geometries %in% proposed_geometries), "three_primary_geometries", "registry",
                  "Primary full proposed-method sources do not cover Wasserstein, SPD, and composition.")
  if (!length(competitors)) add_finding(state, "error", "competitor_source", "registry", "No primary full competitor source is registered.")
  sens_geometries <- unique(unlist(lapply(sensitivity, function(z) z$raw$geometry), use.names = FALSE))
  check_condition(state, all(needed_geometries %in% sens_geometries), "three_sensitivity_geometries", "registry",
                  "Primary sensitivity sources do not cover Wasserstein, SPD, and composition.")
  proposed_raw <- bind_rows_union(lapply(proposed, `[[`, "raw"))
  residual_raw <- bind_rows_union(lapply(proposed, `[[`, "residual_raw"))
  competitor_raw <- bind_rows_union(lapply(competitors, `[[`, "raw"))
  manifests <- bind_rows_union(lapply(proposed, `[[`, "manifest"))
  benchmark_audit <- bind_rows_union(lapply(competitors, `[[`, "benchmark_audit"))
  full_paired <- collect_full_paired_differences(state, proposed_raw, residual_raw, competitor_raw, manifests, benchmark_audit)
  confounding_operating <- bind_rows_union(lapply(proposed, `[[`, "confounding"))
  if (nrow(confounding_operating)) {
    confounding_operating$design <- "imbalanced"
    confounding_operating$test <- ifelse(confounding_operating$method == "Unadjusted energy", "Marginal context", confounding_operating$method)
    confounding_operating$n_eval_per_group <- 300L
    confounding_operating$evidence_set <- "imbalanced confounding audit"
    confounding_operating$applicability <- ifelse(confounding_operating$method == "Unadjusted energy",
                                                   "marginal unadjusted comparison", "proposed conditional test")
    authoritative_truth <- bind_rows_union(lapply(competitors, `[[`, "combined_truth"))
    authoritative_truth <- authoritative_truth[authoritative_truth$design == "imbalanced",
                                                c("geometry", "design", "scenario", "method", "truth_status")]
    names(confounding_operating)[names(confounding_operating) == "truth_status"] <- "source_truth_status"
    confounding_operating <- merge(confounding_operating, authoritative_truth,
                                   by = c("geometry", "design", "scenario", "method"), all.x = TRUE, sort = FALSE)
    check_condition(state, !anyNA(confounding_operating$truth_status), "imbalanced_authoritative_truth", "full_competitors",
                    "Imbalanced proposed/energy rows lack authoritative combined truth qualifications.")
  }
  full_operating <- bind_rows_union(c(lapply(proposed, `[[`, "operating"),
                                      lapply(competitors, `[[`, "operating"), list(confounding_operating)))
  errors <- state$findings[state$findings$severity == "error", , drop = FALSE]
  if (isTRUE(strict) && nrow(errors)) {
    report_abort("Strict validation failed with %d error(s): %s", nrow(errors), paste(unique(errors$message), collapse = " | "))
  }
  result <- list(
    bundle_root = bundle_root,
    proposed_raw = proposed_raw,
    residual_raw = residual_raw,
    competitor_raw = competitor_raw,
    sensitivity_raw = bind_rows_union(lapply(sensitivity, `[[`, "raw")),
    full_operating = full_operating,
    sensitivity_operating = bind_rows_union(lapply(sensitivity, `[[`, "operating")),
    paired = bind_rows_union(lapply(sensitivity, `[[`, "paired")),
    runtime = bind_rows_union(lapply(sensitivity, `[[`, "runtime")),
    full_paired = full_paired,
    profiles = bind_rows_union(lapply(proposed, `[[`, "profiles")),
    classification = bind_rows_union(lapply(proposed, `[[`, "classification")),
    confounding = confounding_operating,
    diagnostics = bind_rows_union(lapply(proposed, `[[`, "diagnostics")),
    manifests = manifests, benchmark_audit = benchmark_audit,
    figure_index = bind_rows_union(lapply(proposed, `[[`, "figure_index")),
    inventory = state$inventory, findings = state$findings,
    registry_snapshot = transform(registry[setdiff(names(registry), "resolved_path")], registry_md5 = registry_md5)
  )
  write_outputs(result, output_dir)
  result$output_dir <- normalizePath(output_dir, mustWork = TRUE)
  invisible(result)
}

# source("reproduce_figures.R") defines functions; Rscript executes reproduce_main().


# ======================================================================
# LaTeX table formatting
# ======================================================================
# Publication-oriented LaTeX views for normalized simulation results.
#
# This helper deliberately writes only .tex views.  The reporting pipeline's
# CSV files remain the complete, full-precision record of every result.

.pt_abort <- function(...) stop(sprintf(...), call. = FALSE)

.pt_require_columns <- function(x, required, label) {
  missing <- setdiff(required, names(x))
  if (length(missing)) {
    .pt_abort("%s is missing required column(s): %s", label,
              paste(missing, collapse = ", "))
  }
  invisible(TRUE)
}

.pt_atomic_write_lines <- function(lines, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(pattern = ".publication-table-", tmpdir = dirname(path),
                  fileext = ".tex")
  writeLines(lines, tmp, useBytes = TRUE)
  if (!file.rename(tmp, path)) {
    unlink(tmp)
    .pt_abort("Could not atomically write %s", path)
  }
  invisible(path)
}

# Escape data, captions, and headings without requiring a Unicode LaTeX engine.
# Known typographic characters used by the normalized report receive portable
# LaTeX representations; all source underscores remain visible and safe.
.pt_latex_escape <- function(x) {
  x <- ifelse(is.na(x), "", as.character(x))
  one <- function(s) {
    chars <- strsplit(s, "", fixed = TRUE)[[1L]]
    paste(vapply(chars, function(ch) switch(ch,
      "\\" = "\\textbackslash{}", "#" = "\\#", "$" = "\\$",
      "%" = "\\%", "&" = "\\&", "_" = "\\_", "{" = "\\{",
      "}" = "\\}", "~" = "\\textasciitilde{}",
      "^" = "\\textasciicircum{}", "é" = "\\'{e}",
      "É" = "\\'{E}", "–" = "--", "—" = "---", "−" = "-",
      ch), character(1L)), collapse = "")
  }
  vapply(x, one, character(1L), USE.NAMES = FALSE)
}

.pt_title_case <- function(x) {
  x <- as.character(x)
  y <- gsub("_", " ", x, fixed = TRUE)
  y <- gsub("/", " / ", y, fixed = TRUE)
  y <- gsub("[[:space:]]+", " ", y)
  trimws(y)
}

.pt_geometry_name <- function(x) {
  z <- tolower(as.character(x))
  out <- as.character(x)
  out[z == "wasserstein"] <- "Wasserstein"
  out[z == "spd"] <- "SPD (log-Cholesky)"
  out[z == "composition"] <- "Composition"
  out
}

.pt_integer <- function(x) {
  ifelse(is.na(x), "", format(round(as.numeric(x)), scientific = FALSE,
                               trim = TRUE, big.mark = ","))
}

.pt_decimal <- function(x, digits = 3L) {
  x <- as.numeric(x)
  ifelse(is.na(x), "", formatC(x, digits = digits, format = "f"))
}

.pt_strength <- function(x) {
  x <- as.numeric(x)
  ifelse(is.na(x), "", formatC(x, digits = 3L, format = "fg", flag = "#"))
}

.pt_ci <- function(lower, upper) {
  ifelse(is.na(lower) | is.na(upper), "",
         sprintf("[%.3f, %.3f]", as.numeric(lower), as.numeric(upper)))
}

.pt_text_spec <- function(width) {
  sprintf(">{\\raggedright\\arraybackslash}p{%s}", width)
}

.pt_number_spec <- function(width) {
  sprintf(">{\\raggedleft\\arraybackslash}p{%s}", width)
}

.pt_table_body <- function(x) {
  if (!nrow(x)) return("\\multicolumn{1}{l}{No rows available.} \\\\")
  escaped <- lapply(x, .pt_latex_escape)
  apply(as.data.frame(escaped, stringsAsFactors = FALSE), 1L,
        function(z) paste0(paste(z, collapse = " & "), " \\\\"))
}

.pt_longtable <- function(x, headers, specs, caption, label, note = NULL) {
  if (ncol(x) != length(headers) || length(headers) != length(specs)) {
    .pt_abort("Longtable column metadata do not match the displayed data.")
  }
  header <- paste(.pt_latex_escape(headers), collapse = " & ")
  spec <- paste0("@{}", paste(specs, collapse = ""), "@{}")
  note_lines <- if (is.null(note) || !nzchar(note)) character() else c(
    "\\midrule",
    sprintf("\\multicolumn{%d}{@{}p{0.96\\linewidth}@{}}{\\footnotesize %s} \\\\",
            ncol(x), .pt_latex_escape(note)))
  c(
    "\\begingroup", "\\small", "\\renewcommand{\\arraystretch}{1.08}",
    "\\setlength{\\tabcolsep}{1pt}",
    sprintf("\\begin{longtable}{%s}", spec),
    sprintf("\\caption{%s}\\label{%s}\\\\", .pt_latex_escape(caption), label),
    "\\toprule", header, "\\\\", "\\midrule", "\\endfirsthead",
    sprintf("\\multicolumn{%d}{c}{\\tablename~\\thetable{} continued} \\\\", ncol(x)),
    "\\toprule", header, "\\\\", "\\midrule", "\\endhead",
    "\\midrule", sprintf("\\multicolumn{%d}{r}{Continued on next page} \\\\", ncol(x)),
    "\\endfoot", "\\bottomrule", "\\endlastfoot",
    .pt_table_body(x), note_lines, "\\end{longtable}", "\\endgroup"
  )
}

.pt_float_table <- function(x, headers, specs, caption, label, note = NULL) {
  if (ncol(x) != length(headers) || length(headers) != length(specs)) {
    .pt_abort("Table column metadata do not match the displayed data.")
  }
  spec <- paste0("@{}", paste(specs, collapse = ""), "@{}")
  note_lines <- if (is.null(note) || !nzchar(note)) character() else c(
    "\\midrule",
    sprintf("\\multicolumn{%d}{@{}p{0.96\\linewidth}@{}}{\\footnotesize %s} \\\\",
            ncol(x), .pt_latex_escape(note)))
  c(
    "\\begin{table}[t]", "\\centering", "\\small",
    "\\renewcommand{\\arraystretch}{1.08}", "\\setlength{\\tabcolsep}{1pt}",
    sprintf("\\caption{%s}", .pt_latex_escape(caption)),
    sprintf("\\label{%s}", label), sprintf("\\begin{tabular}{%s}", spec),
    "\\toprule", paste(.pt_latex_escape(headers), collapse = " & "), "\\\\",
    "\\midrule", .pt_table_body(x), note_lines, "\\bottomrule",
    "\\end{tabular}", "\\end{table}"
  )
}

.pt_truth_note <- paste(
  "Truth is method-specific. Null and alternative refer to the displayed",
  "method's own estimand; different estimand marks a contextual comparison,",
  "and null not established marks a comparison without a justified null in",
  "that reported cell. R is the applicable Monte Carlo denominator;",
  "95% CI denotes the pointwise Wilson interval."
)

.pt_main_wasserstein <- function(full) {
  .pt_require_columns(full, c("geometry", "design", "scenario", "method",
                              "truth_status", "n_eval_per_group", "replicate_count",
                              "applicable_count", "rejection_probability", "mcse",
                              "ci_lower", "ci_upper"), "full_operating")
  x <- full[full$geometry == "wasserstein" & full$design == "balanced", , drop = FALSE]
  keep <- (x$scenario == "Null") |
    (x$scenario == "Mean-risk" & x$method %in%
       c("Mean–variance", "Fréchet ANOVA", "Adjusted dbRDA")) |
    (x$scenario == "Radial" & x$method %in%
       c("Radial", "Same-score CvM", "RCIT (published HBE)", "Random-feature MMD")) |
    (x$scenario == "Directional" & x$method %in%
       c("Angular", "RCIT (published HBE)", "Random-feature MMD"))
  x <- x[keep, , drop = FALSE]
  if (!nrow(x)) .pt_abort("No rows are available for the main Wasserstein table.")
  x <- x[x$n_eval_per_group == max(x$n_eval_per_group, na.rm = TRUE), , drop = FALSE]
  ord <- order(match(x$scenario, c("Null", "Mean-risk", "Radial", "Directional")), x$method)
  x <- x[ord, , drop = FALSE]
  r <- ifelse(is.na(x$applicable_count), x$replicate_count, x$applicable_count)
  data.frame(
    Scenario = x$scenario, Method = x$method, Truth = .pt_title_case(x$truth_status),
    R = .pt_integer(r), Rate = .pt_decimal(x$rejection_probability),
    MCSE = .pt_decimal(x$mcse), `95% CI` = .pt_ci(x$ci_lower, x$ci_upper),
    check.names = FALSE, stringsAsFactors = FALSE
  )
}

.pt_full_view <- function(x) {
  r <- ifelse(is.na(x$applicable_count), x$replicate_count, x$applicable_count)
  data.frame(
    Scenario = x$scenario, Method = x$method, Truth = .pt_title_case(x$truth_status),
    n = .pt_integer(x$n_eval_per_group), R = .pt_integer(r),
    Rate = .pt_decimal(x$rejection_probability), MCSE = .pt_decimal(x$mcse),
    `95% CI` = .pt_ci(x$ci_lower, x$ci_upper), check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

.pt_effect_series <- function(family, effect_label) {
  family <- as.character(family)
  label <- as.character(effect_label)
  width <- ifelse(grepl("_w[0-9.]+_", label),
                  sub(".*_w([0-9.]+)_.*", "\\1", label), "")
  out <- .pt_title_case(family)
  out[nzchar(width)] <- paste0(out[nzchar(width)], " (width ", width[nzchar(width)], ")")
  out
}

.pt_sensitivity_view <- function(x) {
  .pt_require_columns(x, c("family", "effect_label", "effect_strength", "method_display",
                           "population_label", "n_eval_per_group", "replicate_count",
                           "applicable_count", "rejection_probability", "ci_lower", "ci_upper"),
                      "sensitivity_operating")
  r <- ifelse(is.na(x$applicable_count), x$replicate_count, x$applicable_count)
  data.frame(
    Series = .pt_effect_series(x$family, x$effect_label),
    Strength = .pt_strength(x$effect_strength), Method = x$method_display,
    Truth = .pt_title_case(x$population_label), n = .pt_integer(x$n_eval_per_group),
    R = .pt_integer(r), Rate = .pt_decimal(x$rejection_probability),
    `95% CI` = .pt_ci(x$ci_lower, x$ci_upper), check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

.pt_classification_view <- function(x) {
  .pt_require_columns(x, c("geometry", "scenario", "classifier", "n_train_per_group",
                           "n_test_per_group", "replicate_count", "mean_error", "mcse"),
                      "classification")
  data.frame(
    Geometry = .pt_geometry_name(x$geometry), Scenario = x$scenario,
    Feature = x$classifier, `n train` = .pt_integer(x$n_train_per_group),
    `n test` = .pt_integer(x$n_test_per_group), R = .pt_integer(x$replicate_count),
    Error = .pt_decimal(x$mean_error), MCSE = .pt_decimal(x$mcse),
    check.names = FALSE, stringsAsFactors = FALSE
  )
}

.pt_confounding_view <- function(x) {
  .pt_require_columns(x, c("geometry", "scenario", "method", "truth_status",
                           "replicate_count", "applicable_count", "rejection_probability",
                           "mcse", "ci_lower", "ci_upper"), "confounding")
  r <- ifelse(is.na(x$applicable_count), x$replicate_count, x$applicable_count)
  data.frame(
    Geometry = .pt_geometry_name(x$geometry), Scenario = x$scenario, Method = x$method,
    Truth = .pt_title_case(x$truth_status), R = .pt_integer(r),
    Rate = .pt_decimal(x$rejection_probability), MCSE = .pt_decimal(x$mcse),
    `95% CI` = .pt_ci(x$ci_lower, x$ci_upper), check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

.pt_profile_view <- function(x) {
  .pt_require_columns(x, c("geometry", "scenario", "x", "test", "scope",
                           "q25", "median", "q75"), "profiles")
  predictor <- ifelse(is.na(x$x), "global", .pt_decimal(x$x, 2L))
  data.frame(
    Geometry = .pt_geometry_name(x$geometry), Scenario = x$scenario,
    `Predictor x` = predictor, Test = x$test, Scope = x$scope,
    Q25 = .pt_decimal(x$q25), Median = .pt_decimal(x$median),
    Q75 = .pt_decimal(x$q75), check.names = FALSE, stringsAsFactors = FALSE
  )
}

.pt_runtime_view <- function(x) {
  .pt_require_columns(x, c("method_display", "n_eval_per_group", "replicate_count",
                           "mean_seconds", "mcse_mean_seconds", "median_seconds",
                           "q25_seconds", "q75_seconds"), "runtime")
  data.frame(
    Method = x$method_display, n = .pt_integer(x$n_eval_per_group),
    Records = .pt_integer(x$replicate_count), Mean = .pt_decimal(x$mean_seconds),
    MCSE = .pt_decimal(x$mcse_mean_seconds, 4L),
    Median = .pt_decimal(x$median_seconds), Q1 = .pt_decimal(x$q25_seconds),
    Q3 = .pt_decimal(x$q75_seconds), check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

#' Write readable LaTeX views of normalized simulation results.
#'
#' @param result The normalized result list constructed by report_simulations.R.
#' @param output_dir The publication output root containing (or receiving) a
#'   `tables` subdirectory.
#' @return Invisibly, the paths of the generated TeX files.
#'
#' The helper never writes CSV files and performs no statistical calculation.
#' Displayed rates, MCSEs, and Wilson intervals are rounded only in TeX; the
#' full-precision CSVs written by report_simulations.R remain authoritative.
write_publication_table_views <- function(result, output_dir) {
  required <- c("full_operating", "sensitivity_operating", "classification",
                "confounding", "profiles")
  missing <- setdiff(required, names(result))
  if (length(missing)) .pt_abort("Normalized result list is missing: %s", paste(missing, collapse = ", "))
  table_dir <- file.path(output_dir, "tables")
  dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
  paths <- character()

  main <- .pt_main_wasserstein(result$full_operating)
  main_lines <- .pt_float_table(
    main, names(main),
    c(.pt_text_spec("0.70in"), .pt_text_spec("1.10in"), .pt_text_spec("1.20in"),
      .pt_number_spec("0.42in"), .pt_number_spec("0.48in"),
      .pt_number_spec("0.50in"), .pt_number_spec("0.95in")),
    "Wasserstein full-study operating characteristics at 400 evaluation observations per group.",
    "tab:sim-wasserstein-main", .pt_truth_note)
  p <- file.path(table_dir, "main_wasserstein_compact_comparison.tex")
  .pt_atomic_write_lines(main_lines, p); paths <- c(paths, p)

  full <- result$full_operating
  .pt_require_columns(full, c("geometry", "design", "scenario", "method", "truth_status",
                              "n_eval_per_group", "replicate_count", "applicable_count",
                              "rejection_probability", "mcse", "ci_lower", "ci_upper"),
                      "full_operating")
  full$geometry[is.na(full$geometry)] <- "unspecified"
  full$design[is.na(full$design)] <- "unspecified"
  group_key <- interaction(full$geometry, full$design, drop = TRUE, lex.order = TRUE)
  full_parts <- split(full, group_key, drop = TRUE)
  full_lines <- character()
  for (i in seq_along(full_parts)) {
    d <- full_parts[[i]]
    d <- d[order(match(d$scenario, c("Null", "Mean-risk", "Radial", "Directional")),
                 d$method, d$n_eval_per_group), , drop = FALSE]
    geometry <- unique(d$geometry); design <- unique(d$design)
    label <- sprintf("tab:sim-full-%s-%s", gsub("[^a-z0-9]+", "-", tolower(geometry)),
                     gsub("[^a-z0-9]+", "-", tolower(design)))
    caption <- sprintf("Full-study operating characteristics for %s responses under the %s predictor design.",
                       .pt_geometry_name(geometry), .pt_title_case(design))
    block <- .pt_longtable(
      .pt_full_view(d), c("Scenario", "Method", "Truth", "n", "R", "Rate", "MCSE", "95% CI"),
      c(.pt_text_spec("0.70in"), .pt_text_spec("1.10in"), .pt_text_spec("1.20in"),
        .pt_number_spec("0.38in"), .pt_number_spec("0.45in"),
        .pt_number_spec("0.48in"), .pt_number_spec("0.50in"),
        .pt_number_spec("0.95in")), caption, label, .pt_truth_note)
    full_lines <- c(full_lines, if (length(full_lines)) "\\clearpage" else character(), block)
  }
  p <- file.path(table_dir, "supplement_full_operating_characteristics.tex")
  .pt_atomic_write_lines(full_lines, p); paths <- c(paths, p)

  sens <- result$sensitivity_operating
  .pt_require_columns(sens, c("study_id", "geometry", "target", "test"),
                      "sensitivity_operating")
  sens_key <- interaction(sens$geometry, sens$target, drop = TRUE, lex.order = TRUE)
  sens_parts <- split(sens, sens_key, drop = TRUE)
  sens_lines <- character()
  for (i in seq_along(sens_parts)) {
    d <- sens_parts[[i]]
    d <- d[order(d$family, d$effect_label, d$method_display, d$n_eval_per_group), , drop = FALSE]
    geometry <- unique(d$geometry); target <- unique(d$target)
    test <- paste(unique(d$test), collapse = ", ")
    label <- sprintf("tab:sim-sensitivity-%s-%s",
                     gsub("[^a-z0-9]+", "-", tolower(geometry)),
                     gsub("[^a-z0-9]+", "-", tolower(target)))
    caption <- sprintf("%s sensitivity for %s responses. All prespecified strengths and widths are retained.",
                       test, .pt_geometry_name(geometry))
    note <- paste(
      "Truth labels are population labels for each displayed method.",
      "Different estimand identifies a contextual comparator rather than the",
      "proposed intrinsic target. R is the applicable denominator for the",
      "displayed geometry and is never pooled across cells;",
      "95% CI denotes the pointwise Wilson interval."
    )
    block <- .pt_longtable(
      .pt_sensitivity_view(d),
      c("Series", "Strength", "Method", "Truth", "n", "R", "Rate", "95% CI"),
      c(.pt_text_spec("0.95in"), .pt_number_spec("0.55in"),
        .pt_text_spec("1.10in"), .pt_text_spec("1.20in"),
        .pt_number_spec("0.38in"), .pt_number_spec("0.45in"),
        .pt_number_spec("0.48in"), .pt_number_spec("0.95in")),
      caption, label, note)
    sens_lines <- c(sens_lines, if (length(sens_lines)) "\\clearpage" else character(), block)
  }
  p <- file.path(table_dir, "supplement_t12_sensitivity.tex")
  .pt_atomic_write_lines(sens_lines, p); paths <- c(paths, p)

  classification <- result$classification
  classification <- classification[order(classification$geometry, classification$scenario,
                                           classification$classifier), , drop = FALSE]
  p <- file.path(table_dir, "supplement_classification.tex")
  .pt_atomic_write_lines(.pt_longtable(
    .pt_classification_view(classification),
    c("Geometry", "Scenario", "Feature", "n train", "n test", "R", "Error", "MCSE"),
    c(.pt_text_spec("0.92in"), .pt_text_spec("0.72in"), .pt_text_spec("1.10in"),
      .pt_number_spec("0.48in"), .pt_number_spec("0.48in"),
      .pt_number_spec("0.42in"), .pt_number_spec("0.55in"),
      .pt_number_spec("0.55in")),
    "Ancillary held-out classification errors by response geometry and feature set.",
    "tab:sim-classification",
    "Error is the mean held-out classification error; MCSE is sd(error)/sqrt(R). These are ancillary diagnostics, not inferential tests."), p)
  paths <- c(paths, p)

  confounding <- result$confounding
  confounding <- confounding[order(confounding$geometry, confounding$scenario,
                                   confounding$method), , drop = FALSE]
  p <- file.path(table_dir, "supplement_confounding.tex")
  .pt_atomic_write_lines(.pt_longtable(
    .pt_confounding_view(confounding),
    c("Geometry", "Scenario", "Method", "Truth", "R", "Rate", "MCSE", "95% CI"),
    c(.pt_text_spec("0.84in"), .pt_text_spec("0.72in"), .pt_text_spec("1.10in"),
      .pt_text_spec("1.20in"), .pt_number_spec("0.42in"),
      .pt_number_spec("0.45in"), .pt_number_spec("0.45in"),
      .pt_number_spec("0.88in")),
    "Imbalanced-predictor confounding audit with method-specific truth status.",
    "tab:sim-confounding", .pt_truth_note), p)
  paths <- c(paths, p)

  profiles <- result$profiles
  profiles <- profiles[order(profiles$geometry, profiles$test, profiles$scenario,
                             is.na(profiles$x), profiles$x), , drop = FALSE]
  p <- file.path(table_dir, "supplement_evidence_profiles.tex")
  .pt_atomic_write_lines(.pt_longtable(
    .pt_profile_view(profiles),
    c("Geometry", "Scenario", "Predictor x", "Test", "Scope", "Q25", "Median", "Q75"),
    c(.pt_text_spec("0.92in"), .pt_text_spec("0.72in"), .pt_number_spec("0.58in"),
      .pt_text_spec("0.85in"), .pt_text_spec("1.40in"),
      .pt_number_spec("0.52in"), .pt_number_spec("0.52in"),
      .pt_number_spec("0.52in")),
    "Evidence-profile summaries for all response geometries and proposed tests.",
    "tab:sim-evidence-profiles",
    "Q25--Q75 is an interquartile range across replicates, not a confidence interval. Global radial profiles are displayed once per scenario."), p)
  paths <- c(paths, p)

  runtime_input <- character()
  if ("runtime" %in% names(result) && nrow(result$runtime)) {
    runtime <- result$runtime
    .pt_require_columns(runtime, c("study_id", "geometry", "target"), "runtime")
    runtime_key <- interaction(runtime$geometry, runtime$target, drop = TRUE,
                               lex.order = TRUE)
    runtime_parts <- split(runtime, runtime_key, drop = TRUE)
    runtime_lines <- character()
    for (i in seq_along(runtime_parts)) {
      d <- runtime_parts[[i]]
      d <- d[order(d$method_display, d$n_eval_per_group), , drop = FALSE]
      geometry <- unique(d$geometry); target <- unique(d$target)
      target_name <- if (identical(target, "test1")) {
        "Test 1 mean--variance"
      } else if (identical(target, "test2")) {
        "Test 2 radial"
      } else {
        .pt_title_case(target)
      }
      label <- sprintf("tab:sim-runtime-%s-%s",
                       gsub("[^a-z0-9]+", "-", tolower(geometry)),
                       gsub("[^a-z0-9]+", "-", tolower(target)))
      caption <- sprintf("Descriptive recorded runtimes for %s responses, %s.",
                         .pt_geometry_name(geometry), target_name)
      note <- paste(
        "Times are in seconds and summarize the recorded method-specific scope.",
        "For Test 2, the proposed radial time includes nuisance fitting and",
        "reference evaluation, whereas same-score CvM begins from fitted scores.",
        "Record counts aggregate the prespecified effect cells at each n; these",
        "scope-specific summaries do not support a standalone speed claim."
      )
      block <- .pt_longtable(
        .pt_runtime_view(d),
        c("Method", "n", "Records", "Mean", "MCSE", "Median", "Q1", "Q3"),
        c(.pt_text_spec("1.15in"), .pt_number_spec("0.38in"),
          .pt_number_spec("0.55in"), .pt_number_spec("0.52in"),
          .pt_number_spec("0.55in"), .pt_number_spec("0.52in"),
          .pt_number_spec("0.52in"), .pt_number_spec("0.52in")),
        caption, label, note)
      runtime_lines <- c(runtime_lines,
                         if (length(runtime_lines)) "\\clearpage" else character(),
                         block)
    }
    p <- file.path(table_dir, "supplement_sensitivity_runtime.tex")
    .pt_atomic_write_lines(runtime_lines, p); paths <- c(paths, p)
    runtime_input <- c("\\clearpage", "\\input{supplement_sensitivity_runtime.tex}")
  }

  wrapper <- c(
    "\\documentclass[10pt]{article}",
    "\\usepackage{booktabs}", "\\usepackage{longtable}",
    "\\usepackage{array}", "\\usepackage{graphicx}",
    "\\setlength{\\textwidth}{6.5in}",
    "\\setlength{\\oddsidemargin}{0in}",
    "\\setlength{\\evensidemargin}{0in}",
    "\\setlength{\\LTleft}{0pt}", "\\setlength{\\LTright}{0pt}",
    "\\begin{document}",
    "\\input{main_wasserstein_compact_comparison.tex}", "\\clearpage",
    "\\input{supplement_full_operating_characteristics.tex}", "\\clearpage",
    "\\input{supplement_t12_sensitivity.tex}", "\\clearpage",
    "\\input{supplement_classification.tex}", "\\clearpage",
    "\\input{supplement_confounding.tex}", "\\clearpage",
    "\\input{supplement_evidence_profiles.tex}", runtime_input,
    "\\end{document}"
  )
  p <- file.path(table_dir, "publication_tables_standalone.tex")
  .pt_atomic_write_lines(wrapper, p); paths <- c(paths, p)
  invisible(paths)
}


# ======================================================================
# Feature-evidence tables
# ======================================================================
# Summarise the interpretability of the three proposed tests, not rejection
# frequencies. Read the completed profile experiment; never refit or simulate.
# The median and IQR describe statistic / its OWN 95% reference quantile.
# Tests 1 and 3 are evaluated at x=0.50; Test 2 has ONE marginal-law statistic.
# Usage: Rscript --vanilla write_simulation_evidence_tables.R BUNDLE OUTPUT

write_simulation_evidence_table <- function(profiles, geometry, output) {
  stopifnot(geometry %in% c("wasserstein", "spd", "composition"))
  scenarios <- c("Mean-risk", "Radial", "Directional")
  methods <- c("Mean\u2013variance", "Radial", "Angular")
  point <- !is.na(profiles$x) & abs(profiles$x - 0.50) < 1e-8
  selected <- profiles[profiles$geometry == geometry &
    ((profiles$test == "Radial" & is.na(profiles$x)) |
     (profiles$test != "Radial" & point)), , drop = FALSE]
  stopifnot(nrow(selected) == 9L,
    !anyDuplicated(selected[c("scenario", "test")]),
    setequal(unique(selected$scenario), scenarios),
    setequal(unique(selected$test), methods),
    all(is.finite(selected$q25)), all(selected$q25 > 0),
    all(selected$q25 <= selected$median),
    all(selected$median <= selected$q75))
  # Full experiment settings are stated in the run manifests and manuscript.
  # Profile summaries for the two flat objects omit these metadata columns.
  if (geometry == "composition") stopifnot(
    all(selected$n_eval_per_group == 300L),
    all(selected$n_train_per_group == 9192L))
  name <- switch(geometry, wasserstein = "Wasserstein", spd = "SPD",
    composition = "Compositional")
  tag <- switch(geometry, wasserstein = "wass", spd = "spd", composition = "comp")
  stem <- switch(geometry,
    wasserstein = "main_wasserstein_covariate_adjustment",
    spd = "supplement_spd_covariate_adjustment",
    composition = "supplement_comp_covariate_adjustment")
  rows <- character()
  for (i in seq_along(scenarios)) {
    d <- selected[selected$scenario == scenarios[i], ]
    d <- d[match(methods, d$test), ]
    medians <- sprintf("%.2f", d$median)
    # Bold identifies the intended feature, not the largest cross-test ratio.
    medians[i] <- paste0("\\textbf{", medians[i], "}")
    label <- c("Mean--risk change", "Radial-law change", "Directional change")[i]
    intervals <- sprintf("[%.2f, %.2f]", d$q25, d$q75)
    # The main-paper Wasserstein table puts each median and its IQR on one
    # line. Keep the two supplementary tables' established layout unchanged.
    if (geometry == "wasserstein") {
      rows <- c(rows, paste0(label, " & ",
        paste(paste(medians, intervals), collapse = " & "), "\\\\"),
        if (i < 3L) "\\addlinespace" else character())
    } else {
      rows <- c(rows,
        paste0(label, " & ", paste(medians, collapse = " & "), "\\\\"),
        paste0(" & ", paste(intervals, collapse = " & "), "\\\\"),
        if (i < 3L) "\\addlinespace" else character())
    }
  }
  scope <- if (geometry == "composition") paste0(
    " These are working-model numerical results; spherical angular inference",
    " remains outside the CAT(0) theorem.") else ""
  caption <- if (geometry == "wasserstein") paste0(
    "Wasserstein median statistic-to-95\\% reference-quantile ratios",
    " [interquartile ranges] over 100 independent repetitions at $m=300$",
    " per group. Mean--variance and angular ratios are pointwise at $x=0.50$;",
    " radial uses its marginal-law reference, with $N=9192$ independent",
    " training observations per group. Bold marks the test designed for each",
    " change. Ratios are not comparable effect sizes or estimates of power;",
    " brackets are not confidence intervals.") else paste0(name,
    " evidence ratios at $m=300$ per group: medians and interquartile ranges",
    " over 100 independent repetitions. Mean--variance and angular statistics",
    " use pointwise 95\\% reference quantiles at $x=0.50$; the single radial",
    " statistic uses its marginal-law reference, with $N=9192$ independent",
    " training observations per group.",
    " Bold marks the test designed for each change. Ratios are not comparable",
    " effect sizes or estimates of power; brackets are not confidence intervals.", scope)
  lines <- c(
    "% The input path and legacy label are preserved; this table now reports evidence, not rejection proportions.",
    "\\begin{table}[!htb]", "\\centering",
    "\\renewcommand{\\baselinestretch}{1.1}\\selectfont", "\\footnotesize",
    paste0("\\caption{", caption, "}"),
    paste0("\\label{tab:", tag, "-evidence-selectivity}"),
    paste0("\\label{tab:", tag, "-covariate-adjustment}"),
    "\\setlength{\\tabcolsep}{4pt}", "\\begin{tabular}{@{}lccc@{}}",
    "\\toprule", "Scenario & Mean--variance & Radial & Angular\\\\",
    "\\midrule", rows, "\\bottomrule", "\\end{tabular}", "\\end{table}")
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  writeLines(lines, file.path(output, paste0(stem, ".tex")))
  # Keep the earlier adjustment CSVs untouched; this new sidecar gives the
  # exact profile values underlying the replacement table.
  write.csv(selected, file.path(output, paste0(tag, "_evidence_selectivity.csv")),
    row.names = FALSE)
  invisible(selected)
}


# ======================================================================
# Wasserstein interpretation displays
# ======================================================================
make_wasserstein_interpretation_displays <- function(bundle, output) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2.")
  input <- file.path(bundle, "publication", "processed")
  profiles <- read.csv(file.path(input, "evidence_profiles.csv"),
                       stringsAsFactors = FALSE, check.names = FALSE)
  rates <- read.csv(file.path(input, "full_operating_characteristics.csv"),
                    stringsAsFactors = FALSE, check.names = FALSE)
  dir.create(output, recursive = TRUE, showWarnings = FALSE)

  # Supplementary profile: interpret the statistics, not competitor power.
  # Each statistic is divided by its own reference quantile. The log scale
  # makes ratios below one visible alongside large mean-variance ratios.
  scenarios <- c("Mean-risk", "Radial", "Directional")
  methods <- c("Mean\u2013variance", "Radial", "Angular")
  p <- profiles[profiles$geometry == "wasserstein", , drop = FALSE]
  stopifnot(setequal(unique(p$scenario), scenarios),
            setequal(unique(p$test), methods),
            all(is.finite(p$q25)), all(p$q25 > 0),
            all(p$q25 <= p$median), all(p$median <= p$q75))
  radial <- p[p$test == "Radial", , drop = FALSE]
  local <- p[p$test != "Radial", , drop = FALSE]
  stopifnot(nrow(radial) == 3L, all(is.na(radial$x)),
            !anyNA(local$x), !anyDuplicated(radial$scenario),
            !anyDuplicated(local[c("scenario", "test", "x")]))
  grid <- sort(unique(local$x))
  # Test 2 is marginal. Repeating its ONE ratio across x is a display device,
  # not a predictor-indexed residual test or a set of pointwise decisions.
  radial <- do.call(rbind, lapply(seq_len(nrow(radial)), function(i) {
    z <- radial[rep(i, length(grid)), , drop = FALSE]
    z$x <- grid
    z
  }))
  plotted <- rbind(local, radial)
  plotted$panel <- factor(plotted$scenario, levels = scenarios,
                         labels = c("Mean-risk change", "Radial-law change",
                                    "Directional change"))
  plotted$method <- factor(plotted$test, levels = methods,
                          labels = c("Mean-variance", "Radial", "Angular"))
  plotted <- plotted[order(plotted$panel, plotted$method, plotted$x), ]
  colours <- c("Mean-variance" = "#0072B2", "Radial" = "#D55E00",
               "Angular" = "#7B3294")
  figure <- ggplot2::ggplot(plotted, ggplot2::aes(
    x = x, y = median, colour = method, fill = method, linetype = method)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = q25, ymax = q75),
                        alpha = 0.14, colour = NA, show.legend = FALSE) +
    ggplot2::geom_hline(yintercept = 1, linetype = "dotted", colour = "black") +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::facet_wrap(~panel, nrow = 1) +
    ggplot2::scale_y_log10(breaks = c(0.01, 0.1, 1, 10, 100, 1000, 10000),
                          labels = c("0.01", "0.1", "1", "10", "100", "1,000", "10,000")) +
    ggplot2::scale_x_continuous(breaks = c(0.25, 0.50, 0.75)) +
    ggplot2::scale_colour_manual(values = colours) +
    ggplot2::scale_fill_manual(values = colours) +
    ggplot2::scale_linetype_manual(values = c("solid", "longdash", "dotdash")) +
    ggplot2::labs(x = "Predictor x", y = "Statistic / reference quantile",
                  colour = NULL, fill = NULL, linetype = NULL) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank(),
                   strip.background = ggplot2::element_rect(fill = "grey95"))
  ggplot2::ggsave(file.path(output, "main_wasserstein_feature_progression.pdf"),
                 figure, width = 9, height = 3.65,
                 device = publication_pdf_device())
  ggplot2::ggsave(file.path(output, "main_wasserstein_feature_progression.png"),
                 figure, width = 9, height = 3.65, dpi = 220)
  write.csv(plotted, file.path(output, "main_wasserstein_feature_progression.csv"),
            row.names = FALSE)

  # Preserve the earlier adjustment CSV as a numerical archive. Table 2 now
  # has a distinct role: feature-specific median/IQR evidence, not rates.
  selected <- c(methods, "Adjusted dbRDA", "RCIT (published HBE)",
                "Random-feature MMD", "Fr\u00e9chet ANOVA")
  null_rows <- rates[rates$geometry == "wasserstein" & rates$scenario == "Null" &
                     rates$n_eval_per_group == 300 & rates$method %in% selected, ]
  # Accommodate the literal completed-output scenario spelling without
  # guessing or changing the selected scientific scenario.
  if (nrow(null_rows) == 0L) {
    stop("No Null rows: inspect the completed-output scenario labels.")
  }
  stopifnot(nrow(null_rows) == 14L,
    !anyDuplicated(null_rows[c("method", "design")]),
    all(null_rows$replicate_count == 1000L),
    all(null_rows$applicable_count == 1000L), all(null_rows$missing_count == 0L))
  write.csv(null_rows, file.path(output, "main_wasserstein_covariate_adjustment.csv"),
            row.names = FALSE)
  table_data <- write_simulation_evidence_table(profiles, "wasserstein", output)
  invisible(list(figure_data = plotted, table_data = table_data))
}


# ======================================================================
# SPD and compositional comparisons
# ======================================================================
make_supplement_object_displays <- function(bundle, output) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2.")
  input <- file.path(bundle, "publication", "processed")
  read_summary <- function(name) read.csv(file.path(input, name),
    stringsAsFactors = FALSE, check.names = FALSE)
  profiles <- read_summary("evidence_profiles.csv")
  full <- read_summary("full_operating_characteristics.csv")
  sensitivity <- read_summary("sensitivity_operating_characteristics.csv")
  dir.create(output, recursive = TRUE, showWarnings = FALSE)

  # Every rate/interval comes directly from a completed experiment. Validate
  # its denominator and finite results before placing it in a display.
  check_rates <- function(d, repetitions) {
    stopifnot(nrow(d) > 0L, all(d$replicate_count == repetitions),
      all(d$applicable_count == repetitions), all(d$missing_count == 0L),
      all(is.finite(d$rejection_probability)),
      all(abs(d$rejection_probability - d$reject_count / repetitions) < 1e-12),
      all(d$ci_lower >= 0), all(d$ci_upper <= 1),
      all(d$ci_lower <= d$rejection_probability),
      all(d$rejection_probability <= d$ci_upper))
    invisible(d)
  }
  save_plot <- function(p, stem, width, height) {
    ggplot2::ggsave(file.path(output, paste0(stem, ".pdf")), p,
      width = width, height = height, device = publication_pdf_device())
    ggplot2::ggsave(file.path(output, paste0(stem, ".png")), p,
      width = width, height = height, dpi = 220)
  }

  for (geometry in c("wasserstein", "spd", "composition")) {
    tag <- c(wasserstein = "wass", spd = "spd", composition = "comp")[[geometry]]
    repetitions <- if (geometry == "composition") 200L else 1000L
    methods <- c("Mean\u2013variance", "Radial", "Angular")

    # Display 1: interpret all three proposed statistics on their OWN scales.
    # These are medians/IQRs, not confidence bands, effect sizes, or power.
    # The Wasserstein version is written by make_wasserstein_interpretation_displays().
    if (geometry != "wasserstein") {
    d <- profiles[profiles$geometry == geometry, , drop = FALSE]
    scenarios <- c("Mean-risk", "Radial", "Directional")
    stopifnot(setequal(unique(d$scenario), scenarios),
      setequal(unique(d$test), methods), all(is.finite(d$q25)),
      all(d$q25 > 0), all(d$q25 <= d$median), all(d$median <= d$q75))
    radial <- d[d$test == "Radial", , drop = FALSE]
    local <- d[d$test != "Radial", , drop = FALSE]
    stopifnot(nrow(radial) == 3L, all(is.na(radial$x)),
      !anyDuplicated(radial$scenario), !anyNA(local$x),
      !anyDuplicated(local[c("scenario", "test", "x")]))
    grid <- sort(unique(local$x))
    # Test 2 compares a marginal residual law. Its SINGLE ratio is repeated
    # for visual alignment; this is not a predictor-indexed residual test.
    radial <- do.call(rbind, lapply(seq_len(nrow(radial)), function(i) {
      z <- radial[rep(i, length(grid)), , drop = FALSE]
      z$x <- grid
      z
    }))
    d <- rbind(local, radial)
    d$panel <- factor(d$scenario, levels = scenarios, labels =
      c("Mean-risk change", "Radial-law change", "Directional change"))
    d$method <- factor(d$test, levels = methods,
      labels = c("Mean-variance", "Radial", "Angular"))
    d <- d[order(d$panel, d$method, d$x), ]
    colours <- c("Mean-variance" = "#0072B2", Radial = "#D55E00", Angular = "#7B3294")
    p <- ggplot2::ggplot(d, ggplot2::aes(x, median, colour = method,
      fill = method, linetype = method)) +
      ggplot2::geom_ribbon(ggplot2::aes(ymin = q25, ymax = q75),
        alpha = 0.14, colour = NA, show.legend = FALSE) +
      ggplot2::geom_hline(yintercept = 1, linetype = "dotted") +
      ggplot2::geom_line(linewidth = 0.8) +
      ggplot2::facet_wrap(~panel, nrow = 1) +
      ggplot2::scale_y_log10(breaks = c(0.01, 0.1, 1, 10, 100, 1000, 10000),
        labels = c("0.01", "0.1", "1", "10", "100", "1,000", "10,000")) +
      ggplot2::scale_x_continuous(breaks = c(0.25, 0.50, 0.75)) +
      ggplot2::scale_colour_manual(values = colours) +
      ggplot2::scale_fill_manual(values = colours) +
      ggplot2::scale_linetype_manual(values = c("solid", "longdash", "dotdash")) +
      ggplot2::labs(x = "Predictor x", y = "Statistic / reference quantile",
        colour = NULL, fill = NULL, linetype = NULL) +
      ggplot2::theme_bw(base_size = 12) +
      ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank(),
        strip.background = ggplot2::element_rect(fill = "grey95"))
    stem <- paste0("supplement_", tag, "_feature_progression")
    save_plot(p, stem, 9, 3.65)
    write.csv(d, file.path(output, paste0(stem, ".csv")), row.names = FALSE)
    }

    # Display 2: shared axes for scientifically specified comparison questions.
    # Risk/radial rows use the sensitivity study at m=400; directional rows
    # use the separate full study with 1000 repetitions at EVERY size.
    s <- sensitivity[sensitivity$geometry == geometry &
      sensitivity$n_eval_per_group == 400 &
      sensitivity$family %in% c("risk", "radial_local", "radial_broad"), ]
    stopifnot(nrow(s) == 32L, !anyDuplicated(s[c("effect_label", "method")]))
    check_rates(s, repetitions)
    s$panel <- ifelse(s$family == "risk", "Mean-variance\nRisk parameter delta",
      "Radial\nPerturbation parameter eta")
    s$series <- ifelse(s$family == "risk", "Risk difference",
      ifelse(grepl("w0.2", s$effect_label, fixed = TRUE), "Width 0.20",
      ifelse(grepl("w0.4", s$effect_label, fixed = TRUE), "Width 0.40", "Width 0.50")))
    stopifnot(all(s$family != "radial_broad" | s$series == "Width 0.50"),
      setequal(unique(s$method), c("proposed_test1", "adjusted_dbrda",
        "proposed_test2", "residual_cvm")))
    s$procedure <- ifelse(grepl("^proposed", s$method), "Proposed", "Comparator")
    s$x <- s$effect_strength
    columns <- c("x", "rejection_probability", "ci_lower", "ci_upper", "panel",
      "series", "procedure", "replicate_count")
    a <- full[full$geometry == geometry & full$design == "balanced" &
      full$scenario == "Directional" & full$method %in%
      c("Angular", "RCIT (published HBE)", "Random-feature MMD"), ]
    stopifnot(nrow(a) == 15L, !anyDuplicated(a[c("method", "n_eval_per_group")]))
    check_rates(a, 1000L)
    a$panel <- "Angular\nObservations per group"
    a$series <- ifelse(a$method == "Angular", "Angular",
      ifelse(a$method == "RCIT (published HBE)", "RCIT", "MMD (marginal)"))
    a$procedure <- ifelse(a$method == "Angular", "Proposed", "Comparator")
    a$x <- a$n_eval_per_group
    plotted <- rbind(s[, columns], a[, columns])
    plotted$panel <- factor(plotted$panel, levels =
      c("Mean-variance\nRisk parameter delta", "Radial\nPerturbation parameter eta",
        "Angular\nObservations per group"))
    plotted$curve <- interaction(plotted$series, plotted$procedure)
    p <- ggplot2::ggplot(plotted, ggplot2::aes(x, rejection_probability,
      colour = series, linetype = procedure, shape = procedure, group = curve)) +
      ggplot2::geom_hline(yintercept = 0.05, linetype = "dotted", colour = "grey45") +
      ggplot2::geom_line(linewidth = 0.7) +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = ci_lower, ymax = ci_upper),
        width = 0.006, linewidth = 0.4) +
      ggplot2::geom_point(size = 2.2) +
      ggplot2::facet_wrap(~panel, nrow = 1, scales = "free_x") +
      ggplot2::scale_colour_manual(values = c("Risk difference" = "#0072B2",
        "Width 0.20" = "#E69F00", "Width 0.40" = "#D55E00", "Width 0.50" = "#8B4513",
        Angular = "#009E73", RCIT = "#CC79A7", "MMD (marginal)" = "#444444")) +
      ggplot2::scale_linetype_manual(values = c(Proposed = "solid", Comparator = "dashed")) +
      ggplot2::scale_shape_manual(values = c(Proposed = 16, Comparator = 1)) +
      ggplot2::coord_cartesian(ylim = c(0, 1.02)) +
      ggplot2::labs(x = NULL, y = "Rejection proportion", colour = NULL,
        linetype = NULL, shape = NULL) +
      ggplot2::theme_bw(base_size = 14) +
      ggplot2::theme(legend.position = "bottom", legend.box = "vertical",
        panel.grid.minor = ggplot2::element_blank(),
        strip.background = ggplot2::element_rect(fill = "grey95")) +
      ggplot2::guides(colour = ggplot2::guide_legend(nrow = 2),
        linetype = ggplot2::guide_legend(nrow = 1))
    stem <- if (geometry == "wasserstein") {
      "main_wasserstein_risk_radial_sensitivity"
    } else {
      paste0("supplement_", tag, "_risk_radial_directional_comparison")
    }
    save_plot(p, stem, 10.5, 4.4)
    write.csv(plotted, file.path(output, paste0(stem, ".csv")), row.names = FALSE)

    # Preserve adjustment summaries, but replace the displayed table with
    # feature-specific median/IQR evidence. Rejection curves remain separate.
    if (geometry != "wasserstein") {
      selected <- c(methods, "Adjusted dbRDA", "RCIT (published HBE)",
        "Random-feature MMD", "Fr\u00e9chet ANOVA")
      t <- full[full$geometry == geometry & full$scenario == "Null" &
        full$n_eval_per_group == 300 & full$method %in% selected, ]
      stopifnot(nrow(t) == 14L, !anyDuplicated(t[c("method", "design")]))
      check_rates(t, 1000L)
      stem <- paste0("supplement_", tag, "_covariate_adjustment")
      write.csv(t, file.path(output, paste0(stem, ".csv")), row.names = FALSE)
      write_simulation_evidence_table(profiles, geometry, output)
    }
    message("Produced matched profiles, competitor comparisons, and evidence table for ", geometry, ".")
  }
  invisible(NULL)
}


# ======================================================================
# Wasserstein proposed-test size and power
# ======================================================================
make_main_wasserstein_size_power <- function(bundle, output) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2.")
  d <- read.csv(file.path(bundle, "publication", "processed",
    "full_operating_characteristics.csv"), check.names = FALSE)
  methods <- c("Mean\u2013variance", "Radial", "Angular")
  scenarios <- c("Null", "Mean-risk", "Radial", "Directional")
  d <- d[d$geometry == "wasserstein" & d$design == "balanced" &
    d$method %in% methods & d$scenario %in% scenarios, , drop = FALSE]
  stopifnot(nrow(d) == 60L, !anyDuplicated(d[c("scenario", "method",
    "n_eval_per_group")]), all(d$replicate_count == 1000L),
    all(d$applicable_count == 1000L), all(d$missing_count == 0L),
    setequal(unique(d$n_eval_per_group), c(50L, 100L, 200L, 300L, 400L)),
    all(abs(d$rejection_probability - d$reject_count / 1000) < 1e-12),
    all(d$ci_lower <= d$rejection_probability),
    all(d$ci_upper >= d$rejection_probability))
  d$panel <- factor(d$scenario, levels = scenarios, labels =
    c("Common conditional law", "Mean-risk change", "Radial-law change",
      "Directional change"))
  d$method <- factor(d$method, levels = methods, labels =
    c("Mean-variance", "Radial", "Angular"))
  d <- d[order(d$panel, d$method, d$n_eval_per_group), ]
  # Anchor each panel at zero. Use an enlarged null scale so size distortion
  # remains visible; all alternative panels share the 0--1 probability scale.
  bounds <- data.frame(panel = rep(levels(d$panel), each = 2L),
    n_eval_per_group = 50, y = c(0, .21, 0, 1, 0, 1, 0, 1))
  bounds$panel <- factor(bounds$panel, levels = levels(d$panel))
  p <- ggplot2::ggplot(d, ggplot2::aes(n_eval_per_group,
    rejection_probability, colour = method, shape = method, linetype = method)) +
    ggplot2::geom_blank(data = bounds,
      ggplot2::aes(n_eval_per_group, y), inherit.aes = FALSE) +
    ggplot2::geom_hline(yintercept = .05, linetype = "dotted", colour = "grey35") +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = ci_lower, ymax = ci_upper),
      width = 10, linewidth = .4, alpha = .75) +
    ggplot2::geom_line(linewidth = .7) + ggplot2::geom_point(size = 1.8) +
    ggplot2::facet_wrap(~panel, nrow = 1, scales = "free_y") +
    ggplot2::scale_x_continuous(breaks = c(50, 100, 200, 300, 400)) +
    ggplot2::scale_y_continuous(breaks = function(lim)
      if (lim[2] < .3) c(0, .05, .10, .15, .20) else c(0, .25, .50, .75, 1),
      expand = ggplot2::expansion(mult = c(.02, .03))) +
    ggplot2::scale_colour_manual(values = c("#0072B2", "#D55E00", "#009E73")) +
    ggplot2::scale_shape_manual(values = c(16, 17, 15)) +
    ggplot2::scale_linetype_manual(values = c("solid", "longdash", "dotdash")) +
    ggplot2::labs(x = "Evaluation observations per group", y = "Rejection proportion",
      colour = NULL, shape = NULL, linetype = NULL) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(legend.position = "bottom", panel.grid.minor =
      ggplot2::element_blank(), strip.text = ggplot2::element_text(size = 10),
      strip.background = ggplot2::element_rect(fill = "grey95"))
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  stem <- file.path(output, "main_wasserstein_proposed_size_power")
  ggplot2::ggsave(paste0(stem, ".pdf"), p, width = 9, height = 2.8,
    device = publication_pdf_device())
  ggplot2::ggsave(paste0(stem, ".png"), p, width = 9, height = 2.8, dpi = 240)
  write.csv(d, paste0(stem, ".csv"), row.names = FALSE)
  invisible(d)
}

write_manuscript_asset_inventory <- function(bundle) {
  manuscript_root <- file.path(bundle, "publication", "manuscript_assets")
  required_comparisons <- c(
    "main_wasserstein_proposed_size_power.pdf",
    "main_wasserstein_risk_radial_sensitivity.pdf",
    "main_wasserstein_feature_progression.pdf",
    "supplement_spd_feature_progression.pdf",
    "supplement_comp_feature_progression.pdf",
    "supplement_all_geometries_all_methods.pdf",
    "supplement_t12_null_calibration.pdf",
    "supplement_t12_mean_variance_sensitivity.pdf",
    "supplement_t12_radial_sensitivity.pdf"
  )
  missing <- required_comparisons[!file.exists(
    file.path(manuscript_root, "comparisons", required_comparisons)
  )]
  if (length(missing)) {
    report_abort("Missing current-manuscript comparison asset(s): %s",
                 paste(missing, collapse = ", "))
  }
  files <- list.files(manuscript_root, recursive = TRUE, full.names = TRUE)
  files <- files[!dir.exists(files)]
  root_prefix <- paste0(normalizePath(manuscript_root, mustWork = TRUE),
                        .Platform$file.sep)
  relative <- substring(normalizePath(files, mustWork = TRUE),
                        nchar(root_prefix) + 1L)
  inventory <- data.frame(
    manuscript_relative_path = relative,
    bytes = unname(file.info(files)$size),
    md5 = unname(tools::md5sum(files)),
    stringsAsFactors = FALSE
  )
  inventory <- inventory[order(inventory$manuscript_relative_path), , drop = FALSE]
  atomic_write_csv(inventory, file.path(bundle, "publication", "audits",
                                        "manuscript_asset_inventory.csv"))
  invisible(inventory)
}


# Run only after the six full simulation jobs have completed.
reproduce_main <- function() {
  if (length(commandArgs(trailingOnly = TRUE))) {
    stop("Usage: Rscript --vanilla reproduce_figures.R")
  }
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  root <- dirname(normalizePath(sub("^--file=", "", file_arg[1L]), mustWork = TRUE))
  collect_and_report_simulations(root, strict = TRUE)
  output <- file.path(root, "publication", "manuscript_assets", "comparisons")
  make_wasserstein_interpretation_displays(root, output)
  make_supplement_object_displays(root, output)
  make_main_wasserstein_size_power(root, output)
  write_manuscript_asset_inventory(root)
  message("Figures and tables: ", file.path(root, "publication"))
}

if (sys.nframe() == 0L) reproduce_main()

