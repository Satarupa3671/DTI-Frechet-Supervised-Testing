#!/usr/bin/env Rscript
# Read-only recovery of v1/v2 task checkpoints.  The source run directory is
# never modified; all reports and exports go to a separate destination.

t12_recovery_root <- function() {
  argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (!length(argument)) stop("Run this entry point with Rscript.")
  dirname(dirname(normalizePath(sub("^--file=", "", argument[1L]),
                                mustWork = TRUE)))
}

t12_canonical_candidate <- function(path) {
  path <- path.expand(path)
  if (!grepl("^/", path)) path <- file.path(getwd(), path)
  probe <- path
  suffix <- character()
  while (!file.exists(probe)) {
    parent <- dirname(probe)
    if (identical(parent, probe)) stop("Cannot resolve path: ", path)
    suffix <- c(basename(probe), suffix)
    probe <- parent
  }
  answer <- normalizePath(probe, mustWork = TRUE)
  for (component in suffix) {
    if (!nzchar(component) || component == ".") next
    answer <- if (component == "..") dirname(answer) else file.path(answer, component)
    # A previously missing component can be cancelled by `..`, exposing a
    # later existing symlink. Resolve again whenever the constructed prefix
    # exists so `missing/../alias/new` cannot bypass the source-tree guard.
    if (file.exists(answer)) answer <- normalizePath(answer, mustWork = TRUE)
  }
  answer
}

t12_recovery_arguments <- function(arguments) {
  reps_argument <- grep("^--reps=", arguments, value = TRUE)
  balanced <- "--balanced" %in% arguments || length(reps_argument) > 0L
  if (length(reps_argument) > 1L) stop("Supply at most one --reps=N option.")
  cap <- if (length(reps_argument)) {
    value <- suppressWarnings(as.numeric(sub("^--reps=", "", reps_argument)))
    if (length(value) != 1L || !is.finite(value) || value < 1L ||
        value != floor(value)) stop("--reps must be a positive integer.")
    as.integer(value)
  } else NULL
  positional <- arguments[!grepl("^--", arguments)]
  if (!length(positional) || length(positional) > 2L) {
    stop("Usage: Rscript R/export_test12_checkpoints.R INPUT [OUTPUT] [--balanced] [--reps=N]")
  }
  input <- normalizePath(positional[1L], mustWork = TRUE)
  output <- if (length(positional) == 2L) positional[2L] else file.path(
    getwd(), paste0("recovered_test12_", format(Sys.time(), "%Y%m%d_%H%M%S")))
  output <- t12_canonical_candidate(output)
  if (identical(input, output) || startsWith(output, paste0(input, .Platform$file.sep))) {
    stop("OUTPUT must be separate from INPUT; checkpoint recovery is read-only.")
  }
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  output <- normalizePath(output, mustWork = TRUE)
  list(input = input, output = output, balanced = balanced, cap = cap)
}

t12_recovery_geometry_dirs <- function(input) {
  if (file.exists(file.path(input, "manifest.rds"))) return(input)
  candidates <- file.path(input, c("wasserstein", "spd", "composition"))
  candidates[file.exists(file.path(candidates, "manifest.rds"))]
}

t12_recovery_checkpoints <- function(source, manifest, tasks) {
  checkpoint_dir <- file.path(source, "checkpoints")
  files <- c(list.files(checkpoint_dir, "^batch_[0-9]+[.]rds$", full.names = TRUE),
             list.files(file.path(checkpoint_dir, "tasks"), "[.]rds$", full.names = TRUE))
  files <- sort(files)
  if (!length(files)) stop("No checkpoint files found in ", checkpoint_dir)
  checkpoints <- lapply(files, readRDS)
  for (i in seq_along(checkpoints)) {
    checkpoint <- checkpoints[[i]]
    if (!is.list(checkpoint) ||
        !identical(checkpoint$fingerprint, manifest$fingerprint)) {
      stop("Malformed or fingerprint-mismatched checkpoint: ", files[i])
    }
    ids <- as.character(checkpoint$task_ids)
    rows <- checkpoint$rows
    if (!length(ids) || !is.data.frame(rows) || !"task_id" %in% names(rows) ||
        !"method" %in% names(rows) || nrow(rows) != 2L * length(ids) ||
        !setequal(unique(as.character(rows$task_id)), ids) ||
        any(table(rows$task_id) != 2L) ||
        anyDuplicated(paste(rows$task_id, rows$method, sep = "\r"))) {
      stop("Checkpoint does not contain exactly two unique paired rows per task: ",
           files[i])
    }
  }
  ids <- unlist(lapply(checkpoints, `[[`, "task_ids"), use.names = FALSE)
  ids <- as.character(ids)
  if (anyDuplicated(ids)) stop("Duplicate task IDs occur across checkpoint files.")
  if (any(!ids %in% tasks$task_id)) stop("Foreign task IDs occur in checkpoints.")
  raw <- do.call(rbind, lapply(checkpoints, `[[`, "rows"))
  if (nrow(raw) != 2L * length(ids) ||
      any(table(raw$task_id) != 2L) ||
      anyDuplicated(paste(raw$task_id, raw$method, sep = "\r"))) {
    stop("Recovered method rows are not uniquely paired by task and method.")
  }
  effects <- manifest$definition$effects
  target_by_effect <- setNames(vapply(effects$target, t12_target, character(1L)),
                               effects$effect_id)
  task_position <- match(as.character(raw$task_id), tasks$task_id)
  expected_target <- unname(target_by_effect[as.character(
    tasks$effect_id[task_position])])
  allowed_proposed <- ifelse(expected_target == "test1", "proposed_test1",
                             "proposed_test2")
  allowed_comparator <- ifelse(expected_target == "test1", "adjusted_dbrda",
                               "residual_cvm")
  if (any(as.character(raw$method) != allowed_proposed &
          as.character(raw$method) != allowed_comparator)) {
    stop("At least one task does not contain its exact expected paired methods.")
  }
  metadata <- list(effect_id = tasks$effect_id[task_position],
                   n_index = tasks$n_index[task_position],
                   replicate = tasks$replicate[task_position],
                   n_eval_per_group = tasks$n_per_group[task_position])
  for (name in intersect(names(metadata), names(raw))) {
    if (any(as.character(raw[[name]]) != as.character(metadata[[name]]))) {
      stop("Recovered row metadata disagrees with the manifest for field ", name, ".")
    }
  }
  if ("target" %in% names(raw)) {
    observed_target <- unname(vapply(raw$target, t12_target, character(1L)))
    if (!identical(observed_target, expected_target)) {
      stop("Recovered row targets disagree with the manifest task/effect registry.")
    }
  }
  list(files = files, task_ids = ids, raw = raw)
}

t12_recovery_normalize_raw <- function(raw, manifest, geometry) {
  effects <- manifest$definition$effects
  add_from_effect <- function(name, default = NA) {
    if (!name %in% names(raw) && name %in% names(effects)) {
      raw[[name]] <<- effects[[name]][match(raw$effect_id, effects$effect_id)]
    } else if (!name %in% names(raw)) raw[[name]] <<- default
  }
  if (!"geometry" %in% names(raw)) raw$geometry <- geometry
  for (name in c("target", "family", "effect_strength", "width_fraction")) {
    add_from_effect(name)
  }
  raw$target <- vapply(raw$target, t12_target, character(1L))
  if (!"test_name" %in% names(raw)) {
    raw$test_name <- vapply(raw$target, t12_test_label, character(1L))
  }
  if (!"method_label" %in% names(raw)) {
    raw$method_label <- unname(t12_method_labels()[raw$method])
  }
  if (!"mode" %in% names(raw)) raw$mode <- manifest$definition$configuration$mode
  defaults <- list(population_truth = NA_character_,
                   population_estimand = "unknown-v1-recovery",
                   population_applicability = NA_character_,
                   population_label = NA_character_, method_seconds = NA_real_,
                   optimizer_max_stationarity = NA_real_,
                   optimizer_max_net_excess = NA_real_)
  for (name in names(defaults)) if (!name %in% names(raw)) raw[[name]] <- defaults[[name]]
  if (!"execution_backend" %in% names(raw)) raw$execution_backend <- "legacy-R"
  if (!"fast_definition_md5" %in% names(raw)) raw$fast_definition_md5 <- NA_character_
  if (!"fast_comparator_md5" %in% names(raw)) raw$fast_comparator_md5 <- NA_character_
  raw
}

t12_recovery_write_set <- function(raw, cfg, output, status, prefix,
                                   geometry, plots = FALSE) {
  raw <- raw[order(raw$effect_id, raw$n_index, raw$replicate, raw$method), ]
  rownames(raw) <- NULL
  raw$run_status <- status
  summaries <- t12_summarize(raw, cfg)
  summaries$summary$run_status <- status
  summaries$paired$run_status <- status
  t12_write_csv(raw, file.path(output, paste0(prefix, "paired_raw_results.csv")))
  t12_write_csv(summaries$summary,
                file.path(output, paste0(prefix, "rejection_summary.csv")))
  t12_write_csv(summaries$paired,
                file.path(output, paste0(prefix, "paired_rejection_differences.csv")))
  if (plots && requireNamespace("ggplot2", quietly = TRUE)) {
    plot_output <- file.path(output, paste0(prefix, "figures"))
    dir.create(plot_output, recursive = TRUE, showWarnings = FALSE)
    # t12_plots expects the figures subdirectory below its output root.
    temporary_root <- file.path(output, paste0(prefix, "plots"))
    dir.create(file.path(temporary_root, "figures"), recursive = TRUE,
               showWarnings = FALSE)
    t12_plots(summaries$summary, summaries$paired, cfg, temporary_root)
  }
  invisible(summaries)
}

t12_recover_geometry <- function(source, output, balanced, cap) {
  manifest <- readRDS(file.path(source, "manifest.rds"))
  if (!is.list(manifest) || is.null(manifest$fingerprint) ||
      is.null(manifest$definition$tasks)) stop("Malformed manifest in ", source)
  tasks <- manifest$definition$tasks
  if (!is.data.frame(tasks) || anyDuplicated(tasks$task_id)) {
    stop("Manifest task registry is malformed or duplicated in ", source)
  }
  geometry <- if (!is.null(manifest$definition$geometry)) {
    as.character(manifest$definition$geometry)
  } else basename(source)
  destination <- file.path(output, geometry)
  destination_check <- t12_canonical_candidate(destination)
  source_check <- normalizePath(source, mustWork = TRUE)
  if (identical(destination_check, source_check) ||
      startsWith(destination_check, paste0(source_check, .Platform$file.sep))) {
    stop("Recovery destination would modify the source geometry directory: ",
         destination_check)
  }
  dir.create(destination, recursive = TRUE, showWarnings = FALSE)
  recovered <- t12_recovery_checkpoints(source, manifest, tasks)
  raw <- t12_recovery_normalize_raw(recovered$raw, manifest, geometry)
  missing <- tasks[!tasks$task_id %in% recovered$task_ids, , drop = FALSE]
  t12_write_csv(missing, file.path(destination, "missing_task_report.csv"))
  cfg <- manifest$definition$configuration
  if (is.null(cfg$repetitions)) cfg$repetitions <- max(tasks$replicate)
  cfg$n_grid <- sort(unique(tasks$n_per_group))
  t12_recovery_write_set(raw, cfg, destination, "PARTIAL",
                         "all_available_PARTIAL_", geometry, plots = FALSE)
  validation <- data.frame(
    geometry = geometry, source = source,
    fingerprint = manifest$fingerprint,
    checkpoint_files = length(recovered$files),
    planned_tasks = nrow(tasks), available_tasks = length(recovered$task_ids),
    missing_tasks = nrow(missing), available_method_rows = nrow(raw),
    unique_task_ids = !anyDuplicated(recovered$task_ids),
    exactly_two_rows_per_task = nrow(raw) == 2L * length(recovered$task_ids),
    original_study_status = if (nrow(missing)) "PARTIAL" else "COMPLETE",
    execution_backend = paste(sort(unique(raw$execution_backend)), collapse = ";"),
    recovered_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
    stringsAsFactors = FALSE)
  t12_write_csv(validation, file.path(destination, "recovery_validation.csv"))
  t12_write_rds(list(source_manifest = manifest, validation = validation),
                file.path(destination, "recovery_validation.rds"))

  if (balanced) {
    planned_reps <- sort(unique(tasks$replicate))
    complete_by_rep <- vapply(planned_reps, function(replicate) {
      ids <- tasks$task_id[tasks$replicate == replicate]
      length(ids) > 0L && all(ids %in% recovered$task_ids)
    }, logical(1L))
    first_missing <- which(!complete_by_rep)[1L]
    prefix_reps <- if (is.na(first_missing)) length(planned_reps) else first_missing - 1L
    if (!is.null(cap)) prefix_reps <- min(prefix_reps, cap)
    if (prefix_reps < 1L) {
      stop("No complete replicate prefix is recoverable for ", geometry)
    }
    selected_ids <- tasks$task_id[tasks$replicate <= prefix_reps]
    balanced_raw <- raw[raw$task_id %in% selected_ids, , drop = FALSE]
    if (length(unique(balanced_raw$task_id)) != length(selected_ids) ||
        nrow(balanced_raw) != 2L * length(selected_ids) ||
        anyDuplicated(paste(balanced_raw$task_id, balanced_raw$method, sep = "\r"))) {
      stop("Balanced-prefix invariant failed for ", geometry)
    }
    balanced_cfg <- cfg
    balanced_cfg$repetitions <- prefix_reps
    t12_recovery_write_set(balanced_raw, balanced_cfg, destination,
                           "BALANCED_COMPLETE", "balanced_prefix_", geometry,
                           plots = TRUE)
    cells <- unique(tasks[c("effect_id", "n_index", "n_per_group")])
    cells$required_prefix_repetitions <- prefix_reps
    cells$available_prefix_repetitions <- vapply(seq_len(nrow(cells)), function(i) {
      ids <- tasks$task_id[tasks$effect_id == cells$effect_id[i] &
                           tasks$n_index == cells$n_index[i] &
                           tasks$replicate <= prefix_reps]
      sum(ids %in% recovered$task_ids)
    }, integer(1L))
    cells$prefix_complete <- cells$available_prefix_repetitions == prefix_reps
    t12_write_csv(cells, file.path(destination, "balanced_prefix_cell_audit.csv"))
    evidence <- list(
      source_fingerprint = manifest$fingerprint,
      original_planned_repetitions = max(tasks$replicate),
      first_incomplete_replicate = if (is.na(first_missing)) NA_integer_ else planned_reps[first_missing],
      largest_complete_contiguous_prefix = if (is.na(first_missing)) length(planned_reps) else first_missing - 1L,
      requested_cap = cap, exported_balanced_repetitions = prefix_reps,
      selection_rule = paste("Largest contiguous replicate prefix complete in every planned",
                             "effect-by-sample-size cell, optionally capped before inspecting outcomes."),
      original_study_status = validation$original_study_status,
      balanced_export_status = "BALANCED_COMPLETE",
      original_partial_rows_preserved = nrow(raw),
      balanced_rows = nrow(balanced_raw),
      execution_backend = paste(sort(unique(raw$execution_backend)), collapse = ";"))
    t12_write_rds(evidence, file.path(destination, "balanced_recovery_manifest.rds"))
    printable <- vapply(evidence, function(x) paste(x, collapse = ";"), character(1L))
    t12_write_csv(data.frame(field = names(printable), value = unname(printable),
                             stringsAsFactors = FALSE),
                  file.path(destination, "balanced_recovery_manifest.csv"))
  }
  message(geometry, ": recovered ", length(recovered$task_ids), "/",
          nrow(tasks), " tasks to ", destination)
}

t12_recovery_main <- function(package_root) {
  source(file.path(package_root, "R", "test12_methods.R"), local = .GlobalEnv)
  source(file.path(package_root, "R", "run_test12_sensitivity.R"),
         local = .GlobalEnv)
  arguments <- t12_recovery_arguments(commandArgs(TRUE))
  sources <- t12_recovery_geometry_dirs(arguments$input)
  if (!length(sources)) stop("INPUT contains no geometry manifest.rds files.")
  for (source in sources) {
    t12_recover_geometry(source, arguments$output,
                         arguments$balanced, arguments$cap)
  }
  message("Read-only recovery complete: ", arguments$output)
}

if (sys.nframe() == 0L) t12_recovery_main(t12_recovery_root())
