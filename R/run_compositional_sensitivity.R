#!/usr/bin/env Rscript
# Mean-variance/radial sensitivity study: configuration, paired Monte Carlo tasks,
# restartable parallel execution, uncertainty summaries, and comparison plots.
# No legacy automatic driver or Test 3 procedure is executed.

t12_script_root <- function() {
  argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (!length(argument)) stop("Run this entry point with Rscript.")
  dirname(dirname(normalizePath(sub("^--file=", "", argument[1L]),
                                mustWork = TRUE)))
}

t12_integer_env <- function(name, default, minimum = 1L, maximum = 10000L) {
  value <- Sys.getenv(name, "")
  if (!nzchar(value)) return(as.integer(default))
  answer <- suppressWarnings(as.numeric(value))
  if (length(answer) != 1L || !is.finite(answer) || answer != floor(answer) ||
      answer < minimum || answer > maximum) {
    stop(name, " must be an integer in [", minimum, ",", maximum, "].")
  }
  as.integer(answer)
}

t12_configuration <- function() {
  mode <- tolower(Sys.getenv("T12_MODE", "full"))
  if (!mode %in% c("full", "smoke")) stop("T12_MODE must be full or smoke.")
  full <- identical(mode, "full")
  allocated <- t12_integer_env("SLURM_CPUS_PER_TASK", 0L, 0L, 1024L)
  workers <- t12_integer_env("SIM_CORES", if (allocated > 0L) allocated else 2L,
                             1L, 1024L)
  if (allocated > 0L && workers > allocated) {
    stop("SIM_CORES exceeds SLURM_CPUS_PER_TASK; no CPU oversubscription allowed.")
  }
  if (.Platform$OS.type == "windows" && workers > 1L) {
    stop("The persistent fork runner requires Linux/macOS; use SIM_CORES=1 on Windows.")
  }
  fast_backend <- tolower(Sys.getenv("T12_FAST_BACKEND", "native"))
  if (!fast_backend %in% c("native", "reference", "auto")) {
    stop("T12_FAST_BACKEND must be native, reference, or auto.")
  }
  # Reference budgets are fixed by mode, not inherited from legacy SIM flags.
  # T12_REPS can change data repetitions; its actual value is always recorded.
  list(mode = mode, alpha = 0.05,
       repetitions = t12_integer_env("T12_REPS", if (full) 200L else 2L),
       n_grid = if (full) c(50L, 100L, 200L, 300L, 400L) else 20L,
       gaussian_draws = if (full) 1200L else 39L,
       bridge_draws = if (full) 20000L else 199L,
       bridge_intervals = if (full) 8192L else 256L,
       permutations = if (full) 999L else 39L,
       x_grid = c(0.25, 0.50, 0.75), workers = workers,
       batch_size = t12_integer_env("T12_BATCH_SIZE", 40L,
                                   1L, 1000L),
       task_limit = t12_integer_env("T12_TASK_LIMIT", 0L, 0L, 1000000L),
       export_seconds = t12_integer_env("T12_EXPORT_SECONDS", 300L, 1L, 86400L),
       export_tasks = t12_integer_env("T12_EXPORT_TASKS", 1000L, 1L, 1000000L),
       fast_backend = fast_backend,
       study_version = "test12_sensitivity_v2_fast",
       training_rule = "independent N=ceiling(m^1.6) per group",
       seed_version = "mixed_radix_v1")
}

# Mixed-radix injection, disjoint from the legacy seed range [1e8,4.072e8).
# Radices reserve 3 geometries, 64 effects, 10 sizes, 10,000 replicates, 8 streams.
# Distinct seed integers remove seed collisions; they are not a mathematical
# assertion that a pseudorandom generator supplies independent random numbers.
t12_task_seed <- function(geometry, effect_id, n_index, replicate, stream) {
  g <- match(geometry, c("wasserstein", "spd", "composition"))
  values <- c(g, effect_id, n_index, replicate, stream)
  if (anyNA(values) || any(values != floor(values)) ||
      effect_id < 1L || effect_id > 64L || n_index < 1L || n_index > 10L ||
      replicate < 1L || replicate > 10000L || stream < 0L || stream > 7L) {
    stop("Invalid seed coordinates.")
  }
  as.integer(1000000000 +
    (((((g - 1) * 64 + effect_id - 1) * 10 + n_index - 1) * 10000 +
        replicate - 1) * 8 + stream))
}

t12_bridge_seed <- function(geometry) {
  as.integer(1900000000 + match(geometry,
                              c("wasserstein", "spd", "composition")))
}

t12_write_rds <- function(object, path) {
  temporary <- tempfile(".checkpoint-", tmpdir = dirname(path))
  on.exit(if (file.exists(temporary)) unlink(temporary), add = TRUE)
  saveRDS(object, temporary, version = 3L)
  if (!file.rename(temporary, path)) stop("Atomic rename failed for ", path)
}

t12_write_csv <- function(object, path) {
  temporary <- tempfile(".csv-", tmpdir = dirname(path))
  on.exit(if (file.exists(temporary)) unlink(temporary), add = TRUE)
  write.csv(object, temporary, row.names = FALSE, na = "")
  if (!file.rename(temporary, path)) stop("Atomic CSV rename failed for ", path)
}

t12_effects_for_mode <- function(cfg) {
  effects <- t12_effect_grid()
  stopifnot(is.data.frame(effects), !anyDuplicated(effects$effect_id))
  if (cfg$mode == "full") return(effects)
  # Smoke covers both nulls and each alternative family, not inferential power.
  take <- effects$family == "null" |
    (effects$family %in% c("risk", "location") &
       effects$effect_strength == ave(effects$effect_strength, effects$family, FUN = max)) |
    (effects$family %in% c("radial_local", "radial_broad") &
       effects$effect_strength == 1 & effects$width_fraction %in% c(0.2, 0.5))
  effects[take, , drop = FALSE]
}

t12_task_grid <- function(cfg, effects) {
  grid <- expand.grid(effect_id = effects$effect_id,
                      n_index = seq_along(cfg$n_grid),
                      replicate = seq_len(cfg$repetitions),
                      KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  grid$n_per_group <- cfg$n_grid[grid$n_index]
  grid$task_id <- sprintf("e%02d_n%02d_r%05d", grid$effect_id,
                          grid$n_index, grid$replicate)
  # Spread early checkpoints across cells, giving visible progress throughout
  # the design. Task seeds never depend on execution order or worker count.
  grid <- grid[order(grid$replicate, grid$n_index, grid$effect_id), ]
  rownames(grid) <- NULL
  grid
}

t12_code_manifest <- function(package_root) {
  files <- list.files(file.path(package_root, "R"), "[.](R|c)$",
                      full.names = TRUE)
  shared_names <- c(
    "wasserstein_intrinsic_rigorous_final.R",
    "spd_log_cholesky_intrinsic_rigorous_final.R",
    "compositional_sphere_intrinsic_rigorous_final.R",
    "intrinsic_limit_critical_values.R",
    "literature_comparators.R",
    "simulation_design_helpers.R",
    "run_competitor_benchmarks.R"
  )
  shared_files <- file.path(package_root, "R", shared_names)
  if (any(!file.exists(shared_files))) {
    stop("The shared three-test R core is incomplete.")
  }
  files <- sort(unique(files[file.exists(files) & !dir.exists(files)]))
  relative <- paste0("R/", basename(files))
  ordering <- order(relative)
  files <- files[ordering]
  relative <- relative[ordering]
  data.frame(file = relative, md5 = unname(tools::md5sum(files)),
             stringsAsFactors = FALSE)
}

t12_manifest <- function(package_root, cfg, geometry, effects, tasks) {
  execution_names <- c("workers", "batch_size", "task_limit",
                       "export_seconds", "export_tasks")
  scientific <- cfg[setdiff(names(cfg), execution_names)]
  code <- t12_code_manifest(package_root)
  definition <- list(configuration = scientific, geometry = geometry,
                     effects = effects, tasks = tasks, code = code,
                     R_version = as.character(getRversion()))
  list(fingerprint = t12_object_md5(definition), definition = definition,
       created_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
       execution = cfg[intersect(execution_names, names(cfg))])
}

t12_one_task <- function(task, effects, cfg, geometry, core) {
  warnings <- character()
  tryCatch(withCallingHandlers({
    effect <- effects[match(task$effect_id, effects$effect_id), , drop = FALSE]
    streams <- lapply(0:3, function(s) t12_task_seed(
      geometry, task$effect_id, task$n_index, task$replicate, s))
    names(streams) <- c("evaluation", "training", "test1_reference", "comparator")
    streams$bridge_reference <- t12_bridge_seed(geometry)
    evaluation <- t12_generate(core, geometry, task$n_per_group, effect,
                                streams$evaluation)
    target <- t12_target(effect$target)
    training <- if (target == "test2") {
      t12_generate(core, geometry, ceiling(task$n_per_group^1.6), effect,
                    streams$training)
    } else NULL
    result <- t12_run_pair(core, geometry, target, evaluation, training,
                           cfg, streams)
    if (!is.data.frame(result) || nrow(result) != 2L) {
      stop("Every task must return exactly two paired method rows.")
    }
    # Invalid or nonapplicable results are explicit failures, never nonrejections.
    if (any(!is.finite(result$statistic)) || any(!is.finite(result$p_value)) ||
        any(result$p_value < 0 | result$p_value > 1) || anyNA(result$reject)) {
      stop("Nonfinite/nonapplicable method output; inspect the saved error.")
    }
    truth <- do.call(rbind, lapply(result$method, function(method) {
      t12_truth(geometry, method, effect)
    }))
    for (name in names(truth)) {
      result[[paste0("population_", name)]] <- truth[[name]]
    }
    for (name in setdiff(names(effect), "target")) result[[name]] <- effect[[name]]
    result$task_id <- task$task_id
    result$n_index <- task$n_index
    result$replicate <- task$replicate
    result$mode <- cfg$mode
    result$evaluation_seed <- streams$evaluation
    result$training_seed <- if (target == "test2") streams$training else NA_integer_
    result$test1_reference_seed <- if (target == "test1") streams$test1_reference else NA_integer_
    result$comparator_seed <- streams$comparator
    result$bridge_reference_seed <- if (target == "test2") streams$bridge_reference else NA_integer_
    result$execution_backend <- if (exists(".t12_fast_backend", envir = core,
                                           inherits = FALSE)) {
      paste(as.character(core$.t12_fast_backend), collapse = ";")
    } else "reference"
    result$fast_definition_md5 <- if (exists(".t12_fast_definition_md5", envir = core,
                                             inherits = FALSE)) {
      paste(as.character(core$.t12_fast_definition_md5), collapse = ";")
    } else NA_character_
    result$fast_comparator_md5 <- if (exists(".t12_fast_comparator_md5", envir = core,
                                             inherits = FALSE)) {
      paste(as.character(core$.t12_fast_comparator_md5), collapse = ";")
    } else NA_character_
    result$warnings <- paste(unique(warnings), collapse = " | ")
    list(ok = TRUE, task_id = task$task_id, rows = result)
  }, warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }), error = function(e) {
    list(ok = FALSE, task_id = task$task_id,
         error = conditionMessage(e), warnings = paste(unique(warnings), collapse = " | "))
  })
}

t12_wilson <- function(k, n) {
  z <- qnorm(0.975); p <- k / n
  denominator <- 1 + z^2 / n
  centre <- (p + z^2 / (2 * n)) / denominator
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / denominator
  c(lower = max(0, centre - half), upper = min(1, centre + half))
}

t12_summarize <- function(raw, cfg) {
  key <- interaction(raw$geometry, raw$effect_id, raw$n_eval_per_group,
                     raw$method, drop = TRUE)
  summary <- do.call(rbind, lapply(split(raw, key), function(d) {
    n <- nrow(d); k <- sum(d$reject); ci <- t12_wilson(k, n)
    fields <- c("geometry", "target", "test_name", "method", "method_label", "effect_id", "family",
                "effect_strength", "width_fraction", "n_eval_per_group",
                "population_truth", "population_estimand",
                "population_applicability", "population_label", "mode")
    answer <- d[1L, fields, drop = FALSE]
    # `repetitions` remains the number actually available for compatibility
    # with v1 consumers.  The explicit fields prevent partial output from
    # being mistaken for the planned Monte Carlo size.
    answer$repetitions <- n
    answer$available_repetitions <- n
    answer$planned_repetitions <- cfg$repetitions
    answer$rejections <- k
    answer$rejection_rate <- k / n
    answer$mc_standard_error <- sqrt((k / n) * (1 - k / n) / n)
    answer$lower95 <- ci["lower"]; answer$upper95 <- ci["upper"]
    answer$mean_method_seconds <- mean(d$method_seconds)
    answer$max_optimizer_stationarity <- if (all(is.na(d$optimizer_max_stationarity))) NA_real_ else max(d$optimizer_max_stationarity, na.rm = TRUE)
    answer$max_optimizer_net_excess <- if (all(is.na(d$optimizer_max_net_excess))) NA_real_ else max(d$optimizer_max_net_excess, na.rm = TRUE)
    answer
  }))
  rownames(summary) <- NULL
  groups <- split(raw, interaction(raw$geometry, raw$effect_id,
                                   raw$n_eval_per_group, drop = TRUE))
  paired <- do.call(rbind, lapply(groups, function(d) {
    proposed <- d[grepl("^proposed_", d$method), ]
    comparator <- d[!grepl("^proposed_", d$method), ]
    comparator <- comparator[match(proposed$task_id, comparator$task_id), ]
    stopifnot(!anyNA(comparator$task_id),
              identical(proposed$task_id, comparator$task_id))
    difference <- as.integer(proposed$reject) - as.integer(comparator$reject)
    n <- length(difference); se <- if (n > 1L) sd(difference) / sqrt(n) else NA_real_
    answer <- proposed[1L, c("geometry", "target", "test_name", "effect_id", "family",
                             "effect_strength", "width_fraction", "n_eval_per_group", "mode")]
    answer$proposed_method <- proposed$method[1L]
    answer$comparator_method <- comparator$method[1L]
    answer$proposed_method_label <- proposed$method_label[1L]
    answer$comparator_method_label <- comparator$method_label[1L]
    answer$paired_repetitions <- n
    answer$available_repetitions <- n
    answer$planned_repetitions <- cfg$repetitions
    answer$proposed_minus_comparator <- mean(difference)
    answer$paired_mc_standard_error <- se
    answer$lower95 <- max(-1, mean(difference) - qnorm(.975) * se)
    answer$upper95 <- min(1, mean(difference) + qnorm(.975) * se)
    answer$interpretation <- if (all(comparator$population_estimand == "same")) {
      "paired rejection-rate difference; interpret with null rejection rates"
    } else "different estimands: descriptive rejection-rate difference, not a power ranking"
    answer
  }))
  rownames(paired) <- NULL
  list(summary = summary, paired = paired)
}

t12_checkpoint_files <- function(checkpoint_dir) {
  c(list.files(checkpoint_dir, "^batch_[0-9]+[.]rds$", full.names = TRUE),
    list.files(file.path(checkpoint_dir, "tasks"), "[.]rds$", full.names = TRUE))
}

t12_read_checkpoints <- function(checkpoint_dir, fingerprint, tasks,
                                 execution_fingerprint = NULL,
                                 effects = NULL) {
  files <- sort(t12_checkpoint_files(checkpoint_dir))
  checkpoints <- lapply(files, readRDS)
  for (i in seq_along(checkpoints)) {
    checkpoint <- checkpoints[[i]]
    if (!is.list(checkpoint) ||
        !identical(checkpoint$fingerprint, fingerprint)) {
      stop("Checkpoint fingerprint mismatch or malformed checkpoint: ", files[i])
    }
    if (!is.null(execution_fingerprint) &&
        !identical(checkpoint$execution_fingerprint, execution_fingerprint)) {
      stop("Checkpoint execution-backend fingerprint mismatch: ", files[i])
    }
    if (is.null(checkpoint$task_ids) || is.null(checkpoint$rows)) {
      stop("Checkpoint lacks task_ids or rows: ", files[i])
    }
    checkpoint$task_ids <- as.character(checkpoint$task_ids)
    row_ids <- unique(as.character(checkpoint$rows$task_id))
    if (anyNA(row_ids) || !setequal(row_ids, checkpoint$task_ids) ||
        nrow(checkpoint$rows) != 2L * length(checkpoint$task_ids) ||
        any(table(checkpoint$rows$task_id) != 2L) ||
        anyDuplicated(paste(checkpoint$rows$task_id,
                            checkpoint$rows$method, sep = "\r"))) {
      stop("Checkpoint rows do not contain exactly one paired result per task: ",
           files[i])
    }
    row_target <- unname(vapply(checkpoint$rows$target, t12_target,
                                character(1L)))
    task_position <- match(as.character(checkpoint$rows$task_id), tasks$task_id)
    if (anyNA(task_position)) stop("Checkpoint contains a foreign task: ", files[i])
    metadata <- list(effect_id = tasks$effect_id[task_position],
                     n_index = tasks$n_index[task_position],
                     replicate = tasks$replicate[task_position],
                     n_eval_per_group = tasks$n_per_group[task_position])
    for (name in intersect(names(metadata), names(checkpoint$rows))) {
      if (any(as.character(checkpoint$rows[[name]]) !=
              as.character(metadata[[name]]))) {
        stop("Checkpoint metadata disagrees with the manifest for ", name,
             ": ", files[i])
      }
    }
    if (!is.null(effects)) {
      target_map <- setNames(vapply(effects$target, t12_target, character(1L)),
                             effects$effect_id)
      expected_target <- unname(target_map[as.character(
        tasks$effect_id[task_position])])
      if (anyNA(expected_target) || !identical(row_target, expected_target)) {
        stop("Checkpoint targets disagree with the manifest effects: ", files[i])
      }
    } else {
      target_count <- tapply(row_target, checkpoint$rows$task_id,
                             function(x) length(unique(x)))
      if (any(target_count != 1L)) {
        stop("A checkpoint task contains inconsistent targets: ", files[i])
      }
      expected_target <- row_target
    }
    allowed_proposed <- ifelse(expected_target == "test1", "proposed_test1",
                               "proposed_test2")
    allowed_comparator <- ifelse(expected_target == "test1", "adjusted_dbrda",
                                 "residual_cvm")
    if (any(checkpoint$rows$method != allowed_proposed &
            checkpoint$rows$method != allowed_comparator)) {
      stop("Checkpoint contains a method inconsistent with its target: ", files[i])
    }
    checkpoints[[i]] <- checkpoint
  }
  finished <- unlist(lapply(checkpoints, `[[`, "task_ids"), use.names = FALSE)
  if (anyDuplicated(finished) || any(!finished %in% tasks$task_id)) {
    stop("Duplicate or foreign checkpoint tasks; refusing to combine results.")
  }
  list(files = files, checkpoints = checkpoints, finished = finished)
}

t12_backend_provenance <- function(core, cfg, output) {
  fields <- c(".t12_fast_backend", ".t12_fast_definition_md5",
              ".t12_fast_comparator_definition_md5",
              ".t12_fast_comparator_md5", ".t12_method_md5",
              ".t12_execution_method_md5")
  info <- c(list(requested_backend = cfg$fast_backend),
            setNames(lapply(fields, function(name) {
              if (exists(name, envir = core, inherits = FALSE)) core[[name]] else NULL
            }), sub("^[.]t12_", "", fields)))
  info$execution_fingerprint <- t12_object_md5(info)
  info_path <- file.path(output, "backend_info.rds")
  if (file.exists(info_path)) {
    previous <- readRDS(info_path)
    if (!identical(previous$execution_fingerprint, info$execution_fingerprint)) {
      stop("Resume refused: the actual execution backend changed. Use a new T12_OUTPUT_ROOT.")
    }
  } else t12_write_rds(info, info_path)
  printable <- vapply(info, function(value) {
    paste(capture.output(dput(value)), collapse = " ")
  }, character(1L))
  t12_write_csv(data.frame(field = names(printable), value = unname(printable),
                           stringsAsFactors = FALSE),
                file.path(output, "backend_info.csv"))
  invisible(info)
}

t12_write_progress <- function(output, geometry, planned, available,
                               status = "PARTIAL") {
  progress <- data.frame(
    geometry = geometry, run_status = status,
    paired_tasks_planned = planned, paired_tasks_available = available,
    paired_tasks_missing = planned - available,
    method_rows_available = 2L * available,
    fraction_available = available / planned,
    updated_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
    stringsAsFactors = FALSE)
  t12_write_csv(progress, file.path(output, "progress.csv"))
  t12_write_rds(progress, file.path(output, "PROGRESS.rds"))
  invisible(progress)
}

t12_export_available <- function(checkpoint_dir, fingerprint, tasks, cfg,
                                 geometry, output, complete = FALSE,
                                 make_plots = TRUE,
                                 execution_fingerprint = NULL,
                                 registry = NULL, effects = NULL) {
  if (is.null(registry)) {
    registry <- t12_read_checkpoints(checkpoint_dir, fingerprint, tasks,
                                     execution_fingerprint, effects)
  }
  available <- length(registry$finished)
  exact_complete <- available == nrow(tasks)
  if (isTRUE(complete) && !exact_complete) {
    stop("Cannot label outputs COMPLETE while planned tasks are missing.")
  }
  status <- if (exact_complete && isTRUE(complete)) "COMPLETE" else "PARTIAL"
  missing <- tasks[!tasks$task_id %in% registry$finished, , drop = FALSE]
  t12_write_csv(missing, file.path(output, "missing_tasks.csv"))
  progress <- t12_write_progress(output, geometry, nrow(tasks), available,
                                 status)
  if (!length(registry$checkpoints)) return(invisible(progress))
  raw <- do.call(rbind, lapply(registry$checkpoints, `[[`, "rows"))
  raw <- raw[order(raw$effect_id, raw$n_index, raw$replicate, raw$method), ]
  rownames(raw) <- NULL
  raw$run_status <- status
  raw$paired_tasks_planned <- nrow(tasks)
  raw$paired_tasks_available <- available
  summaries <- t12_summarize(raw, cfg)
  summaries$summary$run_status <- status
  summaries$paired$run_status <- status
  t12_write_csv(raw, file.path(output, "paired_raw_results.csv"))
  t12_write_csv(summaries$summary, file.path(output, "rejection_summary.csv"))
  t12_write_csv(summaries$paired,
                file.path(output, "paired_rejection_differences.csv"))
  if (isTRUE(make_plots)) {
    t12_plots(summaries$summary, summaries$paired, cfg, output)
  }
  invisible(list(progress = progress, raw = raw,
                 summary = summaries$summary, paired = summaries$paired))
}

t12_execute_checkpointed_task <- function(task) {
  state <- get(".t12_worker_state", envir = .GlobalEnv, inherits = FALSE)
  answer <- t12_one_task(task, state$effects, state$cfg, state$geometry,
                         state$core)
  if (!isTRUE(answer$ok)) return(answer)
  path <- file.path(state$task_checkpoint_dir,
                    paste0(answer$task_id, ".rds"))
  tryCatch({
    if (file.exists(path)) stop("Task checkpoint already exists: ", path)
    checkpoint <- list(fingerprint = state$fingerprint,
                       execution_fingerprint = state$execution_fingerprint,
                       task_ids = answer$task_id, rows = answer$rows,
                       completed_utc = format(Sys.time(), tz = "UTC", usetz = TRUE))
    t12_write_rds(checkpoint, path)
    list(ok = TRUE, task_id = answer$task_id, checkpoint = checkpoint,
         checkpoint_path = path)
  }, error = function(e) {
    list(ok = FALSE, task_id = answer$task_id,
         error = paste("Checkpoint write failed:", conditionMessage(e)))
  })
}

t12_plots <- function(summary, paired, cfg, output) {
  # All methods stay visible even when a comparator performs better. Wilson
  # intervals retain uncertainty at observed rates 0 and 1.
  label <- t12_method_labels()
  summary$method_label <- unname(label[summary$method])
  summary$sample_label <- factor(paste0("m = ", summary$n_eval_per_group),
                                 levels = paste0("m = ", cfg$n_grid))
  run_status <- if ("run_status" %in% names(summary)) {
    unique(as.character(summary$run_status))
  } else "COMPLETE"
  if (length(run_status) != 1L ||
      !run_status %in% c("PARTIAL", "COMPLETE", "BALANCED_COMPLETE")) {
    stop("Plot input must have one valid run_status.")
  }
  note <- if (run_status == "PARTIAL") {
    paste0("PARTIAL RESULTS: summaries use only currently available successful paired tasks; ",
           "available repetition counts are reported in the CSV.")
  } else if (run_status == "BALANCED_COMPLETE") {
    paste0("BALANCED RECOVERY: complete contiguous replicate prefix in every planned cell; ",
           "the original study remains separately labelled PARTIAL.")
  } else if (cfg$mode == "smoke") {
    "SMOKE CHECK ONLY: too few data repetitions/reference draws for inferential conclusions."
  } else "Error bars: 95% Wilson intervals; all prespecified cells retained."
  theme <- ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(legend.position = "bottom", plot.caption = ggplot2::element_text(hjust = 0))
  palette <- c("Mean-variance" = "#0072B2", "Adjusted dbRDA" = "#D55E00",
               "Radial" = "#0072B2", "Same-score CvM" = "#D55E00")
  styles <- c("Mean-variance" = "solid", "Adjusted dbRDA" = "dashed",
              "Radial" = "solid", "Same-score CvM" = "dashed")
  shapes <- c("Mean-variance" = 16, "Adjusted dbRDA" = 2,
              "Radial" = 16, "Same-score CvM" = 2)
  for (target in c("test1", "test2")) {
    d <- summary[summary$target == target & summary$family != "null", ]
    baseline <- summary[summary$target == target & summary$family == "null", ]
    if (!nrow(d)) next
    if (target == "test1") {
      d$panel <- ifelse(d$family == "risk", "Risk-only: delta", "Location-only: lambda")
      combinations <- unique(d[c("family", "panel")])
      copies <- if (nrow(baseline)) lapply(seq_len(nrow(combinations)), function(i) {
        b <- baseline; b$family <- combinations$family[i]; b$panel <- combinations$panel[i]; b
      }) else list()
    } else {
      d$panel <- paste0("Radial width h/a = ", d$width_fraction)
      combinations <- unique(d[c("family", "width_fraction", "panel")])
      copies <- if (nrow(baseline)) lapply(seq_len(nrow(combinations)), function(i) {
        b <- baseline
        b$family <- combinations$family[i]; b$width_fraction <- combinations$width_fraction[i]
        b$panel <- combinations$panel[i]; b
      }) else list()
    }
    # The same de-duplicated null is shown at strength zero in each panel.
    if (length(copies)) d <- rbind(d, do.call(rbind, copies))
    d$panel <- factor(d$panel, levels = unique(d$panel))
    caption <- paste(note, if (target == "test1")
      "Risk-only dbRDA comparison targets a different mean hypothesis; spherical dbRDA uses chordal means."
      else "Both procedures use identical fitted standardized residual scores.")
    caption <- paste(strwrap(caption, width = if (cfg$mode == "full") 150 else 85), collapse = "\n")
    plot <- ggplot2::ggplot(d, ggplot2::aes(effect_strength, rejection_rate,
                         colour = method_label, linetype = method_label,
                         shape = method_label, group = method_label)) +
      ggplot2::geom_hline(yintercept = cfg$alpha, linetype = 3, colour = "grey45") +
      ggplot2::geom_line(linewidth = .65) + ggplot2::geom_point(size = 2.2) +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = lower95, ymax = upper95), width = 0) +
      ggplot2::facet_wrap(ggplot2::vars(panel, sample_label),
                          ncol = length(cfg$n_grid), scales = "free_x") +
      ggplot2::scale_colour_manual(values = palette) +
      ggplot2::scale_linetype_manual(values = styles) +
      ggplot2::scale_shape_manual(values = shapes) +
      ggplot2::scale_y_continuous(limits = c(0, 1), breaks = c(0, .25, .5, .75, 1)) +
      ggplot2::labs(x = "Prespecified effect strength", y = "Rejection probability",
                    colour = NULL, linetype = NULL, shape = NULL,
                    title = paste0("[", run_status, "] ", summary$geometry[1], " ",
                                   t12_test_label(target), " sensitivity"),
                    caption = caption) + theme
    ggplot2::ggsave(file.path(output, "figures", paste0(target, "_power_overlay.png")),
                    plot, width = if (cfg$mode == "full") 14 else 7,
                    height = if (target == "test1") 6.5 else 8, dpi = 180)
  }
  null <- summary[summary$family == "null", ]
  if (!nrow(null)) return(invisible(NULL))
  plot <- ggplot2::ggplot(null, ggplot2::aes(n_eval_per_group, rejection_rate,
              colour = method_label, linetype = method_label,
              shape = method_label, group = method_label)) +
    ggplot2::geom_hline(yintercept = cfg$alpha, linetype = 3) +
    ggplot2::geom_point(size = 2) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = lower95, ymax = upper95), width = 3) +
    ggplot2::facet_wrap(~ target, labeller = ggplot2::as_labeller(
      c(test1 = "Mean-variance (Test 1)", test2 = "Radial (Test 2)"))) +
    ggplot2::scale_colour_manual(values = palette) +
    ggplot2::scale_linetype_manual(values = styles) + ggplot2::scale_shape_manual(values = shapes) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::labs(x = "Evaluation observations per group", y = "Null rejection probability",
                  colour = NULL, linetype = NULL, shape = NULL,
                  title = paste0("[", run_status, "] ", summary$geometry[1],
                                 " common-null checks"),
                  caption = paste(strwrap(note, width = 105), collapse = "\n")) + theme
  if (length(unique(null$n_eval_per_group)) > 1L) plot <- plot + ggplot2::geom_line()
  ggplot2::ggsave(file.path(output, "figures", "null_rejection_overlay.png"), plot,
                  width = 9, height = 5, dpi = 180)
  invisible(NULL)
}

t12_run_geometry <- function(package_root, cfg, geometry, base_output) {
  output <- file.path(base_output, geometry)
  for (folder in c(output, file.path(output, "checkpoints"),
                   file.path(output, "checkpoints", "tasks"),
                   file.path(output, "figures"))) {
    dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  }
  lock <- file.path(output, "RUNNING.lock")
  if (!dir.create(lock, showWarnings = FALSE)) {
    stop("Another run (or a stale lock) exists at ", lock,
         ". Confirm its job has ended before manually removing only that lock directory.")
  }
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  writeLines(c(paste0("pid=", Sys.getpid()), paste0("host=", Sys.info()["nodename"]),
               paste0("job=", Sys.getenv("SLURM_JOB_ID", "local"))),
             file.path(lock, "owner.txt"))
  effects <- t12_effects_for_mode(cfg)
  tasks <- t12_task_grid(cfg, effects)
  manifest <- t12_manifest(package_root, cfg, geometry, effects, tasks)
  manifest_path <- file.path(output, "manifest.rds")
  if (file.exists(manifest_path)) {
    previous <- readRDS(manifest_path)
    if (!identical(previous$fingerprint, manifest$fingerprint)) {
      stop("Resume refused: scientific configuration, source, or R version changed. ",
           "Use a new T12_OUTPUT_ROOT for the new study; old results are preserved.")
    }
  } else t12_write_rds(manifest, manifest_path)
  t12_write_csv(manifest$definition$code, file.path(output, "source_md5.csv"))
  t12_write_csv(effects, file.path(output, "effect_grid.csv"))
  t12_write_csv(tasks, file.path(output, "task_grid.csv"))
  writeLines(capture.output(sessionInfo()), file.path(output, "sessionInfo.txt"))
  core <- t12_load_core(geometry, package_root, cfg, file.path(output, "bootstrap"))
  t12_write_rds(core$.t12_method_md5, file.path(output, "method_definition_md5.rds"))
  backend_info <- t12_backend_provenance(core, cfg, output)
  execution_fingerprint <- backend_info$execution_fingerprint
  checkpoint_dir <- file.path(output, "checkpoints")
  registry <- t12_read_checkpoints(checkpoint_dir, manifest$fingerprint, tasks,
                                   execution_fingerprint, effects)
  finished <- registry$finished
  pending <- tasks[!tasks$task_id %in% finished, , drop = FALSE]
  message(geometry, ": ", length(finished), "/", nrow(tasks),
          " paired tasks already checkpointed; workers=", cfg$workers)
  partial_path <- file.path(output, "PARTIAL.rds")
  complete_path <- file.path(output, "COMPLETE.rds")
  if (file.exists(complete_path) && nrow(pending)) {
    stop("COMPLETE.rds exists but planned task checkpoints are missing; refusing to continue.")
  }
  if (nrow(pending)) {
    t12_write_rds(list(fingerprint = manifest$fingerprint,
                       paired_tasks_planned = nrow(tasks),
                       paired_tasks_available = length(finished),
                       updated_utc = format(Sys.time(), tz = "UTC", usetz = TRUE)),
                  partial_path)
    t12_export_available(checkpoint_dir, manifest$fingerprint, tasks, cfg,
                         geometry, output, complete = FALSE,
                         execution_fingerprint = execution_fingerprint,
                         registry = registry, effects = effects)
  }
  # The equal-size bridge reference is shared within an object study, generated
  # once before fork. Its Monte Carlo uncertainty is distinct from data MC error.
  if (nrow(pending) && any(effects$target %in% c(2, "2", "test2"))) {
    message("Warming shared projected-bridge reference ...")
    t12_warm_bridge(core, geometry, cfg, t12_bridge_seed(geometry))
  }
  scheduled <- if (cfg$task_limit > 0L) {
    pending[seq_len(min(cfg$task_limit, nrow(pending))), , drop = FALSE]
  } else pending
  batches <- if (nrow(scheduled)) split(seq_len(nrow(scheduled)),
                       ceiling(seq_len(nrow(scheduled)) / cfg$batch_size)) else list()
  started <- Sys.time()
  last_exported <- Sys.time()
  available_at_last_export <- length(finished)
  cluster <- NULL
  assign(".t12_worker_state",
         list(effects = effects, cfg = cfg, geometry = geometry, core = core,
              task_checkpoint_dir = file.path(checkpoint_dir, "tasks"),
              fingerprint = manifest$fingerprint,
              execution_fingerprint = execution_fingerprint),
         envir = .GlobalEnv)
  on.exit({
    if (!is.null(cluster)) try(parallel::stopCluster(cluster), silent = TRUE)
    if (exists(".t12_worker_state", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".t12_worker_state", envir = .GlobalEnv)
    }
  }, add = TRUE)
  if (nrow(scheduled) && cfg$workers > 1L) {
    # Fork exactly once, after the core/native shared library and bridge cache
    # exist.  Load-balanced socket dispatch then reuses those workers without
    # paying one process launch per Monte Carlo task.
    cluster <- parallel::makeForkCluster(min(cfg$workers, nrow(scheduled)))
  }
  for (batch_index in seq_along(batches)) {
    indices <- batches[[batch_index]]
    message(geometry, ": starting batch of ", length(indices), " paired tasks.")
    flush.console()
    jobs <- lapply(indices, function(i) scheduled[i, , drop = FALSE])
    answers <- if (is.null(cluster)) {
      lapply(jobs, t12_execute_checkpointed_task)
    } else {
      parallel::parLapplyLB(cluster, jobs, t12_execute_checkpointed_task)
    }
    valid <- vapply(answers, function(a) is.list(a) && isTRUE(a$ok), logical(1L))
    successful <- answers[valid]
    if (length(successful)) {
      new_ids <- vapply(successful, `[[`, character(1L), "task_id")
      if (anyDuplicated(c(registry$finished, new_ids))) {
        stop("Duplicate task completion detected in the live registry.")
      }
      registry$finished <- c(registry$finished, new_ids)
      registry$files <- c(registry$files, vapply(
        successful, `[[`, character(1L), "checkpoint_path"))
      registry$checkpoints <- c(registry$checkpoints, lapply(
        successful, `[[`, "checkpoint"))
    }
    finished <- registry$finished
    complete_now <- length(finished) == nrow(tasks)
    status <- if (complete_now) "COMPLETE" else "PARTIAL"
    t12_write_progress(output, geometry, nrow(tasks), length(finished), status)
    elapsed_since_export <- as.numeric(difftime(Sys.time(), last_exported,
                                                units = "secs"))
    new_since_export <- length(finished) - available_at_last_export
    export_now <- batch_index == 1L || complete_now || any(!valid) ||
      elapsed_since_export >= cfg$export_seconds ||
      new_since_export >= cfg$export_tasks
    if (export_now) {
      t12_export_available(checkpoint_dir, manifest$fingerprint, tasks, cfg,
                           geometry, output, complete = complete_now,
                           execution_fingerprint = execution_fingerprint,
                           registry = registry, effects = effects)
      last_exported <- Sys.time()
      available_at_last_export <- length(finished)
    }
    if (!complete_now) {
      t12_write_rds(list(fingerprint = manifest$fingerprint,
                         paired_tasks_planned = nrow(tasks),
                         paired_tasks_available = length(finished),
                         updated_utc = format(Sys.time(), tz = "UTC", usetz = TRUE)),
                    partial_path)
    }
    message(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " ", geometry,
            ": completed ", length(finished), "/", nrow(tasks),
            " paired tasks; elapsed ", round(as.numeric(difftime(
              Sys.time(), started, units = "mins")), 1), " min")
    flush.console()
    if (any(!valid)) {
      bad <- lapply(which(!valid), function(i) {
        a <- answers[[i]]
        data.frame(task_id = jobs[[i]]$task_id,
                   error = if (is.list(a) && !is.null(a$error)) a$error else paste(a, collapse = " "),
                   stringsAsFactors = FALSE)
      })
      bad <- do.call(rbind, bad)
      bad$failed_utc <- format(Sys.time(), tz = "UTC", usetz = TRUE)
      history_path <- file.path(output, "failure_history.csv")
      history <- if (file.exists(history_path)) read.csv(
        history_path, stringsAsFactors = FALSE) else bad[FALSE, ]
      t12_write_csv(rbind(history, bad), history_path)
      t12_write_csv(bad, file.path(output, "last_failures.csv"))
      stop("A batch failed; successful tasks were preserved. No failure was counted as a nonrejection. See last_failures.csv.")
    }
  }
  registry <- t12_read_checkpoints(checkpoint_dir, manifest$fingerprint, tasks,
                                   execution_fingerprint, effects)
  if (length(registry$finished) < nrow(tasks)) {
    t12_export_available(checkpoint_dir, manifest$fingerprint, tasks, cfg,
                         geometry, output, complete = FALSE,
                         execution_fingerprint = execution_fingerprint,
                         registry = registry, effects = effects)
    message(geometry, " remains PARTIAL after the requested T12_TASK_LIMIT; ",
            length(registry$finished), "/", nrow(tasks),
            " tasks are safely checkpointed. Resume without T12_TASK_LIMIT.")
    return(invisible(output))
  }
  exported <- t12_export_available(checkpoint_dir, manifest$fingerprint, tasks,
                                   cfg, geometry, output, complete = TRUE,
                                   execution_fingerprint = execution_fingerprint,
                                   registry = registry, effects = effects)
  stopifnot(nrow(exported$raw) == 2L * nrow(tasks),
            !anyDuplicated(paste(exported$raw$task_id, exported$raw$method)),
            identical(sort(unique(exported$raw$task_id)), sort(tasks$task_id)))
  # A completed run with a previous, repaired failure retains its failure log.
  # COMPLETE is written only after all tasks, summaries, and plots succeed.
  t12_write_rds(list(fingerprint = manifest$fingerprint, paired_tasks = nrow(tasks),
                     method_rows = nrow(exported$raw), completed_utc = format(
                       Sys.time(), tz = "UTC", usetz = TRUE)),
                 complete_path)
  if (file.exists(partial_path)) unlink(partial_path)
  message(geometry, " complete; outputs: ", output)
  invisible(output)
}

t12_main <- function(package_root, geometry_override = NULL) {
  source(file.path(package_root, "R", "compositional_sensitivity_methods.R"), local = .GlobalEnv)
  source(file.path(package_root, "R", "sensitivity_generators.R"), local = .GlobalEnv)
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Install ggplot2 before running; no packages are installed automatically.")
  }
  cfg <- t12_configuration()
  argument <- commandArgs(TRUE)
  geometry <- if (!is.null(geometry_override)) {
    t12_geometry(geometry_override)
  } else if (length(argument)) tolower(argument[1L]) else "all"
  geometries <- if (geometry == "all") c("wasserstein", "spd", "composition") else t12_geometry(geometry)
  base_output <- Sys.getenv("T12_OUTPUT_ROOT", file.path(package_root, "results",
                                paste0("test12_", cfg$mode, "_v2_fast")))
  dir.create(base_output, recursive = TRUE, showWarnings = FALSE)
  base_output <- normalizePath(base_output, mustWork = TRUE)
  # One process worker per CPU; threaded BLAS must not multiply this by 40.
  Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1",
             MKL_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1",
             BLAS_NUM_THREADS = "1", R_NUM_THREADS = "1")
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  for (g in geometries) t12_run_geometry(package_root, cfg, g, base_output)
}

if (sys.nframe() == 0L) t12_main(t12_script_root())
