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
    stop("The fork runner requires Linux/macOS; use SIM_CORES=1 on Windows.")
  }
  # Reference budgets are fixed by mode, not inherited from legacy SIM flags.
  # T12_REPS can change data repetitions; its actual value is always recorded.
  list(mode = mode, alpha = 0.05,
       repetitions = t12_integer_env("T12_REPS", if (full) 1000L else 2L),
       n_grid = if (full) c(50L, 100L, 200L, 300L, 400L) else 20L,
       gaussian_draws = if (full) 1200L else 39L,
       bridge_draws = if (full) 20000L else 199L,
       bridge_intervals = if (full) 8192L else 256L,
       permutations = if (full) 999L else 39L,
       x_grid = c(0.25, 0.50, 0.75), workers = workers,
       batch_size = t12_integer_env("T12_BATCH_SIZE", max(40L, workers),
                                   1L, 1000L),
       study_version = "test12_sensitivity_v1",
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
  scientific <- cfg[setdiff(names(cfg), c("workers", "batch_size"))]
  code <- t12_code_manifest(package_root)
  definition <- list(configuration = scientific, geometry = geometry,
                     effects = effects, tasks = tasks, code = code,
                     R_version = as.character(getRversion()))
  list(fingerprint = t12_object_md5(definition), definition = definition,
       created_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
       execution = cfg[c("workers", "batch_size")])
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
    answer$repetitions <- n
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

t12_plots <- function(summary, paired, cfg, output) {
  # All methods stay visible even when a comparator performs better. Wilson
  # intervals retain uncertainty at observed rates 0 and 1.
  label <- t12_method_labels()
  summary$method_label <- unname(label[summary$method])
  summary$sample_label <- factor(paste0("m = ", summary$n_eval_per_group),
                                 levels = paste0("m = ", cfg$n_grid))
  note <- if (cfg$mode == "smoke") {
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
      copies <- lapply(seq_len(nrow(combinations)), function(i) {
        b <- baseline; b$family <- combinations$family[i]; b$panel <- combinations$panel[i]; b
      })
    } else {
      d$panel <- paste0("Radial width h/a = ", d$width_fraction)
      combinations <- unique(d[c("family", "width_fraction", "panel")])
      copies <- lapply(seq_len(nrow(combinations)), function(i) {
        b <- baseline
        b$family <- combinations$family[i]; b$width_fraction <- combinations$width_fraction[i]
        b$panel <- combinations$panel[i]; b
      })
    }
    # The same de-duplicated null is shown at strength zero in each panel.
    d <- rbind(d, do.call(rbind, copies))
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
                    title = paste(summary$geometry[1], t12_test_label(target), "sensitivity"),
                    caption = caption) + theme
    ggplot2::ggsave(file.path(output, "figures", paste0(target, "_power_overlay.png")),
                    plot, width = if (cfg$mode == "full") 14 else 7,
                    height = if (target == "test1") 6.5 else 8, dpi = 180)
  }
  null <- summary[summary$family == "null", ]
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
                  title = paste(summary$geometry[1], "common-null checks"),
                  caption = paste(strwrap(note, width = 105), collapse = "\n")) + theme
  if (length(unique(null$n_eval_per_group)) > 1L) plot <- plot + ggplot2::geom_line()
  ggplot2::ggsave(file.path(output, "figures", "null_rejection_overlay.png"), plot,
                  width = 9, height = 5, dpi = 180)
  invisible(NULL)
}

t12_run_geometry <- function(package_root, cfg, geometry, base_output) {
  output <- file.path(base_output, geometry)
  for (folder in c(output, file.path(output, "checkpoints"),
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
  checkpoint_dir <- file.path(output, "checkpoints")
  files <- list.files(checkpoint_dir, "^batch_[0-9]+[.]rds$", full.names = TRUE)
  checkpoints <- lapply(files, readRDS)
  for (checkpoint in checkpoints) {
    if (!identical(checkpoint$fingerprint, manifest$fingerprint)) {
      stop("Checkpoint fingerprint mismatch; cannot combine studies.")
    }
  }
  finished <- unlist(lapply(checkpoints, `[[`, "task_ids"), use.names = FALSE)
  if (anyDuplicated(finished) || any(!finished %in% tasks$task_id)) {
    stop("Duplicate or foreign checkpoint tasks.")
  }
  pending <- tasks[!tasks$task_id %in% finished, , drop = FALSE]
  message(geometry, ": ", length(finished), "/", nrow(tasks),
          " paired tasks already checkpointed; workers=", cfg$workers)
  # The equal-size bridge reference is shared within an object study, generated
  # once before fork. Its Monte Carlo uncertainty is distinct from data MC error.
  if (nrow(pending) && any(effects$target %in% c(2, "2", "test2"))) {
    message("Warming shared projected-bridge reference ...")
    t12_warm_bridge(core, geometry, cfg, t12_bridge_seed(geometry))
  }
  batches <- if (nrow(pending)) split(seq_len(nrow(pending)),
                       ceiling(seq_len(nrow(pending)) / cfg$batch_size)) else list()
  batch_number <- if (length(files)) max(as.integer(sub(
    "^batch_([0-9]+)[.]rds$", "\\1", basename(files)))) else 0L
  started <- Sys.time()
  for (indices in batches) {
    message(geometry, ": starting batch of ", length(indices), " paired tasks.")
    flush.console()
    jobs <- lapply(indices, function(i) pending[i, , drop = FALSE])
    worker <- function(task) t12_one_task(task, effects, cfg, geometry, core)
    answers <- if (cfg$workers == 1L) lapply(jobs, worker) else {
      parallel::mclapply(jobs, worker, mc.cores = min(cfg$workers, length(jobs)),
                         mc.preschedule = FALSE, mc.set.seed = FALSE)
    }
    valid <- vapply(answers, function(a) is.list(a) && isTRUE(a$ok), logical(1L))
    successful <- answers[valid]
    if (length(successful)) {
      batch_number <- batch_number + 1L
      checkpoint <- list(fingerprint = manifest$fingerprint,
                         task_ids = vapply(successful, `[[`, character(1L), "task_id"),
                         rows = do.call(rbind, lapply(successful, `[[`, "rows")))
      t12_write_rds(checkpoint, file.path(checkpoint_dir,
                         sprintf("batch_%06d.rds", batch_number)))
      checkpoints[[length(checkpoints) + 1L]] <- checkpoint
      finished <- c(finished, checkpoint$task_ids)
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
      t12_write_csv(do.call(rbind, bad), file.path(output, "last_failures.csv"))
      stop("A batch failed; successful tasks were preserved. No failure was counted as a nonrejection. See last_failures.csv.")
    }
  }
  raw <- do.call(rbind, lapply(checkpoints, `[[`, "rows"))
  stopifnot(nrow(raw) == 2L * nrow(tasks),
            !anyDuplicated(paste(raw$task_id, raw$method)),
            identical(sort(unique(raw$task_id)), sort(tasks$task_id)))
  raw <- raw[order(raw$effect_id, raw$n_index, raw$replicate, raw$method), ]
  rownames(raw) <- NULL
  summaries <- t12_summarize(raw, cfg)
  t12_write_csv(raw, file.path(output, "paired_raw_results.csv"))
  t12_write_csv(summaries$summary, file.path(output, "rejection_summary.csv"))
  t12_write_csv(summaries$paired, file.path(output, "paired_rejection_differences.csv"))
  t12_plots(summaries$summary, summaries$paired, cfg, output)
  # A completed run with a previous, repaired failure retains its failure log.
  # COMPLETE is written only after all tasks, summaries, and plots succeed.
  t12_write_rds(list(fingerprint = manifest$fingerprint, paired_tasks = nrow(tasks),
                     method_rows = nrow(raw), completed_utc = format(
                       Sys.time(), tz = "UTC", usetz = TRUE)),
                 file.path(output, "COMPLETE.rds"))
  message(geometry, " complete; outputs: ", output)
  invisible(output)
}

t12_main <- function(package_root) {
  source(file.path(package_root, "R", "mean_variance_radial_methods.R"), local = .GlobalEnv)
  source(file.path(package_root, "R", "sensitivity_generators.R"), local = .GlobalEnv)
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Install ggplot2 before running; no packages are installed automatically.")
  }
  cfg <- t12_configuration()
  argument <- commandArgs(TRUE)
  geometry <- if (length(argument)) tolower(argument[1L]) else "all"
  geometries <- if (geometry == "all") c("wasserstein", "spd", "composition") else t12_geometry(geometry)
  base_output <- Sys.getenv("T12_OUTPUT_ROOT", file.path(package_root, "results",
                                paste0("test12_", cfg$mode, "_v1")))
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
