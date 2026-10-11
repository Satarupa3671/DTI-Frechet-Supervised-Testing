# Standalone benchmark runner; original simulation scripts/results are read-only.
# Rscript R/run_competitor_benchmarks.R [all|wasserstein|spd|composition]
# DTI_SIM_MODE=full (default): five sizes, FULL_REJECTION_REPS=1000 repetitions.
# DTI_SIM_MODE=smoke: sizes 20/30, two repetitions, 39 spectral draws; software QA.
# SIM_CORES controls bounded fork batches.  Each SLURM task must own its output
# directory: concurrent writers to the same geometry checkpoint are forbidden.

dti_driver_directory <- function() {
  frames <- vapply(sys.frames(), function(frame)
    if (is.null(frame$ofile)) "" else as.character(frame$ofile)[1L], character(1L))
  frames <- frames[nzchar(frames)]
  if (length(frames)) return(dirname(normalizePath(tail(frames, 1L))))
  argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(argument)) return(dirname(normalizePath(sub("^--file=", "", argument[1L]))))
  stop("Cannot resolve driver path; run this file with Rscript or source().")
}

DTI_DRIVER_DIRECTORY <- dti_driver_directory()
source(file.path(DTI_DRIVER_DIRECTORY, "literature_comparators.R"), local = TRUE)
source(file.path(DTI_DRIVER_DIRECTORY, "simulation_design_helpers.R"), local = TRUE)

dti_benchmark_configuration <- function() {
  mode <- Sys.getenv("DTI_SIM_MODE", "full")
  if (!mode %in% c("full", "smoke", "fast"))
    stop("DTI_SIM_MODE must be full, smoke, or fast.")
  setting <- switch(mode,
    full = list(n_seq = c(50L, 100L, 200L, 300L, 400L),
                repetitions = dti_environment_integer("FULL_REJECTION_REPS", 1000L, maximum = 10000L),
                spectral_draws = 1200L),
    smoke = list(n_seq = c(20L, 30L), repetitions = 2L, spectral_draws = 39L),
    fast = list(n_seq = c(40L, 80L), repetitions = 60L, spectral_draws = 199L))
  reference_override <- trimws(Sys.getenv("COMPETITOR_REFERENCE_DRAWS", ""))
  if (nzchar(reference_override)) {
    setting$spectral_draws <- dti_positive_integer(
      suppressWarnings(as.numeric(reference_override)),
      "COMPETITOR_REFERENCE_DRAWS"
    )
  }
  setting$mode <- mode
  setting$alpha <- 0.05
  setting$rcit_response_features <- 5L
  setting$rcit_predictor_features <- 100L
  setting$mmd_features <- 64L
  setting$ridge <- 1e-10
  setting$dbrda_permutations <- dti_environment_integer(
    "COMPETITOR_PERMUTATIONS", switch(mode, full = 999L, smoke = 99L, fast = 199L)
  )
  default_designs <- if (identical(mode, "full")) {
    "balanced,imbalanced"
  } else {
    "balanced"
  }
  setting$x_designs <- trimws(strsplit(
    Sys.getenv("DTI_X_DESIGNS", default_designs), ",", fixed = TRUE
  )[[1L]])
  if (!length(setting$x_designs) || anyDuplicated(setting$x_designs) ||
      any(!setting$x_designs %in% c("balanced", "imbalanced")))
    stop("DTI_X_DESIGNS must list balanced and/or imbalanced, separated by commas.")
  # The unequal-predictor experiment is the manuscript's fixed-size
  # confounding diagnostic, not a second five-size power study.  At full scale
  # it is paired with the proposed procedures at m=300; balanced designs retain
  # the complete 50,100,200,300,400 sequence.
  setting$imbalanced_n <- if (identical(mode, "full")) {
    300L
  } else {
    max(setting$n_seq)
  }
  setting
}

dti_worker_count <- function() {
  allocation <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "")))
  physical <- suppressWarnings(parallel::detectCores(logical = FALSE))
  if (length(physical) != 1L || is.na(physical) || physical < 1L) physical <- 1L
  limit <- if (!is.na(allocation) && allocation >= 1L) allocation else physical
  text <- Sys.getenv("SIM_CORES", "")
  requested <- if (nzchar(text)) suppressWarnings(as.integer(text)) else
    if (!is.na(allocation) && allocation >= 1L) allocation else min(4L, limit)
  requested <- dti_positive_integer(requested, "SIM_CORES")
  if (requested > limit) {
    if ((is.na(allocation) || allocation < 1L) &&
        identical(Sys.getenv("DTI_SIM_MODE", "full"), "smoke")) {
      message("Local smoke run: reducing SIM_CORES from ", requested,
              " to detected physical cores ", limit, ".")
      requested <- limit
    } else {
      stop("SIM_CORES exceeds available allocation/hardware (", limit, ").")
    }
  }
  if (.Platform$OS.type == "windows") requested <- 1L
  requested
}

dti_atomic_rds <- function(object, path) {
  temporary <- tempfile("atomic-", tmpdir = dirname(path), fileext = ".rds")
  on.exit(if (file.exists(temporary)) unlink(temporary), add = TRUE)
  saveRDS(object, temporary)
  if (!file.rename(temporary, path)) stop("Cannot atomically commit ", path)
  invisible(path)
}

dti_geometry_source_path <- function(geometry,
                                     directory = DTI_DRIVER_DIRECTORY) {
  filename <- switch(geometry,
    wasserstein = "wasserstein_intrinsic_rigorous_final.R",
    spd = "spd_log_cholesky_intrinsic_rigorous_final.R",
    composition = "compositional_sphere_intrinsic_rigorous_final.R",
    stop("Unknown geometry."))
  normalizePath(file.path(directory, filename), mustWork = TRUE)
}

# A geometry is complete only when its data files, manifest, and sentinel all
# describe the current configuration and current code.  This prevents an old
# sentinel from making an interrupted or changed run appear complete.
dti_geometry_manifest <- function(geometry, cfg,
                                  directory = DTI_DRIVER_DIRECTORY) {
  files <- c(
    core = dti_geometry_source_path(geometry, directory),
    helper = normalizePath(
      file.path(directory, "literature_comparators.R"), mustWork = TRUE
    ),
    design = normalizePath(file.path(directory, "simulation_design_helpers.R"), mustWork = TRUE),
    driver = normalizePath(
      file.path(directory, "run_competitor_benchmarks.R"), mustWork = TRUE
    )
  )
  hashes <- unname(tools::md5sum(files))
  if (anyNA(hashes)) stop("Unable to hash all benchmark source files.")
  list(
    manifest_version = 1L,
    geometry = geometry,
    configuration = cfg,
    code_md5 = stats::setNames(as.character(hashes), names(files)),
    R_version = as.character(getRversion()),
    RNGkind = RNGkind()
  )
}

dti_geometry_completion_valid <- function(geometry, output, cfg,
                                          directory = DTI_DRIVER_DIRECTORY) {
  geometry_output <- file.path(output, geometry)
  manifest_path <- file.path(geometry_output, "benchmark_manifest.rds")
  sentinel_path <- file.path(geometry_output, "RUN_COMPLETED")
  required <- c(
    file.path(geometry_output, "competitor_raw.csv"),
    file.path(geometry_output, "competitor_summary.csv"),
    manifest_path,
    sentinel_path
  )
  if (!all(file.exists(required))) return(FALSE)
  manifest <- tryCatch(readRDS(manifest_path), error = function(error) NULL)
  expected <- tryCatch(
    dti_geometry_manifest(geometry, cfg, directory),
    error = function(error) NULL
  )
  if (is.null(manifest) || is.null(expected) || !identical(manifest, expected))
    return(FALSE)
  manifest_md5 <- unname(tools::md5sum(manifest_path))
  if (is.na(manifest_md5)) return(FALSE)
  sentinel <- tryCatch(
    readLines(sentinel_path, warn = FALSE), error = function(error) character()
  )
  all(c(
    "status=complete",
    paste0("mode=", cfg$mode),
    paste0("manifest_md5=", manifest_md5)
  ) %in% sentinel)
}

# Comparator streams are disjoint from all data-generation and proposed-test
# streams. They use the same mixed-radix registry as the three core scripts.
dti_comparator_seed <- function(geometry, x_design, n_index, scenario_index,
                                replicate, method_index) {
  if (method_index < 1L || method_index > 3L) stop("Invalid comparator stream.")
  dti_simulation_seed(geometry, "competitor", x_design, n_index,
                      scenario_index, replicate, method_index)
}

# Map a benchmark task to the size index used by the corresponding proposed-
# method data generator.  Balanced size/power experiments index the five
# evaluation sizes in cfg$n_seq.  The core scripts treat the separate
# imbalanced-predictor experiment as their first (and only) confounding size,
# even though its numerical sample size is 300.  Keeping that convention here
# is necessary for exact paired-data comparisons.
dti_task_n_index <- function(n, x_design, cfg) {
  if (identical(as.character(x_design), "imbalanced")) return(1L)
  index <- match(as.integer(n), as.integer(cfg$n_seq))
  if (is.na(index)) stop("Balanced benchmark size is absent from cfg$n_seq: ", n)
  as.integer(index)
}

# Parse only the source prefix before the main-driver marker.  Load function
# definitions and an explicit whitelist of DGM constants into an isolated
# environment.  Never execute source startup, plotting, sentinel deletion,
# source() into globalenv, or any original driver.  This avoids changing original
# output files while keeping the original data generators themselves intact.
dti_load_geometry_core <- function(geometry, directory = DTI_DRIVER_DIRECTORY) {
  path <- dti_geometry_source_path(geometry, directory)
  lines <- readLines(path, warn = FALSE)
  marker <- grep("^#.*Main driver", lines)
  if (length(marker) != 1L) stop("Expected one main-driver marker in ", path)
  expressions <- parse(text = lines[seq_len(marker - 1L)])
  environment <- new.env(parent = globalenv())
  # Full-mode generator laws are also used by comparator smoke checks; only
  # numerical counts are reduced.  The Wasserstein evaluation seed is aligned
  # below by replaying the training generator's RNG calls without its objects.
  environment$SMOKE_SIM <- FALSE
  environment$CFG <- list(n_show = 300L, n_eval_show = 300L)
  constants <- switch(geometry,
    wasserstein = c("M", "u_grid", "w_grid", "v1", "v2_raw", "v2", "e3", "e4",
                    "DGM_FILLER_AMPLITUDE"),
    spd = c("P", "Q", "E", paste0("e", 1:6)), composition = character())
  for (expression in expressions) {
    if (!is.call(expression)) next
    head <- as.character(expression[[1L]])[1L]
    if (head == "<-" && is.symbol(expression[[2L]])) {
      name <- as.character(expression[[2L]])
      value <- expression[[3L]]
      is_function <- is.call(value) && identical(value[[1L]], as.name("function"))
      is_constant <- name %in% constants ||
        (geometry == "spd" && grepl("^SPD_(RADIAL|BASE)_", name))
      if (is_function || is_constant) eval(expression, environment)
    } else if (geometry == "wasserstein" && head == "for" &&
               identical(expression[[2L]], as.name("vv"))) {
      # The prespecified fourth orthogonal quantile direction is constructed by
      # this deterministic Gram-Schmidt loop in the original source.
      eval(expression, environment)
    }
  }
  environment$source_path <- path
  environment
}

# The Wasserstein core generates a large independent nuisance-training sample
# before its evaluation sample.  Comparator methods do not use that training
# sample, but they must advance the RNG by exactly the same calls to preserve
# paired evaluation observations.  This routine reproduces only those calls;
# it does not construct the 201-column training quantile matrix.
dti_consume_wasserstein_training_rng <- function(n_per_group, alternative,
                                                 imbalanced_x = FALSE) {
  alternative <- match.arg(
    alternative, c("null", "mean_risk", "radial", "directional")
  )
  n_per_group <- dti_positive_integer(n_per_group, "Wasserstein training size")
  for (group in 1:2) {
    if (imbalanced_x) {
      if (group == 1L) stats::rbeta(n_per_group, 2, 5) else
        stats::rbeta(n_per_group, 5, 2)
      use_uniform <- stats::runif(n_per_group) <= 0.10
      # Base R's ifelse() evaluates its `yes` expression only when at least
      # one selector is TRUE.  Reproduce that data-dependent RNG call exactly.
      if (any(use_uniform)) stats::runif(n_per_group)
    } else {
      stats::runif(n_per_group)
    }
    if (alternative == "directional") {
      # Per observation the original order is: radius U, normal angular
      # perturbation, sign U, and two deformation-coordinate uniforms.
      for (index in seq_len(n_per_group)) {
        stats::runif(1L)
        stats::rnorm(1L)
        stats::runif(3L)
      }
    } else {
      uniforms_per_observation <- if (
        alternative == "radial" && group == 2L
      ) 6L else 4L
      stats::runif(uniforms_per_observation * n_per_group)
    }
  }
  invisible(NULL)
}

# Match the revised shared size/power evaluation seeds exactly. For Wasserstein
# the original generated its training data BEFORE evaluation, so the preceding
# call-only replay is necessary for paired evaluation data.  SPD and composition
# generated evaluation data first.
dti_generate_evaluation <- function(core, geometry, n, scenario, replicate,
                                    x_design = "balanced", n_index = 1L) {
  scenario_index <- match(scenario, c("null", "mean_risk", "radial", "directional"))
  if (is.na(scenario_index)) stop("Unknown scenario.")
  seed <- dti_simulation_seed(
    geometry, if (x_design == "balanced") "size_power" else "confounding",
    x_design, n_index, scenario_index, replicate, stream = 0L
  )
  data <- dti_with_seed(seed, {
    switch(geometry,
      wasserstein = {
        dti_consume_wasserstein_training_rng(
          core$training_size(n), scenario, x_design == "imbalanced"
        )
        core$simulate_wasserstein(
          n, scenario, imbalanced_x = x_design == "imbalanced"
        )
      },
      spd = core$make_spd_data(n, scenario, x_mode = x_design),
      composition = core$simulate_compositional_data(n, scenario, x_design))
  }, kind = "L'Ecuyer-CMRG")
  list(data = data, seed = as.integer(seed))
}

dti_geometry_adapter <- function(data, geometry) {
  switch(geometry,
    wasserstein = {
      Q <- dti_numeric_matrix(data$Q, "quantile responses")
      if (any(apply(Q, 1L, function(row) any(diff(row) < -1e-8))))
        stop("Nonmonotone quantile responses.")
      list(Z = Q / sqrt(ncol(Q)), X = matrix(data$x, ncol = 1L), group = data$g,
           embedding = "W2 quantile isometry on the original equal-weight grid")
    },
    spd = list(Z = as.matrix(data[, paste0("z", 1:6)]),
               X = matrix(data$x, ncol = 1L), group = data$group,
               embedding = "log-Cholesky isometry for SPD objects"),
    composition = {
      Z <- as.matrix(data[, c("y1", "y2", "y3")])
      if (any(Z <= 0) || max(abs(rowSums(Z^2) - 1)) > 1e-8)
        stop("Invalid positive-sphere composition responses.")
      list(Z = Z, X = matrix(data$x, ncol = 1L), group = data$group,
           embedding = "extrinsic chordal kernel on square-root compositions")
    }, stop("Unknown geometry."))
}

dti_geometry_frechet_anova <- function(adapter, geometry, core, alpha = 0.05) {
  Z <- adapter$Z; g <- dti_two_groups(adapter$group, nrow(Z))
  if (geometry == "composition") {
    pooled_mean <- core$frechet_mean_sphere(Z)
    group_means <- lapply(1:2, function(j) core$frechet_mean_sphere(Z[g == j, , drop = FALSE]))
    d2_pooled <- core$sphere_distance_to(Z, pooled_mean)^2
    d2_group <- numeric(nrow(Z))
    for (j in 1:2) d2_group[g == j] <-
      core$sphere_distance_to(Z[g == j, , drop = FALSE], group_means[[j]])^2
  } else {
    pooled_mean <- colMeans(Z)
    d2_pooled <- rowSums(sweep(Z, 2L, pooled_mean, "-")^2)
    d2_group <- numeric(nrow(Z))
    for (j in 1:2) {
      group_data <- Z[g == j, , drop = FALSE]
      d2_group[g == j] <- rowSums(sweep(group_data, 2L, colMeans(group_data), "-")^2)
    }
  }
  dti_frechet_anova(d2_group, d2_pooled, g, alpha)
}

# These predictor functions are fixed in the supplied generators; no outcomes
# or observed group separations are used to choose the adjustment basis. The
# SPD primitive basis spans every mean trajectory in its supplied scenarios.
dti_dbrda_basis <- function(adapter, geometry, core) {
  x <- adapter$X[, 1L]
  switch(geometry, wasserstein = core$raw_analysis_basis(x),
         spd = core$lc_mean_basis(x), composition = core$gfr_features(x))
}

# A method can be under its own null in a data-generating alternative for
# another method. Keep that distinction in every numerical comparison. The
# chordal composition regression is not the intrinsic spherical mean test.
dti_benchmark_truth <- function(method, scenario, design, geometry) {
  status <- dti_method_truth_status(method, scenario, design)
  marginal <- method %in% c("Frechet ANOVA", "Random-feature MMD", "Unadjusted energy")
  status[marginal & design == "imbalanced"] <- "different estimand"
  status[geometry == "composition" & method == "Covariate-adjusted dbRDA" &
           scenario == "radial"] <- "different estimand"
  status[geometry == "composition" & method == "Frechet ANOVA" &
           scenario %in% c("radial", "directional")] <- "null not established"
  status[geometry == "composition" & design == "imbalanced" &
           method %in% c("mean/variance", "residual", "residual CvM permutation",
                         "Covariate-adjusted dbRDA")] <- "working-model null not established"
  status
}

# Each geometry checkpoint has a code/config/task signature and keyed complete
# method rows.  A batch must finish successfully before any rows are committed;
# failed workers (including NULL after process termination) cannot look complete.
dti_run_geometry <- function(geometry, cfg, workers, output) {
  core <- dti_load_geometry_core(geometry)
  scenarios <- c("null", "mean_risk", "radial", "directional")
  tasks <- do.call(rbind, lapply(cfg$x_designs, function(design) {
    expand.grid(
      n = if (identical(design, "imbalanced")) cfg$imbalanced_n else cfg$n_seq,
      scenario = scenarios,
      replicate = seq_len(cfg$repetitions),
      x_design = design,
      KEEP.OUT.ATTRS = FALSE,
      stringsAsFactors = FALSE
    )
  }))
  rownames(tasks) <- NULL
  keys <- do.call(paste, c(tasks, sep = "|"))
  if (anyDuplicated(keys)) stop("Duplicate benchmark tasks.")
  checksums <- tools::md5sum(c(core$source_path,
    file.path(DTI_DRIVER_DIRECTORY, c("literature_comparators.R", "run_competitor_benchmarks.R",
                                      "simulation_design_helpers.R"))))
  signature <- list(version = 2L, geometry = geometry, configuration = cfg,
                    tasks = tasks, source_md5 = unname(checksums),
                    R_version = as.character(getRversion()),
                    RNGkind = RNGkind())
  checkpoint <- file.path(output, paste0(geometry, "_checkpoint.rds"))
  if (identical(Sys.getenv("RESET_SIM_CHECKPOINT", "0"), "1") &&
      file.exists(checkpoint)) {
    unlink(checkpoint)
  }
  state <- list(signature = signature, results = list())
  if (file.exists(checkpoint)) {
    state <- readRDS(checkpoint)
    if (!is.list(state) || !identical(state$signature, signature) ||
        !is.list(state$results) || anyDuplicated(names(state$results)) ||
        any(!names(state$results) %in% keys))
      stop("Incompatible checkpoint ", checkpoint,
           ". Use a fresh DTI_COMPETITOR_OUTDIR for changed code/configuration.")
    if (length(state$results) && any(!vapply(state$results, function(rows)
      is.data.frame(rows) && nrow(rows) == 4L &&
        setequal(rows$method, c("RCIT (published HBE)", "Random-feature MMD", "Frechet ANOVA", "Covariate-adjusted dbRDA")),
      logical(1L)))) stop("Checkpoint contains incomplete method rows.")
  }
  pending <- which(!keys %in% names(state$results))
  batches <- split(pending, ceiling(seq_along(pending) / workers))
  run_one <- function(index) {
    task <- tasks[index, , drop = FALSE]
    task_n_index <- dti_task_n_index(task$n, task$x_design, cfg)
    generated <- dti_generate_evaluation(core, geometry, task$n, task$scenario,
                                        task$replicate, task$x_design,
                                        task_n_index)
    adapter <- dti_geometry_adapter(generated$data, geometry)
    # The seed map is injective over geometry, predictor design, size index,
    # scenario, replication, and method, and is independent of scheduling.
    n_index <- task_n_index
    scenario_index <- match(task$scenario, scenarios)
    rcit_seed <- dti_comparator_seed(
      geometry, task$x_design, n_index, scenario_index, task$replicate, 1L
    )
    mmd_seed <- dti_comparator_seed(
      geometry, task$x_design, n_index, scenario_index, task$replicate, 2L
    )
    dbrda_seed <- dti_comparator_seed(
      geometry, task$x_design, n_index, scenario_index, task$replicate, 3L
    )
    rcit <- dti_rf_rcit(adapter$Z, adapter$X, adapter$group,
      cfg$rcit_response_features, cfg$rcit_predictor_features, cfg$ridge,
      cfg$spectral_draws, cfg$alpha, rcit_seed)
    mmd <- dti_rf_mmd(adapter$Z, adapter$group, cfg$mmd_features,
                      cfg$spectral_draws, cfg$alpha, mmd_seed)
    anova <- dti_geometry_frechet_anova(adapter, geometry, core, cfg$alpha)
    dbrda <- dti_adjusted_dbrda(adapter$Z, dti_dbrda_basis(adapter, geometry, core),
                               adapter$group, cfg$dbrda_permutations, cfg$alpha, dbrda_seed)
    results <- list(rcit, mmd, anova, dbrda)
    methods <- c("RCIT (published HBE)", "Random-feature MMD", "Frechet ANOVA", "Covariate-adjusted dbRDA")
    do.call(rbind, lapply(seq_along(results), function(j) {
      result <- results[[j]]
      data.frame(geometry = geometry, x_design = task$x_design,
        scenario = task$scenario, n_eval_per_group = task$n, replicate = task$replicate,
        method = methods[j],
        truth_status = dti_benchmark_truth(methods[j], task$scenario, task$x_design, geometry),
        benchmark_family = c("conditional law", "marginal distribution", "marginal mean/risk", "covariate-adjusted mean regression")[j],
        null_hypothesis = c("response independent of group given X",
                            "equal marginal laws in the chosen kernel embedding",
                            "equal marginal Frechet means and variances",
                            "zero group and group-by-basis block in response-coordinate mean regression")[j],
        proposed_target = c("Test 3 contextual conditional-law comparison",
                            "Tests 1-3 contextual marginal comparison", "Test 1 marginal mean/risk",
                            "Test 1 mean-regression contextual comparison")[j],
        statistic = result$statistic, p_value = result$p_value, reject = result$reject,
        critical_value = result$critical_value, reference_rank = result$reference_rank,
        reference_draws = result$reference_draws,
        calibration = c("RCIT HBE analytic three-moment approximation",
          "plug-in spectral weighted chi-square; plus-one numerical Monte Carlo p",
          "asymptotic chi-square(1)", "Freedman-Lane reduced-model residual permutation")[j],
        paired_with_proposed = cfg$mode != "smoke",
        embedding = if (j == 3L && geometry == "composition")
          "intrinsic spherical geodesic distance" else adapter$embedding,
        response_features = result$response_features, predictor_features = result$predictor_features,
        effective_response_features = if (is.null(result$effective_response_features))
          result$response_features else result$effective_response_features,
        response_bandwidth = result$response_bandwidth,
        predictor_bandwidth = result$predictor_bandwidth, ridge = result$ridge,
        data_seed = generated$seed,
        comparator_seed = c(rcit_seed, mmd_seed, NA_integer_, dbrda_seed)[j],
        applicability = if (is.null(result$applicability)) "finite-feature approximation" else result$applicability,
        stringsAsFactors = FALSE)
    }))
  }
  for (batch in batches) {
    rows <- if (workers == 1L) lapply(batch, run_one) else
      parallel::mclapply(batch, run_one, mc.cores = min(workers, length(batch)),
                         mc.preschedule = TRUE, mc.set.seed = FALSE)
    valid <- vapply(rows, function(value) is.data.frame(value) && nrow(value) == 4L, logical(1L))
    if (!all(valid)) stop("Benchmark worker failed: ", paste(rows[[which(!valid)[1L]]], collapse = " "))
    names(rows) <- keys[batch]
    state$results[names(rows)] <- rows
    dti_atomic_rds(state, checkpoint)
    partial <- do.call(rbind, unname(state$results))
    utils::write.csv(partial, file.path(output, paste0(geometry, "_partial.csv")), row.names = FALSE)
    message(geometry, ": checkpointed ", length(state$results), "/", nrow(tasks), " tasks")
  }
  result <- do.call(rbind, unname(state$results[keys]))
  rownames(result) <- NULL
  result
}

dti_summarize_competitors <- function(raw) {
  group_columns <- c("geometry", "x_design", "scenario", "n_eval_per_group", "method", "null_hypothesis",
                     "benchmark_family", "proposed_target", "embedding", "calibration",
                     "paired_with_proposed", "truth_status")
  keys <- do.call(paste, c(raw[group_columns], sep = "|"))
  rows <- lapply(split(raw, keys), function(data) {
    row <- data[1L, group_columns, drop = FALSE]
    applicable <- is.finite(data$p_value) & !is.na(data$reject)
    count <- sum(applicable)
    estimate <- if (count) mean(data$reject[applicable]) else NA_real_
    row$rejection_probability <- estimate
    row$mc_se <- if (count) sqrt(estimate * (1 - estimate) / count) else NA_real_
    row$replicate_count <- count
    row$non_applicable_count <- nrow(data) - count
    interval <- if (count) dti_wilson_interval(sum(data$reject[applicable]), count) else matrix(NA_real_, 1L, 2L)
    row$wilson_lower <- interval[1L, 1L]; row$wilson_upper <- interval[1L, 2L]
    row
  })
  result <- do.call(rbind, rows); rownames(result) <- NULL; result
}

# Presentation helpers keep the method-specific inferential status visible in
# every comparison legend, while preserving a common colour for a method across
# its status-specific entries.
dti_method_truth_label <- function(method, truth_status) {
  short_method <- c(
    "mean/variance" = "mean/variance",
    "residual" = "residual",
    "angle-based" = "angle-based",
    "RCIT (published HBE)" = "RCIT-HBE",
    "Covariate-adjusted dbRDA" = "dbRDA",
    "Random-feature MMD" = "RF-MMD",
    "Frechet ANOVA" = "Frechet ANOVA",
    "residual CvM permutation" = "residual CvM",
    "Unadjusted energy" = "energy"
  )[as.character(method)]
  if (anyNA(short_method)) {
    stop("No concise display label is defined for: ",
         paste(unique(method[is.na(short_method)]), collapse = ", "))
  }
  paste0(unname(short_method), " [", as.character(truth_status), "]")
}

dti_method_truth_colours <- function(data, method_colours) {
  labels <- unique(data$method_truth)
  methods <- data$method[match(labels, data$method_truth)]
  colours <- unname(method_colours[methods])
  if (anyNA(colours)) {
    stop("No presentation colour is defined for: ",
         paste(unique(methods[is.na(colours)]), collapse = ", "))
  }
  stats::setNames(colours, labels)
}

dti_primary_reporting_rows <- function(data, cfg) {
  data[
    (data$x_design == "balanced" &
       data$n_eval_per_group == max(cfg$n_seq)) |
      (data$x_design == "imbalanced" &
         data$n_eval_per_group == cfg$imbalanced_n),
    , drop = FALSE
  ]
}

# Read original summaries only when they already exist; do not run or overwrite
# proposed methods.  Matching size/scenario/mode is explicit.  New outputs retain
# marginal versus conditional targets, and do not interpret imbalanced-X
# marginal rejection as conditional-null type-I error.
dti_merge_proposed <- function(competitors, cfg, output, directory = DTI_DRIVER_DIRECTORY) {
  default_proposed_root <- Sys.getenv(
    "DTI_OUTPUT_ROOT",
    file.path(dirname(DTI_DRIVER_DIRECTORY), "results")
  )
  proposed_root <- Sys.getenv("DTI_PROPOSED_ROOT", default_proposed_root)
  directory_names <- c(wasserstein = "wasserstein_theorem_aligned",
                       spd = "spd_log_cholesky_positive_control",
                       composition = "compositional_sphere_positive_control")
  script_names <- c(
    wasserstein = "wasserstein_intrinsic_rigorous_final.R",
    spd = "spd_log_cholesky_intrinsic_rigorous_final.R",
    composition = "compositional_sphere_intrinsic_rigorous_final.R"
  )
  suffix <- if (cfg$mode == "full") "_output" else paste0("_", cfg$mode, "_output")
  competitors$nuisance_training_per_group <- NA_integer_
  tables <- list()
  for (geometry in unique(competitors$geometry)) {
    for (design in cfg$x_designs) {
      filename <- if (design == "balanced") "empirical_size_and_power.csv" else "confounding_check_summary.csv"
      candidates <- unique(c(file.path(proposed_root, paste0(directory_names[geometry], suffix), "tables", filename),
                             file.path(proposed_root, geometry, "tables", filename),
                             file.path(proposed_root, geometry, filename)))
      available <- candidates[file.exists(candidates)]
      if (!length(available)) next
      run_directory <- dirname(dirname(available[1L]))
      manifest_path <- file.path(run_directory, "run_manifest.csv")
      completion_path <- file.path(run_directory, "RUN_COMPLETED")
      if (!file.exists(manifest_path) || !file.exists(completion_path)) {
        stop("Refusing to merge an unverified proposed run: ", run_directory)
      }
      manifest <- utils::read.csv(manifest_path, stringsAsFactors = FALSE)
      if (!identical(names(manifest), c("field", "value")) ||
          anyDuplicated(manifest$field)) {
        stop("Malformed run manifest: ", manifest_path)
      }
      manifest_value <- function(field) {
        value <- manifest$value[manifest$field == field]
        if (length(value) != 1L) stop("Manifest field missing or duplicated: ", field)
        as.character(value)
      }
      recorded_mode <- tolower(manifest_value("run_mode"))
      if (!startsWith(recorded_mode, cfg$mode)) {
        stop("Proposed run mode does not match comparator mode: ", run_directory)
      }
      recorded_md5 <- manifest_value("script_md5")
      current_script <- file.path(DTI_DRIVER_DIRECTORY, script_names[geometry])
      if (!identical(recorded_md5, unname(tools::md5sum(current_script)))) {
        stop("Proposed output was generated by a different core script: ",
             run_directory)
      }
      helper_files <- c(
        simulation_design_helper_md5 = "simulation_design_helpers.R",
        comparison_helper_md5 = "literature_comparators.R",
        limiting_law_helper_md5 = "intrinsic_limit_critical_values.R"
      )
      for (field in names(helper_files)) {
        current_hash <- unname(tools::md5sum(file.path(directory, helper_files[[field]])))
        if (!identical(manifest_value(field), current_hash)) {
          stop("Proposed output has incompatible helper provenance (", field, "): ", run_directory)
        }
      }
      if (!identical(manifest_value("RNG_kind"), "L'Ecuyer-CMRG,Inversion,Rejection"))
        stop("Proposed output uses a different data RNG algorithm: ", run_directory)
      size_field <- intersect(
        c("evaluation_size_grid", "sample_size_grid",
          "sample_size_grid_eval_per_group"), manifest$field
      )[1L]
      if (is.na(size_field)) stop("Sample-size grid is absent from ", manifest_path)
      recorded_sizes <- suppressWarnings(as.numeric(strsplit(
        manifest_value(size_field), ",", fixed = TRUE
      )[[1L]]))
      if (!identical(recorded_sizes, as.numeric(cfg$n_seq))) {
        if (cfg$mode != "full") {
          warning(
            "Skipping proposed non-full output with a different sample-size grid: ",
            run_directory, call. = FALSE
          )
          next
        }
        stop("Proposed and comparator sample-size grids differ: ", run_directory)
      }
      recorded_repetitions <- suppressWarnings(as.integer(
        manifest_value("B_evaluation")
      ))
      if (!identical(recorded_repetitions, as.integer(cfg$repetitions))) {
        if (cfg$mode != "full") {
          warning(
            "Skipping proposed non-full output with a different replicate count: ",
            run_directory, call. = FALSE
          )
          next
        }
        stop("Proposed and comparator replicate counts differ: ", run_directory)
      }
      completion <- readLines(completion_path, warn = FALSE)
      if (!any(completion == "status=complete")) {
        stop("Proposed run is not marked complete: ", run_directory)
      }
      data <- utils::read.csv(available[1L], stringsAsFactors = FALSE)
      size_column <- intersect(c("n_eval_per_group", "n_per_group"), names(data))[1L]
      if (is.na(size_column) || !all(c("test", "scenario", "rejection_probability", "mc_se") %in% names(data)))
        stop("Original summary has an unsupported schema: ", available[1L])
      data <- data[data[[size_column]] %in% cfg$n_seq, , drop = FALSE]
      if (!nrow(data)) next
      if (!"replicate_count" %in% names(data) || anyNA(data$replicate_count) ||
          any(data$replicate_count != cfg$repetitions)) {
        stop("Proposed summary has an incompatible replicate count: ", available[1L])
      }
      training_column <- intersect(
        c("N_train_per_group", "n_train_per_group_test2",
          "n_train_per_group"), names(data)
      )[1L]
      nuisance_training <- if (is.na(training_column)) {
        rep(NA_integer_, nrow(data))
      } else {
        as.integer(data[[training_column]])
      }
      method <- as.character(data$test)
      known_methods <- c(
        "mean/variance", "residual", "angle-based", "Unadjusted energy"
      )
      if (any(!method %in% known_methods)) {
        stop(
          "Original summary contains an unrecognized method label: ",
          paste(unique(method[!method %in% known_methods]), collapse = ", ")
        )
      }
      is_energy <- method == "Unadjusted energy"
      proposed_target <- c(
        "mean/variance" = "mean/variance",
        "residual" = "residual",
        "angle-based" = "angle-based",
        "Unadjusted energy" = "Tests 1-3 contextual marginal comparison"
      )[method]
      null_hypothesis <- c(
        "mean/variance" = paste(
          "equal global Frechet regression targets and adjusted risks",
          "on the fixed grid"
        ),
        "residual" = "equal standardized marginal residual laws",
        "angle-based" = "equal conditional fixed-angle-event probabilities on fixed grid",
        "Unadjusted energy" = "equal marginal object distributions"
      )[method]
      tables[[length(tables) + 1L]] <- data.frame(geometry = geometry, x_design = design,
        scenario = data$scenario, n_eval_per_group = data[[size_column]], method = data$test,
        benchmark_family = ifelse(
          is_energy, "marginal distribution comparator", "proposed procedure"
        ),
        proposed_target = unname(proposed_target),
        null_hypothesis = unname(null_hypothesis),
        embedding = "original intrinsic object metric",
        calibration = ifelse(
          is_energy, "label permutation under marginal exchangeability",
          "original theorem-specific reference"
        ),
        paired_with_proposed = TRUE,
        rejection_probability = data$rejection_probability, mc_se = data$mc_se,
        replicate_count = data$replicate_count,
        non_applicable_count = 0L,
        nuisance_training_per_group = nuisance_training,
        source_file = normalizePath(available[1L]), stringsAsFactors = FALSE)

      # Test 2 has a direct scalar-distribution comparator evaluated on exactly
      # the same independently fitted standardized metric residuals as the
      # proposed residual procedure.  It is written by each geometry's core
      # simulation and must be included in the combined benchmark output.
      residual_file <- file.path(
        proposed_root, paste0(directory_names[geometry], suffix), "tables",
        "residual_cvm_comparator_summary.csv"
      )
      if (design == "balanced" && file.exists(residual_file)) {
        residual <- utils::read.csv(residual_file, stringsAsFactors = FALSE)
        residual_size <- intersect(
          c("n_eval_per_group", "n_per_group"), names(residual)
        )[1L]
        required <- c(
          "scenario", "test", "rejection_probability", "mc_se"
        )
        if (is.na(residual_size) || !all(required %in% names(residual))) {
          stop("Residual comparator summary has an unsupported schema: ",
               residual_file)
        }
        residual <- residual[
          residual[[residual_size]] %in% cfg$n_seq, , drop = FALSE
        ]
        if (nrow(residual)) {
          if (!"replicate_count" %in% names(residual) ||
              anyNA(residual$replicate_count) ||
              any(residual$replicate_count != cfg$repetitions)) {
            stop("Residual comparator has an incompatible replicate count: ",
                 residual_file)
          }
          residual_training_column <- intersect(
            c("N_train_per_group", "n_train_per_group_test2",
              "n_train_per_group"), names(residual)
          )[1L]
          residual_training <- if (is.na(residual_training_column)) {
            rep(NA_integer_, nrow(residual))
          } else {
            as.integer(residual[[residual_training_column]])
          }
          tables[[length(tables) + 1L]] <- data.frame(
            geometry = geometry,
            x_design = design,
            scenario = residual$scenario,
            n_eval_per_group = residual[[residual_size]],
            method = residual$test,
            benchmark_family = "same fitted metric residuals",
            proposed_target = "residual",
            null_hypothesis = paste(
              "equal marginal distributions of the fitted standardized",
              "metric residuals"
            ),
            embedding = "scalar standardized squared metric residual",
            calibration = paste(
              "label permutation of the same fitted residual scores;",
              "reported as a contextual finite-sample benchmark"
            ),
            paired_with_proposed = TRUE,
            rejection_probability = residual$rejection_probability,
            mc_se = residual$mc_se,
            replicate_count = residual$replicate_count,
            non_applicable_count = 0L,
            nuisance_training_per_group = residual_training,
            source_file = normalizePath(residual_file),
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }
  competitors$source_file <- file.path(output, "competitor_raw.csv")
  if (length(tables)) {
    proposed <- do.call(rbind, tables)
    proposed$truth_status <- dti_benchmark_truth(proposed$method, proposed$scenario,
                                                proposed$x_design, proposed$geometry)
    interval <- dti_wilson_interval(round(proposed$rejection_probability * proposed$replicate_count),
                                    proposed$replicate_count)
    proposed$wilson_lower <- interval[, 1L]; proposed$wilson_upper <- interval[, 2L]
    merged <- rbind(competitors, proposed[, names(competitors), drop = FALSE])
  } else merged <- competitors
  utils::write.csv(merged, file.path(output, "comparison_table.csv"), row.names = FALSE)
  utils::write.csv(merged, file.path(output, "empirical_size_and_power_with_competitors.csv"), row.names = FALSE)
  message("Merged ", sum(merged$benchmark_family == "proposed procedure"),
          " existing proposed summary rows; missing originals are not regenerated.")
  # Binomial Wilson intervals retain nonzero uncertainty even when all decisions
  # agree. MC standard errors are also retained for compatibility with core CSVs.
  compact <- dti_primary_reporting_rows(merged, cfg)
  escape <- function(value) {
    value <- gsub("_", "\\_", value, fixed = TRUE)
    gsub("&", "\\&", value, fixed = TRUE)
  }
  row_terminator <- paste0(" ", intToUtf8(92L), intToUtf8(92L))
  rows <- vapply(seq_len(nrow(compact)), function(i) paste0(
    paste(escape(c(compact$geometry[i], compact$x_design[i], compact$scenario[i],
                   compact$method[i], compact$truth_status[i],
                   sprintf("%.3f [%.3f, %.3f]", compact$rejection_probability[i],
                                              compact$wilson_lower[i], compact$wilson_upper[i]))),
          collapse = " & "), row_terminator), character(1L))
  writeLines(c("\\begin{tabular}{llllll}", "\\hline",
    paste0("Geometry & X design & Scenario & Method & Truth status & Rejection rate [95\\% Wilson interval]", row_terminator),
    "\\hline", rows, "\\hline", "\\end{tabular}"), file.path(output, "comparison_table.tex"))
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("ggplot2 is required for comparison figures.")
  method_colours <- c("mean/variance" = "#0072B2", "residual" = "#E69F00",
    "angle-based" = "#009E73", "RCIT (published HBE)" = "#CC79A7",
    "Covariate-adjusted dbRDA" = "#D55E00", "Random-feature MMD" = "#56B4E9",
    "Frechet ANOVA" = "#666666", "residual CvM permutation" = "#88419D",
    "Unadjusted energy" = "#111111")
  plot_data <- merged
  plot_data$method_truth <- dti_method_truth_label(
    plot_data$method, plot_data$truth_status
  )
  plot_colours <- dti_method_truth_colours(plot_data, method_colours)
  figure <- ggplot2::ggplot(plot_data, ggplot2::aes(n_eval_per_group, rejection_probability, colour = method_truth)) +
    ggplot2::geom_hline(yintercept = cfg$alpha, linetype = "dashed", colour = "grey50") +
    ggplot2::geom_line() + ggplot2::geom_point(size = 1.3) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = wilson_lower, ymax = wilson_upper), width = 0) +
    ggplot2::facet_grid(scenario + x_design ~ geometry) +
    ggplot2::scale_colour_manual(values = plot_colours) +
    ggplot2::coord_cartesian(ylim = c(0, 1)) + ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(legend.position = "bottom", legend.box = "vertical") +
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = 3L, byrow = TRUE)) +
    ggplot2::labs(x = "Evaluation observations per group",
                  y = "Rejection probability (95% Wilson intervals)",
                  colour = NULL)
  ggplot2::ggsave(file.path(output, "figure_competitor_comparison.png"), figure,
                 width = 12, height = if (length(cfg$x_designs) == 1L) 10 else 15, dpi = 180)

  # Overlay only scientifically related methods in each targeted comparison.
  # Mean/risk and dbRDA are deliberately called related, not identical nulls:
  # dbRDA is a mean-regression test and uses chordal geometry for compositions.
  families <- list(
    mean_regression = c("mean/variance", "Covariate-adjusted dbRDA"),
    residual_distribution = c("residual", "residual CvM permutation"),
    conditional_distribution = c("angle-based", "RCIT (published HBE)"),
    marginal_context = c("Frechet ANOVA", "Random-feature MMD", "Unadjusted energy")
  )
  for (family in names(families)) {
    selected <- plot_data[plot_data$method %in% families[[family]], , drop = FALSE]
    if (!nrow(selected)) next
    comparison <- ggplot2::ggplot(selected, ggplot2::aes(
      n_eval_per_group, rejection_probability, colour = method_truth, shape = method_truth)) +
      ggplot2::geom_hline(yintercept = cfg$alpha, linetype = "dashed", colour = "grey50") +
      ggplot2::geom_line() + ggplot2::geom_point(size = 1.6) +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = wilson_lower, ymax = wilson_upper), width = 0) +
      ggplot2::facet_grid(scenario + x_design ~ geometry) +
      ggplot2::scale_colour_manual(values = dti_method_truth_colours(selected, method_colours)) +
      ggplot2::coord_cartesian(ylim = c(0, 1)) + ggplot2::theme_bw(base_size = 10) +
      ggplot2::theme(legend.position = "bottom", legend.box = "vertical") +
      ggplot2::guides(
        colour = ggplot2::guide_legend(nrow = 2L, byrow = TRUE),
        shape = ggplot2::guide_legend(nrow = 2L, byrow = TRUE)
      ) +
      ggplot2::labs(x = "Evaluation observations per group",
                    y = "Rejection probability (95% Wilson intervals)",
                    colour = NULL, shape = NULL)
    ggplot2::ggsave(file.path(output, paste0("figure_comparison_", family, ".png")), comparison,
                    width = 11, height = if (length(cfg$x_designs) == 1L) 9 else 14, dpi = 180)
  }
  null_rows <- plot_data[plot_data$truth_status == "null", , drop = FALSE]
  utils::write.csv(null_rows, file.path(output, "null_rejection_summary.csv"), row.names = FALSE)
  if (nrow(null_rows)) {
    null_figure <- ggplot2::ggplot(null_rows, ggplot2::aes(
      n_eval_per_group, rejection_probability, colour = method_truth)) +
      ggplot2::geom_hline(yintercept = cfg$alpha, linetype = "dashed", colour = "black") +
      ggplot2::geom_line() + ggplot2::geom_point(size = 1.4) +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = wilson_lower, ymax = wilson_upper), width = 0) +
      ggplot2::facet_grid(scenario + x_design ~ geometry) +
      ggplot2::scale_colour_manual(values = dti_method_truth_colours(null_rows, method_colours)) +
      ggplot2::coord_cartesian(ylim = c(0, min(1, max(0.15, null_rows$wilson_upper, na.rm = TRUE) * 1.05))) +
      ggplot2::theme_bw(base_size = 10) +
      ggplot2::theme(legend.position = "bottom", legend.box = "vertical") +
      ggplot2::guides(colour = ggplot2::guide_legend(nrow = 2L, byrow = TRUE)) +
      ggplot2::labs(x = "Evaluation observations per group",
                    y = "Null rejection probability (95% Wilson intervals)",
                    colour = NULL)
    ggplot2::ggsave(file.path(output, "figure_null_rejection.png"), null_figure,
                    width = 12, height = if (length(cfg$x_designs) == 1L) 9 else 14, dpi = 180)
  }
  merged
}

dti_run_competitor_benchmarks <- function(arguments = commandArgs(TRUE)) {
  if (length(arguments) > 1L) stop("Supply at most one geometry argument.")
  geometries <- if (!length(arguments) || identical(arguments, "all"))
    c("wasserstein", "spd", "composition") else arguments
  if (any(!geometries %in% c("wasserstein", "spd", "composition"))) stop("Unknown geometry argument.")
  cfg <- dti_benchmark_configuration(); workers <- dti_worker_count()
  default_output_root <- Sys.getenv(
    "DTI_OUTPUT_ROOT",
    file.path(dirname(DTI_DRIVER_DIRECTORY), "results")
  )
  output <- Sys.getenv(
    "DTI_COMPETITOR_OUTDIR",
    file.path(default_output_root, paste0("competitors_", cfg$mode))
  )
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  output <- normalizePath(output, mustWork = TRUE)
  # Invalidate only the geometries requested by this invocation before any
  # work begins.  Checkpoints remain available for a valid resume, but a
  # failed rerun cannot leave a previous completion marker in place.
  for (geometry in geometries) {
    geometry_output <- file.path(output, geometry)
    dir.create(geometry_output, recursive = TRUE, showWarnings = FALSE)
    stale_completion <- c(
      file.path(geometry_output, "RUN_COMPLETED"),
      file.path(geometry_output, "benchmark_manifest.rds")
    )
    stale_completion <- stale_completion[file.exists(stale_completion)]
    if (length(stale_completion)) unlink(stale_completion)
  }
  root_sentinel <- file.path(output, "RUN_COMPLETED")
  if (file.exists(root_sentinel)) unlink(root_sentinel)
  # Threads must be limited by the launcher before R starts as well, because
  # some BLAS builds read these variables only during process initialization.
  Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
             VECLIB_MAXIMUM_THREADS = "1", BLAS_NUM_THREADS = "1")
  message("Benchmark mode=", cfg$mode, "; workers=", workers, "; output=", output)
  raw <- do.call(rbind, lapply(geometries, dti_run_geometry,
                              cfg = cfg, workers = workers, output = output))
  summary <- dti_summarize_competitors(raw)
  for (geometry in geometries) {
    geometry_output <- file.path(output, geometry)
    dir.create(geometry_output, showWarnings = FALSE)
    utils::write.csv(raw[raw$geometry == geometry, ],
                     file.path(geometry_output, "competitor_raw.csv"), row.names = FALSE)
    geometry_summary <- summary[summary$geometry == geometry, ]
    utils::write.csv(geometry_summary, file.path(geometry_output, "competitor_summary.csv"), row.names = FALSE)
    invisible(dti_merge_proposed(geometry_summary, cfg, geometry_output))
    manifest_path <- file.path(geometry_output, "benchmark_manifest.rds")
    dti_atomic_rds(
      dti_geometry_manifest(geometry, cfg), manifest_path
    )
    manifest_md5 <- unname(tools::md5sum(manifest_path))
    if (is.na(manifest_md5)) stop("Cannot hash geometry manifest: ", manifest_path)
    writeLines(
      c(
        "status=complete", paste0("mode=", cfg$mode),
        paste0("manifest_md5=", manifest_md5)
      ),
      file.path(geometry_output, "RUN_COMPLETED")
    )
  }

  # Array jobs invoke this driver once per geometry.  Rebuild the root-level
  # comparison from every completed geometry subdirectory so the last array
  # task produces one combined table and figure instead of overwriting the
  # preceding tasks' root-level files.
  available <- c("wasserstein", "spd", "composition")
  raw_files <- file.path(output, available, "competitor_raw.csv")
  summary_files <- file.path(output, available, "competitor_summary.csv")
  present <- vapply(
    available, dti_geometry_completion_valid, logical(1L),
    output = output, cfg = cfg
  )
  if (!any(present)) stop("No completed geometry-specific comparator output was found.")
  combined_raw <- do.call(rbind, lapply(raw_files[present], utils::read.csv,
                                        stringsAsFactors = FALSE))
  combined_summary <- do.call(rbind, lapply(
    summary_files[present], utils::read.csv, stringsAsFactors = FALSE
  ))
  rownames(combined_raw) <- NULL
  rownames(combined_summary) <- NULL
  utils::write.csv(combined_raw, file.path(output, "competitor_raw.csv"),
                   row.names = FALSE)
  utils::write.csv(combined_summary, file.path(output, "competitor_summary.csv"),
                   row.names = FALSE)
  merged <- dti_merge_proposed(combined_summary, cfg, output)
  completed_geometries <- available[present]
  geometry_manifests <- stats::setNames(lapply(
    completed_geometries,
    function(geometry) readRDS(file.path(
      output, geometry, "benchmark_manifest.rds"
    ))
  ), completed_geometries)
  dti_atomic_rds(list(configuration = cfg, geometry = completed_geometries,
                      workers = workers,
                      RNGkind = RNGkind(),
                      code_md5 = tools::md5sum(file.path(DTI_DRIVER_DIRECTORY,
                        c("literature_comparators.R", "run_competitor_benchmarks.R", "simulation_design_helpers.R"))),
                      geometry_manifests = geometry_manifests,
                      session = utils::sessionInfo(),
                      scope = paste(
                        "published RCIT algorithm with analytic HBE approximation;",
                        "covariate-adjusted coordinate dbRDA with reduced-residual permutations;",
                        "marginal random-feature MMD and Frechet ANOVA;",
                        "same-score residual CvM merged from the core runs"
                      )),
                 file.path(output, "competitor_manifest.rds"))
  expected_geometries <- c("wasserstein", "spd", "composition")
  sentinel_valid <- vapply(
    expected_geometries, dti_geometry_completion_valid, logical(1L),
    output = output, cfg = cfg
  )
  partial_sentinel <- file.path(output, "RUN_PARTIAL")
  if (all(sentinel_valid)) {
    if (file.exists(partial_sentinel)) unlink(partial_sentinel)
    geometry_manifest_md5 <- vapply(expected_geometries, function(geometry) {
      unname(tools::md5sum(file.path(
        output, geometry, "benchmark_manifest.rds"
      )))
    }, character(1L))
    writeLines(
      c(
        "status=complete", paste0("mode=", cfg$mode),
        paste0("geometries=", paste(expected_geometries, collapse = ",")),
        paste0(
          "geometry_manifest_md5=",
          paste(paste(expected_geometries, geometry_manifest_md5, sep = ":"),
                collapse = ",")
        )
      ),
      root_sentinel
    )
  } else {
    if (file.exists(root_sentinel)) unlink(root_sentinel)
    writeLines(c("status=partial", paste0("mode=", cfg$mode),
                 paste0("geometries=", paste(completed_geometries, collapse = ","))),
               partial_sentinel)
  }
  invisible(list(raw = combined_raw, summary = combined_summary,
                 comparison = merged))
}

if (sys.nframe() == 0L) dti_run_competitor_benchmarks()
