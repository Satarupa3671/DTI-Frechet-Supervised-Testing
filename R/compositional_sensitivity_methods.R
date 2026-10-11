# Isolated method layer for the mean-variance (Test 1) and radial (Test 2) study.
#
# The shared three-test R files retain the original definitions. This module evaluates only
# their definitions and pre-driver constants, then calls the original Test 1,
# Test 2, dbRDA, and same-score CvM functions.  It neither sources nor invokes
# any legacy automatic driver.

t12_geometry <- function(geometry) {
  geometry <- tolower(trimws(as.character(geometry)[1L]))
  aliases <- c(w = "wasserstein", wasserstein = "wasserstein",
               spd = "spd", composition = "composition",
               compositional = "composition")
  answer <- unname(aliases[geometry])
  if (!length(answer) || is.na(answer)) {
    stop("geometry must be one of: wasserstein, spd, composition.")
  }
  answer
}

t12_target <- function(target) {
  target <- gsub("[^a-z0-9]", "", tolower(as.character(target)[1L]))
  if (target %in% c("1", "test1", "meanrisk", "meanvariance")) return("test1")
  if (target %in% c("2", "test2", "residual", "radial")) return("test2")
  stop("target must identify mean-variance (Test 1) or radial (Test 2).")
}

# Manuscript names are display labels; stable internal IDs preserve task seeds
# and compatibility with the original method interfaces.
t12_test_label <- function(target) {
  switch(t12_target(target), test1 = "Mean-variance", test2 = "Radial")
}

t12_method_labels <- function() {
  c(proposed_test1 = "Mean-variance", adjusted_dbrda = "Adjusted dbRDA",
    proposed_test2 = "Radial", residual_cvm = "Same-score CvM")
}

t12_validate_cfg <- function(cfg) {
  if (!is.list(cfg)) stop("cfg must be a list.")
  required <- c("mode", "alpha", "gaussian_draws", "bridge_draws",
                "bridge_intervals", "permutations", "x_grid")
  missing <- setdiff(required, names(cfg))
  if (length(missing)) stop("cfg is missing: ", paste(missing, collapse = ", "))
  if (!identical(cfg$mode, "full") && !identical(cfg$mode, "smoke")) {
    stop("cfg$mode must be 'full' or 'smoke'.")
  }
  if (length(cfg$alpha) != 1L || !is.finite(cfg$alpha) ||
      !isTRUE(all.equal(as.numeric(cfg$alpha), 0.05, tolerance = 0))) {
    stop("cfg$alpha must equal the prespecified value 0.05.")
  }
  integer_fields <- c("gaussian_draws", "bridge_draws",
                      "bridge_intervals", "permutations")
  for (field in integer_fields) {
    value <- cfg[[field]]
    if (length(value) != 1L || !is.finite(value) || value < 1L ||
        value != floor(value)) stop("cfg$", field, " must be a positive integer.")
  }
  if (!is.numeric(cfg$x_grid) || !length(cfg$x_grid) ||
      any(!is.finite(cfg$x_grid)) || anyDuplicated(cfg$x_grid)) {
    stop("cfg$x_grid must be a finite numeric vector of distinct values.")
  }
  if (!identical(as.numeric(cfg$x_grid), c(0.25, 0.50, 0.75))) {
    stop("cfg$x_grid must equal the prespecified grid c(0.25,0.50,0.75).")
  }
  expected <- if (cfg$mode == "full") {
    c(gaussian_draws = 1200L, bridge_draws = 20000L,
      bridge_intervals = 8192L, permutations = 999L)
  } else {
    c(gaussian_draws = 39L, bridge_draws = 199L,
      bridge_intervals = 256L, permutations = 39L)
  }
  observed <- vapply(names(expected), function(name) as.integer(cfg[[name]]),
                     integer(1L))
  if (!identical(unname(observed), unname(expected))) {
    stop("The numerical calibration counts do not match cfg$mode.")
  }
  invisible(cfg)
}

t12_legacy_directory <- function(package_root) {
  candidates <- unique(c(
    file.path(package_root, "R"),
    file.path(package_root, "R", "legacy"),
    file.path(package_root, "legacy"),
    package_root,
    file.path(package_root, "..", "three_tests", "R")
  ))
  required <- c("intrinsic_limit_critical_values.R",
                "literature_comparators.R",
                "simulation_design_helpers.R")
  valid <- vapply(candidates, function(path) {
    dir.exists(path) && all(file.exists(file.path(path, required)))
  }, logical(1L))
  if (!any(valid)) {
    stop("Cannot locate the shared three-test core in package_root/R.")
  }
  normalizePath(candidates[which(valid)[1L]], mustWork = TRUE)
}

t12_source_filename <- function(geometry) {
  switch(t12_geometry(geometry),
    wasserstein = "wasserstein_intrinsic_rigorous_final.R",
    spd = "spd_log_cholesky_intrinsic_rigorous_final.R",
    composition = "compositional_sphere_intrinsic_rigorous_final.R")
}

t12_main_driver_pattern <- function(geometry) {
  switch(t12_geometry(geometry),
    wasserstein = "^# 11[.] Main driver[[:space:]]*$",
    spd = "^# Section 9[.] Main driver[[:space:]]*$",
    composition = "^# Main driver[[:space:]]*$")
}

t12_assignment_name <- function(expression) {
  if (!is.call(expression) || !as.character(expression[[1L]])[1L] %in%
      c("<-", "=")) return(NA_character_)
  if (!is.symbol(expression[[2L]])) return(NA_character_)
  as.character(expression[[2L]])
}

t12_is_direct_source <- function(expression) {
  is.call(expression) && identical(expression[[1L]], as.name("source"))
}

t12_restore_environment <- function(previous) {
  for (name in names(previous)) {
    value <- previous[[name]]
    if (is.na(value)) {
      Sys.unsetenv(name)
    } else {
      do.call(Sys.setenv, stats::setNames(list(value), name))
    }
  }
}

t12_raw_md5 <- function(raw_value) {
  path <- tempfile("t12-md5-", fileext = ".bin")
  on.exit(if (file.exists(path)) unlink(path), add = TRUE)
  connection <- file(path, open = "wb")
  on.exit(try(close(connection), silent = TRUE), add = TRUE)
  writeBin(raw_value, connection)
  close(connection)
  unname(tools::md5sum(path))
}

t12_object_md5 <- function(object) {
  t12_raw_md5(serialize(object, NULL, version = 3L))
}

t12_function_md5 <- function(fun) {
  if (!is.function(fun)) stop("Expected a function.")
  t12_object_md5(list(formals = formals(fun), body = body(fun)))
}

t12_load_core <- function(geometry, package_root, cfg, bootstrap_root) {
  geometry <- t12_geometry(geometry)
  t12_validate_cfg(cfg)
  legacy_directory <- t12_legacy_directory(package_root)
  source_path <- normalizePath(
    file.path(legacy_directory, t12_source_filename(geometry)), mustWork = TRUE
  )
  lines <- readLines(source_path, warn = FALSE)
  marker <- grep(t12_main_driver_pattern(geometry), lines)
  if (length(marker) != 1L) {
    stop("Expected exactly one automatic-driver marker in ", source_path,
         "; found ", length(marker), ".")
  }
  expressions <- parse(text = lines[seq_len(marker - 1L)],
                       keep.source = FALSE)

  bootstrap_root <- normalizePath(bootstrap_root, mustWork = FALSE)
  dir.create(bootstrap_root, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(bootstrap_root)) stop("Cannot create bootstrap_root.")

  environment_names <- c(
    "DTI_SIM_MODE", "SMOKE_SIM", "FAST_SIM", "FULL_SIM",
    "DTI_OUTPUT_ROOT", "SIM_CORES", "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
    "BLAS_NUM_THREADS"
  )
  previous_environment <- Sys.getenv(environment_names, unset = NA_character_)
  names(previous_environment) <- environment_names
  previous_rng_kind <- RNGkind()
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) previous_seed <- get(".Random.seed", envir = .GlobalEnv,
                                     inherits = FALSE)
  previous_strings_as_factors <- getOption("stringsAsFactors")
  on.exit({
    t12_restore_environment(previous_environment)
    do.call(RNGkind, as.list(previous_rng_kind))
    if (had_seed) {
      assign(".Random.seed", previous_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
    options(stringsAsFactors = previous_strings_as_factors)
  }, add = TRUE)

  # Always load the publication definitions.  Smoke mode changes only the
  # numerical calibration counts supplied by this sidecar; it must not replace
  # the N=ceiling(n^1.6) independent nuisance-training regime.
  Sys.setenv(DTI_SIM_MODE = "full", SMOKE_SIM = "0", FAST_SIM = "0",
             FULL_SIM = "1", DTI_OUTPUT_ROOT = bootstrap_root,
             SIM_CORES = "1")

  core <- new.env(parent = globalenv())
  # The three shared helpers are sourced into the isolated environment first.
  # Direct source() expressions in the legacy prefixes are skipped below.
  for (helper in c("intrinsic_limit_critical_values.R",
                   "simulation_design_helpers.R",
                   "literature_comparators.R")) {
    sys.source(file.path(legacy_directory, helper), envir = core,
               keep.source = FALSE)
  }

  directory_names <- c("SCRIPT_DIRECTORY", "script_directory")
  for (expression in expressions) {
    assignment <- t12_assignment_name(expression)
    if (!is.na(assignment) && assignment %in% directory_names) {
      assign(assignment, legacy_directory, envir = core)
      next
    }
    if (t12_is_direct_source(expression)) next
    eval(expression, envir = core)
  }

  required <- switch(geometry,
    wasserstein = c("mv_test_prepare", "mv_gaussian_reference",
                    "residual_process_prepare", "dti_adjusted_dbrda",
                    "dti_residual_cvm"),
    spd = c("mv_test_analysis", "residual_test_analysis",
            "dti_adjusted_dbrda", "dti_residual_cvm"),
    composition = c("mv_inference", "summarize_test1_gaussian_reference",
                    "residual_inference", "fit_training_group",
                    "dti_adjusted_dbrda", "dti_residual_cvm")
  )
  absent <- required[!vapply(required, exists, logical(1L), envir = core,
                             inherits = FALSE)]
  if (length(absent)) {
    stop("The isolated legacy core is missing required definitions: ",
         paste(absent, collapse = ", "))
  }
  core$.t12_geometry <- geometry
  core$.t12_source_path <- source_path
  core$.t12_source_md5 <- unname(tools::md5sum(source_path))
  core$.t12_prefix_last_line <- marker - 1L
  core$.t12_cfg <- cfg
  core$.t12_method_md5 <- setNames(
    vapply(required, function(name) t12_function_md5(get(name, core)),
           character(1L)), required
  )
  # Preserve the original definitions for structural checks and provenance.
  # Acceleration changes numerical execution, never the statistical formula,
  # number of starts, reference budget, or independent training design.
  core$.t12_original_methods <- mget(required, envir = core, inherits = FALSE)
  backend <- if (is.null(cfg$fast_backend)) "auto" else cfg$fast_backend
  if (!backend %in% c("native", "auto", "reference")) {
    stop("fast_backend must be native, auto, or reference.")
  }
  core$.t12_fast_backend <- "reference"
  if (backend != "reference") {
    helper <- new.env(parent = globalenv())
    sys.source(file.path(package_root, "R", "test12_fast_comparators.R"),
               envir = helper)
    helper$t12_install_fast_comparators(core)
    if (geometry == "composition") {
      sys.source(file.path(package_root, "R", "test12_fast_sphere.R"),
                 envir = helper)
      helper$t12_install_fast_sphere(core, package_root,
                                    strict = identical(backend, "native"))
      core$.t12_fast_definition_md5 <- c(
        source = core$.t12_fast_source_md5,
        wrapper = core$.t12_fast_wrapper_md5
      )
    } else {
      core$.t12_fast_backend <- "R-vectorized"
    }
  }
  core$.t12_execution_method_md5 <- setNames(
    vapply(required, function(name) t12_function_md5(get(name, core)),
           character(1L)), required
  )
  core
}

t12_validate_core <- function(core, geometry) {
  if (!is.environment(core)) stop("core must be an environment from t12_load_core().")
  geometry <- t12_geometry(geometry)
  if (!identical(core$.t12_geometry, geometry)) {
    stop("core geometry does not match the requested geometry.")
  }
  invisible(geometry)
}

t12_validate_seed <- function(seeds, name) {
  if (is.null(names(seeds)) || !name %in% names(seeds)) {
    stop("seeds must contain a named '", name, "' integer.")
  }
  value <- seeds[[name]]
  if (length(value) != 1L || !is.finite(value) || value < 0 ||
      value > .Machine$integer.max || value != floor(value)) {
    stop("seeds$", name, " must be one nonnegative R integer.")
  }
  as.integer(value)
}

t12_warm_bridge <- function(core, geometry, cfg, seed) {
  t12_validate_core(core, geometry)
  t12_validate_cfg(cfg)
  seed <- as.integer(seed)
  if (length(seed) != 1L || is.na(seed) || seed < 0L) {
    stop("seed must be a nonnegative integer.")
  }
  invisible(core$residual_limit_critical_values(
    observed_ks = 0, observed_cvm = 0, group_sizes = c(1L, 1L),
    alpha = cfg$alpha, number_of_draws = as.integer(cfg$bridge_draws),
    grid_size = as.integer(cfg$bridge_intervals), seed = seed
  ))
}

t12_group_size <- function(data, geometry) {
  geometry <- t12_geometry(geometry)
  group <- if (geometry == "wasserstein") {
    if (!is.null(data$g)) data$g else data$group
  } else data$group
  counts <- table(group)
  if (length(counts) != 2L || any(counts < 2L)) {
    stop("Each input must contain two groups with at least two observations.")
  }
  if (length(unique(as.integer(counts))) != 1L) {
    stop("This sensitivity study requires equal group sizes.")
  }
  as.integer(counts[1L])
}

t12_training_diagnostics <- function(evaluation, training, geometry, cfg) {
  n_eval <- t12_group_size(evaluation, geometry)
  n_train <- t12_group_size(training, geometry)
  expected <- as.integer(ceiling(n_eval^1.6))
  override <- !identical(n_train, expected)
  allowed <- isTRUE(cfg$allow_nuisance_rate_override) ||
    isTRUE(cfg$allow_training_override)
  if (override && !allowed) {
    stop("Test 2 training must have ceiling(n_eval^1.6) observations per group; ",
         "set cfg$allow_nuisance_rate_override=TRUE only for an explicit ",
         "diagnostic override.")
  }
  list(n_eval = n_eval, n_train = n_train, expected_n_train = expected,
       override = override)
}

t12_dbrda_inputs <- function(core, geometry, evaluation) {
  geometry <- t12_validate_core(core, geometry)
  if (geometry == "wasserstein") {
    Q <- as.matrix(evaluation$Q)
    if (!nrow(Q) || !ncol(Q) || any(!is.finite(Q))) {
      stop("Invalid Wasserstein quantile matrix.")
    }
    x <- as.numeric(evaluation$x)
    group <- if (!is.null(evaluation$g)) evaluation$g else evaluation$group
    list(Z = Q / sqrt(ncol(Q)), nuisance = core$raw_analysis_basis(x),
         group = group,
         embedding = "W2 quantile isometry on the original equal-weight grid")
  } else if (geometry == "spd") {
    columns <- paste0("z", seq_len(core$Q))
    list(Z = as.matrix(evaluation[, columns, drop = FALSE]),
         nuisance = core$lc_mean_basis(evaluation$x),
         group = evaluation$group,
         embedding = "log-Cholesky isometry for SPD objects")
  } else {
    Z <- as.matrix(evaluation[, c("y1", "y2", "y3"), drop = FALSE])
    list(Z = Z, nuisance = core$gfr_features(evaluation$x),
         group = evaluation$group,
         embedding = "extrinsic chordal square-root coordinates")
  }
}

t12_composition_training_bank <- function(core, training, evaluation) {
  n_eval <- t12_group_size(evaluation, "composition")
  n_train <- t12_group_size(training, "composition")
  grid <- seq(0, 1, length.out = core$training_curve_grid_size(n_train))
  groups <- levels(training$group)
  if (length(groups) != 2L) stop("Composition training groups are invalid.")
  fits <- setNames(lapply(groups, function(group) {
    core$fit_training_group(
      training[training$group == group, , drop = FALSE], grid
    )
  }), groups)
  list(
    groups = fits,
    n_train_per_group = n_train,
    n_eval_per_group = n_eval,
    scale_bandwidth = core$scale_bandwidth(n_train),
    rho_truncation = n_train^(-3 / 2),
    optimizer_max_stationarity = max(vapply(
      fits, `[[`, numeric(1L), "optimizer_max_stationarity")),
    optimizer_max_net_excess = max(vapply(
      fits, `[[`, numeric(1L), "optimizer_max_net_excess")),
    curve_grid_size = length(grid),
    scenario = "test12_sensitivity",
    x_design = "balanced"
  )
}

t12_result_rows <- function(geometry, target, proposed, comparator,
                            n_eval, n_train = NA_integer_,
                            expected_n_train = NA_integer_,
                            nuisance_override = FALSE,
                            score_md5 = NA_character_,
                            proposed_seconds = NA_real_,
                            comparator_seconds = NA_real_,
                            optimizer_max_stationarity = NA_real_,
                            optimizer_max_net_excess = NA_real_,
                            minimum_fitted_scale = NA_real_,
                            minimum_influence_variance = NA_real_,
                            proposed_fit_finite = NA,
                            comparator_fit_finite = NA) {
  methods <- if (target == "test1") {
    c("proposed_test1", "adjusted_dbrda")
  } else {
    c("proposed_test2", "residual_cvm")
  }
  data.frame(
    geometry = geometry,
    target = target,
    test_name = t12_test_label(target),
    method = methods,
    method_label = unname(t12_method_labels()[methods]),
    statistic = c(proposed$statistic, comparator$statistic),
    p_value = c(proposed$p_value, comparator$p_value),
    reject = as.logical(c(proposed$reject, comparator$reject)),
    applicability = c(proposed$applicability, comparator$applicability),
    n_eval_per_group = as.integer(n_eval),
    n_train_per_group = as.integer(n_train),
    expected_n_train_per_group = as.integer(expected_n_train),
    nuisance_rate_override = as.logical(nuisance_override),
    method_seconds = c(proposed_seconds, comparator_seconds),
    proposed_seconds = as.numeric(proposed_seconds),
    comparator_seconds = as.numeric(comparator_seconds),
    timing_scope = c(
      if (target == "test2") {
        "proposed fit and reference, including nuisance fit from supplied training data"
      } else {
        "proposed fit and reference"
      },
      "comparator fit and reference on the paired proposed-method inputs"
    ),
    optimizer_max_stationarity = as.numeric(optimizer_max_stationarity),
    optimizer_max_net_excess = as.numeric(optimizer_max_net_excess),
    optimizer_certified = if (geometry == "composition") FALSE else NA,
    minimum_fitted_scale = as.numeric(minimum_fitted_scale),
    minimum_influence_variance = as.numeric(minimum_influence_variance),
    method_fit_finite = as.logical(c(proposed_fit_finite,
                                     comparator_fit_finite)),
    score_pairing_md5 = score_md5,
    score_pairing_verified = if (target == "test2") TRUE else NA,
    comparator_refit_scores = if (target == "test2") FALSE else NA,
    stringsAsFactors = FALSE
  )
}

t12_run_pair <- function(core, geometry, target, evaluation, training,
                         cfg, seeds) {
  geometry <- t12_validate_core(core, geometry)
  target <- t12_target(target)
  t12_validate_cfg(cfg)
  n_eval <- t12_group_size(evaluation, geometry)
  comparator_seed <- t12_validate_seed(seeds, "comparator")

  if (target == "test1") {
    reference_seed <- t12_validate_seed(seeds, "test1_reference")
    optimizer_max_stationarity <- optimizer_max_net_excess <- NA_real_
    minimum_influence_variance <- NA_real_
    proposed_start <- proc.time()[["elapsed"]]
    if (geometry == "wasserstein") {
      preparation <- core$mv_test_prepare(evaluation, cfg$x_grid)
      reference <- core$mv_gaussian_reference(
        preparation, B = as.integer(cfg$gaussian_draws), seed = reference_seed
      )
      proposed <- list(
        statistic = reference$global_stat,
        p_value = reference$global_p,
        reject = reference$global_p <= cfg$alpha,
        applicability = "intrinsic mean-variance (Test 1); plug-in Gaussian finite-grid law"
      )
      minimum_influence_variance <- min(preparation$tau2)
    } else if (geometry == "spd") {
      result <- core$mv_test_analysis(
        evaluation, x_grid = cfg$x_grid,
        Breference = as.integer(cfg$gaussian_draws),
        reference_seed = reference_seed
      )
      proposed <- list(
        statistic = result$global$stat[1L],
        p_value = result$global$p_value[1L],
        reject = result$global$reject[1L],
        applicability = "intrinsic mean-variance (Test 1); plug-in Gaussian finite-grid law"
      )
    } else {
      inference <- core$mv_inference(
        evaluation, x_grid = cfg$x_grid,
        number_of_gaussian_draws = as.integer(cfg$gaussian_draws),
        reference_seed = reference_seed
      )
      result <- core$summarize_test1_gaussian_reference(
        inference$observed, inference$gaussian_reference_draws,
        cfg$x_grid, "mean-variance",
        "general-metric mean-variance (Test 1); intrinsic spherical distance statistic",
        alpha = cfg$alpha
      )
      proposed <- list(
        statistic = result$global$stat[1L],
        p_value = result$global$p_value[1L],
        reject = result$global$reject[1L],
        applicability = "intrinsic spherical mean-variance (Test 1); plug-in Gaussian finite-grid law"
      )
      optimizer_max_stationarity <- max(
        inference$details$optimizer_stationarity
      )
      optimizer_max_net_excess <- max(
        inference$details$optimizer_net_excess
      )
    }
    proposed_seconds <- unname(proc.time()[["elapsed"]] - proposed_start)
    proposed_fit_finite <- all(is.finite(c(
      proposed$statistic, proposed$p_value,
      optimizer_max_stationarity[!is.na(optimizer_max_stationarity)],
      optimizer_max_net_excess[!is.na(optimizer_max_net_excess)],
      minimum_influence_variance[!is.na(minimum_influence_variance)]
    )))

    comparator_start <- proc.time()[["elapsed"]]
    db_input <- t12_dbrda_inputs(core, geometry, evaluation)
    db_result <- core$dti_adjusted_dbrda(
      db_input$Z, db_input$nuisance, db_input$group,
      permutations = as.integer(cfg$permutations), alpha = cfg$alpha,
      seed = comparator_seed
    )
    db_applicability <- if (is.null(db_result$applicability)) {
      "reduced-residual permutation; residual exchangeability required"
    } else db_result$applicability
    if (geometry == "composition") {
      db_applicability <- paste(
        db_applicability,
        "extrinsic chordal coordinate-mean estimand, not intrinsic spherical mean-variance (Test 1)",
        sep = "; "
      )
    }
    comparator <- list(statistic = db_result$statistic,
                       p_value = db_result$p_value,
                       reject = db_result$reject,
                       applicability = db_applicability)
    comparator_seconds <- unname(
      proc.time()[["elapsed"]] - comparator_start
    )
    comparator_fit_finite <- all(is.finite(c(
      comparator$statistic, comparator$p_value
    )))
    output <- t12_result_rows(
      geometry, target, proposed, comparator, n_eval = n_eval,
      proposed_seconds = proposed_seconds,
      comparator_seconds = comparator_seconds,
      optimizer_max_stationarity = optimizer_max_stationarity,
      optimizer_max_net_excess = optimizer_max_net_excess,
      minimum_influence_variance = minimum_influence_variance,
      proposed_fit_finite = proposed_fit_finite,
      comparator_fit_finite = comparator_fit_finite
    )
    attr(output, "pairing") <- list(
      evaluation_md5 = t12_object_md5(evaluation),
      paired_evaluation = TRUE,
      comparator = "same evaluation sample; no regenerated data"
    )
    return(output)
  }

  if (missing(training) || is.null(training)) {
    stop("training must be supplied for Test 2.")
  }
  bridge_seed <- t12_validate_seed(seeds, "bridge_reference")
  training_diagnostics <- t12_training_diagnostics(
    evaluation, training, geometry, cfg
  )
  optimizer_max_stationarity <- optimizer_max_net_excess <- NA_real_
  minimum_fitted_scale <- NA_real_
  proposed_start <- proc.time()[["elapsed"]]

  if (geometry == "wasserstein") {
    preparation <- core$residual_process_prepare(training, evaluation)
    scores <- preparation$evaluation$eps
    reference <- core$residual_limit_critical_values(
      observed_ks = preparation$KS, observed_cvm = preparation$CvM,
      group_sizes = preparation$m_g, alpha = cfg$alpha,
      number_of_draws = as.integer(cfg$bridge_draws),
      grid_size = as.integer(cfg$bridge_intervals), seed = bridge_seed
    )
    proposed <- list(
      statistic = unname(reference$statistic["Combined"]),
      p_value = unname(reference$p_value["Combined"]),
      reject = unname(reference$reject["Combined"]),
      applicability = "intrinsic radial (Test 2); projected Brownian-bridge limiting law"
    )
    minimum_fitted_scale <- min(unlist(
      preparation$evaluation$rho, use.names = FALSE
    ))
  } else if (geometry == "spd") {
    # Use the original nuisance and statistic functions; only the numerical
    # bridge draw/grid counts are supplied by the sidecar configuration.
    scores <- core$fit_honest_residuals(training, evaluation)
    components <- core$residual_stat_components(scores)
    reference <- core$residual_limit_critical_values(
      observed_ks = components$ks, observed_cvm = components$cvm,
      group_sizes = components$n_g, alpha = cfg$alpha,
      number_of_draws = as.integer(cfg$bridge_draws),
      grid_size = as.integer(cfg$bridge_intervals), seed = bridge_seed
    )
    minimum_fitted_scale <- min(vapply(
      scores, function(group) min(group$rho), numeric(1L)
    ))
    scores <- lapply(scores, `[[`, "eps")
    proposed <- list(
      statistic = unname(reference$statistic["Combined"]),
      p_value = unname(reference$p_value["Combined"]),
      reject = unname(reference$reject["Combined"]),
      applicability = "intrinsic radial (Test 2); projected Brownian-bridge limiting law"
    )
  } else {
    bank <- t12_composition_training_bank(core, training, evaluation)
    result <- core$residual_inference(
      evaluation, bank, alpha = cfg$alpha,
      number_of_draws = as.integer(cfg$bridge_draws),
      bridge_grid = as.integer(cfg$bridge_intervals),
      reference_seed = bridge_seed
    )
    scores <- result$residuals
    proposed <- list(
      statistic = result$observed,
      p_value = result$p_value,
      reject = result$reject,
      applicability = "intrinsic spherical radial (Test 2); projected Brownian-bridge limiting law"
    )
    optimizer_max_stationarity <- bank$optimizer_max_stationarity
    optimizer_max_net_excess <- bank$optimizer_max_net_excess
    minimum_fitted_scale <- min(vapply(
      bank$groups, function(group) min(group$rho), numeric(1L)
    ))
  }
  proposed_seconds <- unname(proc.time()[["elapsed"]] - proposed_start)
  proposed_fit_finite <- all(is.finite(c(
    proposed$statistic, proposed$p_value,
    unlist(scores, use.names = FALSE), minimum_fitted_scale,
    optimizer_max_stationarity[!is.na(optimizer_max_stationarity)],
    optimizer_max_net_excess[!is.na(optimizer_max_net_excess)]
  )))

  if (length(scores) != 2L || any(vapply(scores, length, integer(1L)) < 2L)) {
    stop("The original Test 2 implementation did not return two residual-score vectors.")
  }
  score_md5 <- t12_object_md5(scores)
  # The comparator receives these exact objects.  No nuisance fit, response
  # transformation, standardization, or score copy with changed values occurs.
  comparator_start <- proc.time()[["elapsed"]]
  cvm_result <- core$dti_residual_cvm(
    scores[[1L]], scores[[2L]],
    permutations = as.integer(cfg$permutations), alpha = cfg$alpha,
    seed = comparator_seed
  )
  comparator_seconds <- unname(
    proc.time()[["elapsed"]] - comparator_start
  )
  comparator_score_md5 <- t12_object_md5(scores)
  if (!identical(score_md5, comparator_score_md5)) {
    stop("Internal error: the same-score CvM input changed before calibration.")
  }
  comparator <- list(
    statistic = cvm_result$statistic,
    p_value = cvm_result$p_value,
    reject = cvm_result$reject,
    applicability = paste(
      "same fitted metric residual scores; label permutation;",
      "finite-sample exchangeability is not asserted"
    )
  )
  comparator_fit_finite <- all(is.finite(c(
    comparator$statistic, comparator$p_value
  )))
  output <- t12_result_rows(
    geometry, target, proposed, comparator, n_eval = n_eval,
    n_train = training_diagnostics$n_train,
    expected_n_train = training_diagnostics$expected_n_train,
    nuisance_override = training_diagnostics$override,
    score_md5 = score_md5,
    proposed_seconds = proposed_seconds,
    comparator_seconds = comparator_seconds,
    optimizer_max_stationarity = optimizer_max_stationarity,
    optimizer_max_net_excess = optimizer_max_net_excess,
    minimum_fitted_scale = minimum_fitted_scale,
    proposed_fit_finite = proposed_fit_finite,
    comparator_fit_finite = comparator_fit_finite
  )
  attr(output, "score_pairing") <- list(
    proposed_score_md5 = score_md5,
    comparator_score_md5 = comparator_score_md5,
    identical = identical(score_md5, comparator_score_md5),
    comparator_refit = FALSE,
    group_score_md5 = vapply(scores, t12_object_md5, character(1L))
  )
  output
}
