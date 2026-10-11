# Shared Monte Carlo design helpers.
#
# The seed map is deliberately algebraic and injective over every coordinate
# used by the three simulation programs.  It replaces the historical decimal
# seed formulas, several of which overlapped across studies and geometries.

dti_environment_integer <- function(name, default, minimum = 1L,
                                    maximum = .Machine$integer.max) {
  value <- trimws(Sys.getenv(name, ""))
  if (!nzchar(value)) return(as.integer(default))
  parsed <- suppressWarnings(as.numeric(value))
  if (length(parsed) != 1L || !is.finite(parsed) || parsed != floor(parsed) ||
      parsed < minimum || parsed > maximum) {
    stop(name, " must be one integer in [", minimum, ", ", maximum, "].")
  }
  as.integer(parsed)
}

dti_simulation_seed <- function(geometry, stage, design = "balanced",
                                n_index = 1L, scenario = 1L,
                                replicate = 1L, stream = 0L) {
  geometries <- c("wasserstein", "spd", "composition")
  stages <- c(
    "validity", "pointwise", "profile", "size_power",
    "classification", "confounding", "competitor", "null_reference"
  )
  designs <- c("balanced", "imbalanced")
  geometry_index <- match(geometry, geometries)
  stage_index <- match(stage, stages)
  design_index <- match(design, designs)
  coordinates <- c(geometry_index, stage_index, design_index, n_index,
                   scenario, replicate, stream)
  if (anyNA(coordinates) || n_index < 1L || n_index > 8L ||
      scenario < 1L || scenario > 5L || replicate < 1L ||
      replicate > 10000L || stream < 0L || stream > 15L) {
    stop("Invalid Monte Carlo seed coordinates.")
  }
  # Mixed radices: 3 geometries, 8 stages, 2 designs, 8 sample-size slots,
  # 5 scenarios, 10,000 replicates, and 16 independent within-task streams.
  seed <- 100000000 +
    ((((((geometry_index - 1L) * 8L + (stage_index - 1L)) * 2L +
          (design_index - 1L)) * 8L + (n_index - 1L)) * 5L +
        (scenario - 1L)) * 10000L + (replicate - 1L)) * 16L + stream
  if (!is.finite(seed) || seed <= 0 || seed > .Machine$integer.max) {
    stop("Monte Carlo seed exceeds the R integer range.")
  }
  as.integer(seed)
}

dti_seed_registry <- function(geometries, stages, designs, n_indices,
                              scenarios, replicates, streams) {
  grid <- expand.grid(
    geometry = geometries, stage = stages, design = designs,
    n_index = n_indices, scenario = scenarios, replicate = replicates,
    stream = streams, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
  )
  grid$seed <- mapply(
    dti_simulation_seed, grid$geometry, grid$stage, grid$design,
    grid$n_index, grid$scenario, grid$replicate, grid$stream
  )
  if (anyDuplicated(grid$seed)) stop("The requested seed registry is not injective.")
  grid
}

dti_wilson_interval <- function(successes, repetitions, level = 0.95) {
  successes <- as.numeric(successes)
  repetitions <- as.numeric(repetitions)
  if (length(successes) != length(repetitions) ||
      any(!is.finite(successes)) || any(!is.finite(repetitions)) ||
      any(repetitions <= 0) || any(successes < 0) ||
      any(successes > repetitions)) {
    stop("successes and repetitions must be aligned valid binomial counts.")
  }
  z <- stats::qnorm(1 - (1 - level) / 2)
  estimate <- successes / repetitions
  denominator <- 1 + z^2 / repetitions
  centre <- (estimate + z^2 / (2 * repetitions)) / denominator
  half_width <- z * sqrt(
    estimate * (1 - estimate) / repetitions + z^2 / (4 * repetitions^2)
  ) / denominator
  cbind(lower = pmax(0, centre - half_width),
        upper = pmin(1, centre + half_width))
}

dti_method_truth_status <- function(method, scenario, x_design = "balanced") {
  method <- as.character(method)
  scenario <- as.character(scenario)
  x_design <- as.character(x_design)
  output <- rep("different estimand", length(method))
  if (length(scenario) == 1L) scenario <- rep(scenario, length(method))
  if (length(x_design) == 1L) x_design <- rep(x_design, length(method))
  if (length(scenario) != length(method) || length(x_design) != length(method)) {
    stop("method, scenario, and x_design must have compatible lengths.")
  }

  mean_methods <- method %in% c(
    "mean/variance", "Covariate-adjusted dbRDA", "Frechet ANOVA"
  )
  residual_methods <- method %in% c("residual", "residual CvM permutation")
  conditional_methods <- method %in% c(
    "angle-based", "RCIT (published HBE)", "RCIT-style random features"
  )
  marginal_methods <- method %in% c(
    "Random-feature MMD", "Unadjusted energy"
  )

  output[mean_methods & scenario == "mean_risk"] <- "alternative"
  output[mean_methods & scenario %in% c("null", "radial", "directional")] <- "null"
  output[residual_methods & scenario == "radial"] <- "alternative"
  output[residual_methods & scenario %in% c("null", "mean_risk", "directional")] <- "null"
  output[conditional_methods & scenario == "null"] <- "null"
  output[conditional_methods & scenario %in% c("mean_risk", "radial", "directional")] <- "alternative"
  output[marginal_methods & x_design == "balanced" & scenario == "null"] <- "null"
  output[marginal_methods & x_design == "balanced" &
           scenario %in% c("mean_risk", "radial", "directional")] <- "alternative"
  output
}
