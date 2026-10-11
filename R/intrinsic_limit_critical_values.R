###############################################################################
# Limiting-law critical values for Tests 1--3
#
# This file contains no observation-level random reweighting or data resampling.
#
# Test 1 uses direct multivariate-Gaussian simulation from the plug-in covariance
# matrix of its influence function on a fixed predictor grid.  Test 2 uses the
# distribution-free projected Brownian-bridge limit proved in the manuscript.
# Test 3 uses the eigenvalues of a plug-in covariance matrix for a fixed library
# of intrinsic angular-cap indicators.  Whenever a limiting law is evaluated by
# a finite number of simulated draws, the result is a numerical Monte Carlo
# approximation.  The asymptotic statements in the manuscript concern exact
# limiting-law evaluation, or equivalently a number of numerical draws that
# tends to infinity.
###############################################################################

.intrinsic_limit_cache <- new.env(parent = emptyenv())
MOORE_PENROSE_RELATIVE_TOLERANCE <- 1e-10

# Run deterministic limiting-law simulation without altering the caller's data-
# generation stream.  This matters in Monte Carlo studies: resetting the global
# seed inside every test call can otherwise make later data replicates dependent
# or even identical.
.with_preserved_intrinsic_seed <- function(seed, expression) {
  if (length(seed) != 1L || !is.numeric(seed) || !is.finite(seed)) {
    stop("seed must be one finite numeric value.")
  }
  had_random_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_random_seed) {
    previous_random_seed <- get(
      ".Random.seed", envir = .GlobalEnv, inherits = FALSE
    )
  }
  on.exit({
    if (had_random_seed) {
      assign(
        ".Random.seed", previous_random_seed,
        envir = .GlobalEnv
      )
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(seed)
  force(expression)
}

# A finite simulated reference distribution is summarized with a plus-one
# upper-tail probability.  The order-statistic critical value below is chosen
# so that `observed > critical_value` is exactly equivalent to
# `p_value <= alpha`, including at ties.  If the draw count is too small for the
# requested alpha, rejection is impossible and the critical value is Inf.
.finite_reference_upper_tail <- function(observed, draws, alpha) {
  draws <- as.numeric(draws)
  if (length(observed) != 1L || !is.numeric(observed) || !is.finite(observed)) {
    stop("observed must be one finite numeric value.")
  }
  if (!length(draws) || any(!is.finite(draws))) {
    stop("draws must be a nonempty finite numeric vector.")
  }
  if (length(alpha) != 1L || !is.numeric(alpha) || !is.finite(alpha) ||
      alpha <= 0 || alpha >= 1) {
    stop("alpha must lie strictly between zero and one.")
  }
  number_of_draws <- length(draws)
  p_value <- (1 + sum(draws >= observed)) / (number_of_draws + 1)
  allowed_upper_tail_draws <- floor(
    alpha * (number_of_draws + 1) - 1 + 10 * .Machine$double.eps
  )
  critical_value <- if (allowed_upper_tail_draws < 0L) {
    Inf
  } else {
    sort(draws, partial = number_of_draws - allowed_upper_tail_draws)[
      number_of_draws - allowed_upper_tail_draws
    ]
  }
  list(
    critical_value = as.numeric(critical_value),
    p_value = as.numeric(p_value),
    reject = isTRUE(p_value <= alpha)
  )
}

# Draw row vectors directly from a centered Gaussian law with the supplied
# covariance matrix.  The eigenvalue check distinguishes harmless floating-
# point roundoff from a materially non-positive-semidefinite covariance
# estimate.  Zero eigenvalues are retained through the corresponding singular
# Gaussian law; no inverse and no sample-level nonsingularity condition is used.
.gaussian_draws_from_covariance <- function(covariance, number_of_draws) {
  covariance <- as.matrix(covariance)
  if (!is.numeric(covariance) || nrow(covariance) < 1L ||
      nrow(covariance) != ncol(covariance) || any(!is.finite(covariance))) {
    stop("covariance must be a finite, nonempty square numeric matrix.")
  }
  if (length(number_of_draws) != 1L || !is.numeric(number_of_draws) ||
      !is.finite(number_of_draws) || number_of_draws < 1L ||
      number_of_draws != as.integer(number_of_draws)) {
    stop("number_of_draws must be one positive integer.")
  }
  number_of_draws <- as.integer(number_of_draws)
  covariance <- (covariance + t(covariance)) / 2
  decomposition <- eigen(covariance, symmetric = TRUE)
  eigenvalues <- decomposition$values
  tolerance <- 100 * .Machine$double.eps *
    max(1, max(abs(eigenvalues)))
  if (min(eigenvalues) < -tolerance) {
    stop(sprintf(
      paste(
        "The plug-in Gaussian covariance has a materially negative",
        "eigenvalue %.6g; inspect its construction or numerical inputs."
      ),
      min(eigenvalues)
    ))
  }
  eigenvalues[abs(eigenvalues) <= tolerance] <- 0
  retained <- which(eigenvalues > 0)
  if (!length(retained)) {
    return(matrix(0, number_of_draws, nrow(covariance)))
  }
  standard_normal <- matrix(
    stats::rnorm(number_of_draws * length(retained)),
    nrow = number_of_draws
  )
  square_root_transpose <- sweep(
    t(decomposition$vectors[, retained, drop = FALSE]),
    1L,
    sqrt(eigenvalues[retained]),
    "*"
  )
  standard_normal %*% square_root_transpose
}

# Exact quantile of sup_{0<=u<=1}|B(u)| for a standard Brownian bridge.  This
# one-dimensional law supplies an audit of the time-grid approximation when
# there are two groups; it is not used to replace the joint KS--CvM simulation.
.kolmogorov_bridge_quantile <- function(probability) {
  if (length(probability) != 1L || !is.finite(probability) ||
      probability <= 0 || probability >= 1) {
    stop("probability must lie strictly between zero and one.")
  }
  distribution_function <- function(x) {
    if (x <= 0) return(0)
    index <- seq_len(1000L)
    terms <- (-1)^(index - 1L) * exp(-2 * index^2 * x^2)
    value <- 1 - 2 * sum(terms)
    min(1, max(0, value))
  }
  stats::uniroot(
    function(x) distribution_function(x) - probability,
    interval = c(0.5, 4), tol = 1e-12
  )$root
}

# Numerically stabilized Moore--Penrose convention used to make every finite-
# sample matrix operation well defined.  Singular values below the recorded
# relative tolerance are treated as numerical zero.  The manuscript's
# population eigenvalue conditions imply that this tolerance is asymptotically
# inactive.
moore_penrose_inverse <- function(
    matrix_value,
    relative_tolerance = MOORE_PENROSE_RELATIVE_TOLERANCE) {
  matrix_value <- as.matrix(matrix_value)
  if (length(relative_tolerance) != 1L ||
      !is.numeric(relative_tolerance) ||
      !is.finite(relative_tolerance) || relative_tolerance < 0) {
    stop("relative_tolerance must be one finite nonnegative number.")
  }
  decomposition <- svd(matrix_value)
  if (!length(decomposition$d)) {
    return(matrix(0, ncol(matrix_value), nrow(matrix_value)))
  }
  largest_singular_value <- decomposition$d[1L]
  if (largest_singular_value == 0) {
    return(matrix(0, ncol(matrix_value), nrow(matrix_value)))
  }
  cutoff <- relative_tolerance * largest_singular_value
  retained <- decomposition$d > cutoff
  if (!any(retained)) {
    return(matrix(0, ncol(matrix_value), nrow(matrix_value)))
  }
  decomposition$v[, retained, drop = FALSE] %*%
    (t(decomposition$u[, retained, drop = FALSE]) /
       decomposition$d[retained])
}

epanechnikov_probability_weights <- function(x, x0, bandwidth) {
  if (!is.numeric(x) || !length(x) || any(!is.finite(x))) {
    stop("x must be a nonempty finite numeric vector.")
  }
  if (!is.finite(x0) || !is.finite(bandwidth) || bandwidth <= 0) {
    stop("x0 and bandwidth must be finite, with bandwidth positive.")
  }
  u <- (x - x0) / bandwidth
  raw_weight <- 0.75 * pmax(1 - u^2, 0) * as.numeric(abs(u) <= 1)
  if (sum(raw_weight) <= 0) {
    # This is the fixed probability-vector convention in the theorem.  The
    # population density and bandwidth conditions make the event negligible.
    return(rep(1 / length(x), length(x)))
  }
  raw_weight / sum(raw_weight)
}

simulate_projected_bridge_statistics <- function(
    group_proportions,
    number_of_draws = 20000L,
    grid_size = 1200L,
    chunk_size = 250L,
    seed = 20260826L) {
  group_proportions <- as.numeric(group_proportions)
  if (length(group_proportions) < 2L ||
      any(!is.finite(group_proportions)) ||
      any(group_proportions <= 0)) {
    stop("group_proportions must contain at least two positive numbers.")
  }
  group_proportions <- group_proportions / sum(group_proportions)
  number_of_draws <- as.integer(number_of_draws)
  grid_size <- as.integer(grid_size)
  chunk_size <- as.integer(chunk_size)
  if (number_of_draws < 1L || grid_size < 100L || chunk_size < 1L) {
    stop("Use at least one draw, at least 100 grid intervals, and a positive chunk size.")
  }

  .with_preserved_intrinsic_seed(seed, {
    time_grid <- seq(0, 1, length.out = grid_size + 1L)
    square_root_proportion <- sqrt(group_proportions)
    kolmogorov_smirnov <- numeric(number_of_draws)
    cramer_von_mises <- numeric(number_of_draws)

    first <- 1L
    while (first <= number_of_draws) {
      last <- min(number_of_draws, first + chunk_size - 1L)
      current_size <- last - first + 1L
      if (length(group_proportions) == 2L) {
        # The rank-one projection has the exact representation
        #   W=(sqrt(gamma_2),-sqrt(gamma_1)) B_0,
        # for one standard Brownian bridge B_0.  Simulating that bridge directly
        # preserves the joint KS--CvM law and halves the numerical work.
        increments <- matrix(
          stats::rnorm(current_size * grid_size, sd = sqrt(1 / grid_size)),
          nrow = current_size,
          ncol = grid_size
        )
        brownian_motion <- cbind(0, t(apply(increments, 1L, cumsum)))
        standard_bridge <- brownian_motion -
          brownian_motion[, grid_size + 1L] %o% time_grid
        kolmogorov_smirnov[first:last] <-
          sum(square_root_proportion) * apply(abs(standard_bridge), 1L, max)
        integrated_square <- standard_bridge^2
      } else {
        bridges <- vector("list", length(group_proportions))
        for (j in seq_along(group_proportions)) {
          increments <- matrix(
            stats::rnorm(current_size * grid_size, sd = sqrt(1 / grid_size)),
            nrow = current_size,
            ncol = grid_size
          )
          brownian_motion <- cbind(0, t(apply(increments, 1L, cumsum)))
          bridges[[j]] <- brownian_motion -
            brownian_motion[, grid_size + 1L] %o% time_grid
        }
        pooled_bridge <- matrix(0, current_size, grid_size + 1L)
        for (j in seq_along(group_proportions)) {
          pooled_bridge <- pooled_bridge +
            square_root_proportion[j] * bridges[[j]]
        }
        projected <- lapply(seq_along(group_proportions), function(j) {
          bridges[[j]] - square_root_proportion[j] * pooled_bridge
        })
        kolmogorov_smirnov[first:last] <- Reduce(
          `+`, lapply(projected, function(z) apply(abs(z), 1L, max))
        )
        integrated_square <- Reduce(`+`, lapply(projected, function(z) z^2))
      }
      cramer_von_mises[first:last] <-
        (rowSums(integrated_square) -
           0.5 * integrated_square[, 1L] -
           0.5 * integrated_square[, grid_size + 1L]) / grid_size
      first <- last + 1L
    }

    cbind(
      KS = kolmogorov_smirnov,
      CvM = cramer_von_mises,
      Combined = kolmogorov_smirnov + cramer_von_mises
    )
  })
}

residual_limit_critical_values <- function(
    observed_ks,
    observed_cvm,
    group_sizes,
    alpha = 0.05,
    number_of_draws = 20000L,
    grid_size = 1200L,
    seed = 20260826L) {
  group_sizes <- as.numeric(group_sizes)
  if (length(group_sizes) < 2L || any(group_sizes <= 0)) {
    stop("group_sizes must contain at least two positive sample sizes.")
  }
  group_proportions <- group_sizes / sum(group_sizes)
  key <- paste(
    paste(formatC(group_proportions, digits = 12, format = "fg"), collapse = ":"),
    as.integer(number_of_draws), as.integer(grid_size), as.integer(seed),
    sep = "|"
  )
  if (!exists(key, envir = .intrinsic_limit_cache, inherits = FALSE)) {
    assign(
      key,
      simulate_projected_bridge_statistics(
        group_proportions = group_proportions,
        number_of_draws = number_of_draws,
        grid_size = grid_size,
        seed = seed
      ),
      envir = .intrinsic_limit_cache
    )
  }
  draws <- get(key, envir = .intrinsic_limit_cache, inherits = FALSE)
  observed <- c(
    KS = as.numeric(observed_ks),
    CvM = as.numeric(observed_cvm),
    Combined = as.numeric(observed_ks + observed_cvm)
  )
  reference_summary <- lapply(seq_along(observed), function(j) {
    .finite_reference_upper_tail(observed[j], draws[, j], alpha)
  })
  critical_value <- vapply(
    reference_summary, `[[`, numeric(1L), "critical_value"
  )
  p_value <- vapply(reference_summary, `[[`, numeric(1L), "p_value")
  reject <- vapply(reference_summary, `[[`, logical(1L), "reject")
  names(critical_value) <- names(p_value) <- names(reject) <- names(observed)
  exact_two_group_ks_critical <- if (length(group_proportions) == 2L) {
    sum(sqrt(group_proportions)) *
      .kolmogorov_bridge_quantile(1 - alpha)
  } else {
    NA_real_
  }
  list(
    statistic = observed,
    critical_value = critical_value,
    p_value = p_value,
    reject = reject,
    reference_draws = draws,
    group_proportions = group_proportions,
    number_of_reference_draws = nrow(draws),
    minimum_attainable_p_value = 1 / (nrow(draws) + 1),
    bridge_grid_intervals = as.integer(grid_size),
    exact_two_group_ks_critical_value = exact_two_group_ks_critical,
    simulated_minus_exact_ks_critical_value =
      unname(critical_value["KS"]) - exact_two_group_ks_critical,
    reference_method = paste(
      "finite-B Monte Carlo approximation to the projected Brownian-bridge",
      "limiting law on a finite time grid; exact limiting-law inference requires",
      "time-grid refinement and exact evaluation or B tending to infinity"
    )
  )
}

spectral_angular_cap_test <- function(
    cap_features,
    predictor_values,
    predictor_grid,
    bandwidth,
    predictor_dimension = 1L,
    alpha = 0.05,
    number_of_draws = 5000L,
    seed = 20260827L) {
  if (length(cap_features) != 2L || length(predictor_values) != 2L) {
    stop("The main-manuscript Test 3 implementation requires two independent groups.")
  }
  valid_feature_matrix <- vapply(cap_features, function(feature_matrix) {
    is.matrix(feature_matrix) &&
      (is.numeric(feature_matrix) || is.logical(feature_matrix)) &&
      all(is.finite(feature_matrix)) &&
      all(feature_matrix %in% c(0, 1))
  }, logical(1L))
  if (!all(valid_feature_matrix)) {
    stop("Each cap-feature input must be a finite binary numeric or logical matrix.")
  }
  if (ncol(cap_features[[1L]]) != ncol(cap_features[[2L]])) {
    stop("The two groups must use the same fixed cap library.")
  }
  number_of_caps <- ncol(cap_features[[1L]])
  if (number_of_caps < 1L) stop("The cap library must be nonempty.")
  group_sizes <- vapply(cap_features, nrow, integer(1L))
  if (any(group_sizes < 2L)) stop("Each group must contain at least two observations.")
  if (any(vapply(predictor_values, length, integer(1L)) != group_sizes)) {
    stop("Each predictor vector must have one entry per cap-feature row.")
  }
  if (any(!vapply(predictor_values, is.numeric, logical(1L))) ||
      any(vapply(predictor_values, function(x) any(!is.finite(x)), logical(1L)))) {
    stop("Each predictor vector must be numeric and finite.")
  }
  if (length(bandwidth) != 1L || !is.numeric(bandwidth) ||
      !is.finite(bandwidth) || bandwidth <= 0) {
    stop("bandwidth must be one finite positive number.")
  }
  if (length(predictor_dimension) != 1L || !is.numeric(predictor_dimension) ||
      !is.finite(predictor_dimension) || predictor_dimension < 1 ||
      predictor_dimension > .Machine$integer.max ||
      predictor_dimension != as.integer(predictor_dimension)) {
    stop("predictor_dimension must be one positive integer.")
  }
  if (length(alpha) != 1L || !is.numeric(alpha) || !is.finite(alpha) ||
      alpha <= 0 || alpha >= 1) {
    stop("alpha must lie strictly between zero and one.")
  }
  if (length(number_of_draws) != 1L || !is.numeric(number_of_draws) ||
      !is.finite(number_of_draws) || number_of_draws < 1 ||
      number_of_draws > .Machine$integer.max ||
      number_of_draws != as.integer(number_of_draws)) {
    stop("number_of_draws must be one positive integer.")
  }
  number_of_draws <- as.integer(number_of_draws)
  total_size <- sum(group_sizes)
  group_proportions <- group_sizes / total_size
  scaling <- total_size * bandwidth^as.integer(predictor_dimension)
  if (!is.finite(scaling) || scaling <= 0) {
    stop("The requested bandwidth scaling is not finite and positive.")
  }
  if (!is.numeric(predictor_grid)) {
    stop("predictor_grid must be a nonempty finite numeric vector.")
  }
  predictor_grid <- as.numeric(predictor_grid)
  if (!length(predictor_grid) || any(!is.finite(predictor_grid))) {
    stop("predictor_grid must be a nonempty finite numeric vector.")
  }
  if (anyDuplicated(predictor_grid)) {
    stop(paste(
      "predictor_grid values must be distinct because the global spectral law",
      "uses independent limiting variables at distinct fixed grid points."
    ))
  }

  observed <- numeric(length(predictor_grid))
  eigenvalues <- vector("list", length(predictor_grid))
  pointwise_draws <- matrix(0, number_of_draws, length(predictor_grid))
  local_probabilities <- vector("list", length(predictor_grid))
  local_weights <- vector("list", length(predictor_grid))
  .with_preserved_intrinsic_seed(seed, {
    for (ell in seq_along(predictor_grid)) {
      local_weights[[ell]] <- lapply(1:2, function(j) {
        epanechnikov_probability_weights(
          predictor_values[[j]], predictor_grid[ell], bandwidth
        )
      })
      local_probabilities[[ell]] <- lapply(1:2, function(j) {
        colSums(cap_features[[j]] * local_weights[[ell]][[j]])
      })
      difference <- local_probabilities[[ell]][[1L]] -
        local_probabilities[[ell]][[2L]]
      observed[ell] <- scaling * prod(group_proportions) * mean(difference^2)

      weighted_centered_by_group <- lapply(1:2, function(j) {
        centered <- sweep(
          cap_features[[j]], 2L, local_probabilities[[ell]][[j]], "-"
        ) / sqrt(number_of_caps)
        weighted_centered <- centered * local_weights[[ell]][[j]]
        nonzero <- local_weights[[ell]][[j]] > 0
        weighted_centered[nonzero, , drop = FALSE]
      })
      weighted_centered <- sqrt(scaling * prod(group_proportions)) *
        do.call(rbind, weighted_centered_by_group)
      # The nonzero eigenvalues of A'A and AA' agree, including
      # multiplicities.  Compact kernel support often leaves far fewer local
      # observations than caps, so diagonalizing the smaller Gram matrix is an
      # exact and much faster evaluation of the same spectral reference law.
      covariance_gram <- if (nrow(weighted_centered) < ncol(weighted_centered)) {
        tcrossprod(weighted_centered)
      } else {
        crossprod(weighted_centered)
      }
      covariance_gram <- (covariance_gram + t(covariance_gram)) / 2
      current_eigenvalues <- eigen(
        covariance_gram, symmetric = TRUE, only.values = TRUE
      )$values
      tolerance <- 100 * .Machine$double.eps *
        max(1, max(abs(current_eigenvalues)))
      if (min(current_eigenvalues) < -tolerance) {
        stop(sprintf(
          paste(
            "The estimated Test 3 covariance has a materially negative",
            "eigenvalue %.6g at predictor_grid[%d]; the covariance construction",
            "or its numerical inputs must be inspected."
          ),
          min(current_eigenvalues), ell
        ))
      }
      current_eigenvalues[abs(current_eigenvalues) <= tolerance] <- 0
      current_eigenvalues <- current_eigenvalues[current_eigenvalues > 0]
      eigenvalues[[ell]] <- current_eigenvalues
      if (length(current_eigenvalues)) {
        gaussian_square <- matrix(
          stats::rnorm(number_of_draws * length(current_eigenvalues))^2,
          nrow = number_of_draws
        )
        pointwise_draws[, ell] <- as.numeric(
          gaussian_square %*% current_eigenvalues
        )
      }
    }
  })

  pointwise_reference_summary <- lapply(seq_along(observed), function(ell) {
    .finite_reference_upper_tail(
      observed[ell], pointwise_draws[, ell], alpha
    )
  })
  pointwise_critical_value <- vapply(
    pointwise_reference_summary, `[[`, numeric(1L), "critical_value"
  )
  pointwise_p_value <- vapply(
    pointwise_reference_summary, `[[`, numeric(1L), "p_value"
  )
  pointwise_reject <- vapply(
    pointwise_reference_summary, `[[`, logical(1L), "reject"
  )

  # The fixed, distinct predictor-grid limits are independent under the
  # compact-support kernel conditions in the theorem.  Independent spectral
  # draws therefore approximate the limiting law of the maximum.  At finite
  # bandwidth, overlapping kernel windows can remain dependent; this reference
  # is asymptotic and is not asserted to be an exact finite-sample law.
  global_draws <- apply(pointwise_draws, 1L, max)
  global_statistic <- max(observed)
  global_reference_summary <- .finite_reference_upper_tail(
    global_statistic, global_draws, alpha
  )
  global_critical_value <- global_reference_summary$critical_value
  global_p_value <- global_reference_summary$p_value
  global_reject <- global_reference_summary$reject

  list(
    pointwise = data.frame(
      x = predictor_grid,
      statistic = observed,
      critical_value = pointwise_critical_value,
      p_value = pointwise_p_value,
      reject = pointwise_reject
    ),
    global = data.frame(
      statistic = global_statistic,
      critical_value = global_critical_value,
      p_value = global_p_value,
      reject = global_reject
    ),
    pointwise_reference_draws = pointwise_draws,
    global_reference_draws = global_draws,
    eigenvalues = eigenvalues,
    local_probabilities = local_probabilities,
    local_weights = local_weights,
    group_sizes = group_sizes,
    group_proportions = group_proportions,
    bandwidth = bandwidth,
    number_of_caps = number_of_caps,
    number_of_reference_draws = number_of_draws,
    minimum_attainable_p_value = 1 / (number_of_draws + 1),
    reference_method = paste(
      "finite-B Monte Carlo approximation to the plug-in spectral",
      "weighted-chi-square limiting law; exact limiting-law inference requires",
      "exact quadratic-form evaluation or B tending to infinity"
    )
  )
}
