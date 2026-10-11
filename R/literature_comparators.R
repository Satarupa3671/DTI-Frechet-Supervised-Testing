# Literature benchmarks for object-valued two-group data.
# Dependencies: base R only. RCIT below implements the published random-feature
# conditional-covariance algorithm with its supported HBE approximation. The
# distance regression uses reduced-model residual permutations (Freedman--Lane).
# See docs_benchmark_methods.md and REFERENCES.md for the scientific scope.

dti_positive_integer <- function(value, name, minimum = 1L) {
  if (length(value) != 1L || !is.numeric(value) || !is.finite(value) ||
      value < minimum || value > .Machine$integer.max || value != floor(value))
    stop(name, " must be one integer >= ", minimum, ".")
  as.integer(value)
}

dti_numeric_matrix <- function(value, name, minimum_rows = 2L) {
  if (is.data.frame(value)) value <- as.matrix(value)
  if (is.null(dim(value))) value <- matrix(value, ncol = 1L)
  if (!is.matrix(value) || !is.numeric(value) || nrow(value) < minimum_rows ||
      ncol(value) < 1L || any(!is.finite(value)))
    stop(name, " must be a finite numeric matrix with >= ", minimum_rows,
         " rows and at least one column.")
  value
}

dti_two_groups <- function(group, n, minimum = 2L) {
  if (length(group) != n || anyNA(group))
    stop("group must have one nonmissing label per response.")
  levels <- unique(as.character(group))
  if (length(levels) != 2L) stop("Exactly two groups are required.")
  labels <- match(as.character(group), levels)
  if (any(tabulate(labels, 2L) < minimum))
    stop("Each group needs at least ", minimum, " observations.")
  labels
}

# Comparator draws never change subsequent data generation.  RNG algorithms
# are explicit so changing a user's global RNGkind does not change this module.
dti_with_seed <- function(seed, expression, kind = "Mersenne-Twister") {
  seed <- dti_positive_integer(seed, "seed", minimum = 0L)
  old_kind <- RNGkind()
  had_seed <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", .GlobalEnv, inherits = FALSE)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) assign(".Random.seed", old_seed, .GlobalEnv) else
      if (exists(".Random.seed", .GlobalEnv, inherits = FALSE))
        rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  set.seed(seed, kind = kind, normal.kind = "Inversion",
           sample.kind = "Rejection")
  force(expression)
}

# The Gaussian kernel uses exp(-||a-b||^2/(2 bandwidth^2)).  The median is
# computed on a deterministic subset of at most 200 observations; this controls
# memory without changing which random draws are used by another method.
# A scalar bandwidth preserves distances in the chosen response embedding;
# per-coordinate standardization would change the object metric.
dti_median_bandwidth <- function(Z, max_rows = 200L) {
  Z <- dti_numeric_matrix(Z, "Z")
  take <- unique(round(seq(1, nrow(Z), length.out = min(max_rows, nrow(Z)))))
  distances <- as.numeric(stats::dist(Z[take, , drop = FALSE]))
  positive <- distances[is.finite(distances) & distances > 0]
  if (!length(positive)) return(1)
  bandwidth <- stats::median(positive)
  if (!is.finite(bandwidth) || bandwidth <= 0) stop("Invalid kernel bandwidth.")
  bandwidth
}

# Random Fourier features approximate a Gaussian kernel.  Separate response
# and predictor scales give a product Gaussian kernel on the joint (Y,X) input.
dti_random_features <- function(Z, features, bandwidth, X = NULL,
                                predictor_bandwidth = NULL) {
  Z <- dti_numeric_matrix(Z, "Z")
  features <- dti_positive_integer(features, "features")
  if (length(bandwidth) != 1L || !is.finite(bandwidth) || bandwidth <= 0)
    stop("bandwidth must be finite and positive.")
  Z <- sweep(Z, 2L, colMeans(Z), "-") / bandwidth
  if (!is.null(X)) {
    X <- dti_numeric_matrix(X, "X")
    if (nrow(X) != nrow(Z)) stop("X and Z need the same number of rows.")
    if (length(predictor_bandwidth) != 1L ||
        !is.finite(predictor_bandwidth) || predictor_bandwidth <= 0)
      stop("predictor_bandwidth must be finite and positive.")
    X <- sweep(X, 2L, colMeans(X), "-") / predictor_bandwidth
    Z <- cbind(Z, X)
  }
  frequencies <- matrix(stats::rnorm(ncol(Z) * features), ncol(Z), features)
  phase <- stats::runif(features, 0, 2 * pi)
  sqrt(2 / features) * cos(sweep(Z %*% frequencies, 2L, phase, "+"))
}

# Spectral calibration of a squared norm of a limiting centered Gaussian
# vector.  Zero eigenvalues are allowed; a materially indefinite covariance
# signals a construction error.  Plus-one probabilities are finite numerical
# approximations to the asymptotic reference, not exact finite-sample p-values.
dti_spectral_reference <- function(statistic, covariance, draws = 1200L,
                                   alpha = 0.05) {
  covariance <- dti_numeric_matrix(covariance, "covariance", minimum_rows = 1L)
  if (nrow(covariance) != ncol(covariance)) stop("covariance must be square.")
  draws <- dti_positive_integer(draws, "draws")
  if (length(statistic) != 1L || !is.finite(statistic) || statistic < 0)
    stop("statistic must be finite and nonnegative.")
  if (length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1)
    stop("alpha must lie in (0,1).")
  eigenvalues <- eigen((covariance + t(covariance)) / 2,
                      symmetric = TRUE, only.values = TRUE)$values
  spectral_scale <- max(abs(eigenvalues))
  tolerance <- if (spectral_scale == 0) 0 else
    100 * .Machine$double.eps * spectral_scale
  if (min(eigenvalues) < -tolerance)
    stop("Spectral covariance has a materially negative eigenvalue.")
  eigenvalues <- eigenvalues[eigenvalues > tolerance]
  if (!length(eigenvalues)) {
    # With an exactly degenerate reference covariance, round-off-sized
    # quadratic forms represent the same zero statistic.  A materially
    # positive statistic is separated from the degenerate null at zero.
    statistic <- if (statistic <= 100 * .Machine$double.eps) 0 else statistic
    reference <- rep(0, draws)
  } else {
    reference <- as.numeric(
      matrix(stats::rnorm(draws * length(eigenvalues))^2, nrow = draws) %*%
        eigenvalues
    )
  }
  p_value <- if (!length(eigenvalues) && statistic == 0) 1 else
    (1 + sum(reference >= statistic)) / (draws + 1)
  allowed <- floor(alpha * (draws + 1) - 1 + 10 * .Machine$double.eps)
  critical_value <- if (allowed < 0) Inf else
    sort(reference, partial = draws - allowed)[draws - allowed]
  list(statistic = statistic, p_value = p_value, reject = p_value <= alpha,
       critical_value = critical_value, reference_rank = length(eigenvalues),
       reference_draws = draws)
}

# Marginal Gaussian-kernel MMD with a finite random feature map.  For balanced
# data, T=(N/4)||mean(F1)-mean(F2)||^2.  The plug-in covariance is
# gamma2 Cov(F1) + gamma1 Cov(F2), which also permits unequal group sizes.
dti_rf_mmd <- function(Z, group, features = 64L, draws = 1200L,
                      alpha = 0.05, seed = 1L) {
  Z <- dti_numeric_matrix(Z, "Z")
  g <- dti_two_groups(group, nrow(Z))
  dti_with_seed(seed, {
    bandwidth <- dti_median_bandwidth(Z)
    F <- dti_random_features(Z, features, bandwidth)
    F1 <- F[g == 1L, , drop = FALSE]; F2 <- F[g == 2L, , drop = FALSE]
    proportions <- c(nrow(F1), nrow(F2)) / nrow(Z)
    difference <- colMeans(F1) - colMeans(F2)
    statistic <- nrow(Z) * prod(proportions) * sum(difference^2)
    covariance <- proportions[2L] * stats::cov(F1) +
      proportions[1L] * stats::cov(F2)
    result <- dti_spectral_reference(statistic, covariance, draws, alpha)
    result$response_bandwidth <- bandwidth
    result$predictor_bandwidth <- NA_real_
    result$response_features <- as.integer(features)
    result$predictor_features <- 0L
    result$ridge <- NA_real_
    result
  })
}

# Standardization used by published RCIT: column means zero, sample SD one.
# Constant columns are represented by zero; this extends the method safely to
# deterministic input without dividing by zero.
dti_rcit_standardize <- function(Z) {
  Z <- dti_numeric_matrix(Z, "RCIT input")
  centred <- sweep(Z, 2L, colMeans(Z), "-")
  scales <- sqrt(colSums(centred^2) / (nrow(Z) - 1L))
  keep <- scales > 0
  centred[, keep] <- sweep(centred[, keep, drop = FALSE], 2L, scales[keep], "/")
  centred[, !keep] <- 0
  centred
}

# Official RCIT uses the median of ALL pair distances (including zero distances)
# among the first min(n,500) rows, with bandwidth one when that median is zero.
dti_rcit_bandwidth <- function(Z) {
  value <- stats::median(as.numeric(stats::dist(Z[seq_len(min(500L, nrow(Z))), , drop = FALSE])))
  if (!is.finite(value) || value == 0) 1 else value
}

# Same finite-feature convention as ericstrobl/RCIT: sqrt(2)*cos(Wz+b), followed
# by column standardization. The same explicit seed is reset before W and b,
# and for each feature block, as in the author's seed-controlled implementation.
dti_rcit_features <- function(Z, count, bandwidth, seed) {
  frequencies <- dti_with_seed(seed, matrix(stats::rnorm(count * ncol(Z)), count, ncol(Z))) / bandwidth
  phases <- dti_with_seed(seed, 2 * pi * stats::runif(count))
  dti_rcit_standardize(sqrt(2) * cos(sweep(Z %*% t(frequencies), 2L, phases, "+")))
}

# Hall--Buckley--Eagleson three-moment approximation to sum(lambda_r*chi^2_1).
# This is an analytic approximation, NOT Monte Carlo draws, bootstrap or
# multipliers. Equal positive eigenvalues reduce exactly to a scaled chi-square.
dti_hbe_reference <- function(statistic, covariance, alpha = 0.05) {
  if (length(statistic) != 1L || !is.finite(statistic) || statistic < 0 ||
      length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1)
    stop("Invalid HBE statistic or alpha.")
  covariance <- dti_numeric_matrix(covariance, "covariance", 1L)
  if (nrow(covariance) != ncol(covariance)) stop("Covariance must be square.")
  values <- eigen((covariance + t(covariance)) / 2, symmetric = TRUE, only.values = TRUE)$values
  tolerance <- 100 * .Machine$double.eps * max(abs(values))
  if (any(values < -tolerance)) stop("HBE covariance is materially indefinite.")
  values <- values[values > tolerance]
  if (!length(values)) {
    p <- if (statistic <= 100 * .Machine$double.eps) 1 else 0
    critical <- 0
  } else {
    # Rescaling before moment calculation avoids overflow/underflow.
    scale <- max(values); values <- values / scale
    s1 <- sum(values); s2 <- sum(values^2); s3 <- sum(values^3)
    degrees <- s2^3 / s3^2
    multiplier <- s3 / s2
    shift <- s1 - s2^2 / s3
    p <- stats::pchisq((statistic / scale - shift) / multiplier,
                      df = degrees, lower.tail = FALSE)
    critical <- scale * (shift + multiplier * stats::qchisq(1 - alpha, degrees))
  }
  list(statistic = statistic, p_value = p, reject = p <= alpha,
       critical_value = critical, reference_rank = length(values), reference_draws = 0L)
}

# Published RCIT: Strobl, Zhang & Visweswaran (2019), J Causal Inference,
# doi:10.1515/jci-2018-0017; specification checked against author RCIT.R,
# https://github.com/ericstrobl/RCIT. x=group, y=response, z=covariates.
# The response features use augmented (Y,X), not Y alone (the latter is RCoT).
# Cxy-Cxz(Czz+1e-10 I)^-1 Czy uses sample covariances (divisor n-1);
# its null covariance uses uncentred residual products with divisor n.
# Defaults are 100 conditioning and 5 features per tested variable. HBE is a
# supported published approximation; it is not the package's default LPB4.
# Fixed-feature/ridge approximations need not give exact level, particularly
# under unequal predictor laws. Retain all empirical null outcomes.
dti_rf_rcit <- function(Z, X, group, response_features = 5L,
                       predictor_features = 100L, ridge = 1e-10,
                       draws = 1200L, alpha = 0.05, seed = 2L) {
  Z <- dti_numeric_matrix(Z, "Z", minimum_rows = 8L)
  X <- dti_numeric_matrix(X, "X", minimum_rows = 8L)
  if (nrow(X) != nrow(Z)) stop("X and Z must have the same number of rows.")
  g <- dti_two_groups(group, nrow(Z), minimum = 4L)
  response_features <- dti_positive_integer(response_features, "response_features")
  predictor_features <- dti_positive_integer(predictor_features, "predictor_features")
  if (length(ridge) != 1L || !is.finite(ridge) || ridge <= 0) stop("ridge must be positive.")
  dti_with_seed(seed, {
    active_X <- apply(X, 2L, stats::sd) > 0
    conditional <- any(active_X)
    group_input <- dti_rcit_standardize(matrix(as.numeric(g == 2L), ncol = 1L))
    response_input <- dti_rcit_standardize(Z)
    predictor_input <- if (conditional) dti_rcit_standardize(X[, active_X, drop = FALSE]) else NULL
    augmented <- if (conditional) cbind(response_input, predictor_input) else response_input
    response_bandwidth <- dti_rcit_bandwidth(augmented)
    predictor_bandwidth <- if (conditional) dti_rcit_bandwidth(predictor_input) else NA_real_
    Fx <- dti_rcit_features(group_input, response_features, dti_rcit_bandwidth(group_input), seed)
    Fy <- dti_rcit_features(augmented, response_features, response_bandwidth, seed)
    Cxy <- stats::cov(Fx, Fy)
    residual_x <- Fx; residual_y <- Fy
    if (conditional) {
      Fz <- dti_rcit_features(predictor_input, predictor_features, predictor_bandwidth, seed)
      inverse <- chol2inv(chol(stats::cov(Fz) + diag(ridge, predictor_features)))
      Cxz <- stats::cov(Fx, Fz); Czy <- stats::cov(Fz, Fy)
      Cxy <- Cxy - Cxz %*% inverse %*% Czy
      residual_x <- Fx - Fz %*% inverse %*% t(Cxz)
      residual_y <- Fy - Fz %*% inverse %*% Czy
    }
    pairs <- expand.grid(seq_len(ncol(Fx)), seq_len(ncol(Fy)))
    products <- residual_x[, pairs[[1L]], drop = FALSE] * residual_y[, pairs[[2L]], drop = FALSE]
    result <- if (!any(apply(Z, 2L, stats::sd) > 0)) {
      dti_hbe_reference(0, matrix(0, 1L, 1L), alpha)
    } else dti_hbe_reference(nrow(Z) * sum(Cxy^2), crossprod(products) / nrow(Z), alpha)
    result$response_bandwidth <- response_bandwidth
    result$predictor_bandwidth <- predictor_bandwidth
    result$response_features <- as.integer(response_features)
    result$effective_response_features <- ncol(Fy)
    result$predictor_features <- as.integer(predictor_features)
    result$ridge <- ridge
    result$applicability <- if (conditional) "published RCIT finite-feature HBE approximation" else
      "unconditional random-feature covariance HBE limit (constant conditioning input)"
    result
  })
}

# Covariate-adjusted distance-based redundancy analysis (McArdle & Anderson,
# 2001, Ecology 82:290-297), using Freedman--Lane reduced residual permutations.
# nuisance_basis is fixed before seeing outcomes. The tested block is GROUP
# AND GROUP x every nuisance-basis column, jointly; thus varying trajectories
# are not reduced to a group-intercept contrast. Z contains Euclidean distance
# coordinates: exact W2/log-Cholesky isometries or explicitly extrinsic chordal
# square-root compositions. It is NOT geodesic spherical dbRDA.
# The coordinate computation is algebraically identical to the Gower-matrix
# pseudo-F, but avoids forming and permuting n-by-n distance matrices. Residual
# exchangeability is required; heteroscedastic DGM runs are robustness evidence,
# not exact conditional-null permutation guarantees.
dti_adjusted_dbrda <- function(Z, nuisance_basis, group, permutations = 999L,
                               alpha = 0.05, seed = 3L) {
  Z <- dti_numeric_matrix(Z, "Z")
  nuisance_basis <- dti_numeric_matrix(nuisance_basis, "nuisance_basis")
  n <- nrow(Z)
  if (nrow(nuisance_basis) != n) stop("Covariates and responses must align.")
  g <- dti_two_groups(group, n)
  permutations <- dti_positive_integer(permutations, "permutations")
  if (length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1) stop("Invalid alpha.")
  orthogonal_basis <- function(D) {
    scales <- sqrt(colSums(D^2))
    D <- D[, scales > 0, drop = FALSE]
    if (!ncol(D)) return(matrix(0, n, 0L))
    D <- sweep(D, 2L, scales[scales > 0], "/")
    decomposition <- qr(D, tol = 1e-9)
    qr.Q(decomposition)[, seq_len(decomposition$rank), drop = FALSE]
  }
  reduced <- cbind(1, nuisance_basis)
  Q0 <- orthogonal_basis(reduced)
  added <- reduced * as.numeric(g == 2L)
  added <- added - Q0 %*% crossprod(Q0, added)
  # Tiny residuals of a tested column already in the reduced span should not
  # be normalized to a unit artificial direction.
  added[, sqrt(colSums(added^2)) < 1e-9 * sqrt(n)] <- 0
  Qt <- orthogonal_basis(added)
  df_test <- ncol(Qt); df_residual <- n - ncol(Q0) - df_test
  base <- list(reference_rank = df_test, reference_draws = permutations,
               response_bandwidth = NA_real_, predictor_bandwidth = NA_real_,
               response_features = ncol(Z), predictor_features = ncol(Q0) - 1L,
               ridge = NA_real_, critical_value = NA_real_,
               applicability = "reduced-residual permutation; residual exchangeability required")
  if (df_test < 1L || df_residual < 1L) {
    base$statistic <- base$p_value <- NA_real_; base$reject <- NA
    base$applicability <- "not applicable: tested design or residual degrees of freedom exhausted"
    return(base)
  }
  Z <- sweep(Z, 2L, colMeans(Z), "-")
  # Remove only numerical-zero singular directions. For the Wasserstein DGM
  # this reduces 201 stored quantile values to its exact four-dimensional span.
  if (ncol(Z) > 12L) {
    decomposition <- svd(Z, nu = min(dim(Z)), nv = 0L)
    keep <- decomposition$d > max(decomposition$d) * 100 * .Machine$double.eps
    Z <- sweep(decomposition$u[, keep, drop = FALSE], 2L, decomposition$d[keep], "*")
  }
  residual <- Z - Q0 %*% crossprod(Q0, Z)
  total <- sum(residual^2)
  ratio <- function(test_ss, residual_ss) {
    if (total <= 100 * .Machine$double.eps * max(sum(Z^2), .Machine$double.eps)) return(0)
    if (residual_ss <= 100 * .Machine$double.eps * total) return(.Machine$double.xmax)
    max(0, test_ss) / df_test / (residual_ss / df_residual)
  }
  test_ss <- sum(crossprod(Qt, residual)^2)
  statistic <- ratio(test_ss, max(0, total - test_ss))
  dti_with_seed(seed, {
    reference <- vapply(seq_len(permutations), function(index) {
      permuted <- residual[sample.int(n), , drop = FALSE]
      test_ss <- sum(crossprod(Qt, permuted)^2)
      nuisance_ss <- sum(crossprod(Q0, permuted)^2)
      ratio(test_ss, max(0, total - nuisance_ss - test_ss))
    }, numeric(1L))
    base$statistic <- statistic
    base$p_value <- (1 + sum(reference >= statistic)) / (permutations + 1)
    base$reject <- base$p_value <= alpha
    base
  })
}

# A partial Wasserstein F-test is deliberately not relabelled as dbRDA. Its
# weighted-chi-square covariance construction and density-response assumptions
# require a separate verified implementation (Petersen, Liu & Divani, 2021,
# doi:10.1214/20-AOS1971). It is not implemented in this benchmark module.

# Distance-based PERMANOVA contextual comparator.  This compares marginal
# object distributions and can reflect dispersion as well as location.  The
# pseudo-F uses the supplied object metric; geodesic squared distances need
# not yield a PSD Gower matrix, so no Euclidean ANOVA interpretation is claimed.
# Label permutation is valid under marginal exchangeability, which is not
# implied by equal conditional laws under unequal covariate distributions.
dti_metric_permanova <- function(distance, group, permutations = 199L,
                                alpha = 0.05, seed = 3L) {
  distance <- dti_numeric_matrix(distance, "distance")
  n <- nrow(distance)
  if (ncol(distance) != n || any(distance < 0) ||
      max(abs(distance - t(distance))) > 1e-8 ||
      max(abs(diag(distance))) > 1e-8)
    stop("distance must be a symmetric nonnegative square matrix with zero diagonal.")
  g <- dti_two_groups(group, n)
  permutations <- dti_positive_integer(permutations, "permutations")
  if (!is.finite(alpha) || length(alpha) != 1L || alpha <= 0 || alpha >= 1)
    stop("alpha must lie in (0,1).")
  dti_with_seed(seed, {
    squared <- distance^2
    Gower <- -0.5 * (squared - rowMeans(squared) -
      rep(colMeans(squared), each = n) + mean(squared))
    total <- sum(diag(Gower)); n1 <- sum(g == 1L); n2 <- n - n1
    pseudo_F <- function(indices) {
      between <- sum(Gower[indices, indices, drop = FALSE]) * (1 / n1 + 1 / n2)
      within <- total - between
      if (total <= 1e-14) return(0)
      if (within <= 1e-14 * max(1, total)) return(.Machine$double.xmax)
      between / (within / (n - 2L))
    }
    statistic <- pseudo_F(which(g == 1L))
    reference <- vapply(seq_len(permutations), function(b)
      pseudo_F(sample.int(n, n1, replace = FALSE)), numeric(1L))
    p_value <- (1 + sum(reference >= statistic)) / (permutations + 1)
    list(statistic = statistic, p_value = p_value, reject = p_value <= alpha,
         critical_value = NA_real_, reference_rank = NA_integer_,
         reference_draws = permutations, response_bandwidth = NA_real_,
         predictor_bandwidth = NA_real_, response_features = 0L,
         predictor_features = 0L, ridge = NA_real_)
  })
}

# Dubey--Mueller marginal Frechet ANOVA, with intrinsic sample Frechet means
# supplied by the geometry adapter.  d2_group[i] is the squared object distance
# to observation i's own group mean; d2_pooled[i] is its squared distance to the
# pooled mean.  This is an object-metric method, not a covariate-adjusted test.
# Its chi-square law assumes positive variances of squared distances and the
# regularity conditions of the original Frechet-ANOVA result.  If a group has
# zero/near-zero estimated distance variance, report non-applicability instead
# of inserting an arbitrary ridge and silently changing the statistic.
dti_frechet_anova <- function(d2_group, d2_pooled, group, alpha = 0.05) {
  if (!is.numeric(d2_group) || !is.numeric(d2_pooled) ||
      length(d2_group) != length(d2_pooled) ||
      any(!is.finite(c(d2_group, d2_pooled))) ||
      any(c(d2_group, d2_pooled) < 0))
    stop("Squared-distance vectors must be aligned, finite and nonnegative.")
  g <- dti_two_groups(group, length(d2_group))
  if (length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1)
    stop("alpha must lie in (0,1).")
  n <- length(g); lambda <- tabulate(g, 2L) / n
  V <- vapply(1:2, function(j) mean(d2_group[g == j]), numeric(1L))
  sigma2 <- vapply(1:2, function(j)
    mean((d2_group[g == j] - V[j])^2), numeric(1L))
  F <- mean(d2_pooled) - sum(lambda * V)
  tolerance <- 1e-10 * max(mean(d2_pooled), max(V), .Machine$double.eps)
  if (F < -tolerance)
    stop("Pooled/group Frechet means give a negative risk gap; verify optimization.")
  F <- max(F, 0)
  base <- list(critical_value = stats::qchisq(1 - alpha, df = 1L),
               reference_rank = 1L, reference_draws = 0L,
               response_bandwidth = NA_real_, predictor_bandwidth = NA_real_,
               response_features = 0L, predictor_features = 0L, ridge = NA_real_,
               frechet_risk_gap = F, applicability = "regular nondegenerate sample")
  if (any(sigma2 <= 100 * .Machine$double.eps * max(max(V^2), .Machine$double.eps))) {
    base$statistic <- NA_real_; base$p_value <- NA_real_; base$reject <- NA
    base$applicability <- "undefined asymptotic reference: near-zero squared-distance variance"
    return(base)
  }
  U <- prod(lambda) * (V[1L] - V[2L])^2 / prod(sigma2)
  statistic <- n * U / sum(lambda / sigma2) +
    n * F^2 / sum(lambda^2 * sigma2)
  base$statistic <- statistic
  base$p_value <- stats::pchisq(statistic, df = 1L, lower.tail = FALSE)
  base$reject <- base$p_value <= alpha
  base
}

# Hook for a direct Test-2 comparator.  Pass the SAME fitted, standardized metric
# residuals used by the proposed procedure; do not replace them with oracle
# residuals or recompute different nuisance fits.  The ordinary two-sample CvM
# statistic below integrates the squared empirical-CDF difference against the
# pooled empirical distribution and is calibrated by label permutations.
# Fitted residuals are not exactly exchangeable in finite samples when the two
# independent nuisance fits differ, so this remains an asymptotic benchmark.
dti_residual_cvm <- function(residual1, residual2, permutations = 199L,
                            alpha = 0.05, seed = 4L) {
  if (!is.numeric(residual1) || !is.numeric(residual2) ||
      length(residual1) < 2L || length(residual2) < 2L ||
      any(!is.finite(c(residual1, residual2))))
    stop("Residual groups must be finite numeric vectors of length >= 2.")
  permutations <- dti_positive_integer(permutations, "permutations")
  if (length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1)
    stop("alpha must lie in (0,1).")
  dti_with_seed(seed, {
    pooled <- c(residual1, residual2)
    n1 <- length(residual1); n2 <- length(residual2); n <- n1 + n2
    order_values <- order(pooled)
    # CDFs are right continuous, including ties.  The last rank of each tied
    # value is therefore used for every observation in that tied block.
    last_rank <- as.integer(rank(pooled[order_values], ties.method = "max"))
    statistic_for <- function(indices) {
      labels <- seq_len(n) %in% indices
      count1 <- cumsum(labels[order_values])[last_rank]
      count2 <- last_rank - count1
      n1 * n2 / n^2 * sum((count1 / n1 - count2 / n2)^2)
    }
    statistic <- statistic_for(seq_len(n1))
    reference <- vapply(seq_len(permutations), function(b)
      statistic_for(sample.int(n, n1)), numeric(1L))
    p_value <- (1 + sum(reference >= statistic)) / (permutations + 1)
    list(statistic = statistic, p_value = p_value, reject = p_value <= alpha,
         reference_draws = permutations)
  })
}
