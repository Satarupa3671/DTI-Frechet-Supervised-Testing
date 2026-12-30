# =============================================================================
# Test II: Residual-distribution homogeneity under the log-Cholesky metric
# =============================================================================
# Computes leave-one-out squared log-Cholesky residual distances, estimates
# their conditional scale using the original mixed-product kernel, and compares
# standardized residual distributions across groups using CvM or KS.
#
# Required packages: frechet, Matrix
#
# Input:
#   tensors    List of n subjects; tensors[[i]] is a list of V SPD 3x3 matrices.
#   covariates Numeric n x 19 matrix, ordered to match tensors.
#   groups     Length-n vector identifying the groups; defaults to ADNI group
#              ordering (101 CI, 29 CN, 39 AD) when omitted.
#   test       "CvM" or "KS".
#   n_sim      Number of Gaussian reference draws (Used in analysis: 1000).
#   seed       RNG seed (Used in analysis: 1234).
#
# Returns the observed statistic, simulated upper-tail p-value, groupwise
# standardized residuals, squared distances, kernel scales, and simulations.
#
# =============================================================================

# Squared distance between two tensor fields under the log-Cholesky metric.
# Both arguments are lists of voxelwise 3 x 3 matrices.
Dist_logchol <- function(Y1, Y2) {
  v <- length(Y1)
  dist_v <- sapply(seq_len(v), function(i) {
    L_1_v <- if (rcond(Y1[[i]], "O") <= 2 * .Machine$double.eps) {
      chol(as.matrix(Matrix::nearPD(Y1[[i]])$mat))
    } else {
      chol(Y1[[i]])
    }
    L_2_v <- if (rcond(Y2[[i]], "O") <= 2 * .Machine$double.eps) {
      chol(as.matrix(Matrix::nearPD(Y2[[i]])$mat))
    } else {
      chol(Y2[[i]])
    }
    sum((L_1_v - L_2_v)^2) -
      sum(diag(L_1_v - L_2_v)^2) +
      sum(log(diag(L_1_v) / diag(L_2_v))^2)
  })
  sum(dist_v)
}

# Voxelwise global Frechet regression using the original package routine.
frechet_logchol <- function(x, M, xout) {
  n <- nrow(x)
  v <- length(M[[1]])
  new_list <- lapply(seq_len(v), function(j) {
    lapply(seq_len(n), function(i) M[[i]][[j]])
  })
  lapply(seq_len(v), function(idx) {
    frechet:::GFRCovCholesky(
      x = x,
      M = new_list[[idx]],
      xout = xout,
      optns = list(metric = "log_cholesky")
    )$Mout[[1]]
  })
}

# Data-dependent bandwidth selection for discrete covariates.
select_lambda_by_variable <- function(X) {
  p <- ncol(X)
  lambda <- numeric(p)
  n <- nrow(X)
  for (j in seq_len(p)) {
    n_unique <- length(unique(X[, j]))
    freq_table <- table(X[, j])
    min_freq <- min(freq_table)
    if (n_unique <= 3) {
      if (min_freq >= 10) {
        lambda[j] <- 0.05
      } else if (min_freq >= 5) {
        lambda[j] <- 0.1
      } else {
        lambda[j] <- 0.2
      }
    } else {
      if (min_freq >= 5) {
        lambda[j] <- 0.3
      } else {
        lambda[j] <- 0.5
      }
    }
  }
  lambda
}

# 19-dimensional kernel estimator:
# first 18 covariates use equality kernels; the 19th uses geometric decay.
nw_discrete_19d <- function(x0, X, response) {
  n <- nrow(X)
  p <- ncol(X)
  lambda <- select_lambda_by_variable(X)
  w <- rep(1, n)
  for (j in 1:18) {
    w <- w * ifelse(X[, j] == x0[j], 1, lambda[j])
  }
  lambda_count <- 0.7
  count_diff <- abs(X[, 19] - x0[19])
  w <- w * lambda_count^count_diff
  denominator <- sum(w)
  if (denominator <= 1e-10) {
    warning("Very sparse neighborhood, returning overall mean")
    return(mean(response))
  }
  sum(w * response) / denominator
}

# Empirical distribution function, evaluated at a single threshold.
edf <- function(t, sample) {
  n <- length(sample)
  length(sample[sample <= t]) / n
}

# Vectorized empirical distribution function.
edf_vectorized <- function(t, sample) {
  out <- array(0)
  for (i in seq_along(t)) {
    out[i] <- length(sample[sample <= t[i]]) / length(sample)
  }
  out
}

# Residual-based homogeneity test for tensor-valued ADNI observations
#
# Arguments:
# tensors              List of subject-level tensor fields.
# covariates           Numeric matrix with 19 columns, aligned with tensors.
# groups               Group membership in the same subject order; when NULL,
#                      assumes the original ADNI group sizes (101, 29, 39).
# test                 Either "CvM" or "KS".
# n_sim                Number of Gaussian simulations; defaults to 1000.
# seed                 Seed for the Gaussian simulations; defaults to 1234.
# Returns a list containing statistic, p_value, errors, distances, rho,
# simulated_statistics, and group_sizes.
frechet_residual_test <- function(tensors, covariates, groups = NULL,
                                  test = c("CvM", "KS"), n_sim = 1000L,
                                  seed = 1234L) {
  test <- match.arg(test)
  X <- as.matrix(covariates)
  if (!is.numeric(X) || ncol(X) != 19L) {
    stop("covariates must be a numeric matrix with exactly 19 columns.")
  }
  if (length(tensors) != nrow(X)) {
    stop("tensors and covariates must have the same number of subjects.")
  }
  if (is.null(groups)) {
    if (nrow(X) != 169L) {
      stop("Provide groups explicitly unless using the 169-subject ADNI ordering.")
    }
    groups <- rep(c("CI", "CN", "AD"), times = c(101, 29, 39))
  }
  if (length(groups) != nrow(X) || anyNA(groups)) {
    stop("groups must contain one nonmissing label per subject.")
  }
  if (length(n_sim) != 1L || !is.finite(n_sim) || n_sim < 1L ||
      n_sim != as.integer(n_sim)) {
    stop("n_sim must be a positive integer.")
  }

  group_levels <- unique(as.character(groups))
  ids <- lapply(group_levels, function(g) which(as.character(groups) == g))
  size <- lengths(ids)
  if (any(size < 2L)) stop("Each group needs at least two subjects.")
  l <- length(size)
  gamma <- size / sum(size)

  # Numerator: leave-one-out fitted mean and squared distance for each subject.
  # The held-out subject's covariate row is the prediction profile xout_gr.
  dist_list <- vector("list", l)
  rho_list <- vector("list", l)
  err_list <- vector("list", l)
  names(dist_list) <- names(rho_list) <- names(err_list) <- group_levels

  for (j in seq_len(l)) {
    cov_matrix <- X[ids[[j]], , drop = FALSE]
    M_list <- tensors[ids[[j]]]
    nj <- size[j]
    dist <- numeric(nj)

    for (index in seq_len(nj)) {
      xout_gr <- matrix(cov_matrix[index, ], nrow = 1)
      mean_gr <- frechet_logchol(
        x = cov_matrix[-index, , drop = FALSE],
        M = M_list[-index],
        xout = xout_gr
      )
      dist[index] <- Dist_logchol(M_list[[index]], mean_gr)
    }
    dist_list[[j]] <- dist

    # Denominator: kernel estimate evaluated at every subject's covariates.
    rho <- vapply(seq_len(nj), function(index) {
      xout_gr <- matrix(cov_matrix[index, ], nrow = 1)
      nw_discrete_19d(x0 = xout_gr, X = cov_matrix, response = dist)
    }, numeric(1))
    rho_list[[j]] <- rho

    # Missing step in the uploaded scripts: standardized residuals.
    err_list[[j]] <- dist / rho
  }

  # Empirical CvM or KS statistic using the pooled empirical distribution.
  all_errors <- sort(unique(unlist(err_list, use.names = FALSE)))
  statistic <- 0
  for (i in seq_len(l)) {
    Zn <- function(t) {
      sqrt(size[i]) * abs(
        edf(t, err_list[[i]]) -
          sum(size * vapply(err_list, function(e) edf(t, e), numeric(1))) /
          sum(size)
      )
    }
    eval_points <- all_errors
    Zn_vals <- vapply(eval_points, Zn, numeric(1))
    if (test == "CvM") {
      statistic <- statistic + mean(Zn_vals^2)
    } else {
      statistic <- statistic + max(Zn_vals)
    }
  }

  # Gaussian reference covariance.
  Ap <- outer(gamma, -gamma, FUN = "*")
  diag(Ap) <- (1 - gamma)^2
  t_values <- all_errors[all_errors < max(all_errors)]
  l_err <- length(t_values)
  if (l_err == 0L) stop("The Gaussian grid is empty: all errors are identical.")
  sigma_m <- matrix(0, l_err, l_err)
  idx <- which(upper.tri(sigma_m, diag = TRUE), arr.ind = TRUE)
  sigma_m[idx] <-
    edf_vectorized(pmin(t_values[idx[, 1]], t_values[idx[, 2]]), all_errors) -
    edf_vectorized(t_values[idx[, 1]], all_errors) *
    edf_vectorized(t_values[idx[, 2]], all_errors)
  sigma_m[lower.tri(sigma_m)] <- t(sigma_m)[lower.tri(sigma_m)]
  sigma_W <- kronecker(sigma_m, Ap)

  # The same Cholesky-based simulation and strict upper-tail p-value as supplied.
  set.seed(seed)
  Tn <- numeric(n_sim)
  U <- t(chol(sigma_W))
  for (i in seq_len(n_sim)) {
    W <- U %*% as.matrix(rnorm(l * l_err))
    dim(W) <- c(l, l_err)
    if (test == "CvM") {
      Tn[i] <- sum(apply(W^2, 1, mean))
    } else {
      Tn[i] <- sum(apply(abs(W), 1, max))
    }
  }
  pval <- length(Tn[Tn > statistic]) / length(Tn)

  list(
    test = test,
    statistic = statistic,
    p_value = pval,
    errors = err_list,
    distances = dist_list,
    rho = rho_list,
    simulated_statistics = Tn,
    group_sizes = stats::setNames(size, group_levels)
  )
}
