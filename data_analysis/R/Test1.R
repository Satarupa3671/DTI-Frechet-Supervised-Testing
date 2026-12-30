# Test I: Covariate-Adjusted Frechet Mean-Variance Homogeneity Test
# ==============================================================
#
# Implements the three-group (or general k-group) mean-variance test for
# diffusion tensors under the log-Cholesky metric.
#
#
# Dependencies: frechet and Matrix (install.packages(c("frechet", "Matrix"))).
#
# Expected inputs:
#   tensors    - list of n subjects; each subject contains the same number
#                of 3 x 3 symmetric positive-definite voxel matrices.
#   covariates - numeric n x p matrix; rows correspond to tensor subjects.
#   groups     - length-n vector of group labels.
#   profile    - numeric vector of length p defining the covariate profile.
#
# Main entry point: frechet_mv_test(). No external intermediate files or
# cluster-specific paths are required.

make_PD_cond <- function(M) {
  const <- .Machine$double.eps
  mat <- M
  if (rcond(M, "O") <= 2 * const) {
    eig <- eigen(M)
    vals <- eig$values
    pos <- unique(c(which(vals <= vals[1] * 2 * const), which(vals < 1e-8)))
    vals[pos] <- max(vals[1] * const * 2.1, 1e-8)
    mat <- eig$vectors %*% diag(vals) %*% t(eig$vectors)
  }
  mat
}

# Squared log-Cholesky distance between two tensor fields.
# For each voxel, compare the off-diagonal Cholesky entries and the logs of
# the diagonal entries, then sum the squared contributions over voxels.
# Ill-conditioned matrices are projected with Matrix::nearPD when required.
Dist_logchol <- function(Y1, Y2) {
  v <- length(Y1)
  dist_v <- sapply(seq_len(v), function(i) {
    L1 <- if (rcond(Y1[[i]], "O") <= 2 * .Machine$double.eps) {
      chol(as.matrix(Matrix::nearPD(Y1[[i]])$mat))
    } else chol(Y1[[i]])
    L2 <- if (rcond(Y2[[i]], "O") <= 2 * .Machine$double.eps) {
      chol(as.matrix(Matrix::nearPD(Y2[[i]])$mat))
    } else chol(Y2[[i]])
    sum((L1 - L2)^2) - sum(diag(L1 - L2)^2) +
      sum(log(diag(L1) / diag(L2))^2)
  })
  sum(dist_v)
}

Dist_tensor <- function(Y1, Y2) Dist_logchol(Y1, Y2)

# Fit the global Frechet regression at a specified covariate profile.
# Reorganize subject-wise tensor fields into voxel-wise samples, then fit
# one log-Cholesky Frechet regression per voxel using the frechet package.
# Returns a list of fitted 3 x 3 matrices, one for each voxel.
frechet_mean <- function(x, M, xout) {
  n <- nrow(x)
  v <- length(M[[1]])
  new_list <- lapply(seq_len(v), function(j) {
    lapply(seq_len(n), function(i) M[[i]][[j]])
  })
  lapply(seq_len(v), function(idx) {
    frechet:::GFRCovCholesky(
      x = x, M = new_list[[idx]], xout = xout,
      optns = list(metric = "log_cholesky")
    )$Mout[[1]]
  })
}

# Compute the fitted conditional Frechet variance (weighted squared risk).
# Regression weights use the sample covariate mean and covariance.
fr_var <- function(x, M, mu, xout) {
  n <- nrow(x)
  xbar <- apply(x, 2, mean)
  S <- 1 + n / (n - 1) *
    t(t(x) - xbar) %*%
    solve(as.matrix(Matrix::nearPD(var(x))$mat)) %*%
    (xout[1, ] - xbar)
  S <- pmax(S, 1e-10)
  v_vec <- unlist(lapply(seq_len(n), function(idx) {
    S[idx] * Dist_tensor(mu, M[[idx]])
  }))
  mean(v_vec)
}

# Estimate the group-specific asymptotic variance of the fitted risk.
# The influence-function expression includes corrections for estimation of
# the covariate mean and covariance matrix.
influence_tau_sq <- function(Xj, Y_profile, mean_gr, xout) {
  h <- Dist_tensor(Y_profile, mean_gr)
  xbar <- colMeans(Xj)
  nj <- nrow(Xj)
  s <- 1 + (Xj - matrix(rep(t(as.matrix(xbar)), each = nj), nrow = nj)) %*%
    solve(as.matrix(Matrix::nearPD(var(Xj))$mat)) %*%
    matrix(xout[1, ] - xbar, ncol(Xj), 1)
  q <- sweep(Xj, 2L, xbar, FUN = "-")
  Sigma_hat <- crossprod(q) / nj
  A_hat <- solve(make_PD_cond(Sigma_hat))
  v <- xout - xbar
  V_hat_j <- mean(s * h)
  U <- sweep(Xj, 2L, 2 * xbar - xout, FUN = "-")
  b_mu <- -drop(A_hat %*% colMeans(U * h))
  Aq <- t(A_hat %*% t(q))
  Av <- drop(A_hat %*% t(v))
  B_raw <- -outer(colMeans(Aq * h), Av)
  B_Sigma <- 0.5 * (B_raw + t(B_raw))
  mu_term <- drop(q %*% b_mu)
  sigma_term <- rowSums((q %*% B_Sigma) * q) - sum(B_Sigma * Sigma_hat)
  phi_hat_jx <- s * h - V_hat_j + mu_term + sigma_term
  mean(phi_hat_jx^2)
}

# Evaluate the mean-variance homogeneity test at one covariate profile.
#
# Arguments:
#   tensors               Subject-wise voxel tensor fields.
#   covariates            Numeric predictor matrix with one row per subject.
#   groups                Subject group labels; their first-appearance order
#                         determines the order of group-specific results.
#   profile               Covariate profile at which to evaluate the test.
#   profile_subject_index Index of the subject whose tensor field is used
#                         in the influence-variance calculation (default 1).
#                         When profile is X[i, ], supply i explicitly.
#
# Returns a named list with Q_V, Q_M, T_MV, and the upper-tail chi-square
# p-value (degrees of freedom = number of groups - 1), plus intermediate
# fitted risks, variance estimates, weights, and group sizes.
frechet_mv_test <- function(tensors, covariates, groups, profile,
                            profile_subject_index = 1L) {
  X <- as.matrix(covariates)
  storage.mode(X) <- "double"
  xout <- matrix(as.numeric(profile), nrow = 1)
  if (length(tensors) != nrow(X) || length(groups) != nrow(X))
    stop("tensors, covariates, and groups must have the same number of subjects")
  if (ncol(xout) != ncol(X)) stop("profile must have one value per covariate")
  if (profile_subject_index < 1 || profile_subject_index > nrow(X))
    stop("Invalid profile_subject_index")

  group_levels <- unique(as.character(groups))
  indices <- lapply(group_levels, function(g) which(as.character(groups) == g))
  sizes <- lengths(indices)
  n <- sum(sizes)
  gamma <- sizes / n
  k <- length(sizes)
  if (k < 2) stop("At least two groups are required")

  mean_gr <- vector("list", k)
  V_hat <- tau_sq <- numeric(k)
  for (j in seq_len(k)) {
    ids <- indices[[j]]
    Xj <- X[ids, , drop = FALSE]
    Yj <- tensors[ids]
    mean_gr[[j]] <- frechet_mean(Xj, Yj, xout)
    V_hat[j] <- fr_var(Xj, Yj, mean_gr[[j]], xout)
    tau_sq[j] <- influence_tau_sq(
      Xj, tensors[[profile_subject_index]], mean_gr[[j]], xout
    )
  }

  # Fit the pooled Frechet regression using all subjects and predictors.
  mean_p <- frechet_mean(X, tensors, xout)
  Vp <- fr_var(X, tensors, mean_p, xout)

  # Construct the variance contrast, mean contrast, combined statistic,
  # and asymptotic chi-square p-value at the requested covariate profile.
  a_hat <- gamma / tau_sq
  Vbar_hat <- sum(a_hat * V_hat) / sum(a_hat)
  Q_V <- n * sum(a_hat * (V_hat - Vbar_hat)^2)
  bm_hat <- sum(tau_sq * gamma^2)
  DeltaM_hat <- Vp - sum(gamma * V_hat)
  Q_M <- n * DeltaM_hat^2 / bm_hat
  T_MV <- Q_M + Q_V
  p_value <- 1 - stats::pchisq(T_MV, df = k - 1)

  names(V_hat) <- names(tau_sq) <- names(a_hat) <- group_levels
  list(Q_V = as.numeric(Q_V), Q_M = as.numeric(Q_M),
       T_MV = as.numeric(T_MV), p_value = as.numeric(p_value),
       V_hat = V_hat, Vp = Vp, tau_sq = tau_sq,
       a_hat = a_hat, Vbar_hat = Vbar_hat,
       bm_hat = bm_hat, DeltaM_hat = DeltaM_hat,
       group_sizes = stats::setNames(sizes, group_levels))
}

