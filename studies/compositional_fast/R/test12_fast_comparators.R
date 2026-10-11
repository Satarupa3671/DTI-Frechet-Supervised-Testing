# Equivalent permutation kernels for the immutable literature comparators.
# The seed scope, sequence of sample.int calls, finite-sample statistics,
# right-continuous tied CDFs, and plus-one calibration are unchanged.

t12_fast_residual_cvm <- function(residual1, residual2, permutations = 199L,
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
    last_rank <- as.integer(rank(pooled[order_values], ties.method = "max"))
    # Map observation indices directly to sorted positions. Index assignment
    # replaces hashing with %in%; CDF arithmetic remains in the original order.
    sorted_position <- integer(n)
    sorted_position[order_values] <- seq_len(n)
    statistic_for <- function(indices) {
      labels <- logical(n)
      labels[sorted_position[indices]] <- TRUE
      count1 <- cumsum(labels)[last_rank]
      count2 <- last_rank - count1
      n1 * n2 / n^2 * sum((count1 / n1 - count2 / n2)^2)
    }
    statistic <- statistic_for(seq_len(n1))
    reference <- vapply(seq_len(permutations), function(b)
      statistic_for(sample.int(n, n1)), numeric(1L))
    p_value <- (1 + sum(reference >= statistic)) / (permutations + 1)
    answer <- list(statistic = statistic, p_value = p_value,
                   reject = p_value <= alpha, reference_draws = permutations)
    if (isTRUE(getOption("test12.fast.keep_reference", FALSE)))
      attr(answer, "permutation_reference") <- reference
    answer
  })
}

t12_fast_adjusted_dbrda <- function(Z, nuisance_basis, group,
                                   permutations = 999L,
                                   alpha = 0.05, seed = 3L) {
  Z <- dti_numeric_matrix(Z, "Z")
  nuisance_basis <- dti_numeric_matrix(nuisance_basis, "nuisance_basis")
  n <- nrow(Z)
  if (nrow(nuisance_basis) != n) stop("Covariates and responses must align.")
  g <- dti_two_groups(group, n)
  permutations <- dti_positive_integer(permutations, "permutations")
  if (length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1)
    stop("Invalid alpha.")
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
  if (ncol(Z) > 12L) {
    decomposition <- svd(Z, nu = min(dim(Z)), nv = 0L)
    keep <- decomposition$d > max(decomposition$d) * 100 * .Machine$double.eps
    Z <- sweep(decomposition$u[, keep, drop = FALSE], 2L, decomposition$d[keep], "*")
  }
  residual <- Z - Q0 %*% crossprod(Q0, Z)
  total <- sum(residual^2)
  # This tolerance is invariant across permutations. Its original expression
  # squared the complete response matrix anew for every reference draw.
  zero_total <- total <= 100 * .Machine$double.eps *
    max(sum(Z^2), .Machine$double.eps)
  ratio <- function(test_ss, residual_ss) {
    if (zero_total) return(0)
    if (residual_ss <= 100 * .Machine$double.eps * total)
      return(.Machine$double.xmax)
    max(0, test_ss) / df_test / (residual_ss / df_residual)
  }
  test_ss <- sum(crossprod(Qt, residual)^2)
  statistic <- ratio(test_ss, max(0, total - test_ss))
  dti_with_seed(seed, {
    # Keep crossproducts and sums in the legacy order. Caching the invariant
    # norm is beneficial without batching changes to floating-point ties.
    reference <- vapply(seq_len(permutations), function(index) {
      permuted <- residual[sample.int(n), , drop = FALSE]
      test_ss <- sum(crossprod(Qt, permuted)^2)
      nuisance_ss <- sum(crossprod(Q0, permuted)^2)
      ratio(test_ss, max(0, total - nuisance_ss - test_ss))
    }, numeric(1L))
    base$statistic <- statistic
    base$p_value <- (1 + sum(reference >= statistic)) / (permutations + 1)
    base$reject <- base$p_value <= alpha
    if (isTRUE(getOption("test12.fast.keep_reference", FALSE)))
      attr(base, "permutation_reference") <- reference
    base
  })
}

t12_install_fast_comparators <- function(core) {
  stopifnot(is.environment(core))
  replacements <- list(dti_adjusted_dbrda = t12_fast_adjusted_dbrda,
                        dti_residual_cvm = t12_fast_residual_cvm)
  for (name in names(replacements)) {
    original_name <- paste0(".t12_original_", name)
    if (!exists(original_name, core, inherits = FALSE))
      assign(original_name, get(name, core, inherits = TRUE), envir = core)
    fun <- replacements[[name]]
    environment(fun) <- core
    assign(name, fun, envir = core)
  }
  core$.t12_fast_comparator_md5 <- setNames(vapply(names(replacements),
    function(name) t12_function_md5(get(name, core, inherits = FALSE)),
    character(1L)), names(replacements))
  invisible(core)
}
