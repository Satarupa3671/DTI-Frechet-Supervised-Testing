# Prespecified sensitivity generators for Tests 1 and 2.
#
# This file is intentionally a library: sourcing it defines functions but does
# not load packages, alter RNG state, source a legacy driver, or run a study.

.t12_geometry <- function(geometry) {
  if (length(geometry) != 1L || is.na(geometry)) {
    stop("geometry must be one non-missing string.")
  }
  key <- gsub("[^a-z0-9]", "", tolower(as.character(geometry)))
  if (key %in% c("w", "w2", "wasserstein")) return("wasserstein")
  if (key %in% c("spd", "logcholesky")) return("spd")
  if (key %in% c("sphere", "composition", "compositional")) return("sphere")
  stop("Unknown geometry: ", geometry)
}

.t12_member <- function(x, name) {
  if (is.environment(x)) {
    if (exists(name, envir = x, inherits = FALSE)) {
      return(get(name, envir = x, inherits = FALSE))
    }
    return(NULL)
  }
  if (is.list(x) && !is.null(x[[name]])) return(x[[name]])
  NULL
}

.t12_core_get <- function(core, geometry, candidates, required = TRUE) {
  geometry <- .t12_geometry(geometry)
  aliases <- switch(
    geometry,
    wasserstein = c("wasserstein", "w", "W"),
    spd = c("spd", "SPD"),
    sphere = c("sphere", "composition", "compositional")
  )
  containers <- list(core)
  for (alias in aliases) {
    nested <- .t12_member(core, alias)
    if (!is.null(nested)) containers <- c(list(nested), containers)
  }
  for (container in containers) {
    for (candidate in candidates) {
      value <- .t12_member(container, candidate)
      if (!is.null(value)) return(value)
    }
  }
  if (required) {
    stop(
      "The core object for ", geometry, " must provide one of: ",
      paste(candidates, collapse = ", "), "."
    )
  }
  NULL
}

.t12_with_seed <- function(seed, code) {
  if (length(seed) != 1L || is.na(seed) || !is.finite(seed) || seed < 0 ||
      seed > .Machine$integer.max || seed != floor(seed)) {
    stop("seed must be one non-negative integer within the R integer range.")
  }
  seed <- as.integer(seed)

  old_kind <- RNGkind()
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  force(code)
}

.t12_effect_row <- function(effectrow) {
  if (is.data.frame(effectrow)) {
    if (nrow(effectrow) != 1L) stop("effectrow must contain exactly one row.")
    row <- as.list(effectrow[1L, , drop = FALSE])
  } else if (is.list(effectrow)) {
    row <- effectrow
  } else {
    stop("effectrow must be a one-row data frame or a named list.")
  }
  needed <- c("effect_id", "target", "family")
  if (!all(needed %in% names(row))) {
    stop("effectrow is missing: ", paste(setdiff(needed, names(row)), collapse = ", "))
  }
  row$effect_id <- as.integer(row$effect_id[[1L]])
  row$target <- as.integer(row$target[[1L]])
  row$family <- as.character(row$family[[1L]])
  if (is.na(row$effect_id) || !(row$target %in% 1:2) ||
      !(row$family %in% c("null", "risk", "location",
                         "radial_local", "radial_broad"))) {
    stop("effectrow contains an invalid effect_id, target, or family.")
  }
  for (name in c("effect_strength", "delta", "lambda", "eta",
                 "width_fraction")) {
    if (!is.null(row[[name]])) row[[name]] <- as.numeric(row[[name]][[1L]])
  }
  row
}

# The grid is fixed before any data are generated.  Zero is represented once
# for each target, rather than being repeated under every alternative family.
t12_effect_grid <- function() {
  target1 <- data.frame(
    target = 1L,
    family = c("null", rep("risk", 4L), rep("location", 4L)),
    effect_strength = c(0, c(0.025, 0.05, 0.10, 0.20),
                        c(0.10, 0.20, 0.40, 0.80)),
    delta = c(0, c(0.025, 0.05, 0.10, 0.20), rep(NA_real_, 4L)),
    lambda = c(0, rep(NA_real_, 4L), c(0.10, 0.20, 0.40, 0.80)),
    eta = NA_real_,
    width_fraction = NA_real_,
    stringsAsFactors = FALSE
  )
  target2 <- data.frame(
    target = 2L,
    family = c("null", rep("radial_local", 8L), rep("radial_broad", 4L)),
    effect_strength = c(0, rep(c(0.25, 0.50, 0.75, 1.00), 3L)),
    delta = NA_real_,
    lambda = NA_real_,
    eta = c(0, rep(c(0.25, 0.50, 0.75, 1.00), 3L)),
    width_fraction = c(NA_real_, rep(0.20, 4L), rep(0.40, 4L),
                       rep(0.50, 4L)),
    stringsAsFactors = FALSE
  )
  grid <- rbind(target1, target2)
  grid$effect_id <- seq_len(nrow(grid))
  grid$is_null <- grid$family == "null"
  grid$effect_label <- ifelse(
    grid$is_null,
    paste0("test", grid$target, "_null"),
    ifelse(
      grid$target == 1L,
      paste0(grid$family, "_", format(grid$effect_strength, trim = TRUE)),
      paste0(grid$family, "_w", format(grid$width_fraction, trim = TRUE),
             "_eta", format(grid$eta, trim = TRUE))
    )
  )
  grid <- grid[, c("effect_id", "target", "family", "effect_strength",
                   "delta", "lambda", "eta", "width_fraction", "is_null",
                   "effect_label")]
  rownames(grid) <- NULL
  grid
}

.t12_radial_segments <- function(eta, width_fraction, a = 0.30) {
  if (length(eta) != 1L || is.na(eta) || eta < 0 || eta > 1) {
    stop("eta must lie in [0, 1].")
  }
  if (length(width_fraction) != 1L || is.na(width_fraction) ||
      !(width_fraction %in% c(0.20, 0.40, 0.50))) {
    stop("width_fraction must be one of 0.20, 0.40, or 0.50.")
  }
  h <- a * width_fraction
  breaks <- c(1 - a, 1 - 2 * h, 1 - h, 1, 1 + h, 1 + 2 * h, 1 + a)
  q <- c(0, 1, -1, -1, 1, 0)
  keep <- diff(breaks) > 32 * .Machine$double.eps
  left <- breaks[-length(breaks)][keep]
  right <- breaks[-1L][keep]
  q <- q[keep]
  density <- (1 + eta * q) / (2 * a)
  probability <- (right - left) * density
  probability <- probability / sum(probability)
  data.frame(left = left, right = right, q = q, density = density,
             probability = probability)
}

.t12_draw_radial_s <- function(n, group, row, a = 0.30) {
  if (group == 1L || row$target == 1L || row$family == "null") {
    return(runif(n, 1 - a, 1 + a))
  }
  segments <- .t12_radial_segments(row$eta, row$width_fraction, a)
  bin <- sample.int(nrow(segments), n, replace = TRUE,
                    prob = segments$probability)
  segments$left[bin] + runif(n) * (segments$right[bin] - segments$left[bin])
}

# Exact CDF of S=R^2.  Group 1, both Test 1 groups, and either common null use
# Uniform(0.7,1.3).  Under Test 2, group 2 adds the prespecified q perturbation.
t12_radial_cdf <- function(s, effectrow, group = 2L, a = 0.30) {
  row <- .t12_effect_row(effectrow)
  s <- as.numeric(s)
  if (length(group) != 1L || is.na(group) || !(group %in% 1:2)) {
    stop("group must be 1 or 2.")
  }
  base <- pmin(pmax((s - (1 - a)) / (2 * a), 0), 1)
  if (group == 1L || row$target == 1L || row$family == "null") return(base)

  h <- a * row$width_fraction
  left <- c(1 - 2 * h, 1 - h, 1, 1 + h)
  right <- left + h
  q <- c(1, -1, -1, 1)
  q_integral <- numeric(length(s))
  for (j in seq_along(q)) {
    q_integral <- q_integral + q[j] * pmax(pmin(s, right[j]) - left[j], 0)
  }
  pmin(pmax(base + row$eta * q_integral / (2 * a), 0), 1)
}

# Population radial moments and exact CDF separations.  The CvM quantity is
# integral (F2-F1)^2 dF1; integrating against the equally weighted pooled CDF
# gives the same value because the perturbation term cancels exactly.
t12_analytical_moments <- function(effectrow, a = 0.30) {
  row <- .t12_effect_row(effectrow)
  eta <- if (row$target == 2L && row$family != "null") row$eta else 0
  width_fraction <- if (eta > 0) row$width_fraction else NA_real_
  h <- if (eta > 0) a * width_fraction else 0
  variance1 <- a^2 / 3
  variance2 <- variance1 + if (eta > 0) 2 * eta * h^3 / a else 0
  moments <- data.frame(
    group = 1:2,
    expected_S = c(1, 1),
    variance_S = c(variance1, variance2),
    expected_S2 = c(1 + variance1, 1 + variance2)
  )
  attr(moments, "cdf_separation") <- c(
    ks = if (eta > 0) eta * h / (2 * a) else 0,
    cvm = if (eta > 0) eta^2 * h^3 / (6 * a^3) else 0,
    integrated_squared_cdf = if (eta > 0) eta^2 * h^3 / (3 * a^2) else 0
  )
  attr(moments, "density") <- list(
    support = c(1 - a, 1 + a), eta = eta, h = h,
    width_fraction = width_fraction,
    continuous_cdf = TRUE, density_has_jumps = eta > 0
  )
  moments
}

.t12_wasserstein <- function(core, n_per_group, row) {
  base_quantile <- .t12_core_get(core, "wasserstein", "base_quantile")
  sigma_base <- .t12_core_get(core, "wasserstein", "sigma_base")
  v1 <- as.numeric(.t12_core_get(core, "wasserstein", "v1"))
  v2 <- as.numeric(.t12_core_get(core, "wasserstein", "v2"))
  e3 <- as.numeric(.t12_core_get(core, "wasserstein", "e3"))
  e4 <- as.numeric(.t12_core_get(core, "wasserstein", "e4"))
  epsilon <- .t12_core_get(
    core, "wasserstein", c("DGM_FILLER_AMPLITUDE", "filler_amplitude")
  )
  epsilon <- as.numeric(epsilon)[1L]
  m <- length(v1)
  if (!all(lengths(list(v2, e3, e4)) == m)) {
    stop("The Wasserstein core directions have incompatible lengths.")
  }
  n <- 2L * n_per_group
  g <- rep(1:2, each = n_per_group)
  x <- runif(n)
  S <- numeric(n)
  S[g == 1L] <- .t12_draw_radial_s(n_per_group, 1L, row)
  S[g == 2L] <- .t12_draw_radial_s(n_per_group, 2L, row)
  theta <- runif(n, 0, 2 * pi)
  filler3 <- runif(n, -sqrt(3), sqrt(3))
  filler4 <- runif(n, -sqrt(3), sqrt(3))

  mean_matrix <- t(vapply(x, base_quantile, numeric(m)))
  sigma0 <- as.numeric(sigma_base(x))
  if (length(sigma0) != n) sigma0 <- vapply(x, sigma_base, numeric(1L))
  sigma <- sigma0
  if (row$target == 1L && row$family == "risk") {
    sigma[g == 2L] <- sqrt(sigma0[g == 2L]^2 + row$delta * 0.215^2)
  }
  if (row$target == 1L && row$family == "location") {
    mean_matrix[g == 2L, ] <- mean_matrix[g == 2L, , drop = FALSE] +
      row$lambda * 0.215 * matrix(e3, n_per_group, m, byrow = TRUE)
  }

  primary <- outer(cos(theta) * sqrt(S), v1) +
    outer(sin(theta) * sqrt(S), v2)
  filler <- (outer(filler3, e3) + outer(filler4, e4)) / sqrt(2)
  standardized <- sqrt(1 - epsilon^2) * primary + epsilon * filler
  Q <- mean_matrix + standardized * sigma

  assert_quantile <- .t12_core_get(
    core, "wasserstein", "assert_quantile_matrix", required = FALSE
  )
  if (is.function(assert_quantile)) {
    assert_quantile(Q, "Test 1/2 Wasserstein responses")
  } else if (min(apply(Q, 1L, function(z) min(diff(z)))) < -1e-8) {
    stop("The Wasserstein generator produced a non-monotone quantile.")
  }

  out <- list(
    x = x,
    group = factor(g, levels = 1:2, labels = c("Group 1", "Group 2")),
    g = g, Q = Q, radial = sqrt(S), theta = theta,
    filler3 = filler3, filler4 = filler4,
    alternative = row$family, n_per_group = n_per_group,
    imbalanced_x = FALSE
  )
  w_grid <- .t12_core_get(core, "wasserstein", "w_grid", required = FALSE)
  if (is.null(w_grid)) w_grid <- rep(1 / m, m)
  residual_distance_sq <- rowSums(
    (Q - mean_matrix)^2 * matrix(w_grid, n, m, byrow = TRUE)
  )
  oracle <- list(
    S = S, sigma0 = sigma0, sigma = sigma,
    mean = mean_matrix,
    standardized_norm_sq = (1 - epsilon^2) * S +
      epsilon^2 * (filler3^2 + filler4^2) / 2,
    residual_distance_sq = residual_distance_sq,
    filler_amplitude = epsilon,
    sigma_star = 0.215,
    note = paste(
      "The realized standardized squared norm is",
      "(1-epsilon^2)S + epsilon^2(U3^2+U4^2)/2, not S;",
      "its conditional expectation is one."
    )
  )
  attr(out, "oracle") <- oracle
  out
}

.t12_spd <- function(core, n_per_group, row) {
  mu0 <- .t12_core_get(core, "spd", c("mu0_lc_matrix", "mu0_matrix"))
  sigma_fun <- .t12_core_get(core, "spd", c("sigma_group", "sigma_base"))
  q <- .t12_core_get(core, "spd", c("Q", "coordinate_dimension"), FALSE)
  q <- if (is.null(q)) 6L else as.integer(q)[1L]
  n <- 2L * n_per_group
  g <- rep(1:2, each = n_per_group)
  x <- runif(n)
  S <- numeric(n)
  S[g == 1L] <- .t12_draw_radial_s(n_per_group, 1L, row)
  S[g == 2L] <- .t12_draw_radial_s(n_per_group, 2L, row)
  mean_matrix <- as.matrix(mu0(x))
  if (!identical(dim(mean_matrix), c(n, q))) {
    mean_matrix <- t(vapply(x, function(xx) as.numeric(mu0(xx)), numeric(q)))
  }
  sigma0 <- tryCatch(
    as.numeric(sigma_fun(x, 1L, "null")),
    error = function(e) as.numeric(sigma_fun(x))
  )
  if (length(sigma0) != n) {
    sigma0 <- vapply(x, function(xx) {
      tryCatch(sigma_fun(xx, 1L, "null"), error = function(e) sigma_fun(xx))
    }, numeric(1L))
  }
  sigma <- sigma0
  if (row$target == 1L && row$family == "risk") {
    sigma[g == 2L] <- sqrt(sigma0[g == 2L]^2 + row$delta * 0.26^2)
  }
  shift_direction <- numeric(q)
  shift_direction[4L] <- 1
  if (row$target == 1L && row$family == "location") {
    mean_matrix[g == 2L, ] <- mean_matrix[g == 2L, , drop = FALSE] +
      row$lambda * 0.26 * matrix(shift_direction, n_per_group, q, byrow = TRUE)
  }
  direction <- matrix(rnorm(n * q), n, q)
  direction <- direction / sqrt(rowSums(direction^2))
  Z <- mean_matrix + direction * (sigma * sqrt(S))
  out <- data.frame(
    id = seq_len(n), group = factor(g, levels = 1:2), x = x, Z,
    check.names = FALSE
  )
  names(out)[4:(3 + q)] <- paste0("z", seq_len(q))
  attr(out, "oracle") <- list(
    S = S, sigma0 = sigma0, sigma = sigma, mean = mean_matrix,
    direction = direction, residual_distance_sq = rowSums((Z - mean_matrix)^2),
    sigma_star = 0.26,
    coordinate_map = "log-Cholesky",
    location_direction = "e4 (the log L11 coordinate)"
  )
  out
}

.t12_unit <- function(v) {
  norm <- sqrt(sum(v^2))
  if (!is.finite(norm) || norm <= 0) stop("Cannot normalize a zero vector.")
  v / norm
}

.t12_tangent_frame <- function(mu) {
  a <- c(1, -1, 0)
  a <- a - sum(a * mu) * mu
  e1 <- .t12_unit(a)
  b <- c(1, 1, -2)
  b <- b - sum(b * mu) * mu - sum(b * e1) * e1
  cbind(e1, .t12_unit(b))
}

.t12_sphere_exp <- function(mu, v) {
  distance <- sqrt(sum(v^2))
  if (distance < 1e-15) return(mu)
  cos(distance) * mu + sin(distance) * v / distance
}

.t12_sphere <- function(core, n_per_group, row) {
  n <- 2L * n_per_group
  g <- rep(1:2, each = n_per_group)
  x <- runif(n)
  S <- numeric(n)
  S[g == 1L] <- .t12_draw_radial_s(n_per_group, 1L, row)
  S[g == 2L] <- .t12_draw_radial_s(n_per_group, 2L, row)
  center <- rep(1 / sqrt(3), 3L)
  means <- rbind(center, center)
  if (row$target == 1L && row$family == "location") {
    e1 <- .t12_tangent_frame(center)[, 1L]
    means[2L, ] <- .t12_sphere_exp(center, row$lambda * 0.105 * e1)
  }
  sigma <- rep(0.105, n)
  if (row$target == 1L && row$family == "risk") {
    sigma[g == 2L] <- 0.105 * sqrt(1 + row$delta)
  }
  theta <- runif(n, 0, 2 * pi)
  Y <- matrix(NA_real_, n, 3L)
  mean_matrix <- matrix(NA_real_, n, 3L)
  for (group in 1:2) {
    take <- which(g == group)
    mu <- means[group, ]
    frame <- .t12_tangent_frame(mu)
    tangent_unit <- outer(cos(theta[take]), frame[, 1L]) +
      outer(sin(theta[take]), frame[, 2L])
    radius <- sigma[take] * sqrt(S[take])
    Y[take, ] <- cos(radius) * matrix(mu, length(take), 3L, byrow = TRUE) +
      sin(radius) * tangent_unit
    mean_matrix[take, ] <- matrix(mu, length(take), 3L, byrow = TRUE)
  }
  P <- Y^2
  P <- P / rowSums(P)
  if (any(Y <= 0) || max(abs(rowSums(Y^2) - 1)) > 1e-12 ||
      any(P <= 0) || max(abs(rowSums(P) - 1)) > 1e-12) {
    stop("The sphere generator violated the positive-orthant geometry.")
  }
  out <- data.frame(
    group = factor(g, levels = 1:2, labels = c("Group 1", "Group 2")),
    x = x, y1 = Y[, 1L], y2 = Y[, 2L], y3 = Y[, 3L],
    p1 = P[, 1L], p2 = P[, 2L], p3 = P[, 3L]
  )
  attr(out, "oracle") <- list(
    S = S, sigma0 = rep(0.105, n), sigma = sigma, mean = mean_matrix,
    theta = theta, residual_distance_sq = sigma^2 * S,
    maximum_possible_residual_radius = max(sigma) * sqrt(1.30),
    sigma_star = 0.105,
    center = center,
    location_direction = "first vector of the fixed tangent frame"
  )
  out
}

# Generate one balanced two-group dataset in the original geometry-specific
# response format.  The explicit seed is recorded, while the caller's global
# RNG kind and state are restored exactly on exit.
t12_generate <- function(core, geometry, n_per_group, effectrow, seed) {
  geometry <- .t12_geometry(geometry)
  row <- .t12_effect_row(effectrow)
  if (length(n_per_group) != 1L || is.na(n_per_group) ||
      !is.finite(n_per_group) || n_per_group < 1L ||
      n_per_group > .Machine$integer.max || n_per_group != floor(n_per_group)) {
    stop("n_per_group must be a positive integer.")
  }
  n_per_group <- as.integer(n_per_group)
  grid <- t12_effect_grid()
  expected <- grid[grid$effect_id == row$effect_id, , drop = FALSE]
  if (nrow(expected) != 1L || expected$target != row$target ||
      expected$family != row$family) {
    stop("effectrow is not a row of the prespecified t12_effect_grid().")
  }
  required_parameter <- switch(
    row$family,
    null = NULL,
    risk = "delta",
    location = "lambda",
    radial_local = c("eta", "width_fraction"),
    radial_broad = c("eta", "width_fraction")
  )
  for (parameter in required_parameter) {
    supplied <- row[[parameter]]
    prescribed <- expected[[parameter]][1L]
    if (is.null(supplied) || length(supplied) != 1L || is.na(supplied) ||
        abs(supplied - prescribed) > 16 * .Machine$double.eps) {
      stop("effectrow does not have the prespecified ", parameter, " value.")
    }
  }
  out <- .t12_with_seed(seed, switch(
    geometry,
    wasserstein = .t12_wasserstein(core, n_per_group, row),
    spd = .t12_spd(core, n_per_group, row),
    sphere = .t12_sphere(core, n_per_group, row)
  ))
  attr(out, "t12_design") <- list(
    geometry = geometry, n_per_group = n_per_group, seed = as.integer(seed),
    effect = expected,
    x_distribution = "Uniform(0,1), independently in each group",
    radial_baseline = "S=R^2 ~ Uniform(0.7,1.3)",
    selected_or_tuned = FALSE
  )
  out
}

# Method-aware population truth.  A data-frame return prevents a change of
# estimand or a failed permutation exchangeability condition from being folded
# silently into a conventional null/power label.
t12_truth <- function(geometry, method, effectrow) {
  geometry <- .t12_geometry(geometry)
  row <- .t12_effect_row(effectrow)
  method_key <- gsub("[^a-z0-9]", "", tolower(as.character(method)[1L]))
  is_dbrda <- grepl("dbrda|distancebasedredundancy", method_key)
  same_target <- if (row$target == 1L) {
    !grepl("test2|radial|cdf", method_key)
  } else {
    grepl("test2|radial|cdf", method_key) || !grepl("test1|meanrisk", method_key)
  }
  truth <- if (row$family == "null") "null" else "alternative"
  estimand <- if (same_target) "same" else "different"
  applicability <- "primary"
  note <- "Population truth for the prespecified target."

  if (is_dbrda) {
    estimand <- "different"
    applicability <- "descriptive"
    if (row$family == "risk") {
      if (geometry == "sphere") {
        truth <- "alternative"
        note <- paste(
          "Spherical risk changes the extrinsic coordinate mean through",
          "E{cos(sigma R)}; this is an alternative for dbRDA but a different",
          "estimand from intrinsic Test 1."
        )
      } else {
        truth <- "null"
        applicability <- "not_fair_power_claim"
        note <- paste(
          "The flat-coordinate mean is unchanged, while heteroskedasticity",
          "violates the usual permutation exchangeability condition; do not",
          "interpret rejection as a fair power comparison."
        )
      }
    } else if (row$family == "location") {
      truth <- "alternative"
      note <- "dbRDA sees a location alternative, but targets an extrinsic/distance-based estimand."
    } else if (row$family %in% c("radial_local", "radial_broad")) {
      if (geometry == "sphere") {
        truth <- "alternative"
        applicability <- "descriptive"
        note <- paste(
          "Although the intrinsic center and risk are unchanged, different",
          "higher radial moments change E{cos(sigma R)} and hence the spherical",
          "extrinsic coordinate mean; dbRDA therefore sees a different-estimand",
          "alternative, not the intrinsic radial-CDF estimand."
        )
      } else {
        truth <- "null"
        applicability <- "not_fair_power_claim"
        note <- paste(
          "The flat-coordinate mean is unchanged and radial distributions differ;",
          "dbRDA is a different estimand and its permutation behavior is not a",
          "fair Test 2 power comparison."
        )
      }
    }
  }
  data.frame(
    truth = truth, estimand = estimand, applicability = applicability,
    label = if (estimand == "same") truth else paste(truth, "different_estimand", sep = "/"),
    note = note, stringsAsFactors = FALSE
  )
}

# Geometry and oracle checks designed for unit tests and smoke runs.  No check
# estimates power or chooses an effect size.
t12_check_invariants <- function(data, core = NULL, tolerance = 1e-9) {
  design <- attr(data, "t12_design")
  oracle <- attr(data, "oracle")
  if (is.null(design) || is.null(oracle)) {
    stop("data lacks t12_design or oracle metadata; use t12_generate().")
  }
  geometry <- design$geometry
  n_expected <- 2L * design$n_per_group
  checks <- c(
    correct_total_n = if (geometry == "wasserstein")
      length(data$x) == n_expected else nrow(data) == n_expected,
    balanced_groups = if (geometry == "wasserstein")
      identical(as.integer(table(data$g)), rep(design$n_per_group, 2L)) else
      identical(as.integer(table(data$group)), rep(design$n_per_group, 2L)),
    x_in_unit_interval = all(data$x >= 0 & data$x <= 1),
    positive_radial_s = all(oracle$S > 0),
    radial_support = all(oracle$S >= 0.70 - tolerance & oracle$S <= 1.30 + tolerance)
  )

  diagnostics <- numeric(0)
  if (geometry == "wasserstein") {
    minimum_increment <- min(apply(data$Q, 1L, function(z) min(diff(z))))
    checks <- c(checks, monotone_quantiles = minimum_increment >= -tolerance)
    diagnostics <- c(diagnostics, minimum_quantile_increment = minimum_increment)
    w_grid <- .t12_core_get(core, "wasserstein", "w_grid", FALSE)
    if (is.null(w_grid)) w_grid <- rep(1 / ncol(data$Q), ncol(data$Q))
    actual <- rowSums((data$Q - oracle$mean)^2 *
                        matrix(w_grid, nrow(data$Q), length(w_grid), byrow = TRUE))
    identity_error <- max(abs(actual - oracle$sigma^2 * oracle$standardized_norm_sq))
    checks <- c(checks, oracle_metric_identity = identity_error <= tolerance)
    diagnostics <- c(diagnostics, oracle_metric_identity_error = identity_error)
  } else if (geometry == "spd") {
    Z <- as.matrix(data[, paste0("z", 1:6)])
    identity_error <- max(abs(rowSums((Z - oracle$mean)^2) - oracle$sigma^2 * oracle$S))
    checks <- c(checks, oracle_metric_identity = identity_error <= tolerance)
    lc_to_spd <- .t12_core_get(core, "spd", "lc_to_spd", FALSE)
    if (is.function(lc_to_spd)) {
      spd_ok <- vapply(seq_len(nrow(Z)), function(i) {
        min(eigen(lc_to_spd(Z[i, ]), symmetric = TRUE,
                  only.values = TRUE)$values) > 0
      }, logical(1L))
      checks <- c(checks, positive_definite = all(spd_ok))
    }
    diagnostics <- c(diagnostics, oracle_metric_identity_error = identity_error)
  } else {
    Y <- as.matrix(data[, c("y1", "y2", "y3")])
    P <- as.matrix(data[, c("p1", "p2", "p3")])
    dots <- pmin(1, pmax(-1, rowSums(Y * oracle$mean)))
    distance2 <- acos(dots)^2
    identity_error <- max(abs(distance2 - oracle$sigma^2 * oracle$S))
    norm_error <- max(abs(rowSums(Y^2) - 1))
    simplex_error <- max(abs(rowSums(P) - 1))
    checks <- c(
      checks,
      positive_orthant = all(Y > 0),
      valid_compositions = all(P > 0),
      unit_sphere = norm_error <= tolerance,
      simplex_sum = simplex_error <= tolerance,
      maximum_radius_below_014 = oracle$maximum_possible_residual_radius < 0.14,
      oracle_metric_identity = identity_error <= 20 * tolerance
    )
    diagnostics <- c(
      diagnostics, maximum_sphere_norm_error = norm_error,
      maximum_simplex_sum_error = simplex_error,
      oracle_metric_identity_error = identity_error
    )
  }
  list(all_pass = all(checks), checks = checks, diagnostics = diagnostics)
}
