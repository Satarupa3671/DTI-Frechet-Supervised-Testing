# Check that the changed flat DGMs still have exactly specified conditional
# squared-loss regression in the UNCHANGED fixed feature libraries.
source("R/test12_methods.R")
source("R/test12_generators.R")
source("R/run_test12_sensitivity.R")
Sys.setenv(T12_MODE = "smoke")
cfg <- t12_configuration()
x <- seq(0, 1, length.out = 501L)
effects <- t12_effect_grid()
for (geometry in c("wasserstein", "spd")) {
  core <- t12_load_core(geometry, getwd(), cfg,
                        file.path(tempdir(), paste0("loss-representation-", geometry)))
  if (geometry == "wasserstein") {
    baseline <- t(vapply(x, core$base_quantile, numeric(core$M)))
    rho0 <- core$sigma_base(x)^2
    unit <- core$e3
    weights <- core$w_grid
    design <- core$design_features(x)
    sigma_star <- .215
  } else {
    baseline <- core$mu0_lc_matrix(x)
    rho0 <- core$sigma_group(x, 1L, "null")^2
    unit <- c(0, 0, 0, 1, 0, 0)
    weights <- rep(1, 6L)
    design <- core$lc_design(x)
    sigma_star <- .26
  }
  # Three fixed response candidates, including a non-target point, check the
  # full conditional loss rather than merely the fitted mean coefficients.
  candidates <- rbind(baseline[126L, ], baseline[251L, ],
                       baseline[376L, ] + .07 * unit)
  largest <- 0
  for (i in seq_len(nrow(effects))) {
    e <- effects[i, ]; mu <- baseline; rho <- rho0
    if (e$family == "risk") rho <- rho + e$delta * sigma_star^2
    if (e$family == "location") mu <- mu + e$lambda * sigma_star *
      matrix(unit, nrow(mu), ncol(mu), byrow = TRUE)
    for (j in seq_len(nrow(candidates))) {
      loss <- rowSums((mu - matrix(candidates[j, ], nrow(mu), ncol(mu),
                                    byrow = TRUE))^2 *
                        matrix(weights, nrow(mu), ncol(mu), byrow = TRUE)) + rho
      fit <- qr.fitted(qr(design), loss)
      largest <- max(largest, max(abs(loss - fit)))
    }
  }
  stopifnot(is.finite(largest), largest < 1e-9)
  message(geometry, " maximum complete-loss representation error: ",
           format(largest, digits = 5))
}
message("Sphere conditional laws are X-independent: every conditional loss is constant in X.")
