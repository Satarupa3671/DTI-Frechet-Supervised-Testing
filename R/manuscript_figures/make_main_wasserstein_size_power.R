# Main-only size/power display from the completed principal experiment.
# No simulation, fitting, competitor filtering by performance, or result edits.
# Keep the existing supplementary proposed/competitor figure unchanged.
# Usage: Rscript --vanilla make_main_wasserstein_size_power.R BUNDLE OUTPUT

make_main_wasserstein_size_power <- function(bundle, output) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2.")
  d <- read.csv(file.path(bundle, "publication", "processed",
    "full_operating_characteristics.csv"), check.names = FALSE)
  methods <- c("Mean\u2013variance", "Radial", "Angular")
  scenarios <- c("Null", "Mean-risk", "Radial", "Directional")
  d <- d[d$geometry == "wasserstein" & d$design == "balanced" &
    d$method %in% methods & d$scenario %in% scenarios, , drop = FALSE]
  stopifnot(nrow(d) == 60L, !anyDuplicated(d[c("scenario", "method",
    "n_eval_per_group")]), all(d$replicate_count == 1000L),
    all(d$applicable_count == 1000L), all(d$missing_count == 0L),
    setequal(unique(d$n_eval_per_group), c(50L, 100L, 200L, 300L, 400L)),
    all(abs(d$rejection_probability - d$reject_count / 1000) < 1e-12),
    all(d$ci_lower <= d$rejection_probability),
    all(d$ci_upper >= d$rejection_probability))
  d$panel <- factor(d$scenario, levels = scenarios, labels =
    c("Common conditional law", "Mean-risk change", "Radial-law change",
      "Directional change"))
  d$method <- factor(d$method, levels = methods, labels =
    c("Mean-variance", "Radial", "Angular"))
  d <- d[order(d$panel, d$method, d$n_eval_per_group), ]
  # Anchor each panel at zero. Use an enlarged null scale so size distortion
  # remains visible; all alternative panels share the 0--1 probability scale.
  bounds <- data.frame(panel = rep(levels(d$panel), each = 2L),
    n_eval_per_group = 50, y = c(0, .21, 0, 1, 0, 1, 0, 1))
  bounds$panel <- factor(bounds$panel, levels = levels(d$panel))
  p <- ggplot2::ggplot(d, ggplot2::aes(n_eval_per_group,
    rejection_probability, colour = method, shape = method, linetype = method)) +
    ggplot2::geom_blank(data = bounds,
      ggplot2::aes(n_eval_per_group, y), inherit.aes = FALSE) +
    ggplot2::geom_hline(yintercept = .05, linetype = "dotted", colour = "grey35") +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = ci_lower, ymax = ci_upper),
      width = 10, linewidth = .4, alpha = .75) +
    ggplot2::geom_line(linewidth = .7) + ggplot2::geom_point(size = 1.8) +
    ggplot2::facet_wrap(~panel, nrow = 1, scales = "free_y") +
    ggplot2::scale_x_continuous(breaks = c(50, 100, 200, 300, 400)) +
    ggplot2::scale_y_continuous(breaks = function(lim)
      if (lim[2] < .3) c(0, .05, .10, .15, .20) else c(0, .25, .50, .75, 1),
      expand = ggplot2::expansion(mult = c(.02, .03))) +
    ggplot2::scale_colour_manual(values = c("#0072B2", "#D55E00", "#009E73")) +
    ggplot2::scale_shape_manual(values = c(16, 17, 15)) +
    ggplot2::scale_linetype_manual(values = c("solid", "longdash", "dotdash")) +
    ggplot2::labs(x = "Evaluation observations per group", y = "Rejection proportion",
      colour = NULL, shape = NULL, linetype = NULL) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(legend.position = "bottom", panel.grid.minor =
      ggplot2::element_blank(), strip.text = ggplot2::element_text(size = 10),
      strip.background = ggplot2::element_rect(fill = "grey95"))
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  stem <- file.path(output, "main_wasserstein_proposed_size_power")
  ggplot2::ggsave(paste0(stem, ".pdf"), p, width = 9, height = 2.8,
    device = grDevices::cairo_pdf)
  ggplot2::ggsave(paste0(stem, ".png"), p, width = 9, height = 2.8, dpi = 240)
  write.csv(d, paste0(stem, ".csv"), row.names = FALSE)
  invisible(d)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 2L) stop("Usage: Rscript script.R BUNDLE OUTPUT")
  make_main_wasserstein_size_power(args[1], args[2])
}
