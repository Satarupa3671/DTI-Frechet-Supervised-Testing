# Reproduce matched SPD and compositional illustrations from completed results.
# No data generation, estimation, resimulation, or changes to rejection decisions.
# Usage: Rscript --vanilla make_supplement_object_interpretation.R BUNDLE OUTPUT
# BUNDLE contains publication/processed; OUTPUT is the manuscript asset folder.

# Resolve the shared table writer next to this script, including source() use.
.source_paths <- vapply(sys.frames(), function(fr)
  if (is.null(fr$ofile)) "" else fr$ofile, character(1))
.cli_paths <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
.script_path <- tail(c(.cli_paths, .source_paths[nzchar(.source_paths)]), 1L)
if (length(.script_path) != 1L) stop("Cannot locate this script's table writer.")
source(file.path(dirname(normalizePath(.script_path)),
  "write_simulation_evidence_tables.R"), local = TRUE)
rm(.source_paths, .cli_paths, .script_path)

make_supplement_object_displays <- function(bundle, output) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2.")
  input <- file.path(bundle, "publication", "processed")
  read_summary <- function(name) read.csv(file.path(input, name),
    stringsAsFactors = FALSE, check.names = FALSE)
  profiles <- read_summary("evidence_profiles.csv")
  full <- read_summary("full_operating_characteristics.csv")
  sensitivity <- read_summary("sensitivity_operating_characteristics.csv")
  dir.create(output, recursive = TRUE, showWarnings = FALSE)

  # Every rate/interval comes directly from a completed experiment. Validate
  # its denominator and finite results before placing it in a display.
  check_rates <- function(d, repetitions) {
    stopifnot(nrow(d) > 0L, all(d$replicate_count == repetitions),
      all(d$applicable_count == repetitions), all(d$missing_count == 0L),
      all(is.finite(d$rejection_probability)),
      all(abs(d$rejection_probability - d$reject_count / repetitions) < 1e-12),
      all(d$ci_lower >= 0), all(d$ci_upper <= 1),
      all(d$ci_lower <= d$rejection_probability),
      all(d$rejection_probability <= d$ci_upper))
    invisible(d)
  }
  save_plot <- function(p, stem, width, height) {
    ggplot2::ggsave(file.path(output, paste0(stem, ".pdf")), p,
      width = width, height = height, device = grDevices::cairo_pdf)
    ggplot2::ggsave(file.path(output, paste0(stem, ".png")), p,
      width = width, height = height, dpi = 220)
  }

  for (geometry in c("spd", "composition")) {
    tag <- if (geometry == "spd") "spd" else "comp"
    repetitions <- if (geometry == "spd") 1000L else 200L

    # Display 1: interpret all three proposed statistics on their OWN scales.
    # These are medians/IQRs, not confidence bands, effect sizes, or power.
    d <- profiles[profiles$geometry == geometry, , drop = FALSE]
    scenarios <- c("Mean-risk", "Radial", "Directional")
    methods <- c("Mean\u2013variance", "Radial", "Angular")
    stopifnot(setequal(unique(d$scenario), scenarios),
      setequal(unique(d$test), methods), all(is.finite(d$q25)),
      all(d$q25 > 0), all(d$q25 <= d$median), all(d$median <= d$q75))
    radial <- d[d$test == "Radial", , drop = FALSE]
    local <- d[d$test != "Radial", , drop = FALSE]
    stopifnot(nrow(radial) == 3L, all(is.na(radial$x)),
      !anyDuplicated(radial$scenario), !anyNA(local$x),
      !anyDuplicated(local[c("scenario", "test", "x")]))
    grid <- sort(unique(local$x))
    # Test 2 compares a marginal residual law. Its SINGLE ratio is repeated
    # for visual alignment; this is not a predictor-indexed residual test.
    radial <- do.call(rbind, lapply(seq_len(nrow(radial)), function(i) {
      z <- radial[rep(i, length(grid)), , drop = FALSE]
      z$x <- grid
      z
    }))
    d <- rbind(local, radial)
    d$panel <- factor(d$scenario, levels = scenarios, labels =
      c("Mean-risk change", "Radial-law change", "Directional change"))
    d$method <- factor(d$test, levels = methods,
      labels = c("Mean-variance", "Radial", "Angular"))
    d <- d[order(d$panel, d$method, d$x), ]
    colours <- c("Mean-variance" = "#0072B2", Radial = "#D55E00", Angular = "#7B3294")
    p <- ggplot2::ggplot(d, ggplot2::aes(x, median, colour = method,
      fill = method, linetype = method)) +
      ggplot2::geom_ribbon(ggplot2::aes(ymin = q25, ymax = q75),
        alpha = 0.14, colour = NA, show.legend = FALSE) +
      ggplot2::geom_hline(yintercept = 1, linetype = "dotted") +
      ggplot2::geom_line(linewidth = 0.8) +
      ggplot2::facet_wrap(~panel, nrow = 1) +
      ggplot2::scale_y_log10(breaks = c(0.01, 0.1, 1, 10, 100, 1000, 10000),
        labels = c("0.01", "0.1", "1", "10", "100", "1,000", "10,000")) +
      ggplot2::scale_x_continuous(breaks = c(0.25, 0.50, 0.75)) +
      ggplot2::scale_colour_manual(values = colours) +
      ggplot2::scale_fill_manual(values = colours) +
      ggplot2::scale_linetype_manual(values = c("solid", "longdash", "dotdash")) +
      ggplot2::labs(x = "Predictor x", y = "Statistic / reference quantile",
        colour = NULL, fill = NULL, linetype = NULL) +
      ggplot2::theme_bw(base_size = 12) +
      ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank(),
        strip.background = ggplot2::element_rect(fill = "grey95"))
    stem <- paste0("supplement_", tag, "_feature_progression")
    save_plot(p, stem, 9, 3.65)
    write.csv(d, file.path(output, paste0(stem, ".csv")), row.names = FALSE)

    # Display 2: shared axes for scientifically specified comparison questions.
    # Risk/radial rows use the sensitivity study at m=400; directional rows
    # use the separate full study with 1000 repetitions at EVERY size.
    s <- sensitivity[sensitivity$geometry == geometry &
      sensitivity$n_eval_per_group == 400 &
      sensitivity$family %in% c("risk", "radial_local", "radial_broad"), ]
    stopifnot(nrow(s) == 32L, !anyDuplicated(s[c("effect_label", "method")]))
    check_rates(s, repetitions)
    s$panel <- ifelse(s$family == "risk", "Mean-variance\nRisk parameter delta",
      "Radial\nPerturbation parameter eta")
    s$series <- ifelse(s$family == "risk", "Risk difference",
      ifelse(grepl("w0.2", s$effect_label, fixed = TRUE), "Width 0.20",
      ifelse(grepl("w0.4", s$effect_label, fixed = TRUE), "Width 0.40", "Width 0.50")))
    stopifnot(all(s$family != "radial_broad" | s$series == "Width 0.50"),
      setequal(unique(s$method), c("proposed_test1", "adjusted_dbrda",
        "proposed_test2", "residual_cvm")))
    s$procedure <- ifelse(grepl("^proposed", s$method), "Proposed", "Comparator")
    s$x <- s$effect_strength
    columns <- c("x", "rejection_probability", "ci_lower", "ci_upper", "panel",
      "series", "procedure", "replicate_count")
    a <- full[full$geometry == geometry & full$design == "balanced" &
      full$scenario == "Directional" & full$method %in%
      c("Angular", "RCIT (published HBE)", "Random-feature MMD"), ]
    stopifnot(nrow(a) == 15L, !anyDuplicated(a[c("method", "n_eval_per_group")]))
    check_rates(a, 1000L)
    a$panel <- "Angular\nObservations per group"
    a$series <- ifelse(a$method == "Angular", "Angular",
      ifelse(a$method == "RCIT (published HBE)", "RCIT", "MMD (marginal)"))
    a$procedure <- ifelse(a$method == "Angular", "Proposed", "Comparator")
    a$x <- a$n_eval_per_group
    plotted <- rbind(s[, columns], a[, columns])
    plotted$panel <- factor(plotted$panel, levels =
      c("Mean-variance\nRisk parameter delta", "Radial\nPerturbation parameter eta",
        "Angular\nObservations per group"))
    plotted$curve <- interaction(plotted$series, plotted$procedure)
    p <- ggplot2::ggplot(plotted, ggplot2::aes(x, rejection_probability,
      colour = series, linetype = procedure, shape = procedure, group = curve)) +
      ggplot2::geom_hline(yintercept = 0.05, linetype = "dotted", colour = "grey45") +
      ggplot2::geom_line(linewidth = 0.7) +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = ci_lower, ymax = ci_upper),
        width = 0.006, linewidth = 0.4) +
      ggplot2::geom_point(size = 2.2) +
      ggplot2::facet_wrap(~panel, nrow = 1, scales = "free_x") +
      ggplot2::scale_colour_manual(values = c("Risk difference" = "#0072B2",
        "Width 0.20" = "#E69F00", "Width 0.40" = "#D55E00", "Width 0.50" = "#8B4513",
        Angular = "#009E73", RCIT = "#CC79A7", "MMD (marginal)" = "#444444")) +
      ggplot2::scale_linetype_manual(values = c(Proposed = "solid", Comparator = "dashed")) +
      ggplot2::scale_shape_manual(values = c(Proposed = 16, Comparator = 1)) +
      ggplot2::coord_cartesian(ylim = c(0, 1.02)) +
      ggplot2::labs(x = NULL, y = "Rejection proportion", colour = NULL,
        linetype = NULL, shape = NULL) +
      ggplot2::theme_bw(base_size = 14) +
      ggplot2::theme(legend.position = "bottom", legend.box = "vertical",
        panel.grid.minor = ggplot2::element_blank(),
        strip.background = ggplot2::element_rect(fill = "grey95")) +
      ggplot2::guides(colour = ggplot2::guide_legend(nrow = 2),
        linetype = ggplot2::guide_legend(nrow = 1))
    stem <- paste0("supplement_", tag, "_risk_radial_directional_comparison")
    save_plot(p, stem, 10.5, 4.4)
    write.csv(plotted, file.path(output, paste0(stem, ".csv")), row.names = FALSE)

    # Preserve adjustment summaries, but replace the displayed table with
    # feature-specific median/IQR evidence. Rejection curves remain separate.
    selected <- c(methods, "Adjusted dbRDA", "RCIT (published HBE)",
      "Random-feature MMD", "Fr\u00e9chet ANOVA")
    t <- full[full$geometry == geometry & full$scenario == "Null" &
      full$n_eval_per_group == 300 & full$method %in% selected, ]
    stopifnot(nrow(t) == 14L, !anyDuplicated(t[c("method", "design")]))
    check_rates(t, 1000L)
    stem <- paste0("supplement_", tag, "_covariate_adjustment")
    write.csv(t, file.path(output, paste0(stem, ".csv")), row.names = FALSE)
    write_simulation_evidence_table(profiles, geometry, output)
    message("Produced matched profiles, competitor comparisons, and evidence table for ", geometry, ".")
  }
  invisible(NULL)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 2L) stop("Usage: Rscript script.R BUNDLE OUTPUT")
  make_supplement_object_displays(args[1], args[2])
}
