# Rebuild the two interpretation displays from completed simulation summaries.
# This script does not simulate data, refit a method, or change any result.
# Usage: Rscript --vanilla make_main_wasserstein_interpretation.R BUNDLE OUTPUT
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

make_wasserstein_interpretation_displays <- function(bundle, output) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2.")
  input <- file.path(bundle, "publication", "processed")
  profiles <- read.csv(file.path(input, "evidence_profiles.csv"),
                       stringsAsFactors = FALSE, check.names = FALSE)
  rates <- read.csv(file.path(input, "full_operating_characteristics.csv"),
                    stringsAsFactors = FALSE, check.names = FALSE)
  dir.create(output, recursive = TRUE, showWarnings = FALSE)

  # Supplementary profile: interpret the statistics, not competitor power.
  # Each statistic is divided by its own reference quantile. The log scale
  # makes ratios below one visible alongside large mean-variance ratios.
  scenarios <- c("Mean-risk", "Radial", "Directional")
  methods <- c("Mean\u2013variance", "Radial", "Angular")
  p <- profiles[profiles$geometry == "wasserstein", , drop = FALSE]
  stopifnot(setequal(unique(p$scenario), scenarios),
            setequal(unique(p$test), methods),
            all(is.finite(p$q25)), all(p$q25 > 0),
            all(p$q25 <= p$median), all(p$median <= p$q75))
  radial <- p[p$test == "Radial", , drop = FALSE]
  local <- p[p$test != "Radial", , drop = FALSE]
  stopifnot(nrow(radial) == 3L, all(is.na(radial$x)),
            !anyNA(local$x), !anyDuplicated(radial$scenario),
            !anyDuplicated(local[c("scenario", "test", "x")]))
  grid <- sort(unique(local$x))
  # Test 2 is marginal. Repeating its ONE ratio across x is a display device,
  # not a predictor-indexed residual test or a set of pointwise decisions.
  radial <- do.call(rbind, lapply(seq_len(nrow(radial)), function(i) {
    z <- radial[rep(i, length(grid)), , drop = FALSE]
    z$x <- grid
    z
  }))
  plotted <- rbind(local, radial)
  plotted$panel <- factor(plotted$scenario, levels = scenarios,
                         labels = c("Mean-risk change", "Radial-law change",
                                    "Directional change"))
  plotted$method <- factor(plotted$test, levels = methods,
                          labels = c("Mean-variance", "Radial", "Angular"))
  plotted <- plotted[order(plotted$panel, plotted$method, plotted$x), ]
  colours <- c("Mean-variance" = "#0072B2", "Radial" = "#D55E00",
               "Angular" = "#7B3294")
  figure <- ggplot2::ggplot(plotted, ggplot2::aes(
    x = x, y = median, colour = method, fill = method, linetype = method)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = q25, ymax = q75),
                        alpha = 0.14, colour = NA, show.legend = FALSE) +
    ggplot2::geom_hline(yintercept = 1, linetype = "dotted", colour = "black") +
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
  ggplot2::ggsave(file.path(output, "main_wasserstein_feature_progression.pdf"),
                 figure, width = 9, height = 3.65, device = grDevices::cairo_pdf)
  ggplot2::ggsave(file.path(output, "main_wasserstein_feature_progression.png"),
                 figure, width = 9, height = 3.65, dpi = 220)
  write.csv(plotted, file.path(output, "main_wasserstein_feature_progression.csv"),
            row.names = FALSE)

  # Preserve the earlier adjustment CSV as a numerical archive. Table 2 now
  # has a distinct role: feature-specific median/IQR evidence, not rates.
  selected <- c(methods, "Adjusted dbRDA", "RCIT (published HBE)",
                "Random-feature MMD", "Fr\u00e9chet ANOVA")
  null_rows <- rates[rates$geometry == "wasserstein" & rates$scenario == "Null" &
                     rates$n_eval_per_group == 300 & rates$method %in% selected, ]
  # Accommodate the literal completed-output scenario spelling without
  # guessing or changing the selected scientific scenario.
  if (nrow(null_rows) == 0L) {
    stop("No Null rows: inspect the completed-output scenario labels.")
  }
  stopifnot(nrow(null_rows) == 14L,
    !anyDuplicated(null_rows[c("method", "design")]),
    all(null_rows$replicate_count == 1000L),
    all(null_rows$applicable_count == 1000L), all(null_rows$missing_count == 0L))
  write.csv(null_rows, file.path(output, "main_wasserstein_covariate_adjustment.csv"),
            row.names = FALSE)
  table_data <- write_simulation_evidence_table(profiles, "wasserstein", output)
  invisible(list(figure_data = plotted, table_data = table_data))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 2L) stop("Usage: Rscript script.R BUNDLE OUTPUT")
  make_wasserstein_interpretation_displays(args[1], args[2])
}
