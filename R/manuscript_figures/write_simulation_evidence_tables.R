# Summarise the interpretability of the three proposed tests, not rejection
# frequencies. Read the completed profile experiment; never refit or simulate.
# The median and IQR describe statistic / its OWN 95% reference quantile.
# Tests 1 and 3 are evaluated at x=0.50; Test 2 has ONE marginal-law statistic.
# Usage: Rscript --vanilla write_simulation_evidence_tables.R BUNDLE OUTPUT

write_simulation_evidence_table <- function(profiles, geometry, output) {
  stopifnot(geometry %in% c("wasserstein", "spd", "composition"))
  scenarios <- c("Mean-risk", "Radial", "Directional")
  methods <- c("Mean\u2013variance", "Radial", "Angular")
  point <- !is.na(profiles$x) & abs(profiles$x - 0.50) < 1e-8
  selected <- profiles[profiles$geometry == geometry &
    ((profiles$test == "Radial" & is.na(profiles$x)) |
     (profiles$test != "Radial" & point)), , drop = FALSE]
  stopifnot(nrow(selected) == 9L,
    !anyDuplicated(selected[c("scenario", "test")]),
    setequal(unique(selected$scenario), scenarios),
    setequal(unique(selected$test), methods),
    all(is.finite(selected$q25)), all(selected$q25 > 0),
    all(selected$q25 <= selected$median),
    all(selected$median <= selected$q75))
  # Full experiment settings are stated in the run manifests and manuscript.
  # Profile summaries for the two flat objects omit these metadata columns.
  if (geometry == "composition") stopifnot(
    all(selected$n_eval_per_group == 300L),
    all(selected$n_train_per_group == 9192L))
  name <- switch(geometry, wasserstein = "Wasserstein", spd = "SPD",
    composition = "Compositional")
  tag <- switch(geometry, wasserstein = "wass", spd = "spd", composition = "comp")
  stem <- switch(geometry,
    wasserstein = "main_wasserstein_covariate_adjustment",
    spd = "supplement_spd_covariate_adjustment",
    composition = "supplement_comp_covariate_adjustment")
  rows <- character()
  for (i in seq_along(scenarios)) {
    d <- selected[selected$scenario == scenarios[i], ]
    d <- d[match(methods, d$test), ]
    medians <- sprintf("%.2f", d$median)
    # Bold identifies the intended feature, not the largest cross-test ratio.
    medians[i] <- paste0("\\textbf{", medians[i], "}")
    label <- c("Mean--risk change", "Radial-law change", "Directional change")[i]
    intervals <- sprintf("[%.2f, %.2f]", d$q25, d$q75)
    # The main-paper Wasserstein table puts each median and its IQR on one
    # line. Keep the two supplementary tables' established layout unchanged.
    if (geometry == "wasserstein") {
      rows <- c(rows, paste0(label, " & ",
        paste(paste(medians, intervals), collapse = " & "), "\\\\"),
        if (i < 3L) "\\addlinespace" else character())
    } else {
      rows <- c(rows,
        paste0(label, " & ", paste(medians, collapse = " & "), "\\\\"),
        paste0(" & ", paste(intervals, collapse = " & "), "\\\\"),
        if (i < 3L) "\\addlinespace" else character())
    }
  }
  scope <- if (geometry == "composition") paste0(
    " These are working-model numerical results; spherical angular inference",
    " remains outside the CAT(0) theorem.") else ""
  caption <- if (geometry == "wasserstein") paste0(
    "Wasserstein median statistic-to-95\\% reference-quantile ratios",
    " [interquartile ranges] over 100 independent repetitions at $m=300$",
    " per group. Mean--variance and angular ratios are pointwise at $x=0.50$;",
    " radial uses its marginal-law reference, with $N=9192$ independent",
    " training observations per group. Bold marks the test designed for each",
    " change. Ratios are not comparable effect sizes or estimates of power;",
    " brackets are not confidence intervals.") else paste0(name,
    " evidence ratios at $m=300$ per group: medians and interquartile ranges",
    " over 100 independent repetitions. Mean--variance and angular statistics",
    " use pointwise 95\\% reference quantiles at $x=0.50$; the single radial",
    " statistic uses its marginal-law reference, with $N=9192$ independent",
    " training observations per group.",
    " Bold marks the test designed for each change. Ratios are not comparable",
    " effect sizes or estimates of power; brackets are not confidence intervals.", scope)
  lines <- c(
    "% The input path and legacy label are preserved; this table now reports evidence, not rejection proportions.",
    "\\begin{table}[!htb]", "\\centering",
    "\\renewcommand{\\baselinestretch}{1.1}\\selectfont", "\\footnotesize",
    paste0("\\caption{", caption, "}"),
    paste0("\\label{tab:", tag, "-evidence-selectivity}"),
    paste0("\\label{tab:", tag, "-covariate-adjustment}"),
    "\\setlength{\\tabcolsep}{4pt}", "\\begin{tabular}{@{}lccc@{}}",
    "\\toprule", "Scenario & Mean--variance & Radial & Angular\\\\",
    "\\midrule", rows, "\\bottomrule", "\\end{tabular}", "\\end{table}")
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  writeLines(lines, file.path(output, paste0(stem, ".tex")))
  # Keep the earlier adjustment CSVs untouched; this new sidecar gives the
  # exact profile values underlying the replacement table.
  write.csv(selected, file.path(output, paste0(tag, "_evidence_selectivity.csv")),
    row.names = FALSE)
  invisible(selected)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 2L) stop("Usage: Rscript script.R BUNDLE OUTPUT")
  profiles <- read.csv(file.path(args[1], "publication", "processed",
    "evidence_profiles.csv"), stringsAsFactors = FALSE, check.names = FALSE)
  for (geometry in c("wasserstein", "spd", "composition"))
    write_simulation_evidence_table(profiles, geometry, args[2])
}
