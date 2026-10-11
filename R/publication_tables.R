# Publication-oriented LaTeX views for normalized simulation results.
#
# This helper deliberately writes only .tex views.  The reporting pipeline's
# CSV files remain the complete, full-precision record of every result.

.pt_abort <- function(...) stop(sprintf(...), call. = FALSE)

.pt_require_columns <- function(x, required, label) {
  missing <- setdiff(required, names(x))
  if (length(missing)) {
    .pt_abort("%s is missing required column(s): %s", label,
              paste(missing, collapse = ", "))
  }
  invisible(TRUE)
}

.pt_atomic_write_lines <- function(lines, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(pattern = ".publication-table-", tmpdir = dirname(path),
                  fileext = ".tex")
  writeLines(lines, tmp, useBytes = TRUE)
  if (!file.rename(tmp, path)) {
    unlink(tmp)
    .pt_abort("Could not atomically write %s", path)
  }
  invisible(path)
}

# Escape data, captions, and headings without requiring a Unicode LaTeX engine.
# Known typographic characters used by the normalized report receive portable
# LaTeX representations; all source underscores remain visible and safe.
.pt_latex_escape <- function(x) {
  x <- ifelse(is.na(x), "", as.character(x))
  one <- function(s) {
    chars <- strsplit(s, "", fixed = TRUE)[[1L]]
    paste(vapply(chars, function(ch) switch(ch,
      "\\" = "\\textbackslash{}", "#" = "\\#", "$" = "\\$",
      "%" = "\\%", "&" = "\\&", "_" = "\\_", "{" = "\\{",
      "}" = "\\}", "~" = "\\textasciitilde{}",
      "^" = "\\textasciicircum{}", "é" = "\\'{e}",
      "É" = "\\'{E}", "–" = "--", "—" = "---", "−" = "-",
      ch), character(1L)), collapse = "")
  }
  vapply(x, one, character(1L), USE.NAMES = FALSE)
}

.pt_title_case <- function(x) {
  x <- as.character(x)
  y <- gsub("_", " ", x, fixed = TRUE)
  y <- gsub("/", " / ", y, fixed = TRUE)
  y <- gsub("[[:space:]]+", " ", y)
  trimws(y)
}

.pt_geometry_name <- function(x) {
  z <- tolower(as.character(x))
  out <- as.character(x)
  out[z == "wasserstein"] <- "Wasserstein"
  out[z == "spd"] <- "SPD (log-Cholesky)"
  out[z == "composition"] <- "Composition"
  out
}

.pt_integer <- function(x) {
  ifelse(is.na(x), "", format(round(as.numeric(x)), scientific = FALSE,
                               trim = TRUE, big.mark = ","))
}

.pt_decimal <- function(x, digits = 3L) {
  x <- as.numeric(x)
  ifelse(is.na(x), "", formatC(x, digits = digits, format = "f"))
}

.pt_strength <- function(x) {
  x <- as.numeric(x)
  ifelse(is.na(x), "", formatC(x, digits = 3L, format = "fg", flag = "#"))
}

.pt_ci <- function(lower, upper) {
  ifelse(is.na(lower) | is.na(upper), "",
         sprintf("[%.3f, %.3f]", as.numeric(lower), as.numeric(upper)))
}

.pt_text_spec <- function(width) {
  sprintf(">{\\raggedright\\arraybackslash}p{%s}", width)
}

.pt_number_spec <- function(width) {
  sprintf(">{\\raggedleft\\arraybackslash}p{%s}", width)
}

.pt_table_body <- function(x) {
  if (!nrow(x)) return("\\multicolumn{1}{l}{No rows available.} \\\\")
  escaped <- lapply(x, .pt_latex_escape)
  apply(as.data.frame(escaped, stringsAsFactors = FALSE), 1L,
        function(z) paste0(paste(z, collapse = " & "), " \\\\"))
}

.pt_longtable <- function(x, headers, specs, caption, label, note = NULL) {
  if (ncol(x) != length(headers) || length(headers) != length(specs)) {
    .pt_abort("Longtable column metadata do not match the displayed data.")
  }
  header <- paste(.pt_latex_escape(headers), collapse = " & ")
  spec <- paste0("@{}", paste(specs, collapse = ""), "@{}")
  note_lines <- if (is.null(note) || !nzchar(note)) character() else c(
    "\\midrule",
    sprintf("\\multicolumn{%d}{@{}p{0.96\\linewidth}@{}}{\\footnotesize %s} \\\\",
            ncol(x), .pt_latex_escape(note)))
  c(
    "\\begingroup", "\\small", "\\renewcommand{\\arraystretch}{1.08}",
    "\\setlength{\\tabcolsep}{1pt}",
    sprintf("\\begin{longtable}{%s}", spec),
    sprintf("\\caption{%s}\\label{%s}\\\\", .pt_latex_escape(caption), label),
    "\\toprule", header, "\\\\", "\\midrule", "\\endfirsthead",
    sprintf("\\multicolumn{%d}{c}{\\tablename~\\thetable{} continued} \\\\", ncol(x)),
    "\\toprule", header, "\\\\", "\\midrule", "\\endhead",
    "\\midrule", sprintf("\\multicolumn{%d}{r}{Continued on next page} \\\\", ncol(x)),
    "\\endfoot", "\\bottomrule", "\\endlastfoot",
    .pt_table_body(x), note_lines, "\\end{longtable}", "\\endgroup"
  )
}

.pt_float_table <- function(x, headers, specs, caption, label, note = NULL) {
  if (ncol(x) != length(headers) || length(headers) != length(specs)) {
    .pt_abort("Table column metadata do not match the displayed data.")
  }
  spec <- paste0("@{}", paste(specs, collapse = ""), "@{}")
  note_lines <- if (is.null(note) || !nzchar(note)) character() else c(
    "\\midrule",
    sprintf("\\multicolumn{%d}{@{}p{0.96\\linewidth}@{}}{\\footnotesize %s} \\\\",
            ncol(x), .pt_latex_escape(note)))
  c(
    "\\begin{table}[t]", "\\centering", "\\small",
    "\\renewcommand{\\arraystretch}{1.08}", "\\setlength{\\tabcolsep}{1pt}",
    sprintf("\\caption{%s}", .pt_latex_escape(caption)),
    sprintf("\\label{%s}", label), sprintf("\\begin{tabular}{%s}", spec),
    "\\toprule", paste(.pt_latex_escape(headers), collapse = " & "), "\\\\",
    "\\midrule", .pt_table_body(x), note_lines, "\\bottomrule",
    "\\end{tabular}", "\\end{table}"
  )
}

.pt_truth_note <- paste(
  "Truth is method-specific. Null and alternative refer to the displayed",
  "method's own estimand; different estimand marks a contextual comparison,",
  "and null not established marks a comparison without a justified null in",
  "that reported cell. R is the applicable Monte Carlo denominator;",
  "95% CI denotes the pointwise Wilson interval."
)

.pt_main_wasserstein <- function(full) {
  .pt_require_columns(full, c("geometry", "design", "scenario", "method",
                              "truth_status", "n_eval_per_group", "replicate_count",
                              "applicable_count", "rejection_probability", "mcse",
                              "ci_lower", "ci_upper"), "full_operating")
  x <- full[full$geometry == "wasserstein" & full$design == "balanced", , drop = FALSE]
  keep <- (x$scenario == "Null") |
    (x$scenario == "Mean-risk" & x$method %in%
       c("Mean–variance", "Fréchet ANOVA", "Adjusted dbRDA")) |
    (x$scenario == "Radial" & x$method %in%
       c("Radial", "Same-score CvM", "RCIT (published HBE)", "Random-feature MMD")) |
    (x$scenario == "Directional" & x$method %in%
       c("Angular", "RCIT (published HBE)", "Random-feature MMD"))
  x <- x[keep, , drop = FALSE]
  if (!nrow(x)) .pt_abort("No rows are available for the main Wasserstein table.")
  x <- x[x$n_eval_per_group == max(x$n_eval_per_group, na.rm = TRUE), , drop = FALSE]
  ord <- order(match(x$scenario, c("Null", "Mean-risk", "Radial", "Directional")), x$method)
  x <- x[ord, , drop = FALSE]
  r <- ifelse(is.na(x$applicable_count), x$replicate_count, x$applicable_count)
  data.frame(
    Scenario = x$scenario, Method = x$method, Truth = .pt_title_case(x$truth_status),
    R = .pt_integer(r), Rate = .pt_decimal(x$rejection_probability),
    MCSE = .pt_decimal(x$mcse), `95% CI` = .pt_ci(x$ci_lower, x$ci_upper),
    check.names = FALSE, stringsAsFactors = FALSE
  )
}

.pt_full_view <- function(x) {
  r <- ifelse(is.na(x$applicable_count), x$replicate_count, x$applicable_count)
  data.frame(
    Scenario = x$scenario, Method = x$method, Truth = .pt_title_case(x$truth_status),
    n = .pt_integer(x$n_eval_per_group), R = .pt_integer(r),
    Rate = .pt_decimal(x$rejection_probability), MCSE = .pt_decimal(x$mcse),
    `95% CI` = .pt_ci(x$ci_lower, x$ci_upper), check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

.pt_effect_series <- function(family, effect_label) {
  family <- as.character(family)
  label <- as.character(effect_label)
  width <- ifelse(grepl("_w[0-9.]+_", label),
                  sub(".*_w([0-9.]+)_.*", "\\1", label), "")
  out <- .pt_title_case(family)
  out[nzchar(width)] <- paste0(out[nzchar(width)], " (width ", width[nzchar(width)], ")")
  out
}

.pt_sensitivity_view <- function(x) {
  .pt_require_columns(x, c("family", "effect_label", "effect_strength", "method_display",
                           "population_label", "n_eval_per_group", "replicate_count",
                           "applicable_count", "rejection_probability", "ci_lower", "ci_upper"),
                      "sensitivity_operating")
  r <- ifelse(is.na(x$applicable_count), x$replicate_count, x$applicable_count)
  data.frame(
    Series = .pt_effect_series(x$family, x$effect_label),
    Strength = .pt_strength(x$effect_strength), Method = x$method_display,
    Truth = .pt_title_case(x$population_label), n = .pt_integer(x$n_eval_per_group),
    R = .pt_integer(r), Rate = .pt_decimal(x$rejection_probability),
    `95% CI` = .pt_ci(x$ci_lower, x$ci_upper), check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

.pt_classification_view <- function(x) {
  .pt_require_columns(x, c("geometry", "scenario", "classifier", "n_train_per_group",
                           "n_test_per_group", "replicate_count", "mean_error", "mcse"),
                      "classification")
  data.frame(
    Geometry = .pt_geometry_name(x$geometry), Scenario = x$scenario,
    Feature = x$classifier, `n train` = .pt_integer(x$n_train_per_group),
    `n test` = .pt_integer(x$n_test_per_group), R = .pt_integer(x$replicate_count),
    Error = .pt_decimal(x$mean_error), MCSE = .pt_decimal(x$mcse),
    check.names = FALSE, stringsAsFactors = FALSE
  )
}

.pt_confounding_view <- function(x) {
  .pt_require_columns(x, c("geometry", "scenario", "method", "truth_status",
                           "replicate_count", "applicable_count", "rejection_probability",
                           "mcse", "ci_lower", "ci_upper"), "confounding")
  r <- ifelse(is.na(x$applicable_count), x$replicate_count, x$applicable_count)
  data.frame(
    Geometry = .pt_geometry_name(x$geometry), Scenario = x$scenario, Method = x$method,
    Truth = .pt_title_case(x$truth_status), R = .pt_integer(r),
    Rate = .pt_decimal(x$rejection_probability), MCSE = .pt_decimal(x$mcse),
    `95% CI` = .pt_ci(x$ci_lower, x$ci_upper), check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

.pt_profile_view <- function(x) {
  .pt_require_columns(x, c("geometry", "scenario", "x", "test", "scope",
                           "q25", "median", "q75"), "profiles")
  predictor <- ifelse(is.na(x$x), "global", .pt_decimal(x$x, 2L))
  data.frame(
    Geometry = .pt_geometry_name(x$geometry), Scenario = x$scenario,
    `Predictor x` = predictor, Test = x$test, Scope = x$scope,
    Q25 = .pt_decimal(x$q25), Median = .pt_decimal(x$median),
    Q75 = .pt_decimal(x$q75), check.names = FALSE, stringsAsFactors = FALSE
  )
}

.pt_runtime_view <- function(x) {
  .pt_require_columns(x, c("method_display", "n_eval_per_group", "replicate_count",
                           "mean_seconds", "mcse_mean_seconds", "median_seconds",
                           "q25_seconds", "q75_seconds"), "runtime")
  data.frame(
    Method = x$method_display, n = .pt_integer(x$n_eval_per_group),
    Records = .pt_integer(x$replicate_count), Mean = .pt_decimal(x$mean_seconds),
    MCSE = .pt_decimal(x$mcse_mean_seconds, 4L),
    Median = .pt_decimal(x$median_seconds), Q1 = .pt_decimal(x$q25_seconds),
    Q3 = .pt_decimal(x$q75_seconds), check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

#' Write readable LaTeX views of normalized simulation results.
#'
#' @param result The normalized result list constructed by report_simulations.R.
#' @param output_dir The publication output root containing (or receiving) a
#'   `tables` subdirectory.
#' @return Invisibly, the paths of the generated TeX files.
#'
#' The helper never writes CSV files and performs no statistical calculation.
#' Displayed rates, MCSEs, and Wilson intervals are rounded only in TeX; the
#' full-precision CSVs written by report_simulations.R remain authoritative.
write_publication_table_views <- function(result, output_dir) {
  required <- c("full_operating", "sensitivity_operating", "classification",
                "confounding", "profiles")
  missing <- setdiff(required, names(result))
  if (length(missing)) .pt_abort("Normalized result list is missing: %s", paste(missing, collapse = ", "))
  table_dir <- file.path(output_dir, "tables")
  dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
  paths <- character()

  main <- .pt_main_wasserstein(result$full_operating)
  main_lines <- .pt_float_table(
    main, names(main),
    c(.pt_text_spec("0.70in"), .pt_text_spec("1.10in"), .pt_text_spec("1.20in"),
      .pt_number_spec("0.42in"), .pt_number_spec("0.48in"),
      .pt_number_spec("0.50in"), .pt_number_spec("0.95in")),
    "Wasserstein full-study operating characteristics at 400 evaluation observations per group.",
    "tab:sim-wasserstein-main", .pt_truth_note)
  p <- file.path(table_dir, "main_wasserstein_compact_comparison.tex")
  .pt_atomic_write_lines(main_lines, p); paths <- c(paths, p)

  full <- result$full_operating
  .pt_require_columns(full, c("geometry", "design", "scenario", "method", "truth_status",
                              "n_eval_per_group", "replicate_count", "applicable_count",
                              "rejection_probability", "mcse", "ci_lower", "ci_upper"),
                      "full_operating")
  full$geometry[is.na(full$geometry)] <- "unspecified"
  full$design[is.na(full$design)] <- "unspecified"
  group_key <- interaction(full$geometry, full$design, drop = TRUE, lex.order = TRUE)
  full_parts <- split(full, group_key, drop = TRUE)
  full_lines <- character()
  for (i in seq_along(full_parts)) {
    d <- full_parts[[i]]
    d <- d[order(match(d$scenario, c("Null", "Mean-risk", "Radial", "Directional")),
                 d$method, d$n_eval_per_group), , drop = FALSE]
    geometry <- unique(d$geometry); design <- unique(d$design)
    label <- sprintf("tab:sim-full-%s-%s", gsub("[^a-z0-9]+", "-", tolower(geometry)),
                     gsub("[^a-z0-9]+", "-", tolower(design)))
    caption <- sprintf("Full-study operating characteristics for %s responses under the %s predictor design.",
                       .pt_geometry_name(geometry), .pt_title_case(design))
    block <- .pt_longtable(
      .pt_full_view(d), c("Scenario", "Method", "Truth", "n", "R", "Rate", "MCSE", "95% CI"),
      c(.pt_text_spec("0.70in"), .pt_text_spec("1.10in"), .pt_text_spec("1.20in"),
        .pt_number_spec("0.38in"), .pt_number_spec("0.45in"),
        .pt_number_spec("0.48in"), .pt_number_spec("0.50in"),
        .pt_number_spec("0.95in")), caption, label, .pt_truth_note)
    full_lines <- c(full_lines, if (length(full_lines)) "\\clearpage" else character(), block)
  }
  p <- file.path(table_dir, "supplement_full_operating_characteristics.tex")
  .pt_atomic_write_lines(full_lines, p); paths <- c(paths, p)

  sens <- result$sensitivity_operating
  .pt_require_columns(sens, c("study_id", "geometry", "target", "test"),
                      "sensitivity_operating")
  sens_key <- interaction(sens$geometry, sens$target, drop = TRUE, lex.order = TRUE)
  sens_parts <- split(sens, sens_key, drop = TRUE)
  sens_lines <- character()
  for (i in seq_along(sens_parts)) {
    d <- sens_parts[[i]]
    d <- d[order(d$family, d$effect_label, d$method_display, d$n_eval_per_group), , drop = FALSE]
    geometry <- unique(d$geometry); target <- unique(d$target)
    test <- paste(unique(d$test), collapse = ", ")
    label <- sprintf("tab:sim-sensitivity-%s-%s",
                     gsub("[^a-z0-9]+", "-", tolower(geometry)),
                     gsub("[^a-z0-9]+", "-", tolower(target)))
    caption <- sprintf("%s sensitivity for %s responses. All prespecified strengths and widths are retained.",
                       test, .pt_geometry_name(geometry))
    note <- paste(
      "Truth labels are population labels for each displayed method.",
      "Different estimand identifies a contextual comparator rather than the",
      "proposed intrinsic target. R is the applicable denominator for the",
      "displayed geometry and is never pooled across cells;",
      "95% CI denotes the pointwise Wilson interval."
    )
    block <- .pt_longtable(
      .pt_sensitivity_view(d),
      c("Series", "Strength", "Method", "Truth", "n", "R", "Rate", "95% CI"),
      c(.pt_text_spec("0.95in"), .pt_number_spec("0.55in"),
        .pt_text_spec("1.10in"), .pt_text_spec("1.20in"),
        .pt_number_spec("0.38in"), .pt_number_spec("0.45in"),
        .pt_number_spec("0.48in"), .pt_number_spec("0.95in")),
      caption, label, note)
    sens_lines <- c(sens_lines, if (length(sens_lines)) "\\clearpage" else character(), block)
  }
  p <- file.path(table_dir, "supplement_t12_sensitivity.tex")
  .pt_atomic_write_lines(sens_lines, p); paths <- c(paths, p)

  classification <- result$classification
  classification <- classification[order(classification$geometry, classification$scenario,
                                           classification$classifier), , drop = FALSE]
  p <- file.path(table_dir, "supplement_classification.tex")
  .pt_atomic_write_lines(.pt_longtable(
    .pt_classification_view(classification),
    c("Geometry", "Scenario", "Feature", "n train", "n test", "R", "Error", "MCSE"),
    c(.pt_text_spec("0.92in"), .pt_text_spec("0.72in"), .pt_text_spec("1.10in"),
      .pt_number_spec("0.48in"), .pt_number_spec("0.48in"),
      .pt_number_spec("0.42in"), .pt_number_spec("0.55in"),
      .pt_number_spec("0.55in")),
    "Ancillary held-out classification errors by response geometry and feature set.",
    "tab:sim-classification",
    "Error is the mean held-out classification error; MCSE is sd(error)/sqrt(R). These are ancillary diagnostics, not inferential tests."), p)
  paths <- c(paths, p)

  confounding <- result$confounding
  confounding <- confounding[order(confounding$geometry, confounding$scenario,
                                   confounding$method), , drop = FALSE]
  p <- file.path(table_dir, "supplement_confounding.tex")
  .pt_atomic_write_lines(.pt_longtable(
    .pt_confounding_view(confounding),
    c("Geometry", "Scenario", "Method", "Truth", "R", "Rate", "MCSE", "95% CI"),
    c(.pt_text_spec("0.84in"), .pt_text_spec("0.72in"), .pt_text_spec("1.10in"),
      .pt_text_spec("1.20in"), .pt_number_spec("0.42in"),
      .pt_number_spec("0.45in"), .pt_number_spec("0.45in"),
      .pt_number_spec("0.88in")),
    "Imbalanced-predictor confounding audit with method-specific truth status.",
    "tab:sim-confounding", .pt_truth_note), p)
  paths <- c(paths, p)

  profiles <- result$profiles
  profiles <- profiles[order(profiles$geometry, profiles$test, profiles$scenario,
                             is.na(profiles$x), profiles$x), , drop = FALSE]
  p <- file.path(table_dir, "supplement_evidence_profiles.tex")
  .pt_atomic_write_lines(.pt_longtable(
    .pt_profile_view(profiles),
    c("Geometry", "Scenario", "Predictor x", "Test", "Scope", "Q25", "Median", "Q75"),
    c(.pt_text_spec("0.92in"), .pt_text_spec("0.72in"), .pt_number_spec("0.58in"),
      .pt_text_spec("0.85in"), .pt_text_spec("1.40in"),
      .pt_number_spec("0.52in"), .pt_number_spec("0.52in"),
      .pt_number_spec("0.52in")),
    "Evidence-profile summaries for all response geometries and proposed tests.",
    "tab:sim-evidence-profiles",
    "Q25--Q75 is an interquartile range across replicates, not a confidence interval. Global radial profiles are displayed once per scenario."), p)
  paths <- c(paths, p)

  runtime_input <- character()
  if ("runtime" %in% names(result) && nrow(result$runtime)) {
    runtime <- result$runtime
    .pt_require_columns(runtime, c("study_id", "geometry", "target"), "runtime")
    runtime_key <- interaction(runtime$geometry, runtime$target, drop = TRUE,
                               lex.order = TRUE)
    runtime_parts <- split(runtime, runtime_key, drop = TRUE)
    runtime_lines <- character()
    for (i in seq_along(runtime_parts)) {
      d <- runtime_parts[[i]]
      d <- d[order(d$method_display, d$n_eval_per_group), , drop = FALSE]
      geometry <- unique(d$geometry); target <- unique(d$target)
      target_name <- if (identical(target, "test1")) {
        "Test 1 mean--variance"
      } else if (identical(target, "test2")) {
        "Test 2 radial"
      } else {
        .pt_title_case(target)
      }
      label <- sprintf("tab:sim-runtime-%s-%s",
                       gsub("[^a-z0-9]+", "-", tolower(geometry)),
                       gsub("[^a-z0-9]+", "-", tolower(target)))
      caption <- sprintf("Descriptive recorded runtimes for %s responses, %s.",
                         .pt_geometry_name(geometry), target_name)
      note <- paste(
        "Times are in seconds and summarize the recorded method-specific scope.",
        "For Test 2, the proposed radial time includes nuisance fitting and",
        "reference evaluation, whereas same-score CvM begins from fitted scores.",
        "Record counts aggregate the prespecified effect cells at each n; these",
        "scope-specific summaries do not support a standalone speed claim."
      )
      block <- .pt_longtable(
        .pt_runtime_view(d),
        c("Method", "n", "Records", "Mean", "MCSE", "Median", "Q1", "Q3"),
        c(.pt_text_spec("1.15in"), .pt_number_spec("0.38in"),
          .pt_number_spec("0.55in"), .pt_number_spec("0.52in"),
          .pt_number_spec("0.55in"), .pt_number_spec("0.52in"),
          .pt_number_spec("0.52in"), .pt_number_spec("0.52in")),
        caption, label, note)
      runtime_lines <- c(runtime_lines,
                         if (length(runtime_lines)) "\\clearpage" else character(),
                         block)
    }
    p <- file.path(table_dir, "supplement_sensitivity_runtime.tex")
    .pt_atomic_write_lines(runtime_lines, p); paths <- c(paths, p)
    runtime_input <- c("\\clearpage", "\\input{supplement_sensitivity_runtime.tex}")
  }

  wrapper <- c(
    "\\documentclass[10pt]{article}",
    "\\usepackage{booktabs}", "\\usepackage{longtable}",
    "\\usepackage{array}", "\\usepackage{graphicx}",
    "\\setlength{\\textwidth}{6.5in}",
    "\\setlength{\\oddsidemargin}{0in}",
    "\\setlength{\\evensidemargin}{0in}",
    "\\setlength{\\LTleft}{0pt}", "\\setlength{\\LTright}{0pt}",
    "\\begin{document}",
    "\\input{main_wasserstein_compact_comparison.tex}", "\\clearpage",
    "\\input{supplement_full_operating_characteristics.tex}", "\\clearpage",
    "\\input{supplement_t12_sensitivity.tex}", "\\clearpage",
    "\\input{supplement_classification.tex}", "\\clearpage",
    "\\input{supplement_confounding.tex}", "\\clearpage",
    "\\input{supplement_evidence_profiles.tex}", runtime_input,
    "\\end{document}"
  )
  p <- file.path(table_dir, "publication_tables_standalone.tex")
  .pt_atomic_write_lines(wrapper, p); paths <- c(paths, p)
  invisible(paths)
}

