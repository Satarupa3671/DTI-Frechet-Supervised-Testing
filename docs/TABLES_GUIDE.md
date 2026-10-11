# Publication table views

The publication pipeline preserves every normalized result at full precision in
`publication/processed/*.csv` and the complete table extracts in
`publication/tables/*.csv`. The LaTeX files in `publication/tables/` are
typeset views of those records: numerical values are rounded for display only,
and no statistical quantity is recomputed by the table helper.

`R/publication_tables.R` defines:

```r
write_publication_table_views(result, output_dir)
```

`result` is the normalized list created by `report_simulations.R`; `output_dir`
is the publication root. The helper writes only `.tex` files. It should be
called after the report's CSV and initial table writes, but before files whose
names begin with `main_` or `supplement_` are copied into the corresponding
`publication/main/tables/` and `publication/supplement/tables/` directories.

## Views and interpretation

- `main_wasserstein_compact_comparison.tex` is the focused Wasserstein table at
  400 evaluation observations per group. Its seven columns are Scenario,
  Method, method-specific Truth, applicable Monte Carlo denominator `R`, Rate,
  MCSE, and the 95% Wilson interval.
- `supplement_full_operating_characteristics.tex` contains a separate paginated
  `longtable` for every geometry and predictor design. Every normalized
  operating-characteristic row is retained.
- `supplement_t12_sensitivity.tex` contains a separate paginated `longtable`
  for every geometry and target. Series names expose local-radial widths;
  Strength and the actual applicable denominator `R` remain explicit. Results
  are presented under one common sensitivity-study structure and are never
  pooled across geometry or effect cells.
- `supplement_classification.tex`, `supplement_confounding.tex`, and
  `supplement_evidence_profiles.tex` use at most eight columns and retain every
  normalized row. Evidence-profile quartiles are across-replicate summaries,
  not confidence intervals.

Truth labels are method-specific. `null` and `alternative` refer to the method's
own estimand. `different estimand` identifies a contextual comparison rather
than the proposed target. `null not established` means that the corresponding
comparison does not have a justified null interpretation in that cell. These
qualifications are printed in the table captions or notes and must not be
removed when tables are moved into a manuscript.

## LaTeX requirements and validation

The fragments use only ordinary `booktabs`, `longtable`, and `array` constructs.
`publication/tables/publication_tables_standalone.tex` supplies a complete
validation document with this preamble:

```tex
\documentclass[10pt]{article}
\usepackage{booktabs}
\usepackage{longtable}
\usepackage{array}
\usepackage{graphicx}
```

Compile from `publication/tables/` so its relative `\input` paths resolve:

```sh
pdflatex -interaction=nonstopmode -halt-on-error -draftmode publication_tables_standalone.tex
```

The draft-mode command validates syntax without producing a PDF. The table
fragments themselves are intended for `\input` into a manuscript that loads
the same packages.

