# Publication reporting guide

`R/report_simulations.R` builds publication artifacts from completed simulation
outputs. It never simulates, resamples, modifies a source result, or searches the
filesystem for an unregistered substitute. The registry is the authority.

This code-and-smoke release does not include those full inputs or prebuilt
publication results. Run this reporter only after the registered full studies
finish. The root README and registry use the current `studies/` folder layout.

## Run the report

From the bundle root:

```sh
Rscript R/report_simulations.R --root "$PWD"
```

An explicit destination is also supported:

```sh
Rscript R/report_simulations.R --root "$PWD" --output "$PWD/publication"
```

The only runtime dependency beyond base R is `ggplot2`. The script is portable:
all registered inputs must be paths relative to `--root`. Absolute paths and
paths containing `..` are rejected. Sourcing the file only defines functions:

```r
source("R/report_simulations.R")
collect_and_report_simulations(bundle_root, strict = TRUE)
```

Run focused tests with:

```sh
Rscript tests/test_reporting.R
```

## Registry contract

`config/source_registry.csv` must have exactly these usable fields (additional
fields are ignored):

| Field | Meaning |
|---|---|
| `source_id` | Unique provenance identifier for one physical source. |
| `study_id` | Scientific study identifier; different numerical studies must have different IDs. |
| `geometry` | `wasserstein`, `spd`, `composition`, or `all` for the aggregate competitor file. |
| `kind` | `full_proposed`, `full_competitors`, or `sensitivity`. |
| `path` | Source path relative to the bundle root. |
| `include_primary` | `TRUE` only for authoritative completed evidence. |
| `notes` | Human-readable provenance and limitations. |

The intended paths are:

- `studies/three_tests/results/wasserstein_theorem_aligned_output`
- `studies/three_tests/results/spd_log_cholesky_positive_control_output`
- `studies/three_tests/results/compositional_sphere_positive_control_output`
- `studies/three_tests/results/competitors_full/competitor_raw.csv`
- `studies/mean_variance_radial/results/test12_full_v1/wasserstein/paired_raw_results.csv`
- `studies/mean_variance_radial/results/test12_full_v1/spd/paired_raw_results.csv`
- `studies/compositional_fast/results/test12_full_v2_fast/composition/paired_raw_results.csv`

Do not register per-geometry copies of the aggregate competitor CSV. Do not mark
smoke, demo, partial, checkpoint, or archived incomplete results
as primary. The reporter rejects obvious smoke/demo/partial paths and duplicate
resolved paths. It requires `RUN_COMPLETED` for full studies and competitors and
`COMPLETE.rds` for sensitivity studies.

## Validation performed

Strict mode is the default. It verifies:

- unique replicate keys within study, source, geometry, design, scenario/effect,
  sample size, replicate, and method;
- the exact prespecified full-study grid and replicate IDs `1,...,1000` (so a
  wholly missing cell cannot pass a represented-cell count check);
- exact completion against each sensitivity source's registered manifest,
  including its source-specific replicate IDs, without pooling studies;
- exactly two expected methods per sensitivity task;
- finite p-values in `[0,1]`, valid rejection indicators, and exact consistency
  with the recorded `p <= 0.05` rejection rule;
- preservation of method-specific `truth_status` or `population_label`,
  including “null not established” and different-estimand statuses;
- exact repetition of the residual CvM columns across all three full proposed
  test rows before collapsing to one residual-comparator replication;
- exact constancy of SPD/composition radial profiles across their 41 repeated
  predictor values before displaying one global profile; and
- equality of sensitivity manifest and completion fingerprints/counts and an
  exact match to every manifest task; and
- exact task/evaluation-seed joins for paired Test 1 differences, plus equal,
  verified shared-fitted-score hashes for paired Test 2 differences.

`publication/audits/source_inventory.csv` records MD5, byte size, row count, and
column count for every consumed input. `source_registry_snapshot.csv` preserves
the selected registry and its MD5. `validation_findings.csv` records nonfatal or
non-strict findings. Strict validation stops before publication files are
written if any error remains.

## Statistical summaries

Rejection summaries use the number of nonmissing, applicable replications as the
denominator. They report the rejection count, denominator, missing count,
binomial Monte Carlo standard error
`sqrt(p * (1 - p) / R)`, and a 95% Wilson interval. Wilson intervals are used so
estimates of zero or one still have informative uncertainty bounds.

Paired sensitivity differences are formed only after the pairing checks above.
They report the mean replicate-level difference, `sd(D) / sqrt(R)`, and both
discordant counts. An independent-samples standard error is never substituted.
Full-study paired differences are also retained for every proposed/competitor
pair after matching benchmark-core MD5 values and exact
geometry/design/scenario/size/replicate joins. Different-estimand and
method-specific truth labels remain attached; pairing does not make their nulls
identical.

Classification error is a continuous replicate-level loss. Its uncertainty is
`sd(error) / sqrt(R)`, not a pooled Bernoulli calculation. Evidence-profile
`q25` and `q75` values are interquartile limits across replications, not
confidence limits.

## Outputs

`publication/processed/` contains normalized raw and summary CSVs with
`source_id` and `study_id` provenance. It includes proposed tests, the deduplicated
same-score CvM comparator, all full competitors, sensitivity results, paired
differences, profiles, classification, confounding checks, manifests, and
available numerical diagnostics.

`publication/figures/` contains matching PNG and PDF versions. Identical,
submission-oriented copies are split physically between `publication/main/figures/`
and `publication/supplement/figures/`:

- the flagship Wasserstein size/power display for Mean–variance, Radial, and
  Angular tests;
- targeted Wasserstein competitor overlays with method-specific truth status in
  the legend;
- a complete balanced-design supplementary display for all methods, scenarios,
  and three geometries; and
- separate Test 1 and Test 2 sensitivity curves. The three object geometries
  share a common presentation, while every estimate retains its own registered
  source and replication denominator for Monte Carlo uncertainty.

The main candidates also include a combined Wasserstein Test 1--2 sensitivity
display spanning all prespecified risk, location, local-radial, and broad-radial
strengths. Supplementary figures separately show common-null calibration with
Wilson intervals, Test 1--2 null calibration, paired rejection-rate differences,
evidence profiles, classification diagnostics, and confounding diagnostics.

`publication/tables/` contains a compact main-paper Wasserstein comparison and
complete supplementary CSV/LaTeX tables; identical categorized copies appear in
`publication/main/tables/` and `publication/supplement/tables/`. Detailed CSVs
retain all provenance and denominator fields, while TeX views use shorter
manuscript-width columns. LaTeX files use `booktabs`; long tables also require
`longtable`.

## Interpretation limits

The reporting code intentionally does not manufacture a ranking or an
unconditional dominance claim. Competitors with a marginal, extrinsic,
working-model, or otherwise different estimand retain that qualifier. Power is
read beside each method's own null behavior.

The adjusted dbRDA and the intrinsic proposed procedure need not target the same
estimand. The same-score CvM comparison is paired because it uses verified shared
fitted scores. Test 1 adjusted-dbRDA comparisons are paired on the same task and
evaluation stream, but remain different-estimand comparisons where labeled.

Runtime fields are retained in normalized sensitivity data for reproducibility,
and `sensitivity_runtime_summary.csv` plus the matching supplementary CSV/TeX
table report replicate counts, means, medians, quartiles, standard deviations,
and Monte Carlo standard errors within each recorded timing scope. These are
descriptive scope-specific aggregates, not speed ratios: proposed Test 2 timing
includes nuisance fitting whereas the residual CvM timing scope does not, so the
reporter makes no standalone speed claim. Likewise,
composition optimization is a numerical signed-Karcher approximation with audit
net checks, not a certificate of the global optimum. The angular spherical-cap
illustration lies outside CAT(0) guarantees and carries no omnibus-consistency
claim.
