# Figure and table captions

These captions apply to both the PDF and PNG versions of each figure. The
placement recommendations are manuscript choices only: no generated display or
processed result should be deleted. Rejection probabilities use the applicable
nonmissing Monte Carlo denominator. Where shown, individual-proportion error
bars are 95% Wilson intervals. In the sensitivity study, the actual
geometry-specific denominator `R` remains visible in the companion table and is
used in every Monte Carlo uncertainty calculation; results are not pooled across
geometry or effect cells.

## Recommended main-paper set

Use the following three displays in the main paper:

1. `main_wasserstein_three_tests_size_power`: the cleanest account of the
   progression from the common-law null through mean--risk, radial, and
   directional changes.
2. `main_wasserstein_targeted_competitors`: the principal comparison with
   methods from the literature, with method-specific truth status retained.
3. `main_wasserstein_compact_comparison`: the numerical counterpart at
   400 evaluation observations per group, including actual `R`, MCSE, and
   Wilson intervals.

Place `main_wasserstein_test12_sensitivity` in the supplement despite its
current filename. It is valuable, but its exhaustive effect-strength role is
better served alongside the corresponding all-geometry sensitivity figures and
table. All other displays are supplementary.

## Figure captions and use notes

### `main_wasserstein_three_tests_size_power`

**Caption.** Empirical rejection probabilities of the proposed mean--variance,
radial, and angular procedures for quadratic-Wasserstein distributional
responses under the balanced predictor design. The four panels progress from a
common conditional law to a mean or optimized-risk change, a radial-law change
with conditional Fréchet means and risks preserved, and a directional change
that additionally preserves the standardized radial law. Evaluation sample
sizes are 50, 100, 200, 300, and 400 observations per group, with 1,000
independent data repetitions per cell. Vertical bars are pointwise 95% Wilson
intervals and the horizontal dotted line marks 0.05. The Wasserstein quantile
representation is isometric for the implemented metric. A targeted procedure
remaining near 0.05 when its feature is preserved is evidence of
feature-specificity, not a power failure.

**Use.** Main paper, first simulation figure. It provides the clearest visual
statement of the paper's three-stage inferential progression.

### `main_wasserstein_targeted_competitors`

**Caption.** Targeted comparison of the proposed procedures with relevant
competitors for quadratic-Wasserstein responses under the balanced predictor
design. The null panel includes all eight methods; the alternative panels retain
the comparisons most relevant to the feature changed by that scenario.
Evaluation sample sizes are 50, 100, 200, 300, and 400 per group, with 1,000
independent repetitions per cell. Vertical bars are pointwise 95% Wilson
intervals, the dotted line marks 0.05, and line type records each method's own
truth status. RCIT-HBE is the published finite-feature HBE approximation and
RF-MMD is random-feature MMD. The proposed intrinsic targets, adjusted
coordinate-mean dbRDA target, marginal Fréchet ANOVA and RF-MMD targets, and
representation-based RCIT target are not interchangeable; different-estimand
curves are contextual comparisons rather than like-for-like type-I-error or
power claims.

**Use.** Main paper, second simulation figure. Interpret power only beside the
same method's null behavior and retain the truth-status legend.

### `main_wasserstein_test12_sensitivity`

**Caption.** Sensitivity of the Wasserstein mean--variance and radial procedures
and their paired comparators over the prespecified Test 1 and Test 2 effect
grids. Test 1 varies location and optimized-risk effects; Test 2 varies broad
radial effects and local radial effects of widths 0.2 and 0.4. Curves show the
five evaluation sample sizes per group, and panels retain all four prespecified
nonzero strengths in each series. The actual Monte Carlo denominator for every
cell is recorded in the companion table and is not pooled. Adjusted dbRDA tests
a coordinate mean-regression target rather than the joint intrinsic
mean--variance target; same-score CvM uses the radial procedure's fitted scalar
scores but a label-permutation reference without nuisance refitting. Pointwise
Wilson intervals are reported in the companion table.

**Use.** Supplement. Use as the Wasserstein-focused overview immediately before
the separate all-geometry Test 1 and Test 2 figures.

### `supplement_all_geometries_all_methods`

**Caption.** Complete balanced-design operating characteristics for all eight
reported procedures, four scenarios, five evaluation sample sizes, and three
response geometries (480 cells; 1,000 independent repetitions per cell).
Quadratic-Wasserstein quantile coordinates and log-Cholesky SPD coordinates are
isometries for their implemented metrics. The proposed compositional procedures
use intrinsic spherical geodesic distance, whereas coordinate competitors use
square-root chordal coordinates. The spherical angular procedure is exploratory
outside the CAT(0) theory, and finite-feature competitors do not establish
unrestricted omnibus sensitivity. The dotted line marks 0.05; method-specific
truth status, applicability, MCSE, and Wilson intervals are given in the full
operating-characteristics table.

**Use.** Supplement. This is the exhaustive balanced-design comparison and
should not replace the more legible targeted main-paper figure.

### `supplement_imbalanced_all_methods`

**Caption.** Operating characteristics under the imbalanced-predictor audit for
all eight applicable methods, four scenarios, and the three response geometries
at 300 evaluation observations per group (96 cells; 1,000 independent
repetitions per cell). Vertical bars are pointwise 95% Wilson intervals and the
dotted line marks 0.05. The display deliberately combines conditional,
marginal, intrinsic, coordinate, and working-model questions; in particular,
unadjusted energy tests marginal metric-law equality. Method-specific truth and
applicability in the companion table must therefore govern interpretation.

**Use.** Supplement. Pair with the confounding diagnostic below and the
imbalanced-design block of the full table.

### `supplement_common_null_calibration`

**Caption.** Common-law null rejection probabilities for all eight methods over
five evaluation sample sizes and the three response geometries (120 cells;
1,000 independent repetitions per cell). Vertical bars are pointwise 95% Wilson
intervals and the dotted line marks the nominal 0.05 level. This display should
be read before alternative-scenario power comparisons; deviations are observed
finite-simulation behavior under each method's own reference law and do not
change the method's estimand.

**Use.** Supplement, near the start of the comparative results.

### `supplement_t12_mean_variance_sensitivity`

**Caption.** Test 1 sensitivity across the three response geometries for the
proposed mean--variance procedure and adjusted dbRDA. The display retains the
four prespecified location strengths, four optimized-risk strengths, and five
evaluation sample sizes per group (240 nonnull operating-characteristic cells).
Color and shape identify method and line type identifies sample size. The
actual applicable `R` and pointwise 95% Wilson interval for every cell appear in
the companion table. For spherical compositions, the proposed target uses
intrinsic geodesic geometry while dbRDA uses square-root chordal coordinates;
the two methods can therefore have different population truth labels.

**Use.** Supplement. Present with the corresponding null-calibration figure and
avoid a universal ranking across different estimands.

### `supplement_t12_radial_sensitivity`

**Caption.** Test 2 sensitivity across the three response geometries for the
proposed radial procedure and the same-score residual CvM comparator. The
display retains four broad-radial strengths and four strengths at each local
radial width, 0.2 and 0.4, over five evaluation sample sizes per group (360
nonnull operating-characteristic cells). Both methods receive the same fitted
standardized squared metric scores, but the proposed test uses a projected
bridge reference after independent nuisance training whereas CvM uses 999 label
permutations without nuisance refitting. The actual applicable `R` and
pointwise 95% Wilson interval for every cell appear in the companion table.

**Use.** Supplement. Read jointly with the paired-difference display rather
than as an unpaired method ranking.

### `supplement_t12_null_calibration`

**Caption.** Null calibration for the Test 1 and Test 2 sensitivity procedures
and their comparators across all three geometries and five evaluation sample
sizes (60 operating-characteristic cells). Vertical bars are pointwise 95%
Wilson intervals and the dotted line marks 0.05. The applicable denominator is
retained separately for every cell in the companion table. Because the
procedures have method-specific targets and reference laws, null behavior is
the required baseline for interpreting the nonnull sensitivity curves.

**Use.** Supplement, immediately before the nonnull sensitivity figures.

### `supplement_t12_paired_differences`

**Caption.** Paired rejection-rate differences for the Test 1 and Test 2
sensitivity comparisons across the three geometries, all nonnull effect series,
and five evaluation sample sizes (300 displayed paired cells). For each matched
replicate,
\(D=I\{\text{proposed rejects}\}-I\{\text{comparator rejects}\}\); points show
the mean of \(D\), and bars show
\(\bar D\pm1.96\,\mathrm{MCSE}(\bar D)\), where
\(\mathrm{MCSE}(\bar D)=\mathrm{sd}(D)/\sqrt{R}\). These are normal Monte Carlo
intervals for a paired difference, not Wilson or independent-samples intervals.
Positive values favor the proposed procedure only in observed rejection
frequency; different-estimand labels remain in force. The 30 paired null cells
remain in the processed results and are not included in this nonnull display.

**Use.** Supplement. Use as a paired diagnostic after the two sensitivity-curve
figures, not as evidence of universal superiority.

### `supplement_classification_diagnostics`

**Caption.** Ancillary held-out classification errors for feature sets derived
from the mean--variance, radial, and angular constructions under the three
nonnull scenarios and three response geometries (27 cells). Each point averages
100 independent training/test repetitions with 300 observations per group in
each split; bars show the mean error plus or minus 1.96 Monte Carlo standard
errors, truncated to the unit interval. Uncertainty is across fitted
replications, not pooled test observations. Classification error diagnoses what
the feature representation retains and is not a rejection probability or a
formal power measure.

**Use.** Supplement as an interpretability diagnostic.

### `supplement_confounding_diagnostics`

**Caption.** Predictor-imbalance confounding diagnostic for the three proposed
procedures and unadjusted energy over four scenarios and three response
geometries at 300 evaluation observations per group (48 cells; 1,000 independent
repetitions per cell). Vertical bars are pointwise 95% Wilson intervals and the
dotted line marks 0.05. Unadjusted energy answers the marginal metric-law
question and is therefore labelled as a different estimand; compositional
mean--variance and radial entries whose intrinsic working-model null has not
been established retain that qualification in the companion table.

**Use.** Supplement. This focused diagnostic complements, but does not duplicate,
the eight-method imbalanced-design display.

### `supplement_evidence_profiles`

**Caption.** Evidence-ratio profiles for the three proposed tests across the
three response geometries and three nonnull scenarios, summarized over 100
independent repetitions (747 reported rows). Mean--variance and angular evidence
is shown over the 41-point predictor grid from 0.10 to 0.90; radial evidence is
global and is displayed once at 0.5 rather than repeated over predictor values.
Lines and points are replicate medians, and ribbons or vertical bars span the
replicate interquartile range. These bands are descriptive IQRs, not confidence
intervals. Each evidence ratio uses its procedure's own threshold and is not a
common cross-procedure effect-size scale.

**Use.** Supplement, after operating characteristics, to explain where the
procedure-specific evidence is concentrated.

## Table captions and use notes

### `main_wasserstein_compact_comparison`

**Caption.** Selected Wasserstein operating characteristics at 400 evaluation
observations per group under the balanced predictor design. The 18 rows comprise
all eight methods under the common-law null and the targeted method sets for the
mean--risk, radial, and directional alternatives. `Truth` is method-specific;
`R` is the actual applicable Monte Carlo denominator (1,000 in these cells),
`Rate` is the empirical rejection probability, `MCSE` is its binomial Monte
Carlo standard error, and the final column is the 95% Wilson interval.
Different-estimand entries are contextual comparisons, not common-null power
comparisons.

**Use.** Main paper as the third and final simulation display.

### `supplement_full_operating_characteristics`

**Caption.** Complete operating characteristics for the three response
geometries, balanced and imbalanced predictor designs, four scenarios, and all
applicable methods (576 rows: 480 balanced and 96 imbalanced). Every cell is
based on 1,000 independent repetitions. Tables are partitioned by geometry and
design; columns report method-specific truth, evaluation sample size, applicable
`R`, empirical rejection probability, binomial MCSE, and 95% Wilson interval.
Truth labels distinguish intrinsic, coordinate, marginal, working-model, and
otherwise different estimands; the compositional angular procedure remains an
exploratory spherical calculation outside CAT(0) theory.

**Use.** Supplement as the authoritative numerical record for the full
three-test study. Do not shorten it by dropping unfavorable or
different-estimand rows.

### `supplement_t12_sensitivity`

**Caption.** Complete Test 1--2 sensitivity operating characteristics across the
three response geometries, two targets, all prespecified null and nonnull effect
series, and five evaluation sample sizes per group (660 rows; 220 per geometry).
The Test 1 grid contains the null plus four location and four optimized-risk
strengths; the Test 2 grid contains the null plus four broad-radial strengths
and four strengths at each local width, 0.2 and 0.4. Tables are partitioned by
geometry and target. `R` is the actual applicable denominator for the displayed
cell, and rates are accompanied by 95% Wilson intervals. The presentation uses
one common study structure; no replicate counts are pooled across geometry or
effect cells.

**Use.** Supplement as the complete numerical counterpart to the sensitivity
figures.

### `supplement_classification`

**Caption.** Held-out classification-error summaries for the mean--variance,
radial, and angular feature sets over the three nonnull scenarios and three
response geometries (27 rows). Each row summarizes 100 independent fitted
training/test repetitions with 300 observations per group in each split.
`Error` is the mean held-out error and `MCSE` is its across-replication standard
error; neither quantity is a rejection probability.

**Use.** Supplement with the classification diagnostic figure.

### `supplement_confounding`

**Caption.** Focused predictor-imbalance audit for the three proposed procedures
and unadjusted energy across four scenarios and three response geometries (48
rows at 300 evaluation observations per group; 1,000 repetitions per row).
Columns give method-specific truth, applicable `R`, rejection probability,
binomial MCSE, and 95% Wilson interval. Unadjusted energy is a marginal
different-estimand comparison; unestablished compositional working-model nulls
are explicitly labelled and must not be interpreted as calibrated type-I-error
cells.

**Use.** Supplement with the focused confounding figure.

### `supplement_evidence_profiles`

**Caption.** Evidence-profile summaries for the three proposed procedures,
three response geometries, and three nonnull scenarios (747 rows from 100
independent repetitions). For predictor-specific mean--variance and angular
profiles, rows cover the 41-point grid from 0.10 to 0.90. The radial profile is
global and appears once per geometry and scenario. `Q25`, `Median`, and `Q75`
are across-replication quartiles; their range is an IQR, not a confidence
interval, and evidence ratios are procedure-specific rather than a common
effect-size scale.

**Use.** Supplement as the numerical source for the evidence-profile figure.

### `supplement_sensitivity_runtime` (optional descriptive table)

**Caption.** Descriptive recorded runtimes for the Test 1 and Test 2 sensitivity
procedures and their comparators, partitioned by response geometry and target
(60 rows: two methods at each of five evaluation sample sizes in each of six
geometry-by-target blocks). `Records` is the actual number of timing records
contributing at that sample size; the table reports the mean and its Monte Carlo
standard error together with the median and first and third quartiles. Timing
scopes are method-specific: in Test 2, the proposed radial timing includes
nuisance fitting and reference evaluation, whereas same-score CvM begins from
already fitted scores. These summaries document recorded computational work and
do not support a standalone speed claim or efficiency ranking.

**Use.** Optional supplement only. Keep the scope caveat attached to the table.

## Preservation and interpretation notes

- The placement recommendation leaves all 13 figures and all seven generated
  tables in the publication bundle.
- The 780 full-study paired comparison rows, all 330 sensitivity paired rows
  (including the 30 null rows omitted from the nonnull paired figure), normalized
  raw decisions, diagnostics, manifests, and provenance records remain in
  `publication/processed/` and `publication/audits/`.
- Pairing establishes a common replicate stream, not a common estimand. The
  method-specific truth and applicability fields must remain attached.
- Simulation evidence supports observed calibration, sensitivity, and
  interpretability in these designs. It does not establish universal dominance,
  unrestricted omnibus consistency, exact finite-sample level, a certified
  spherical global optimum, or a computational-efficiency ordering.
