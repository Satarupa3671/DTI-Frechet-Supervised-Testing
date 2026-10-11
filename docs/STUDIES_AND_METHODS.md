# Studies, hypotheses, and scope of comparative evidence

## Separate evidence streams

The three-test study and subsequent Test 1–2 sensitivity study are distinct
experiments. Their raw rows cannot be combined merely because object names or
replicate numbers match. This upload contains code and saved smoke examples
only, not completed full results, historical duplicates, or partial production
runs. The reporter's inclusion registry selects expected completed full inputs
after those studies have been run; smoke examples are never selected.

Within the Test 1–2 sensitivity study, all three object types use the same
effect grid and common comparative presentation. Their completed analytic
results are reported in one comparative layout. They will be generated under
the two sensitivity study folders named in the root README. Run-version
identifiers are provenance metadata, not separate presentation categories;
each cell's actual valid denominator determines its Monte Carlo uncertainty.

The three-test package uses four scenarios: common conditional law, mean/risk
change, radial change with matched means/risks, and directional change with
matched means/risks/standardized radial laws. A separate predictor-imbalance
experiment compares conditional and marginal questions. The Test 1–2 study
instead varies weaker location/risk effects and the strength/width of radial
distribution changes. Its full effect grid is retained, including broad changes
and weak-location cases that may favor a competitor. Original generator
definitions and coefficients are in each package's `R/` and `docs/` folders.

## Method map

| Procedure | Target and representation | Reference and interpretation |
|---|---|---|
| Mean–variance | Group-specific adjusted Fréchet targets and optimized squared-loss risks | Plug-in Gaussian influence-function reference over a fixed predictor grid; not a generic whole-law comparison |
| Radial | Marginal law of standardized squared metric distances after groupwise regression and scale fitting | Combined KS–CvM projected-bridge reference; independent nuisance training; not a covariate-indexed residual-law test |
| Angular | Selected intrinsic angular-set probabilities of the conditional raw-object law | Plug-in weighted chi-squared spectral reference; a fixed finite library does not establish unrestricted omnibus sensitivity |
| Covariate-adjusted dbRDA | Coordinate mean-regression differences including group-by-predictor-basis interaction | Reduced-residual Freedman–Lane permutations; different from the joint intrinsic mean/risk target; permutation validity is not asserted under arbitrary heteroscedasticity |
| Fréchet ANOVA | Marginal intrinsic Fréchet means/variances, without covariate adjustment | Asymptotic chi-squared reference; not a conditional-null competitor under differing predictor distributions |
| Same-score residual CvM | Same fitted standardized scalar metric residuals as radial | 999 label permutations, without nuisance refit; finite-sample exchangeability of separately estimated scores is not assumed |
| RCIT, published HBE | Conditional independence of response representation and group given predictor representation | Published random-feature conditional covariance algorithm and analytic HBE approximation; five response and 100 conditioning features; no numerical reference draws required |
| Random-feature MMD | Marginal object-law comparison through finite random features | Spectral reference; 64 features, not an exact full-kernel omnibus comparison |
| Unadjusted energy | Marginal metric response-law equality | Label-permutation diagnostic in predictor-imbalance experiments only |

References and exact algorithm details are preserved in
`studies/three_tests/REFERENCES.md`, `docs_benchmark_methods.md`,
and the sensitivity packages' design documents. Reporting does not introduce
new implementations or silently substitute another literature method.

## Geometry

Wasserstein quantile coordinates and log-Cholesky SPD coordinates are isometries
for the implemented metrics. The compositional proposed methods use intrinsic
spherical geodesic distance; coordinate competitors use square-root chordal
coordinates. They are not the same geometry. Under a spherical risk-only change,
the chordal mean can change even when the intrinsic Fréchet mean is unchanged.
The sensitivity outputs explicitly mark dbRDA as a different estimand, including
flat risk-only cases in which its own coordinate mean null remains true.

The sphere is not CAT(0): its angular reference is exploratory outside that
theorem's geometric scope. Small stationarity residuals and dominance over a
finite audit net do not certify the global near-minimizer conditions for
spherical Tests 1–2. The native-C backend preserves the numerical optimization
algorithm, not a mathematical guarantee of a global solution. These
qualifications remain in table metadata and captions.

## Pairing and uncertainty

The new full package's source hashes match its proposed and benchmark manifests.
Its mixed-radix seed registry gives 72,000 distinct competitor evaluation
datasets. SPD and compositional proposed raw seeds agree with matched benchmark
seeds; Wasserstein generation replays the original training RNG calls before
evaluation, as checked by the package's invariant tests. Full-package pairing
uses geometry, predictor design, scenario, evaluation size, and replicate.
Historical repository replicate labels alone do not establish this pairing.

Sensitivity pairs use their exact task and evaluation seeds. Both radial
procedures receive identical fitted scores, recorded by score hashes. For paired
decisions, D = I(proposed rejects) - I(competitor rejects); its Monte Carlo
standard error is sd(D)/sqrt(R), not the standard error for independent rates.
Normal paired-difference intervals are Monte Carlo approximations, not exact
binomial intervals; discordant counts are retained. Wilson intervals are used
for individual rejection proportions.

Three-test Brownian references are cached within geometry. Reported Monte Carlo
uncertainty concerns repeated independent datasets conditional on these
numerical references, not uncertainty in reference approximation. Available
sensitivity timings must retain their scope: proposed radial includes nuisance
fitting plus reference evaluation, whereas CvM starts after fitted scores exist.
No fair standalone speed ranking follows from these measurements.

Evidence ratios use a procedure's own threshold and are not a common effect-size
scale. Radial evidence is global for all three geometries; repeated identical
values across legacy predictor-profile rows must be collapsed to one global
display. Profile interquartile bands are descriptive replicate variability.
Held-out classifier errors have uncertainty across independent fitted
training/test repetitions, not across pooled test observations.

Comparative conclusions must be read with method-specific null status and size
behavior. Simulation evidence can demonstrate sensitivity, interpretation, and
observed relative performance in these designs; it cannot establish universal
dominance or repair a theoretical or numerical qualification.
