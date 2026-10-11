# Benchmark methods and interpretation

The benchmark study compares procedures only after identifying the null each
procedure tests. Let `G` denote group, `X` the covariates and `Y` the random
object. The paper's strongest null is equality of the conditional object laws,

`Law(Y | X=x, G=1) = Law(Y | X=x, G=2)`,

over their common predictor support. With overlap, this is the conditional
independence statement `Y independent of G given X`. Marginal methods instead
test `Law(Y | G=1) = Law(Y | G=2)`, and the first two proposed procedures test
specific lower-order features of the conditional law. The output therefore
records `truth_status` separately for every method, scenario and predictor
design. A row labelled `different estimand` is retained for context but is not
used to assess conditional type-I error.

## Comparators and their roles

| Proposed procedure | Closest implemented comparisons | Scope of the comparison |
| --- | --- | --- |
| Test 1: conditional Fréchet target and adjusted risk | Dubey--Müller Fréchet ANOVA; covariate-adjusted distance-based redundancy analysis (`dbRDA`) | Fréchet ANOVA is intrinsic but marginal. The adjusted dbRDA model contains the predictor basis, group and all group-by-basis interactions; it is a broader coordinate-based trajectory comparison, not the same mean--risk statistic. |
| Test 2: distribution of fitted standardized metric residuals | Ordinary two-sample Cramér--von Mises comparison of exactly the same fitted residual scores | This isolates the effect of replacing the proposed projected-bridge reference law by a familiar scalar two-sample comparison. It is not a separate object regression fit. |
| Test 3: conditional object law through intrinsic angular events | Published randomized conditional independence test (`RCIT`); covariate-adjusted dbRDA | Both test broader conditional associations after representing the object by coordinates. RCIT is a random-feature approximation; dbRDA uses reduced-model residual permutations. Neither is an intrinsic angular procedure. |
| Context for all three | Random-feature MMD and marginal Fréchet ANOVA | These show what an unadjusted object-law or mean--variance comparison reports. Under unequal predictor distributions their null can fail even when the conditional response mechanism is common. |

The feature-isolation data-generating mechanisms are unchanged from the
supplied scripts. The mean--risk, radial and directional scenarios preserve
successively more of the lower-order structure. This design makes the extra
information targeted by the next proposed procedure visible, but it does not
guarantee that a proposed method dominates every benchmark. Tuning rules and
signals are fixed before the full comparison, and unfavorable outcomes and
failed fits remain in the output.

## Published RCIT benchmark

`dti_rf_rcit()` implements the random-feature conditional-covariance algorithm
of Strobl, Zhang and Visweswaran (2019), checked against the authors' `RCIT.R`
implementation at Git commit
`7a7fb2be17ca6d8c657c750d435032824d1111a9`. In the published notation, the
binary group is the first tested variable, the object coordinates are the
second tested variable and the ordinary predictors form the conditioning
variable. Because this is RCIT rather than RCoT, the second tested-variable
features are constructed from the augmented response--predictor vector.

The implementation uses the authors' defaults of five random features for each
tested variable, 100 features for the conditioning variable and ridge
`1e-10`. It standardizes each feature block, computes

`C_xy - C_xz (C_zz + 1e-10 I)^(-1) C_zy`,

and evaluates its squared Frobenius norm. The null covariance is formed from
the uncentred products of the residual feature columns. The Hall--Buckley--
Eagleson three-moment approximation supplied with RCIT gives the reference
law; no data bootstrap, random multiplier process or Monte Carlo null draw is
used for RCIT. Focused tests reconstruct the covariance equation and verify
the moment identities independently.

RCIT remains an approximation. Its accuracy can depend on the finite feature
counts, bandwidths, ridge term and predictor design. The full run must
therefore report its empirical null rejection together with power. Published
full-kernel consistency statements are not automatically inherited by a fixed
random-feature realization.

## Covariate-adjusted dbRDA

The distance-based comparison follows McArdle and Anderson (2001). The reduced
model contains the fixed predictor basis. The tested block contains group and
every group-by-basis interaction, so a varying group difference is not reduced
to an intercept shift. The pseudo-F statistic is evaluated in Euclidean
distance coordinates, which is algebraically equivalent to the corresponding
Gower-matrix calculation. Numerical-zero singular directions are removed,
without truncating any nonzero response variation.

Reference values use Freedman--Lane permutations of reduced-model residuals.
The full configuration uses 999 permutations and a plus-one tail probability.
Residual exchangeability is needed for a permutation interpretation; under a
heteroscedastic alternative or a deliberately misspecified design, the result
is a robustness comparison rather than an exact conditional randomization
test. The implementation has been checked against explicit reduced/full
least-squares refits and is invariant to orthogonal rotations of the response
coordinates.

The response coordinates have different geometric status:

| Object | Coordinates used by RCIT, dbRDA and MMD |
| --- | --- |
| Distribution-valued response | Quadrature-weighted stored quantiles. Euclidean squared distance is exactly the discrete `W_2^2` used by the generator. |
| SPD matrix | Log-Cholesky coordinates. Euclidean distance is exactly the selected log-Cholesky metric. |
| Composition | Square-root compositions with chordal distance. This is an explicitly extrinsic comparison and is not the spherical geodesic metric used by the proposed intrinsic statistics. |

## Marginal Fréchet ANOVA and random-feature MMD

The Dubey--Müller procedure is implemented with the geometry-specific sample
Fréchet means and squared distances. It compares marginal Fréchet means and
variances and therefore provides the closest published intrinsic comparator to
Test 1, but it does not adjust for predictors. Rows for which its required
variance quantity degenerates are reported as not applicable; they are not
silently counted as non-rejections.

The random-feature MMD benchmark approximates a Gaussian kernel on the disclosed
object coordinates. It compares marginal response laws. Its statistic is the
weighted squared difference of the two random-feature means, and its reference
law is obtained from the eigenvalues of the estimated feature covariance.
Finite-rank MMD detects differences in the selected feature expectations; it
does not inherit an omnibus claim merely from the characteristic full Gaussian
kernel. Under predictor imbalance, both MMD and Fréchet ANOVA can reject their
own marginal null even when the paper's conditional null holds.

## Same-score residual comparison

The Cramér--von Mises benchmark receives exactly the standardized squared
metric residuals fitted for proposed Test 2. It does not use oracle residuals
or refit a different regression. A plus-one label-permutation probability is
computed from the pooled scalar scores. Separate group nuisance fits mean
that those fitted scores need not be exactly exchangeable in finite samples;
the result is therefore a familiar scalar benchmark, not a claim of an exact
permutation test after estimation.

## Methods not relabelled or approximated

Two closely related procedures are documented but not presented as executed
comparators. Petersen, Liu and Divani (2021) developed Wasserstein F-tests for
density-response Fréchet regression. Their weighted covariance construction
and density/transport assumptions require a separate implementation; the
generic dbRDA calculation is not labelled as that method. Song, Dubey, Müller
and Petersen (2026) proposed tests of global and partial predictor effects in
Fréchet regression using random multipliers and Cauchy combination. The
manuscript specification excludes multiplier procedures, so this method is
cited and the omission is explicit rather than replaced by an unverified
surrogate.

## Fair reporting

The full comparisons use the same generated evaluation sample as the proposed
procedures. A collision-free mixed-radix seed registry assigns distinct
streams across geometry, stage, predictor design, sample size, scenario,
replicate and method randomization; deliberate sharing is confined to the
paired evaluation-data stream. Every rejection proportion is accompanied by
its Monte Carlo standard error and a 95% Wilson binomial interval. With 1,000
repetitions, the standard error at a rejection probability of 0.05 is about
0.0069, rather than about 0.015 for 200 repetitions.

Power curves are overlaid when the methods address a comparable target. A
separate figure collects method-specific null rejection rates. Interpret an
apparent power advantage only after checking the corresponding null behavior,
failure rate, response representation and estimand. The simulations establish
performance in the reported regimes; they do not establish universal
dominance.
