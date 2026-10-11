# Prespecified statistical design and interpretation

This version is a sensitivity study fixed before its production results are
observed. It is not a claim that a chosen method must win. Retain all strength
levels and both null studies; do not choose a favorable strength after looking
at the simulated ranking. Completed earlier studies remain separate.

## Object spaces and covariates

Both groups have independent X ~ Uniform(0,1). We use the original
Wasserstein quantile grid, original moving mean and scale; the original
six-dimensional log-Cholesky moving mean and scale for 3-by-3 SPD matrices;
and a constant spherical center (1,1,1)/sqrt(3) and scale 0.105 for the
square-root representation of three-part compositions.

Wasserstein and log-Cholesky coordinates are isometries for the implemented
metrics. The use of coordinates to construct these particular generators does
not change the intrinsic test statistic. Sphere responses use the geodesic
exponential map and intrinsic geodesic distance. Constant spherical conditional
laws make the conditional squared-loss function independent of X, hence
exactly represented by the existing fixed regression basis. This clean
curved-space benchmark does not validate arbitrary moving-center regression
models. The earlier moving-center experiments remain untouched.

All directions are uniform on the relevant circle/sphere, independent of the
radius. SPD coordinates are mapped by the original log-Cholesky inverse, so
positive definiteness is automatic. Sphere radii are at most
0.105 sqrt(1.2) sqrt(1.3) < 0.132; the largest location shift is 0.084.
Every generated point remains strictly in the positive orthant. Reflection
symmetry and the small-ball uniqueness result of
[Afsari (2011)](https://www.ams.org/proc/2011-139-02/S0002-9939-2010-10541-5/S0002-9939-2010-10541-5.pdf)
give the stated intrinsic spherical mean;
the squared geodesic risk is sigma^2 E(R^2). Unit norm, positivity, and distance
identities are checked by the executable invariant tests.

## Mean–variance (Test 1): risk-only and weak-location alternatives

Let sigma_star be 0.215, 0.26, and 0.105 for Wasserstein, SPD, and sphere.
The baseline squared radius is S=R^2 ~ Uniform(0.7,1.3), so E(S)=1.

For risk-only changes, means agree and

    rho_2(x) = rho_1(x) + delta * sigma_star^2,
    delta in {0.025, 0.05, 0.10, 0.20}.

For location-only changes, risks agree. The flat-coordinate group 2 mean is
shifted by lambda*sigma_star in a fixed unit direction, and the spherical
center is moved by that geodesic distance, where

    lambda in {0.10, 0.20, 0.40, 0.80}.

The Wasserstein direction is a constant quantile translation; the SPD direction
is e4 (log L11); the sphere uses the first fixed tangent-frame direction.
Risk perturbations add a constant to the complete conditional squared-loss
function. Flat location perturbations use mean functions already represented
by the existing design. Thus no regression basis is selected from outcomes.

There is one common Test 1 null plus these eight alternatives. Weak location
changes may favor dbRDA: the Test 1 location component is based on a pooled
optimized-risk gap and then squares that gap. This is a deliberately retained
stress test, not a discarded unfavorable result.

Wasserstein retains the original common small auxiliary perturbations of
amplitude epsilon=0.04. Its true standardized squared metric residual is

    (1-epsilon^2) S + epsilon^2 (U3^2+U4^2)/2,

where U3,U4 are independent Uniform(-sqrt(3),sqrt(3)). Its expectation is one.
The implemented risk is therefore sigma^2, but the latent S distribution is
not literally the entire Wasserstein standardized residual law.

## Radial (Test 2): bounded continuous-CDF radial alternatives

Means and risks agree. Put a=0.30. Group 1 has S ~ Uniform(1-a,1+a).
Group 2 has density

    f_eta(s) = {1 + eta q_h(s)} / (2a),  1-a <= s <= 1+a,

with q_h taking values +1,-1,-1,+1 on four adjacent intervals of width h
covering [1-2h,1+2h], and zero elsewhere. Use the full product grid

    eta in {0.25,0.50,0.75,1.00},  h/a in {0.20,0.40,0.50}.

Widths 0.20 and 0.40 redistribute mass locally; width 0.50 covers the whole
baseline interval and is the broad comparator stress test. The density is
nonnegative and bounded. It is piecewise constant and generally has jumps;
the CDF, not the density, is continuous and Lipschitz. The first two integral
constraints are exact:

    integral q_h(s) ds = 0,
    integral s q_h(s) ds = 0,
    E(S)=1 in both groups.

We match E(R^2), not E(R^4). In fact

    E(S^2) = 1 + a^2/3 + 2 eta h^3/a  (group 2),
    sup |F2-F1| = eta h/(2a),
    integral (F2-F1)^2 d{(F1+F2)/2} = eta^2 h^3/(6a^3).

The different h orders motivate inspecting a supremum component for narrow
CDF changes. They do not prove a universal power ordering for the combined
Test 2 statistic. For SPD and sphere these are the exact oracle standardized
residual laws. The common Wasserstein auxiliary perturbations convolve the
latent law; the displayed separation formulas apply to latent S, not to its
convolved Wasserstein residual CDF. Both procedures receive the same fitted
residual scores, including this perturbation, so the comparison remains paired.

There is one common Test 2 null plus twelve radial alternatives. Each replicate
receives its own independent training data, N=ceiling(m^1.6) per group. No
training banks are reused across data repetitions. Finite-sample nuisance
errors are shared by the proposed and CvM statistics and remain part of their
null rejection behavior.

## Comparator definitions and scope

The distance-based regression follows the multivariate model partitioning of
[McArdle and Anderson (2001)](https://doi.org/10.1890/0012-9658%282001%29082%5B0290%3AFMMTCD%5D2.0.CO%3B2).
The reduced model contains the fixed predictor basis; the full model adds the
group term and group-by-basis interactions. We compute the partial multivariate
pseudo-F statistic and permute reduced-model residuals (Freedman–Lane scheme).
This is not relabelled as a published Fréchet-regression predictor test or as
an intrinsic Fréchet ANOVA. It is the same comparator implementation used in
the completed package, with 999 permutations and plus-one tail probabilities.
See [Anderson and Robinson (2001)](https://www.uvm.edu/~statdhtx/fundamentals9/Supplements/RandomizationTestsWithR/permut2.pdf)
for the approximate linear-model permutation schemes and their assumptions.

For the flat spaces the coordinate-mean null holds in risk-only alternatives,
although heteroskedasticity may invalidate exact residual exchangeability.
Thus risk-only plots illustrate different targets, not superior power against
the same null. In the sphere, E(Y|X)=E{cos(sigma R)}m; changing risk changes
this chordal coordinate mean even when the intrinsic mean is unchanged.
Spherical dbRDA results therefore require a different-estimand qualification.
Under common nulls, variable conditional scales and estimated residuals also
prevent an automatic claim of exact permutation validity.

The Test 2 comparator is the ordinary two-sample CvM statistic of
[Anderson (1962)](https://doi.org/10.1214/aoms/1177704477), evaluated on the
identical two fitted residual-score vectors. It computes the integrated squared
empirical CDF difference against the pooled empirical distribution, and uses
999 uniform label permutations with a plus-one p-value. It does not refit
nuisance models. The fitted-score permutation reference is not asserted to
be an exact finite-sample test after group-specific nuisance fitting.

The proposed Test 1 uses the original finite-grid Gaussian reference; the
proposed Test 2 uses the original combined KS–CvM statistic and joint
projected-bridge reference. Numerical budgets are 1200 Gaussian draws,
20000 bridge draws, and 8192 equal intervals for every object. These are
approximations to limiting reference laws, not exact finite-sample laws.

## What can be claimed from the production results

Report size before power, actual Monte Carlo uncertainty, and paired differences
only where null targets are genuinely comparable. Relative rejection rates
between different estimands are descriptive. A method with larger null
rejection rates has not thereby demonstrated greater sensitivity. Do not infer
computation-time superiority from a plot of power; runtime columns include the
stated nuisance-fitting/reference costs and need separate analysis.

The original spherical solver supplies numerical, not certified global,
minimizers. Saved stationarity and finite-net objective diagnostics cannot
establish the n^-1/N^-2 global objective-gap conditions of the manuscript.
This limitation must accompany any spherical Test 1/Test 2 conclusions.
