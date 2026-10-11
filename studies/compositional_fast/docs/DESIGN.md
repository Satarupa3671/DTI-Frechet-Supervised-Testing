# Prespecified compositional sensitivity design

Both groups have independent X~Uniform(0,1). A response composition is
P=Y^2 componentwise, where Y lies on the positive unit sphere. The statistic
uses intrinsic distance acos(Y'Z), not chordal distance. Conditional laws have
constant center m0=(1,1,1)/sqrt(3), scale sigma=0.105, and a uniform tangent-circle
direction independent of the radius. This constant-law benchmark makes every
conditional squared-loss function independent of X and exactly representable
by the unchanged regression basis. It does not validate arbitrary moving-mean
spherical regression models.

## Mean–variance alternatives

The baseline squared radius S=R^2 is Uniform(0.7,1.3), with E(S)=1. Risk-only
changes retain the mean and set rho2=rho1+delta*0.105^2, with
delta in {0.025,0.05,0.10,0.20}. Location-only changes retain the risk and move
the second center along the first fixed tangent-frame direction by geodesic
distance lambda*0.105, lambda in {0.10,0.20,0.40,0.80}.

One common null and these eight alternatives give nine effects. All generated
points remain strictly inside the positive orthant; reflection symmetry and
small-ball uniqueness identify the stated intrinsic mean. The geodesic risk
is sigma^2 E(R^2). The relevant uniqueness result is
[Afsari (2011)](https://www.ams.org/proc/2011-139-02/S0002-9939-2010-10541-5/S0002-9939-2010-10541-5.pdf).
Executable checks validate norms, positivity and distance identities.

## Radial alternatives

Means and risks agree. Let a=0.30; group 1 retains Uniform(1-a,1+a).
Group 2 has density f_eta(s)={1+eta*q_h(s)}/(2a) on this same interval.
The perturbation q_h takes values +1,-1,-1,+1 on the four adjacent intervals
of width h covering [1-2h,1+2h], and zero elsewhere. The complete grid is
eta in {0.25,0.50,0.75,1.00}, h/a in {0.20,0.40,0.50}.

The mass and first-moment perturbations vanish exactly, so E(S)=1 in both
groups. Densities are nonnegative, bounded and piecewise constant; the CDFs
are continuous and Lipschitz. The identity
sup|F2-F1|=eta*h/(2a) and the integrated discrepancy
integral(F2-F1)^2 d{(F1+F2)/2}=eta^2*h^3/(6a^3)
motivate contrasting narrow and broad changes. They do not imply a universal
power ordering. Fourth moments are not matched:
E(S^2)=1+a^2/3+2*eta*h^3/a in group 2.

One common null and twelve alternatives give thirteen effects. Each repetition
has its own independent training sample, N=ceiling(m^1.6) per group. The target
grid has max(31,ceiling(N^0.70)) points. The fitted scale uses the original local
linear smoother and deterministic floor N^(-3/2). None of these settings is
reduced by the acceleration.

## Comparators and scope

The mean–variance comparator is partial distance-based redundancy analysis with
fixed predictor features and group-by-feature terms, using Freedman–Lane
reduced-residual permutations. See
[McArdle and Anderson (2001)](https://doi.org/10.1890/0012-9658%282001%29082%5B0290%3AFMMTCD%5D2.0.CO%3B2).
For compositions it uses extrinsic chordal square-root coordinates. A risk
change can alter this coordinate mean even when the intrinsic mean agrees,
so comparisons under risk-only changes are descriptive differences between
estimands, not a power ranking for an identical null. Heteroskedasticity and
estimated nuisance effects do not automatically preserve exact residual
exchangeability.

The radial comparator is the ordinary two-sample Cramér–von Mises statistic of
[Anderson (1962)](https://doi.org/10.1214/aoms/1177704477), integrated against the
pooled empirical distribution. It receives exactly the same two fitted score
vectors as the proposed radial statistic, handles ties right-continuously,
and uses 999 label permutations with a plus-one tail probability. It does not
refit nuisance models. Fitted-score exchangeability is not claimed exactly
in finite samples.

The proposed methods retain their original plug-in finite-grid Gaussian and
joint projected-bridge limiting references. The spherical solver remains
numerical: stationarity and dominance over a fixed audit net do not certify
the global objective-gap requirements of the theory. Saved diagnostics must
accompany interpretation. Assess null behavior before comparing power, and
report Monte Carlo uncertainty and all prespecified cells.
