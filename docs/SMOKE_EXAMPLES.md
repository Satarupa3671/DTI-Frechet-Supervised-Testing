# Saved small example runs

Only smoke/demo output is included in this GitHub release. These files demonstrate
what the code writes; tiny data-repetition counts do not establish size or power.
They are not pooled with or substituted for full experiments.

| Object | Example generator display | Evidence profiles |
|---|---|---|
| Wasserstein | [Quantile functions](../examples/smoke/three_tests/wasserstein/figures/figure1a_wasserstein_mean_risk_quantiles.png) | [Profiles](../examples/smoke/three_tests/wasserstein/figures/figure2_evidence_profiles.png) |
| SPD | [Mean-matrix display](../examples/smoke/three_tests/spd/figures/figure1a_spd_mean_risk_ellipses.png) | [Profiles](../examples/smoke/three_tests/spd/figures/figure2_evidence_profiles.png) |
| Compositions | [Simplex targets](../examples/smoke/three_tests/composition/figures/figure1a_compositional_mean_risk_simplex.png) | [Profiles](../examples/smoke/three_tests/composition/figures/figure2_evidence_profiles.png) |

Each object folder also contains radial and directional displays, example
rejection/classification plots, tables, manifests, and a completion marker.
The marker describes that smoke grid, not a production run.

The [benchmark example](../examples/smoke/three_tests/competitors/figure_competitor_comparison.png)
and [CSV summary](../examples/smoke/three_tests/competitors/competitor_summary.csv)
show the comparative output format. Saved benchmark smoke rows have two
repetitions; `paired_with_proposed` is false because core smoke grids differ.

The [mean–variance](../examples/smoke/compositional_fast/composition/figures/test1_power_overlay.png)
and [radial](../examples/smoke/compositional_fast/composition/figures/test2_power_overlay.png)
compositional figures demonstrate the latest fast sensitivity output.
Its [summary](../examples/smoke/compositional_fast/composition/rejection_summary.csv)
and [raw paired CSV](../examples/smoke/compositional_fast/composition/paired_raw_results.csv)
retain method/null status, actual repetitions, seed pairing and uncertainty.
The saved run uses two repetitions and 20 evaluation observations per group
in represented cells. Its spherical/optimization qualifications still apply.

Wasserstein/SPD sensitivity smoke folders contain the corresponding raw
decisions, summaries, paired differences and figures. See the root
[README](../README.md) for rerunning any example without overwriting these files.
