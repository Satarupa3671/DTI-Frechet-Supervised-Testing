# DTI Fréchet Supervised Testing

Reproduction code for the simulation studies in **Supervised Homogeneity Testing for Random Objects: Mean–Variance, Residual and Angle-Based Geometric Methods**. We compare the mean–variance, radial and angular tests with existing methods for probability distributions, positive-definite matrices and compositions.

The repository contains the required R and C code, one Slurm launcher, this README and small smoke-run examples. Full simulation results, manuscript sources and generated publication files are excluded. This is the **simulation** repository; it does not contain ADNI participant data or the scripts for the real-data analysis.

## Start here

Run commands from the repository root, where this README is located. There are only three entry scripts:

```text
DTI-Frechet-Supervised-Testing/
├── README.md
├── .gitignore
├── run_simulations.R       # Run all six stages, or one selected stage
├── run_slurm.sh            # Submit the six full stages to Slurm
├── reproduce_figures.R     # Collect completed full runs and build paper outputs
├── R/                      # Required methods, generators and driver code
└── smoke_outputs/          # Small example CSVs and plots; no full results
```

For a first check:

```bash
Rscript --vanilla -e 'install.packages("ggplot2", repos="https://cloud.r-project.org")'
SIM_CORES=2 Rscript --vanilla run_simulations.R smoke
```

The detailed instructions below cover dependencies, full runs, restarting jobs and producing the manuscript figures and tables.

## Simulation protocols

### Three complementary questions

The **mean–variance test** compares adjusted Fréchet targets and minimised risks. The **radial test** compares the distributions of squared distances from the groupwise targets, divided by their conditional means. The **angular test** compares conditional distributions through regions defined by geodesic angles. They answer different questions: agreement of adjusted targets and risks still permits different radial shapes, and agreement of radial laws still permits different directional structure.

The code uses two independent groups and a scalar predictor. In the main experiments both groups have a uniform predictor on `[0,1]`. Four scenarios are generated separately:

| Scenario in the output | What changes between groups? |
|---|---|
| `null` | Neither conditional response distribution changes. |
| `mean_risk` | The adjusted target and the amount of variation change. |
| `radial` | Radial concentration and tails change while the generating targets and risks agree. |
| `directional` | Directions change while the generating targets, risks and radial laws agree. |

The unequal-predictor experiment uses a mixture of 10% uniform and 90% Beta(2,5) in group 1, and 10% uniform and 90% Beta(5,2) in group 2. This separates changes in predictor composition from changes in the conditional response distributions.

| Object | Generation and metric | Functions containing the exact generator |
|---|---|---|
| Wasserstein distributions | Responses have 201 equally weighted ordered quantile values. Squared Wasserstein distance is their mean squared difference. Covariate-dependent quantile targets receive bounded, sign-symmetric perturbations; the code checks that generated quantiles remain ordered. | `simulate_wasserstein()` and `simulate_train_eval()` in `R/wasserstein_intrinsic_rigorous_final.R` |
| Positive-definite matrices | Responses are `3 × 3` matrices generated in six log-Cholesky coordinates and mapped back to positive-definite matrices. Target, radial and directional changes are specified in this metric. | `make_spd_data()`, `mu_group_lc()` and `sigma_group()` in `R/spd_log_cholesky_intrinsic_rigorous_final.R` |
| Compositions | Three-component compositions are represented by their square roots on the positive spherical orthant. The generator perturbs a covariate-dependent spherical centre along geodesics; distances and fitted targets use the spherical metric. | `simulate_compositional_data()`, `generate_one()` and `sample_direction()` in `R/compositional_sphere_intrinsic_rigorous_final.R` |

The `full` defaults are:

| Setting | Value |
|---|---|
| Evaluation observations per group | 50, 100, 200, 300, 400 |
| Significance level | 0.05 |
| Predictor values for mean–variance and angular testing | 0.25, 0.50, 0.75 |
| Size/power repetitions | 1,000 per scenario and sample size, for each object |
| Unequal-predictor study | 300 evaluation observations per group, 1,000 repetitions |
| Independent radial training observations per group | `ceiling(m^1.6)`, where `m` is the evaluation sample size |
| Descriptive profiles and classification experiments | 100 repetitions each; the profiles use 41 predictor values from 0.10 to 0.90 |
| Mean–variance Gaussian draws | 1,200 |
| Radial Brownian-bridge draws and intervals | 20,000 draws; 8,192 intervals |
| Angular weighted chi-squared draws | 5,000 |
| Permutations in the main competitor runner | 999 |

The numerical draws approximate the test's null distribution; they are separate from the repetitions used to estimate size and power. Regression uses the fixed feature transformations defined in each object driver. The radial scale and angular probabilities are smoothed in the scalar predictor. Full radial experiments use independent training observations; the smaller smoke settings are software checks and do not satisfy the full study design.

### Comparisons with existing methods

| Proposed test or comparison question | Competitor and its role |
|---|---|
| Mean–variance | Covariate-adjusted distance-based redundancy analysis (`dbRDA`), which tests group differences in coordinate means. |
| Radial | Cramér–von Mises (`CvM`) permutation test applied to the **same fitted residuals** as the proposed test. |
| Angular / conditional distributions | Random-feature conditional independence testing (`RCIT`), using its published moment approximation. |
| Marginal comparisons | Unadjusted Fréchet ANOVA and random-feature maximum mean discrepancy (`MMD`). The object drivers also retain their energy-test confounding summaries. |

Mean-focused, radial, conditional and marginal procedures have different null hypotheses. For example, rejection by an unadjusted method under unequal predictor distributions is not evidence of a conditional difference. The output records the relevant scenario and method separately. `R/literature_comparators.R` contains the implementations and literature references; the RCIT settings use 5 response features and 100 predictor features, and MMD uses 64 random features.

### Additional mean–variance and radial sensitivity experiments

Stages 4–6 use paired data: each proposed test and its corresponding competitor receive the same evaluation observations, and both radial procedures use the same fitted residuals. All three objects follow the effect grid in `R/sensitivity_generators.R::t12_effect_grid()`:

- Mean–variance: a null, risk strengths `0.025, 0.05, 0.10, 0.20`, and location strengths `0.10, 0.20, 0.40, 0.80`.
- Radial: a null and strengths `0.25, 0.50, 0.75, 1.00` at widths `0.20, 0.40, 0.50`. Widths 0.20 and 0.40 give concentrated changes; width 0.50 gives a broader change. The baseline squared radius is uniform on `[0.7,1.3]`; the perturbed distributions retain mean one.

There are 22 effect settings and five evaluation sample sizes per object. The saved full protocol uses **1,000 paired repetitions per cell for Wasserstein and matrices, and 200 for compositions**. They are collected together under `results/full/sensitivity/`; summaries retain the actual repetition counts, Wilson intervals and paired differences. The native C routine accelerates the compositional optimisation without replacing the statistical procedure. These stages add sensitivity comparisons for the first two tests; angular comparisons come from stages 1–3.

## Which script does what?

Only the three top-level scripts are intended as entry points. They locate and load the files in `R/` automatically.

| Script | Responsibility |
|---|---|
| [`run_simulations.R`](run_simulations.R) | Selects `smoke` or `full`, runs stages 1–6, sets output locations and worker counts, prevents duplicate stage writers and checks completion markers. |
| [`run_slurm.sh`](run_slurm.sh) | Runs the full stages as a Slurm array, with at most one active task. |
| [`reproduce_figures.R`](reproduce_figures.R) | Reads completed full results, checks the required design and counts, and creates summary CSVs, LaTeX tables, and PNG/PDF figures. It does not simulate new data. |

Every file below is in `R/` and is required by those entry points.

| File | Responsibility |
|---|---|
| `wasserstein_intrinsic_rigorous_final.R` | Wasserstein generation, three tests, size/power, descriptive profiles, classification and unequal-predictor experiments. |
| `spd_log_cholesky_intrinsic_rigorous_final.R` | The corresponding experiments for log-Cholesky matrices. |
| `compositional_sphere_intrinsic_rigorous_final.R` | The corresponding experiments for spherical compositions. |
| `intrinsic_limit_critical_values.R` | Shared Gaussian, projected Brownian-bridge and weighted chi-squared calculations. |
| `simulation_design_helpers.R` | Task seeds, environment settings, rejection summaries and method-specific null/alternative labels. |
| `literature_comparators.R` | Competitor methods and their critical values. |
| `run_competitor_benchmarks.R` | Runs competitors for each object, then combines the completed objects and matching proposed-test results. |
| `sensitivity_generators.R` | Effect grid, data generation and exact radial-distribution formulas for the paired sensitivity studies. |
| `mean_variance_radial_methods.R` | Loads the original routines into an isolated environment and applies them to sensitivity data. |
| `run_mean_variance_radial.R` | Wasserstein and matrix sensitivity tasks, parallel execution, checkpoints, paired summaries and plots. |
| `compositional_sensitivity_methods.R` | Connects the compositional generator and original methods to the faster numerical routines. |
| `run_compositional_sensitivity.R` | Compositional sensitivity tasks, persistent workers, checkpoints and partial-progress exports. |
| `test12_fast_comparators.R` | Faster permutation calculations for the compositional sensitivity comparisons. |
| `test12_fast_sphere.R` | Builds and loads the C optimiser using `R CMD SHLIB`. |
| `t12_fast_sphere.c` | Signed-weight spherical optimisation; compiled automatically in R's temporary directory. |

## Steps to reproduce the full outcome

### 1. Obtain the code and prepare R

Clone the repository, or extract the supplied ZIP, and enter its root:

```bash
git clone https://github.com/Satarupa3671/DTI-Frechet-Supervised-Testing.git
cd DTI-Frechet-Supervised-Testing
```

Requirements are **R, ggplot2 and a C compiler compatible with R**. The smoke run supplied with this update used R 4.4.2. Cairo is preferred for PDF fonts; the reporting script falls back to the standard R PDF device when it is unavailable. No script installs packages automatically.

```bash
# On HiPerGator, first load the intended R module:
module load R

# Install once, if needed, using the same R installation as the batch jobs:
Rscript --vanilla -e 'install.packages("ggplot2", repos="https://cloud.r-project.org")'

# Check the R version and plotting package:
Rscript --vanilla -e 'cat(R.version.string,"\n"); stopifnot(requireNamespace("ggplot2",quietly=TRUE)); print(packageVersion("ggplot2"))'
```

Omit `module load R` on a local machine without modules. If necessary, install packages in a personal library and export `R_LIBS_USER` for the batch jobs. The compositional smoke stage tests the C compiler. On Windows, use `SIM_CORES=1` and the Rtools version matching R; multi-worker runs use Linux/macOS process workers.

### 2. Run the smoke check

```bash
SIM_CORES=2 Rscript --vanilla run_simulations.R smoke
```

This runs all six stages and writes fresh output under `results/smoke/`, leaving `smoke_outputs/` unchanged. A successful run prints `Finished stage 1.` through `Finished stage 6.` and exits with status zero. To check one stage, append its number:

```bash
SIM_CORES=2 Rscript --vanilla run_simulations.R smoke 6
```

Smoke runs use small, object-specific sizes and repetition counts. The comparator merger therefore skips proposed-result overlays with incompatible smoke settings; this is expected and does not skip execution of the proposed tests. The full settings agree across the main proposed and competitor experiments. Smoke rejection proportions are sanity-check examples, not size/power estimates for the paper.

### 3. Run all six full stages

On Slurm:

```bash
sbatch run_slurm.sh
```

The launcher requests 40 CPUs, 320 GB and 68 hours **per array task**, with at most one task active at a time (`--array=1-6%1`). Each worker uses one numerical-library thread. Add the account/partition options required by your site; `R_MODULE` can select a different R module. For a smaller allocation, for example:

```bash
sbatch --cpus-per-task=8 --mem=64G run_slurm.sh
```

`SIM_CORES` defaults to the allocation and must not exceed it. Requested resources and the time limit do not guarantee completion; unfinished work can be resumed from checkpoints. Do not launch full simulations on a cluster login node.

| Stage | Experiment | Drivers executed |
|---|---|---|
| 1 | Wasserstein: three tests and competitors | Wasserstein driver, then `run_competitor_benchmarks.R wasserstein` |
| 2 | Matrices: three tests and competitors | Matrix driver, then `run_competitor_benchmarks.R spd` |
| 3 | Compositions: three tests and competitors | Compositional driver, then `run_competitor_benchmarks.R composition` |
| 4 | Wasserstein sensitivity | `run_mean_variance_radial.R wasserstein` |
| 5 | Matrix sensitivity | `run_mean_variance_radial.R spd` |
| 6 | Compositional sensitivity | `run_compositional_sensitivity.R composition` |

On a sufficiently resourced local machine or an existing compute allocation:

```bash
SIM_CORES=8 Rscript --vanilla run_simulations.R full
# Or run only one stage:
SIM_CORES=8 Rscript --vanilla run_simulations.R full 4
```

Keep the default scientific settings for paper reproduction. `FULL_REJECTION_REPS`, `FULL_PROFILE_REPS`, `FULL_CLASSIFICATION_REPS`, `COMPETITOR_REFERENCE_DRAWS`, `COMPETITOR_PERMUTATIONS` and `T12_REPS` override counts if explicitly set. `T12_TASK_LIMIT` deliberately produces a partial compositional run. Unset these overrides before a standard full run; the reporting script rejects incomplete or reduced-count paper inputs.

### 4. Confirm completion and resume if necessary

Slurm logs are `dti_JOBID_STAGE.log` and `.err` in the repository root. Each successful stage ends with `Finished stage N.`. The object and competitor folders have `RUN_COMPLETED` files; each sensitivity folder has `COMPLETE.rds`. The collector also checks planned rows and settings, so a completion marker alone does not establish that results match the paper protocol.

To resubmit one interrupted stage:

```bash
sbatch --array=6 run_slurm.sh
# Local equivalent:
SIM_CORES=2 Rscript --vanilla run_simulations.R full 6
```

Unchanged runs reuse matching checkpoints. Do not edit method code or scientific settings during a run: checkpoints record the code and configuration and refuse incompatible resumes. Do not run the same stage twice simultaneously, or run competitor stages 1–3 concurrently because they update a shared combined table. If a killed process leaves an empty `results/full/.stage_N.lock` directory, remove that directory only after confirming the job has stopped. Keep the checkpoints. A partial stage is reported as incomplete, not successful.

### 5. Collect full results and build figures and tables

After all six full stages complete:

```bash
Rscript --vanilla reproduce_figures.R
```

This reads `results/full/`, verifies the required studies and creates `publication/`. It neither reruns simulations nor edits the manuscript. Missing or incomplete inputs cause a clear failure; finish the indicated stage and rerun the command. The final paper displays require full results; the collector deliberately does not promote smoke results to publication figures.

## Where to find the results

Generated files follow this structure for both `full` and `smoke` modes:

```text
results/full/
├── three_tests/
│   ├── wasserstein_theorem_aligned_output/
│   ├── spd_log_cholesky_positive_control_output/
│   ├── compositional_sphere_positive_control_output/
│   └── competitors_full/
└── sensitivity/
    ├── wasserstein/
    ├── spd/
    └── composition/
```

The smoke object folders have `_smoke_output` suffixes and the competitor folder is `competitors_smoke`. All object drivers write `figures/` and `tables/`. Sensitivity folders contain `paired_raw_results.csv`, `rejection_summary.csv`, `paired_rejection_differences.csv`, `effect_grid.csv`, `task_grid.csv` and their figures. Run manifests record settings and code versions; raw rows retain task identifiers and seeds.

`publication/processed/` contains collected numerical results; `publication/tables/` contains CSV and LaTeX tables; `publication/figures/` contains general comparison plots. `publication/manuscript_assets/` contains the assembled manuscript assets. In its `comparisons/` subfolder, the key displays include:

- `main_wasserstein_proposed_size_power.pdf`: all three proposed tests under the common null and feature-specific alternatives.
- `main_wasserstein_risk_radial_sensitivity.pdf`: mean–variance and radial sensitivity, with the angular competitor comparison.
- `supplement_spd_feature_progression.pdf` and `supplement_comp_feature_progression.pdf`: how the three tests respond across predictor values.
- `supplement_spd_risk_radial_directional_comparison.pdf` and `supplement_comp_risk_radial_directional_comparison.pdf`: corresponding competitor comparisons.

Object figures are copied to `publication/manuscript_assets/{wass,spd,comp}/figures/`, retaining their filenames. This includes data-generation panels 1a–1c and additional size/power, profile, classification and unequal-predictor displays. The asset inventory is written to `publication/audits/manuscript_asset_inventory.csv`.

To install the generated simulation assets in a separate manuscript folder, copy the contents of `publication/manuscript_assets/` into its `Figures_paper/` directory. The `comparisons/`, `wass/`, `spd/` and `comp/` paths then match the current main and supplementary LaTeX. For example, after setting `MANUSCRIPT_DIR` to the manuscript folder:

```bash
: "${MANUSCRIPT_DIR:?Set MANUSCRIPT_DIR to the manuscript folder first}"
mkdir -p "$MANUSCRIPT_DIR/Figures_paper"
cp -R publication/manuscript_assets/. "$MANUSCRIPT_DIR/Figures_paper/"
```

Review the regenerated figures before submission; this step updates simulation assets, not manuscript text or ADNI figures. Do not substitute the saved smoke examples. A root `source_registry.csv` can optionally redirect the collector to completed result folders **inside this repository**; preserve the results' manifests and completion files. Earlier layouts using `results/full/composition/composition/` must be relocated to the sensitivity path or registered explicitly before collection.

## Saved smoke examples and reproducibility

`smoke_outputs/` contains seven small CSV summaries and five plots covering the three objects, proposed tests, competitors and paired sensitivity studies. `sessionInfo.txt` records the software used for the refreshed examples. The smoke command above reproduces complete fresh runs; the saved examples are selected outputs, not the full checkpoint trees.

Seeds are assigned to tasks independently of worker scheduling. The three-test drivers use L'Ecuyer-CMRG and the sensitivity generators use explicitly seeded Mersenne-Twister streams. Use matching R and package versions for closest numerical agreement; a different BLAS, compiler or platform can change floating-point results. Reports use actual counts and include Monte Carlo uncertainty. The `.gitignore` keeps generated results, logs, R session files and compiled objects out of Git, while retaining the small examples.
