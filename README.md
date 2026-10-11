# DTI Fréchet Supervised Testing

Code for reproducing the paper's mean-variance, radial and angular tests and comparisons for Wasserstein distributions, log-Cholesky SPD matrices and spherical compositions. Only the required code, this README and small smoke examples are included; full results are not bundled.

## Which script does what?

Use these **three entry points**; they load or launch the other files automatically. Do not run the helper files individually.

| Script | Role | When to use it |
|---|---|---|
| `run_simulations.R` | Runs the six experiments below in `smoke` or `full` mode, sets output paths and worker counts, and prevents simultaneous writes to one stage. | Local smoke checks, or one selected experiment inside a compute allocation. |
| `run_slurm.sh` | Submits stages 1–6 as a sequential Slurm array; each stage calls `run_simulations.R full STAGE`. | Full reproduction on HiPerGator with 40 allocated CPUs per stage. |
| `reproduce_figures.R` | Collects and checks all completed full results, calculates summaries and Monte Carlo uncertainty, and writes the main/supplement figures and tables. It does not generate new simulation data. | After all six full stages have completed successfully. |

The files below are all in `R/`. They are retained because the entry points depend on them.

| File | What it implements |
|---|---|
| `wasserstein_intrinsic_rigorous_final.R` | Distribution-valued data generation under the quadratic Wasserstein metric; all three proposed tests; feature displays, evidence profiles, size/power, classification and unequal-predictor studies. |
| `spd_log_cholesky_intrinsic_rigorous_final.R` | The corresponding three-test experiments for SPD matrices under the log-Cholesky metric. |
| `compositional_sphere_intrinsic_rigorous_final.R` | The corresponding three-test experiments for square-root compositions with intrinsic spherical distances. |
| `run_competitor_benchmarks.R` | Runs the existing-method benchmarks for a selected object, combines completed object results, and joins compatible proposed-method summaries for comparison. |
| `literature_comparators.R` | Implements the comparison methods and their reference calculations. |
| `intrinsic_limit_critical_values.R` | Shared Gaussian, projected Brownian-bridge and weighted chi-squared reference calculations for Tests 1–3. |
| `simulation_design_helpers.R` | Shared reproducible task seeds, environment settings, Monte Carlo summaries and method-specific null/alternative labels. |
| `run_mean_variance_radial.R` | Executes the paired mean-variance/radial sensitivity experiments used for Wasserstein and SPD; manages parallel tasks, checkpoints, summaries and comparison plots. |
| `mean_variance_radial_methods.R` | Loads the original testing routines without executing their full drivers and applies the proposed and comparison methods to the paired sensitivity data. |
| `sensitivity_generators.R` | Defines the prespecified sensitivity alternatives and generates the paired data for all three object types. |
| `run_compositional_sensitivity.R` | Executes the faster compositional mean-variance/radial sensitivity experiment, including persistent workers, checkpoints and progress exports. |
| `compositional_sensitivity_methods.R` | Connects the compositional sensitivity generator to the original tests and the faster numerical routines. |
| `test12_fast_comparators.R` | Faster equivalent permutation calculations for the paired comparison methods. |
| `test12_fast_sphere.R` | Compiles, loads and connects the native spherical optimizer used by the fast compositional sensitivity experiment. |
| `t12_fast_sphere.c` | C implementation of that signed-weight spherical optimizer. It is compiled automatically, not run separately. |

## Steps to reproduce the full outcome

### 1. Extract the package and prepare R

Upload the ZIP to HiPerGator and extract it into a fresh working directory. Then enter the repository root—the directory containing this README and `run_slurm.sh`:

```bash
unzip DTI-Frechet-Supervised-Testing_Minimal.zip
cd DTI-Frechet-Supervised-Testing
module load R
Rscript --vanilla -e 'stopifnot(requireNamespace("ggplot2", quietly=TRUE)); cat(R.version.string, "\n")'
```

Requirements are R, `ggplot2`, and a C compiler/development toolchain compatible with `R CMD SHLIB`. R 4.4.2 was used for the saved runs. If `ggplot2` is missing, install it once for the same R module before proceeding:

```bash
Rscript --vanilla -e 'install.packages("ggplot2", repos="https://cloud.r-project.org")'
```

If the default R library is not writable, install to a personal library and export its path through `R_LIBS_USER` before submitting; the batch jobs must use that same library. No packages are installed by the simulation scripts. Linux/macOS support multi-worker execution; on Windows use `SIM_CORES=1` and a compatible compiler.

### 2. Run the small sanity check

On a local machine or a small compute allocation, run:

```bash
SIM_CORES=2 Rscript --vanilla run_simulations.R smoke
```

This runs **all six stages**, including all three object types, the three proposed tests, the competitors and the fast C-backed compositional sensitivity study. Successful execution ends with `Finished stage 6.` and exit status zero. Fresh outputs go to `results/smoke/`; the saved files in `smoke_outputs/` are not changed. To check only the native compositional stage, use `SIM_CORES=2 Rscript --vanilla run_simulations.R smoke 6`.

Smoke settings are deliberately small and are not publication-level size/power estimates. The compiler requirement concerns stage 6; the standard compositional three-test driver in stage 3 is an R implementation.

### 3. Submit all full experiments

From the same repository root:

```bash
SIM_CORES=40 sbatch run_slurm.sh
```

The submission prints an array job ID. The launcher requests **40 CPUs**, 320 GB and 68 hours per stage, with completion/failure email to `bhattacharjee.sa@ufl.edu`. The `%1` array setting runs one stage at a time. Each uses up to 40 process workers and one numerical-library thread per worker. Do not start full experiments directly on a cluster login node.

| Stage | Experiment | Drivers called, in order |
|---|---|---|
| 1 | Wasserstein: all three tests and competitors | Wasserstein driver, then competitor runner with `wasserstein` |
| 2 | SPD: all three tests and competitors | SPD driver, then competitor runner with `spd` |
| 3 | Composition: all three tests and competitors | Compositional driver, then competitor runner with `composition` |
| 4 | Wasserstein: paired mean-variance/radial sensitivity | `run_mean_variance_radial.R wasserstein` |
| 5 | SPD: paired mean-variance/radial sensitivity | `run_mean_variance_radial.R spd` |
| 6 | Composition: fast paired mean-variance/radial sensitivity | `run_compositional_sensitivity.R composition` |

Stages 1–3 supply the directional comparisons as well as mean-variance and radial results. Stages 4–6 add the finer mean-variance/radial sensitivity comparisons; they do not replace the three-test experiments. The full outcome requires **all six stages**.

### 4. Confirm completion or restart an interrupted stage

Wait until all six array tasks finish successfully. Logs are `dti_JOBID_STAGE.log` and `.err`; look for `Finished stage N.` in each stage's log. Completion markers are `RUN_COMPLETED` in each proposed object output and the combined competitor folder, and `COMPLETE.rds` in each sensitivity output. The reporting step additionally checks the manifests and planned result rows, so a marker alone is not sufficient.

To restart only stage 6, for example:

```bash
SIM_CORES=40 sbatch --array=6 run_slurm.sh
```

All study drivers support compatible checkpoints. Resubmitting an unchanged stage reuses them. Start fresh output directories for this streamlined release: older packages' checkpoint fingerprints are not compatible. Do not run one stage twice simultaneously. If a killed job leaves `results/full/.stage_N.lock`, remove **only that empty lock directory**, and only after confirming no matching job is running. Do not remove the checkpoints. Runtime depends on the cluster and experiment; the requested time limit is not a completion guarantee.

### 5. Generate the paper's figures and tables

After all six full stages succeed, run the following with the same R module/library on a suitable compute allocation:

```bash
Rscript --vanilla reproduce_figures.R
```

This command reads the full results, checks completeness, and generates the collected main/supplement outputs under `publication/`. It does **not** rerun the simulations or edit the manuscript LaTeX files. A missing or incomplete study stops the reporting step; complete/resume the indicated stage and rerun this command. Smoke results are deliberately not accepted as paper inputs.

For a full run outside Slurm, use `SIM_CORES=40 Rscript --vanilla run_simulations.R full` only on a machine/allocation with sufficient resources; append a stage number to run just that stage. Omit `40` or reduce it when fewer CPUs are available.

## Settings required for paper reproduction

Full three-test studies use group sizes 50, 100, 200, 300 and 400; 1,000 rejection-study repetitions per cell; 100 profile and 100 classification repetitions. Tests 1–3 use 1,200, 20,000 and 5,000 null-law draws respectively, with 8,192 bridge intervals. The separate paired sensitivity experiments use 1,000 repetitions for Wasserstein/SPD and 200 for compositions. Actual counts and Monte Carlo uncertainty are retained in the output.

Explicit environment settings override defaults: `SIM_CORES`, `FULL_REJECTION_REPS`, `FULL_PROFILE_REPS`, `FULL_CLASSIFICATION_REPS`, `COMPETITOR_REFERENCE_DRAWS`, `COMPETITOR_PERMUTATIONS` and `T12_REPS`. Leave scientific settings unchanged for paper reproduction. Task seeds do not depend on worker scheduling; use the same R/package versions for closest numerical agreement. The paper reporting step requires the complete full design and manuscript repetition counts.

## Where outputs go

- `results/smoke/`: freshly generated sanity-check outputs.
- `results/full/three_tests/wasserstein_theorem_aligned_output/`: Wasserstein three-test figures, tables and underlying results.
- `results/full/three_tests/spd_log_cholesky_positive_control_output/`: SPD three-test outputs.
- `results/full/three_tests/compositional_sphere_positive_control_output/`: compositional three-test outputs.
- `results/full/three_tests/competitors_full/`: per-object and combined competitor results and comparison plots.
- `results/full/sensitivity/{wasserstein,spd}/`: paired comparison summaries and figures.
- `results/full/composition/composition/`: fast compositional comparison outputs.
- `publication/`: collected CSV/LaTeX tables, PNG/PDF figures and manuscript assets; latest comparison displays are in `publication/manuscript_assets/comparisons/`.

Inside each proposed object output, `figures/` contains the data-generation illustrations, evidence profiles, size/power and additional study figures; `tables/` contains numerical summaries and LaTeX tables. Sensitivity folders contain paired raw results, rejection summaries and comparison figures. The final `publication/` folder includes `processed/`, `figures/`, `tables/` and `manuscript_assets/`; latest main/supplement comparison displays are in `publication/manuscript_assets/comparisons/`. Use the generated PNG/PDF figures and CSV/LaTeX tables to populate the manuscript and supplement.

The reporting script includes the expected input paths. If completed results are relocated, an optional root `source_registry.csv` can override them; paths must remain inside the repository. Keep manifests and completion markers with the corresponding results. Generated full outputs, logs and compiled objects are excluded from Git.

## What is included

`R/` is the only code folder: three object simulation scripts, their shared helpers, the competitor runner, two sensitivity drivers and their required routines/C source. The top-level `reproduce_figures.R` combines the result collectors and all manuscript figure/table builders. There are no archived versions, duplicate core scripts, test folders or extra documentation folders.

Comparators include adjusted distance-based redundancy analysis, Fréchet ANOVA, same-score residual Cramér–von Mises permutation testing, RCIT with its published moment approximation, and marginal random-feature MMD. Their null hypotheses differ: mean-focused tests are not general distribution tests, and marginal comparisons do not establish conditional differences under predictor imbalance. Algorithm references and statistical roles are documented in the code. The positively curved spherical angular experiment remains outside the manuscript's CAT(0) guarantee; numerical signed-weight spherical fits do not certify a global minimum.

`smoke_outputs/` contains **seven small summary CSVs and five example plots**, covering all objects, all three tests and competitors. They are software sanity-check examples, not estimates of publication-level size or power. Run the smoke command above to generate complete fresh examples, including checkpoints, without changing these saved files.
