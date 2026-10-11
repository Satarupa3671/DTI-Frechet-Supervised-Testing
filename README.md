# DTI Fréchet Supervised Testing

Code for reproducing the paper's mean-variance, radial and angular tests and comparisons for Wasserstein distributions, log-Cholesky SPD matrices and spherical compositions. Only the required code, this README and small smoke examples are included; full results are not bundled.

## Three commands

Run these from the repository root:

```bash
# 1. Small sanity check for every object, test and comparison
SIM_CORES=2 Rscript --vanilla run_simulations.R smoke

# 2. Full paper experiments on HiPerGator
sbatch run_slurm.sh

# 3. Collect completed full results and reproduce figures/tables
Rscript --vanilla reproduce_figures.R
```

Requirements: R (4.4.2 was used for the saved runs), `ggplot2`, and Linux/macOS for multi-worker runs. Install `ggplot2` once with `install.packages("ggplot2")`. The fast compositional sensitivity study compiles its included C source using `R CMD SHLIB`; a compatible C compiler/R development toolchain is required. Nothing is installed automatically. On HiPerGator, the launcher loads the R module; install packages for that R version before submitting. On Windows use `SIM_CORES=1` and a compatible compiler.

## Full runs and parallel execution

`run_slurm.sh` requests **40 CPUs**, 320 GB and 68 hours per array task, with completion/failure email to `bhattacharjee.sa@ufl.edu`. The six tasks run sequentially, each using up to 40 process workers with one numerical-library thread per worker. Completion time depends on the cluster and experiment; the time request is not a runtime guarantee.

| Stage | Experiment |
|---|---|
| 1 | Wasserstein: all three tests and competitors |
| 2 | SPD: all three tests and competitors |
| 3 | Composition: all three tests and competitors |
| 4 | Wasserstein: paired mean-variance/radial sensitivity comparisons |
| 5 | SPD: paired mean-variance/radial sensitivity comparisons |
| 6 | Composition: fast paired mean-variance/radial sensitivity comparisons |

Select one stage with `sbatch --array=6 run_slurm.sh`, or locally with `Rscript --vanilla run_simulations.R smoke 6`. Logs are `dti_JOB_STAGE.log` and `.err`. Slurm notifications depend on the cluster mail service.

Full three-test studies use group sizes 50, 100, 200, 300 and 400; 1,000 rejection-study repetitions per cell; 100 profile and 100 classification repetitions. Tests 1–3 use 1,200, 20,000 and 5,000 null-law draws respectively, with 8,192 bridge intervals. The separate paired sensitivity experiments use 1,000 repetitions for Wasserstein/SPD and 200 for compositions. Actual counts and Monte Carlo uncertainty are retained in the output.

Explicit environment settings override defaults: `SIM_CORES`, `FULL_REJECTION_REPS`, `FULL_PROFILE_REPS`, `FULL_CLASSIFICATION_REPS`, `COMPETITOR_REFERENCE_DRAWS`, `COMPETITOR_PERMUTATIONS` and `T12_REPS`. Leave scientific settings unchanged for paper reproduction. Task seeds do not depend on worker scheduling; use the same R/package versions for closest numerical agreement. The paper reporting step requires the complete full design and manuscript repetition counts.

Restart an interrupted, unchanged sensitivity run by resubmitting its stage; it reads its saved checkpoints. Start fresh directories for this streamlined release: old packages' checkpoint fingerprints are not compatible. Do not run one stage twice simultaneously. After a killed job, remove its empty `.stage_N.lock` only after confirming that no matching job is running.

## Where outputs go

- `results/smoke/`: freshly generated sanity-check outputs.
- `results/full/three_tests/`: object-specific figures/tables plus competitor results.
- `results/full/sensitivity/{wasserstein,spd}/`: paired comparison summaries and figures.
- `results/full/composition/composition/`: fast compositional comparison outputs.
- `publication/`: collected CSV/LaTeX tables, PNG/PDF figures and manuscript assets; latest comparison displays are in `publication/manuscript_assets/comparisons/`.

The reporting script includes the expected input paths. If completed results are relocated, an optional root `source_registry.csv` can override them; paths must remain inside the repository. Smoke results are not accepted as paper evidence. Generated full outputs, logs and compiled objects are excluded from Git.

## What is included

`R/` is the only code folder: three object simulation scripts, their shared helpers, the competitor runner, two sensitivity drivers and their required routines/C source. The top-level `reproduce_figures.R` combines the result collectors and all manuscript figure/table builders. There are no archived versions, duplicate core scripts, test folders or extra documentation folders.

Comparators include adjusted distance-based redundancy analysis, Fréchet ANOVA, same-score residual Cramér–von Mises permutation testing, RCIT with its published moment approximation, and marginal random-feature MMD. Their null hypotheses differ: mean-focused tests are not general distribution tests, and marginal comparisons do not establish conditional differences under predictor imbalance. Algorithm references and statistical roles are documented in the code. The positively curved spherical angular experiment remains outside the manuscript's CAT(0) guarantee; numerical signed-weight spherical fits do not certify a global minimum.

`smoke_outputs/` contains **seven small summary CSVs and five example plots**, covering all objects, all three tests and competitors. They are software sanity-check examples, not estimates of publication-level size or power. Run the smoke command above to generate complete fresh examples, including checkpoints, without changing these saved files.
