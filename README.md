# DTI-Fréchet Supervised Testing

This is the **code-and-smoke GitHub release** for supervised homogeneity testing
with distribution-valued, positive-definite matrix, and compositional responses.
It includes the current R implementations, literature competitors, Slurm
launchers, required native C source, method documentation, reporting scripts,
and saved small example runs. **No full simulation results, partial production
results, production checkpoints, manuscript figures, clinical data, or Git
history are included.** Your existing full results remain outside this release.

Start here: this is one upload folder, with three clearly identified studies
and one common location for saved examples. Duplicate historical repositories
and superseded development packages have been left out.

## 1. Folder map and which code to use

```text
DTI-Frechet-Supervised-Testing/
  README.md                         setup, methods, running and sharing
  studies/
    three_tests/                    Tests 1–3 and literature competitors
    mean_variance_radial/            Test 1–2 sensitivity: Wasserstein/SPD
    compositional_fast/              latest fast Test 1–2 composition code
  examples/smoke/                    saved small runs, one copy per example
  scripts/                          convenient root-level run commands
  R/                                publication reporting and figure builders
  config/source_registry.csv        expected paths after full runs finish
  docs/                             interpretation and reporting instructions
  tests/                            reporting tests
  SOURCE_MANIFEST.csv               file sizes and SHA-256 checksums
```

Within each study, `R/` contains the implementation, `scripts/` contains the
Slurm/local launchers, and `tests/` contains focused checks. The sensitivity
studies retain `R/legacy/` because their loaders reuse the original test functions;
these are necessary dependencies, not additional studies to run. The fast
compositional study also contains `src/t12_fast_sphere.c` and its design and
performance notes in `docs/`.

Use `three_tests` for the complete mean–variance/radial/angular experiment on
all three objects. Use `mean_variance_radial` for the additional Wasserstein/SPD
effect-strength comparisons, and `compositional_fast` for their compositional
counterpart. Do not run both the older compositional sensitivity implementation
and the fast one and pool their results. The latter is the current runner.

## 2. Statistical questions and competitors

The three proposed procedures retain the names **mean–variance**, **radial**,
and **angular**. They provide different information rather than interchangeable
tests of the same feature:

| Procedure | What is compared | Reference distribution |
|---|---|---|
| Mean–variance, Test 1 | Adjusted Fréchet targets and optimized squared-distance risks | Plug-in Gaussian influence-function law over a predictor grid |
| Radial, Test 2 | Marginal law of standardized squared metric distances, after groupwise target/scale estimation | Combined supremum/integrated discrepancy and projected Brownian-bridge law |
| Angular, Test 3 | Conditional probabilities of selected intrinsic angular events | Plug-in spectral weighted-chi-squared law |

Test 2 uses independent nuisance-training observations in each data repetition.
It is not a covariate-indexed residual-law test. A finite collection of angular
events does not establish sensitivity against every possible distributional
alternative.

The three-test study includes adjusted distance-based redundancy analysis
(dbRDA), marginal Fréchet ANOVA, same-fitted-score Cramér–von Mises (CvM),
RCIT with the published HBE approximation, and random-feature MMD. Unadjusted
energy is a marginal-law comparison in the unequal-predictor experiment.
The sensitivity study compares mean–variance with adjusted dbRDA and radial
with the CvM test of the exact same fitted scores.

These comparisons must retain their method-specific nulls. dbRDA focuses on
coordinate mean regression; Fréchet ANOVA, MMD, and energy do not adjust for
covariates. CvM's score permutations do not automatically have exact
finite-sample exchangeability after separate nuisance fitting. Wasserstein
quantile coordinates and log-Cholesky SPD coordinates are isometric for the
implemented metrics. Compositional coordinate competitors instead use chordal
square-root distance, while the proposed procedures use spherical geodesic
distance. Their inferential targets need not coincide.

The spherical angular example is outside the CAT(0) theorem. Spherical
Tests 1–2 use numerical intrinsic optimization, not a certified global solver.
The native backend speeds up that same optimizer; it does not remove its
theoretical qualification. See [method discussion](docs/STUDIES_AND_METHODS.md),
[benchmark algorithms](studies/three_tests/docs_benchmark_methods.md), and
[verified method references](studies/three_tests/REFERENCES.md).

## 3. Data generation and study settings

The primary study generates Wasserstein responses as valid quantile functions,
SPD responses through inverse log-Cholesky coordinates, and compositions by
squaring positive spherical responses componentwise. Each object has a common-law
null, mean/risk change, radial-law change with matched means/risks, and directional
change preserving the preceding features. A separate unequal-predictor experiment
distinguishes conditional and marginal comparisons. Exact generator coefficients,
covariate bases, radial laws, and directions are in the three main R scripts.

The sensitivity study varies risk-only and weak-location effects for Test 1,
and narrow/broad moment-matched radial perturbations for Test 2. It retains all
strengths, including cases that favor a competitor. Details are in
[Wasserstein/SPD sensitivity design](studies/mean_variance_radial/docs/DESIGN.md)
and [compositional sensitivity design](studies/compositional_fast/docs/DESIGN.md).

| Full-mode setting | Three-test study | Wasserstein/SPD sensitivity | Fast compositional sensitivity |
|---|---:|---:|---:|
| Evaluation observations per group | 50, 100, 200, 300, 400 | same | same |
| Independent rejection repetitions per cell | 1,000 | 1,000 | 200 |
| Profile/classification repetitions | 100 each | not a separate stage | not a separate stage |
| Test 1 Gaussian draws | 1,200 | 1,200 | 1,200 |
| Test 2 bridge draws | 20,000 | 20,000 | 20,000 |
| Equal bridge intervals | 8,192 | 8,192 | 8,192 |
| Test 3 spectral draws | 5,000 | Test 3 not run | Test 3 not run |
| Radial training sample per group | ceiling(m^1.6) | same | same |

Numerical reference draws are separate from independent data repetitions.
The sensitivity competitors use 999 permutations. The benchmark study's MMD,
energy, and other competitor reference settings are recorded separately; the
proposed Test 3's 5,000 draws do not apply to every competitor. Exported variables
can change budgets, but a changed configuration must use a new output directory.

Seeds are explicitly assigned to tasks, with separate geometry/study namespaces
and recorded pairing. Checkpoints make compatible jobs resumable. Read actual
manifests and valid denominators, not a filename alone, when describing a run.
Rejection proportions must be interpreted alongside null rejection and Monte
Carlo uncertainty. Evidence ratios/IQRs and classification errors are distinct
summaries, not interchangeable power estimates or universal performance rankings.

## 4. Installation

Use Linux for the HiPerGator runs. R 4.4 or later is recommended for this release;
the reporting code was checked with R 4.4.2 and ggplot2 3.5.2. Install `ggplot2`
once in the user library for the same R module used by your batch job:

```bash
module load R                 # omit for a local R installation
Rscript --vanilla -e 'install.packages("ggplot2", repos="https://cloud.r-project.org")'
Rscript --vanilla -e 'stopifnot(requireNamespace("ggplot2", quietly=TRUE)); sessionInfo()'
```

The native compositional optimizer needs R's configured C compiler, not Rcpp.
Check before submission:

```bash
(cd studies/compositional_fast && Rscript --vanilla R/check_environment.R)
```

The default `T12_FAST_BACKEND=native` fails explicitly if compilation is unavailable.
`reference` selects the slower R implementation; `auto` explicitly permits a
reported fallback. Use the same R version/backend when resuming checkpoints.

## 5. Smoke examples: included outputs and fresh runs

Saved examples are in `examples/smoke/`:

| Example | Folder |
|---|---|
| Proposed tests on all three objects | `three_tests/wasserstein/`, `three_tests/spd/`, `three_tests/composition/` |
| Literature benchmarks on all three objects | `three_tests/competitors/` |
| Wasserstein/SPD sensitivity | `mean_variance_radial/wasserstein/`, `mean_variance_radial/spd/` |
| Latest fast compositional sensitivity | `compositional_fast/composition/` |

These folders contain example CSVs, figures, LaTeX tables where produced, small
checkpoints, manifests, and completion records. They are **software demonstrations,
not full-run scientific evidence**. The saved benchmark smoke rows have two
repetitions; they are not paired with the proposed smoke runs because the core
smoke grids differ. The fast compositional example uses two repetitions and
20 evaluation observations per group in its represented cells.

Open the [benchmark example graphic](examples/smoke/three_tests/competitors/figure_competitor_comparison.png)
or [fast compositional summary](examples/smoke/compositional_fast/composition/rejection_summary.csv).
The [smoke example guide](docs/SMOKE_EXAMPLES.md) links to more displays.

From this upload folder, run one small example or all of them:

```bash
bash scripts/run_smoke.sh three_tests
bash scripts/run_smoke.sh mean_variance_radial
bash scripts/run_smoke.sh compositional_fast
# Or run all three groups in sequence:
bash scripts/run_smoke.sh all
```

New smoke outputs go to `runs/smoke/`, never into the saved examples. The root
launcher defaults to two workers; use `SIM_CORES=1 bash scripts/run_smoke.sh all`
on a single-core machine. Running `all` invokes several tests and is not an
instantaneous syntax-only check. Smoke budgets differ intentionally from full
mode. A smoke `COMPLETE.rds`/`RUN_COMPLETED` means its small task grid finished.

## 6. Full runs on HiPerGator: 40 workers

No full outputs are bundled. Generate them with these commands from the root:

```bash
(cd studies/three_tests && sbatch scripts/run_hipergator_40cores.sh)
(cd studies/mean_variance_radial && \
  sbatch --array=1-2%1 scripts/run_test12_hipergator.sh)
(cd studies/compositional_fast && sbatch scripts/run_composition_hipergator.sh)
```

The first job runs all three objects. The second deliberately selects only
Wasserstein/SPD; the third is the current compositional sensitivity runner.
The first two are arrays throttled to one geometry at a time. Each task requests
40 CPUs, 320 GB, and 68 hours; these are requests, not runtime guarantees. The
supplied launchers send END/FAIL email to `bhattacharjee.sa@ufl.edu`. Add any
account/QoS options required by your own allocation. Separate submissions use
separate allocations: submit sequentially if you want at most 40 cores in total.

Environment values take precedence. For example, from the relevant study folder:

```bash
# Three-test study:
sbatch --export=ALL,SIM_CORES=40,DTI_OUTPUT_ROOT=/your/scratch/three_tests \
  scripts/run_hipergator_40cores.sh
# Wasserstein/SPD sensitivity:
sbatch --array=1-2%1 \
  --export=ALL,SIM_CORES=40,T12_REPS=1000,T12_OUTPUT_ROOT=/your/scratch/test12 \
  scripts/run_test12_hipergator.sh
# Compositional sensitivity:
sbatch --export=ALL,SIM_CORES=40,T12_REPS=200,T12_OUTPUT_ROOT=/your/scratch/compfast \
  scripts/run_composition_hipergator.sh
```

| Setting | Meaning |
|---|---|
| `SIM_CORES` | Worker processes; defaults to allocated CPUs, 40 in Slurm |
| `DTI_SIM_MODE` | Three-test mode, `full` by default |
| `DTI_OUTPUT_ROOT` | Three-test output base, otherwise that study's `results/` |
| `FULL_REJECTION_REPS` | Three-test data repetitions, 1,000 by default |
| `FULL_PROFILE_REPS`, `FULL_CLASSIFICATION_REPS` | Three-test budgets, 100 each |
| `T12_MODE` | Sensitivity mode, `full` by default |
| `T12_REPS` | Sensitivity budget, 1,000 in v1 or 200 in fast compositions |
| `T12_OUTPUT_ROOT` | Sensitivity output base, otherwise that study's `results/` |
| `T12_FAST_BACKEND` | Compositional native/reference/auto backend |

One numerical-library thread is used inside each worker to avoid oversubscription.
`OMP_NUM_THREADS=40` is not a substitute for 40 Monte Carlo workers. The production
three-test launcher rejects diagnostic mode unless explicitly permitted by
`ALLOW_NONFULL_RUN=1`. Configuration/source checks prevent incompatible restarts.

## 7. Outputs, progress, and restarting

Default full outputs are generated under each study's `results/` directory:

- `studies/three_tests/results/`: the three object-specific output folders and
  `competitors_full/`.
- `studies/mean_variance_radial/results/test12_full_v1/`: Wasserstein/SPD results.
- `studies/compositional_fast/results/test12_full_v2_fast/composition/`: the current
  compositional sensitivity results.

Raw CSVs retain decisions, statistics, seeds, applicability and available timing
information. Summary CSVs retain actual denominators, Monte Carlo uncertainty,
and comparisons; figures/tables are saved in their associated output directories.
Sensitivity outputs include matched-score hashes, paired differences, effect/task
grids, source hashes, session information, and completion records.

Monitor `squeue -u "$USER"` and the submission-directory logs. Three-test logs are
`slurm_JOBID_ARRAYID.out/.err`; sensitivity logs are `test12_JOBID_ARRAYID.log/.err`;
fast compositional logs are `compfast_JOBID.log/.err`. Progress/checkpoints appear
during execution. Final completion requires `RUN_COMPLETED` (three-test) or
`COMPLETE.rds` (sensitivity), not merely a partial CSV or an unfinished log.

Resubmit the same output location, code, R version, backend and scientific
configuration to resume compatible checkpoints. Do not merge runs after changing
repetition counts or scientific settings; use a new directory. Never delete
checkpoints to clear a stale lock. Confirm the prior job is no longer active
before removing only its exact lock directory or using the documented lock-reset
option. The fast compositional runner saves task progress and bounded-interval
partial exports; its C code retains the numerical optimizer and tolerances.

## 8. Checks and Wasserstein source provenance

Quick checks that do not run a full experiment:

```bash
(cd studies/three_tests && Rscript --vanilla tests/test_full_sim_configuration.R)
(cd studies/three_tests && Rscript --vanilla tests/test_seed_registry.R)
(cd studies/mean_variance_radial && Rscript --vanilla tests/test_configuration.R)
(cd studies/compositional_fast && Rscript --vanilla tests/test_configuration.R)
Rscript --vanilla tests/test_reporting.R
Rscript --vanilla scripts/verify_release.R
```

Additional generator, comparator, pairing, checkpoint, and native/reference
equivalence checks are in each study's `tests/`. Some run numerical fixtures and
take longer. The native C source is needed for those checks and actual fast runs.

The authenticated original Wasserstein R source is included as a single
provenance dependency, not as a second historical package. From its study folder:

```bash
Rscript --vanilla tools/verify_wasserstein_provenance.R provenance/original_wasserstein.R
```

This parses and compares generator definitions without executing simulations.
Production simulation R/C code was copied unchanged for this release. Relocation,
run wrappers, documentation and the reporting input registry are packaging changes.
The reporter's output-path guard also protects the new study/example directories.

## 9. Rebuild publication figures after full simulations finish

The reporting code is included, but its full inputs are intentionally absent.
Do **not** substitute smoke outputs for them. Once the default full runs above
have completed, the supplied registry points at their expected locations:

```bash
Rscript --vanilla R/report_simulations.R --root . --output publication
bash scripts/build_manuscript_illustrations.sh
```

For custom scratch outputs, edit the relative paths in `config/source_registry.csv`
or collect the outputs under the expected relative study locations first. The
report requires completed studies and the registered full grids; reduced or
changed-budget experiments require a corresponding explicit reporting change.
It writes normalized summaries, comparative figures/tables and provenance
information under `publication/`. The second command adds the latest main and
supplement evidence displays to `publication/manuscript_assets/comparisons/`.
See [reporting details](docs/REPORTING_GUIDE.md) and [table instructions](docs/TABLES_GUIDE.md).

## 10. Upload to GitHub

Upload **this folder only**, not the earlier full-results archive. Generated
`studies/**/results/`, `runs/`, `publication/`, compiled binaries and private
environment files are ignored; saved `examples/smoke/` are included. This release
contains no large full-result CSVs and does not need their Git LFS rules.

For a fresh extraction and an empty GitHub repository:

```bash
git init
git add .
git status --short                 # inspect before committing
git commit -m "Add simulation code, Slurm scripts and smoke examples"
git branch -M main
git remote add origin https://github.com/YOUR_ACCOUNT/DTI-Frechet-Supervised-Testing.git
git push -u origin main
```

Replace `YOUR_ACCOUNT`. For an existing checkout/remote, inspect its status and
history first; do not force-push or replace its origin automatically. No commit
or remote modification was performed in preparing this ZIP. No software license
is invented: choose one if you wish to permit public reuse. Private clinical
observations, credentials, and the previously completed full studies must remain
outside this code-and-smoke upload.
