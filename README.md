# DTI-Fréchet Supervised Testing

Simulation code and archived results accompanying work on supervised tests of homogeneity for object-valued responses. The three procedures compare (1) global Fréchet regression targets and adjusted risks, (2) distributions of standardized squared-distance residuals, and (3) conditional probabilities of intrinsic angular events. The simulations use distribution-valued responses under quadratic Wasserstein distance, 3 × 3 SPD matrices under log-Cholesky distance, and three-part compositions under spherical geodesic distance.

This repository contains **simulated data products only**; it does not contain subject-level diffusion tensor imaging data. The spherical angle-based illustration is outside the paper's CAT(0) theorem. Its numerical results are an exploration, not a theorem-backed validation. The compositional global Fréchet fits use a numerical optimizer whose global objective gap has not been certified.

## Contents

| Path | Contents |
| --- | --- |
| `simulations/wasserstein_intrinsic_rigorous_final.R` | Wasserstein generator, tests, figures, and tables |
| `simulations/spd_log_cholesky_intrinsic_rigorous_final.R` | Log-Cholesky SPD generator, tests, figures, and tables |
| `simulations/compositional_sphere_intrinsic_rigorous_final.R` | Compositional-sphere generator, tests, figures, and tables |
| `simulations/intrinsic_limit_critical_values.R` | Shared numerical evaluation of the limiting reference laws |
| `simulations/test_full_sim_configuration.R` | Static checks of the three full-run configurations and parallel execution paths |
| `scripts/run_smoke.R` | Small end-to-end runs without changing the full-run scripts |
| `results/full/` | Archived full-run figures, tables, manifests, R session information, R objects, and checkpoints where available |
| `results/smoke/` | End-to-end demonstration outputs and run logs |

Each output directory contains a `run_manifest.csv` that records its actual settings and a `RUN_COMPLETED` marker when the script finished. Files under `tables/` include raw replicate-level CSV files as well as summaries and LaTeX tables; `figures/` holds the saved illustrations. Checkpoints are intermediate restart state, not additional independent experiments.

## Requirements and execution

Install R and `ggplot2` (for example, `install.packages("ggplot2")`). The scripts use base R for their other numerical work and load the shared helper from the same directory. The archived `session_info.txt` files identify the R and package versions used for the retained runs. Work on a Unix-like system for process-fork parallelism; on Windows the simulation code may use one worker.

To check the full-run settings without executing the long experiments, run `Rscript --vanilla simulations/test_full_sim_configuration.R`.

From the repository root, make a quick end-to-end demonstration with:

```sh
Rscript --vanilla scripts/run_smoke.R
```

To run just one example, append `wasserstein`, `spd`, or `compositional`. The runner uses isolated temporary copies, selects the scripts' smoke configurations, checks for completion, and stores each new run under `results/smoke_reruns/` with a unique run identifier. The packaged demonstration outputs remain in `results/smoke/` and are not overwritten. These small runs check execution; their rejection frequencies are **not** publication estimates.

Each publication script selects its full configuration internally. To start a full run, for example:

```sh
SIM_CORES=30 Rscript --vanilla simulations/spd_log_cholesky_intrinsic_rigorous_final.R
```

Use `SIM_CORES` to select parallel Monte Carlo workers when the host has sufficient cores and memory. Run the other two scripts by substituting their filenames. The scripts write new result directories beside themselves in `simulations/`; those generated directories are ignored by Git to avoid silently replacing the archived results. Compare the new `run_manifest.csv` and output tables with the archive before copying new results into `results/full/`. Full SPD and compositional runs can take substantial time and memory. The shared reference-law draws are numerical approximations distinct from independent repetitions of simulated data.

The currently packaged full-run scripts specify 200 repetitions per scenario and evaluation size, 100 profile repetitions, 100 classification repetitions, evaluation sizes 50, 100, 200, 300, and 400 per group, and respectively 1,200, 20,000, and 5,000 numerical draws for the three reference laws. Their Brownian-bridge grid uses 8,192 intervals. **Read each archived manifest rather than assuming these settings describe every archived result.** In particular, the archived Wasserstein rejection study contains 1,000 repetitions and its classification study contains 200; its recorded script checksum does not match the latest packaged Wasserstein script. The exact source snapshot for that run is unavailable here, so exact bit-for-bit regeneration of that archive is not asserted. The helper with the archived Wasserstein checksum is retained in `simulations/archive/` for provenance. The SPD and compositional archived script and helper checksums match the packaged versions.

## Interpretation and provenance

The full-run tables report empirical rejection proportions, Monte Carlo standard errors, pointwise and global evidence, and descriptive classification results. Classification and unequal-predictor comparisons are ancillary illustrations, not alternative reference laws for the three supervised tests. The individual `run_manifest.csv` files are the authoritative record of sample sizes, numerical draw counts, seeds, worker counts, and output provenance. Paths in manifests refer to the original computing environment and need not exist on a new machine.

The repository name refers to the motivating DTI application. The present package is limited to reproducible simulation code and outputs; it neither redistributes clinical data nor runs the real-data analysis. No reuse license is included at this stage.
