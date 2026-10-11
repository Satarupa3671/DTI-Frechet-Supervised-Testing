# Verification — 9 October 2026

## Executed checks

The package was tested locally on macOS arm64 with R 4.4.2 and ggplot2 3.5.2.
The included C source built with the R-configured compiler and loaded through
registered native symbols. HiPerGator will compile its own Linux library;
no macOS binary is shipped. Run the environment preflight with the same R module
you will use for the submitted job.

All following checks passed:

- Configuration: 200 full repetitions, all 22 effects, five evaluation sizes,
  22,000 paired tasks, 1200/20000/8192/999 reference settings, CPU-allocation
  validation and disjoint task seed coordinates.
- Comparators: exact equality of observed and all 999 permuted reference
  statistics, final probabilities and RNG state against the original functions;
  ties, unequal sizes, degenerate observations and rank-deficient designs.
- Native optimizer: positive and signed weights, warm and cold starts,
  coincident observations, cancellation and invalid-input checks; direct
  objective/stationarity verification and a complete fitted nuisance curve.
- Isolated compositional methods: preserved original function bodies and
  interfaces; finite mean–variance and radial results; independent training
  sizes; exactly identical radial score vectors supplied to both methods;
  explicit numerical-optimization diagnostics; no Test 3 invocation.
- Native end-to-end runner: deterministic serial/parallel equality excluding
  elapsed times; five-task partial stop, two-worker restart and complete fresh
  run; checkpoints unchanged on another compatible restart; changed scientific
  settings refused; failures never converted into nonrejections.
- Recovery: every available partial row retained, outcome-independent balanced
  prefix selected, actual counts and status labels checked. The actual v1 smoke
  checkpoint recovered all 12 tasks/24 method rows and both complete repetitions.
  Source checkpoint files were not rewritten.
- Adversarial guards: relative/nonexistent output paths, symlink aliases,
  `missing/../alias` and parent-directory collisions cannot write into the
  source; inconsistent target/method pairs are rejected against the manifest.
- One compositional fixture for each test ran with the full 1200 Gaussian,
  20000 projected-bridge, 8192-interval and 999-permutation budgets at m=50,
  including the radial training size N=523.
- R parsing and shell syntax validation; two-worker compositional-only smoke
  run; visual inspection of the overlaid comparison figure and its explicit
  smoke-only warning.

## Independent numerical review

An independent reviewer checked the native implementation against the original
R optimizer on 80 ordinary signed/degenerate fixtures and 150 additional
boundary/signed fixtures. Maximum fitted-point differences were approximately
1.16e-8 and 9.12e-9, respectively. Input-error behavior agreed on the tested
cases. The reviewer also challenged checkpoint pairing, recovery destination
isolation, cached result handling and export cadence. Identified path and
pair-validation issues were repaired and regression-tested before packaging.

The four immutable legacy snapshots have the hashes in
`LEGACY_SOURCE_MD5.csv`; their definitions were not rewritten. Native optimizer
source hash: `58013263a3dd7df4a096a73c701328a8`.

## Limits of verification

Numerical agreement is not bitwise identity across compilers, platforms or
BLAS implementations. Reproducible seeds and worker-count independence were
tested within this environment; using the same R module and backend on restart
is required. Native calculations can differ from the previous R implementation
at floating-point precision, so new and old results are not silently combined.

The optimizer is still a multi-start numerical solver. Stationarity and a
finite audit net do not certify a global minimum or the theorem's shrinking
objective-gap condition. The acceleration preserves, rather than removes,
that limitation. Comparator hypotheses and exchangeability qualifications are
stated in `DESIGN.md`.

The enclosed smoke run uses two repetitions, m=20 and reduced numerical draws.
It establishes execution and bookkeeping only, not size, power or superiority.
No new full 40-worker production run was executed locally. The supplied SLURM
logs establish time-limit cancellation of the old compositional job, not a
runtime guarantee for this new package. Performance measurements and their
scope are in `PERFORMANCE.md`.
