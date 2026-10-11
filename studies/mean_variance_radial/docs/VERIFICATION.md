# Verification record — 6 October 2026

This record concerns implementation checks. It is not a completed production
simulation or evidence of a favorable ranking.

The naming follow-up retains **mean–variance (Test 1)** and **radial (Test 2)**
in the public documentation, CSV labels, and figure titles and legends. All
three smoke studies were rerun after this change. Their statistics, p-values,
decisions, seeds, score hashes, and deterministic diagnostics exactly match
the preceding smoke run; only display labels and wall-clock timings differ.
The method-interface tests also pass, including the public-name aliases.
Internal method identifiers and output filenames remain unchanged.

The following checks passed when the archive was prepared:

1. **Configuration and seed injection.** `tests/test_configuration.R` checks
   all full settings, 22 effects, 110,000 paired tasks per object, every actual
   full-study task seed across all three objects and four task streams,
   disjoint bridge seeds, CPU allocation checks, and Wilson intervals at
   observed rejection proportions 0, 0.5, and 1.
2. **Generators.** `tests/test_generators.R` checks input validation,
   preservation and specification of the RNG, deterministic repeats, response
   shapes, monotone quantiles, SPD validity, positive spherical coordinates,
   unit norm, geodesic distance identities, exact radial mass and first moments,
   CDF monotonicity/continuity, moment/separation formulas, and truth labels.
3. **Conditional-loss specification.**
   `tests/test_population_loss_representation.R` checks all 22 generator rows
   and three fixed response candidates over a 501-point predictor grid against
   the unchanged complete-loss feature libraries. Largest absolute projection
   errors were approximately 1.99e-14 (Wasserstein) and 7.36e-15 (SPD). Spherical
   conditional laws are independent of X, so their conditional loss is constant
   in X. These are numerical checks supplementing the generator identities,
   not empirical proofs of an asymptotic theorem.
4. **Unchanged methods and paired scores.** `tests/test_methods.R` checks
   structural equality of the original method formals and bodies, isolated
   loading before the automatic-driver markers, preserved environment state,
   all object/test interfaces, finite outputs, N=ceiling(m^1.6) training,
   matching residual-score hashes, no comparator refitting, and no Test 3 test
   invocation. Test 3 test functions are replaced by failure stubs in this
   harness. Separate file MD5 checks confirm all six legacy snapshots exactly
   match the original package; see `LEGACY_SOURCE_MD5.csv`.
5. **Parallel reproducibility and restart behavior.** `tests/test_runner.R`
   executes complete tiny all-object studies with one and two workers and
   verifies identical statistics, p-values, decisions, seeds, hashes, truth
   labels, and deterministic diagnostics. Wall-clock timings are deliberately
   excluded from equality. Resuming with a changed worker count leaves
   checkpoint hashes unchanged. Changing the repetition count refuses resume
   and preserves the original manifest. A deliberate task error is returned
   as a failure, never as a nonrejection.
6. **Actual full reference budgets.** `tests/test_full_budgets.R` passed one
   Test 1 and one Test 2 fixture for each object at m=50, with independent
   N=ceiling(50^1.6) Test 2 training. These fixtures used 1200 Gaussian draws,
   20000 bridge draws, 8192 intervals, and 999 permutations; all outputs were
   finite. They do not estimate size or power.
7. **Packaged smoke study.** All three objects completed a two-worker smoke
   run: six effects, two repetitions, m=20, twelve paired tasks per object,
   twenty-four method rows per object. Checkpoints, raw CSVs, summaries,
   same-score hashes, optimizer diagnostics, nine comparison figures, and
   COMPLETE markers were produced. Smoke reference budgets are intentionally
   reduced and explicitly labelled. The results are provided as immutable
   examples under `demo_results/`, separate from fresh server output paths.
8. **Independent audit and shell syntax.** A separate read-only audit checked
   mathematical generator constraints, comparator estimands/exchangeability,
   seeds, failure semantics, source preservation, and restart integrity; its
   substantive checks passed. Both shell launchers pass `bash -n`. Plot
   legends use different line types/shapes as well as colors so coincident
   curves remain identifiable, and captions were visually checked.

The full 330,000-paired-task production study has **not** been run locally.
Actual HiPerGator execution, scheduler resource availability, runtime, and
completion emails remain to be checked on the server. R and package versions
are recorded with each run; reference-budget fixtures are not a substitute for
examining full-study null rejection rates. The spherical optimizer remains a
numerical approximation without a certified global objective-gap bound.

The main/supplement LaTeX sources, previous simulation code/results, and Test 3
were not edited by this package-building task. No old simulation data were
deleted, overwritten, or relabelled as new results.
