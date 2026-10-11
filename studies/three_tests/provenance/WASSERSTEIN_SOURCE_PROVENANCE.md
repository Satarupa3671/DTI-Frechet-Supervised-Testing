# Wasserstein source provenance

The user-supplied original is
`/Users/bhattacharjee.sa/Documents/Codex/dti/ple/outputs/wasserstein_intrinsic_rigorous_final.R`.
The packaged source is `R/wasserstein_intrinsic_rigorous_final.R`, relative to
the package root. Their SHA-256 and MD5 hashes are recorded separately in
[source_hashes.csv](source_hashes.csv). The original was authenticated at
`2026-10-05T04:07:59Z`; the packaged snapshot was refreshed at
`2026-10-05T04:42:09Z` after the reporting-only truth-status and Wilson-interval
revision. The verifier still checks every normalized DGM definition against
the authenticated original. The complete scripts have different hashes.

The packaged revision adds or updates orchestration, checkpoints, comparator
integration, Monte Carlo budgets and reporting, and the shared seed design.
The intended scientific data-generating mechanism is retained. This statement
is checked separately from complete-file hashing: neither different script
hashes nor a matching selected function alone establish DGM invariance.
This code-only release includes a byte-identical copy of the authenticated
original as `provenance/original_wasserstein.R`. It is not modified by the
verifier and is retained solely for portable source comparison.

Run from the package root:

```bash
Rscript --vanilla tools/verify_wasserstein_provenance.R provenance/original_wasserstein.R
```

On another machine, supply the original file's new location:

```bash
Rscript --vanilla tools/verify_wasserstein_provenance.R /path/to/original/wasserstein_intrinsic_rigorous_final.R
```

The verifier uses only base/recommended R. It checks the original MD5 with
`tools::md5sum` and checks SHA-256 when `sha256sum`, `shasum`, or `openssl` is
available. Missing SHA-256 tools are reported explicitly; an original-hash
mismatch is an error. A missing original is also an error, because the function
comparison cannot then be performed. Moving the original without changing its
bytes is permitted by the positional path argument.

Both files are parsed without running their top-level code. The verifier
compares normalized parsed definitions, including arguments and bodies, for
the core DGM functions. It also compares the entire fixed DGM-support block
from `M` through `GLOBAL_CORRECT_SPEC`, covering the quantile grid, weights,
orthonormal directions, filler amplitude, analysis basis, scenario definitions,
and runtime moment/monotonicity checks. Comments and formatting are ignored;
changed expressions, constants, missing functions, or reordered support code
fail clearly. This is source-invariance evidence, not a proof of every
statistical null or asymptotic theorem.

The packaged full-file hash is a dated snapshot. The verifier reports a later
full-file change and still checks the DGM definitions against the authenticated
original. Add `--require-snapshot` to make any packaged full-file hash change
an error. Normalized DGM comparison remains mandatory in either mode. Do not
refresh the original hashes to make an unreviewed source change pass.

Separate executable checks of metric validity, generated objects, null labels,
seed uniqueness, and paired evaluation-data replay belong to the package's
test suite. Source comparison does not replace those checks or a mathematical
audit of the simulation design.
