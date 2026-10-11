# Checks for the code-and-smoke upload

The current simulation R/C source was copied unchanged from the completed source
packages. Study directories were renamed for a single coherent upload layout;
the root run wrapper, README, input registry and reporting output-path guard were
adapted to that layout. Duplicate historical packages and all full/partial
production outputs were excluded. Each saved smoke example appears once.

Checks completed on this organized folder:

- All 62 R source files parse, and all nine shell scripts pass `bash -n`.
- The three-test full-configuration and seed-registry checks pass.
- Both sensitivity configuration/CPU/uncertainty checks pass.
- The authenticated Wasserstein source and normalized DGM match checks pass.
- The reporting unit tests pass after adapting the output-path protection.
- The native compositional environment preflight compiles successfully.
- A fresh `bash scripts/run_smoke.sh compositional_fast` finishes all twelve
  paired smoke tasks with two workers and saves its completion record.
- Root README and saved-example links resolve to included files.

The fresh validation output is a local ignored run, not bundled as a duplicate
of the saved examples. The upload contains no generated full-results directory,
full-run CSVs/checkpoints, Git history, clinical observations or compiled binaries.
All source/example files are hashed in `SOURCE_MANIFEST.csv`; verify them with
`Rscript --vanilla scripts/verify_release.R`. The manifest cannot hash itself.

These are software/packaging checks, not a new full simulation or a mathematical
validation of the inferential guarantees. Method-specific nulls, finite-sample
uncertainty, spherical geometry, and numerical optimization qualifications in
the main README remain applicable. No Git commit or remote change was made.
