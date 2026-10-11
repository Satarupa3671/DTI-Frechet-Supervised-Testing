# Configuration, seed injection, and uncertainty formulas: base-R tests.
source("R/test12_methods.R")
source("R/test12_generators.R")
source("R/run_test12_sensitivity.R")
Sys.unsetenv(c("T12_MODE", "T12_REPS", "SIM_CORES", "T12_BATCH_SIZE",
               "SLURM_CPUS_PER_TASK"))
cfg <- t12_configuration()
stopifnot(cfg$mode == "full", cfg$repetitions == 1000L,
          identical(cfg$n_grid, c(50L, 100L, 200L, 300L, 400L)),
          cfg$gaussian_draws == 1200L, cfg$bridge_draws == 20000L,
          cfg$bridge_intervals == 8192L, cfg$permutations == 999L)
effects <- t12_effects_for_mode(cfg)
tasks <- t12_task_grid(cfg, effects)
stopifnot(nrow(effects) == 22L, nrow(tasks) == 110000L,
          !anyDuplicated(tasks$task_id), sum(effects$family == "null") == 2L)
# Vectorized expression equals t12_task_seed and exhaustively checks the
# actual full-study registry: 330,000 paired tasks times 4 task streams.
all_seeds <- unlist(lapply(1:3, function(g) {
  unlist(lapply(0:3, function(s) {
    as.integer(1000000000 +
      (((((g - 1) * 64 + tasks$effect_id - 1) * 10 + tasks$n_index - 1) *
          10000 + tasks$replicate - 1) * 8 + s))
  }))
}), use.names = FALSE)
stopifnot(!anyNA(all_seeds), !anyDuplicated(all_seeds),
          min(all_seeds) >= 1000000000, max(all_seeds) < 1900000000,
          !any(t12_bridge_seed("wasserstein") %in% all_seeds),
          t12_task_seed("wasserstein", 1, 1, 1, 0) == 1000000000L,
          t12_task_seed("composition", 64, 10, 10000, 7) == 1153599999L)
Sys.setenv(T12_MODE = "smoke", SIM_CORES = "2")
smoke <- t12_configuration()
stopifnot(smoke$repetitions == 2L, smoke$bridge_intervals == 256L,
          nrow(t12_effects_for_mode(smoke)) == 6L)
Sys.setenv(SLURM_CPUS_PER_TASK = "40", SIM_CORES = "41")
stopifnot(inherits(try(t12_configuration(), silent = TRUE), "try-error"))
for (k in c(0, 50, 100)) {
  ci <- t12_wilson(k, 100)
  stopifnot(all(is.finite(ci)), ci[1] >= 0, ci[2] <= 1, ci[1] < ci[2])
}
message("test_configuration.R: full design, seeds, CPU checks, and Wilson intervals passed.")
