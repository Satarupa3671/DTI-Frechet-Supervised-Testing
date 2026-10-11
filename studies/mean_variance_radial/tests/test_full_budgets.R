# One fixture per test and geometry at FULL numerical reference budgets.
# This verifies the full execution path, not Monte Carlo size or power.
source("R/test12_methods.R")
source("R/test12_generators.R")
source("R/run_test12_sensitivity.R")
Sys.unsetenv(c("T12_MODE", "T12_REPS", "SIM_CORES", "SLURM_CPUS_PER_TASK"))
cfg <- t12_configuration()
effects <- t12_effect_grid()
for (geometry in c("wasserstein", "spd", "composition")) {
  core <- t12_load_core(geometry, getwd(), cfg,
                        file.path(tempdir(), paste0("full-budget-", geometry)))
  bridge <- t12_bridge_seed(geometry)
  t12_warm_bridge(core, geometry, cfg, bridge)
  # Null and local radial fixtures exercise both data/training interfaces.
  for (effect_id in c(1L, 14L)) {
    effect <- effects[effects$effect_id == effect_id, , drop = FALSE]
    seeds <- list(test1_reference = t12_task_seed(geometry, effect_id, 1, 1, 2),
                  comparator = t12_task_seed(geometry, effect_id, 1, 1, 3),
                  bridge_reference = bridge)
    evaluation <- t12_generate(core, geometry, 50L, effect,
                                t12_task_seed(geometry, effect_id, 1, 1, 0))
    training <- if (effect$target == 2L) t12_generate(
      core, geometry, ceiling(50^1.6), effect,
      t12_task_seed(geometry, effect_id, 1, 1, 1)) else NULL
    result <- t12_run_pair(core, geometry, effect$target, evaluation, training,
                           cfg, seeds)
    stopifnot(nrow(result) == 2L, all(is.finite(result$statistic)),
              all(is.finite(result$p_value)), !anyNA(result$reject))
  }
  message("Full reference-budget fixtures passed: ", geometry)
}
