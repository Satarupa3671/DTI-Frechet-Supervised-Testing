# Adversarial regression tests: recovery must not write into its input, and
# a saved task must contain its planned target's exact proposed/comparator pair.
source("R/test12_methods.R")
source("R/test12_generators.R")
source("R/run_test12_sensitivity.R")
source("R/export_test12_checkpoints.R")

must_fail <- function(expression) {
  stopifnot(inherits(try(force(expression), silent = TRUE), "try-error"))
}
scratch <- tempfile("t12-guard-")
input <- file.path(scratch, "input")
dir.create(input, recursive = TRUE)
must_fail(t12_recovery_arguments(c(input, file.path(input, "missing"))))
stopifnot(!dir.exists(file.path(input, "missing")))
previous_wd <- getwd()
setwd(scratch)
must_fail(t12_recovery_arguments(c("input", "input/relative_missing")))
setwd(previous_wd)
stopifnot(!dir.exists(file.path(input, "relative_missing")))
if (.Platform$OS.type == "unix") {
  alias <- file.path(scratch, "alias")
  stopifnot(file.symlink(input, alias))
  must_fail(t12_recovery_arguments(c(input, file.path(alias, "symlink_missing"))))
  must_fail(t12_recovery_arguments(c(input,
    file.path(scratch, "missing", "..", "alias", "dotdot_missing"))))
  stopifnot(!dir.exists(file.path(input, "symlink_missing")),
            !dir.exists(file.path(input, "dotdot_missing")))
}

Sys.setenv(T12_MODE = "smoke", T12_REPS = "2", SIM_CORES = "1",
           SLURM_CPUS_PER_TASK = "0")
cfg <- t12_configuration()
effects <- t12_effects_for_mode(cfg)
tasks <- t12_task_grid(cfg, effects)
task <- tasks[1L, , drop = FALSE]
rows <- data.frame(task_id = rep(task$task_id, 2L),
                   target = c("test1", "test1"),
                   method = c("proposed_test1", "adjusted_dbrda"),
                   effect_id = rep(task$effect_id, 2L),
                   n_index = rep(task$n_index, 2L),
                   replicate = rep(task$replicate, 2L),
                   n_eval_per_group = rep(task$n_per_group, 2L))
checkpoint_dir <- file.path(scratch, "checkpoints", "tasks")
dir.create(checkpoint_dir, recursive = TRUE)
path <- file.path(checkpoint_dir, "fixture.rds")
fingerprint <- "guard-fixture"
save_fixture <- function(rows) saveRDS(list(fingerprint = fingerprint,
  task_ids = task$task_id, rows = rows), path)
save_fixture(rows)
valid <- t12_read_checkpoints(dirname(checkpoint_dir), fingerprint, tasks,
                              effects = effects)
stopifnot(identical(valid$finished, task$task_id))
rows$target <- c("test1", "test2")
rows$method <- c("proposed_test1", "proposed_test2")
save_fixture(rows)
must_fail(t12_read_checkpoints(dirname(checkpoint_dir), fingerprint, tasks,
                               effects = effects))
rows$target <- c("test2", "test2")
rows$method <- c("proposed_test2", "residual_cvm")
save_fixture(rows)
must_fail(t12_read_checkpoints(dirname(checkpoint_dir), fingerprint, tasks,
                               effects = effects))
message("test_checkpoint_guards.R: path isolation and manifest-target checks passed.")
