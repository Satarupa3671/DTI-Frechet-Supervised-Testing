################################################################################

# Simulation mode is controlled by the calling environment.  DTI_SIM_MODE may
# be "full", "fast", "smoke", or "default".  Legacy flags are honored when
# DTI_SIM_MODE is absent; otherwise the publication-scale full run is used.
configure_simulation_mode <- function(default = "full") {
  requested <- tolower(trimws(Sys.getenv("DTI_SIM_MODE", "")))
  legacy <- c(
    smoke = identical(Sys.getenv("SMOKE_SIM", "0"), "1"),
    fast = identical(Sys.getenv("FAST_SIM", "0"), "1"),
    full = identical(Sys.getenv("FULL_SIM", "0"), "1")
  )
  if (!nzchar(requested)) {
    if (sum(legacy) > 1L) {
      stop("Set at most one legacy simulation-mode flag to 1.")
    }
    requested <- if (any(legacy)) names(legacy)[which(legacy)] else default
  }
  if (!requested %in% c("full", "fast", "smoke", "default")) {
    stop("DTI_SIM_MODE must be one of: full, fast, smoke, default.")
  }
  Sys.setenv(
    FAST_SIM = if (requested == "fast") "1" else "0",
    FULL_SIM = if (requested == "full") "1" else "0",
    SMOKE_SIM = if (requested == "smoke") "1" else "0"
  )
  invisible(requested)
}
configure_simulation_mode()
# Prevent each forked simulation worker from starting an additional pool of
# BLAS/OpenMP threads.  Nested threading is slower and can exhaust memory on a
# laptop.  Set SIM_CORES before running the script to choose the number of
# independent Monte Carlo workers; otherwise a conservative default is used.
Sys.setenv(
  OMP_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  BLAS_NUM_THREADS = "1"
)
# SPD log-Cholesky positive-control simulations for supervised homogeneity tests
# ------------------------------------------------------------------------------
# This script generates 3 x 3 symmetric positive definite (SPD) matrix responses
# under the log-Cholesky metric.  It is written from scratch and is deliberately
# verbose: every major function states its purpose and the statistical target of
# the resulting figure or table.
#
# Required package: ggplot2.  Everything else is base R.
#
# Main aims:
#   1. Generate genuine SPD-valued responses under the log-Cholesky metric.
#   2. Construct three feature-isolated alternatives:
#        mean_risk   : Fréchet mean and Fréchet risk differ strongly.
#        radial      : independently fitted standardized radial residual CDFs differ strongly.
#        directional : residual angular distributions differ strongly.
#   3. Use the theorem-specific null reference law for every reported test:
#        Test 1 uses a plug-in multivariate-Gaussian influence-function law;
#        Test 2 uses the explicit projected Brownian-bridge limiting law; and
#        Test 3 uses the plug-in spectral law of the angular-cap quadratic form.
#   4. Produce a small number of main-paper plots and tables without clutter.
################################################################################

if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("Package 'ggplot2' is required. Install it with install.packages('ggplot2').")
}
suppressPackageStartupMessages({
  library(ggplot2)
})

# All figures deliberately omit plot titles and subtitles.  This local wrapper
# preserves axis and legend labels while discarding title arguments supplied by
# the plotting functions below.
labs <- function(..., title = NULL, subtitle = NULL) {
  ggplot2::labs(...)
}

# Locate the shared limiting-law implementation relative to this script.  The
# fallback candidates allow the script to be run either from the project root
# or directly from the outputs directory.
script_argument <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
source_file <- tryCatch(
  sys.frame(1L)$ofile,
  error = function(e) NULL
)
script_directory <- if (length(script_argument)) {
  dirname(normalizePath(sub("^--file=", "", script_argument[1L]),
                        mustWork = FALSE))
} else if (!is.null(source_file) && length(source_file) == 1L &&
           nzchar(source_file)) {
  dirname(normalizePath(source_file, mustWork = FALSE))
} else {
  normalizePath(getwd(), mustWork = FALSE)
}

limit_helper_candidates <- unique(c(
  file.path(script_directory, "intrinsic_limit_critical_values.R"),
  file.path(getwd(), "outputs", "intrinsic_limit_critical_values.R"),
  file.path(getwd(), "intrinsic_limit_critical_values.R")
))
limit_helper_path <- limit_helper_candidates[file.exists(limit_helper_candidates)][1L]
if (is.na(limit_helper_path)) {
  stop("Cannot locate intrinsic_limit_critical_values.R relative to the script or working directory.")
}
source(limit_helper_path, local = .GlobalEnv)

simulation_helper_candidates <- unique(c(
  file.path(script_directory, "simulation_design_helpers.R"),
  file.path(getwd(), "R", "simulation_design_helpers.R"),
  file.path(getwd(), "simulation_design_helpers.R")
))
simulation_helper_path <-
  simulation_helper_candidates[file.exists(simulation_helper_candidates)][1L]
if (is.na(simulation_helper_path)) {
  stop(paste(
    "Cannot locate simulation_design_helpers.R relative to the script",
    "or working directory."
  ))
}
source(simulation_helper_path, local = .GlobalEnv)

spd_task_seeds <- function(stage, design = "balanced", n_index = 1L,
                           scenario = 1L, replicate = 1L) {
  setNames(
    vapply(0:6, function(stream) {
      dti_simulation_seed(
        "spd", stage, design = design, n_index = n_index,
        scenario = scenario, replicate = replicate, stream = stream
      )
    }, integer(1L)),
    c("data", "training", "test1_reference", "test2_reference",
      "test3_reference", "residual_comparator", "energy_reference")
  )
}

SPD_DEFAULT_REFERENCE_SEEDS <- spd_task_seeds(
  "null_reference", design = "balanced", n_index = 1L,
  scenario = 1L, replicate = 1L
)

comparison_helper_path <- file.path(
  script_directory, "literature_comparators.R"
)
if (!file.exists(comparison_helper_path)) {
  stop("Cannot locate literature_comparators.R beside the simulation script.")
}
source(comparison_helper_path, local = .GlobalEnv)

# The limiting-law helpers set their own deterministic seeds.  Preserve the
# simulation stream around each call so reference-law simulation cannot cause
# later data-generating replicates to repeat.
with_preserved_random_seed <- function(expression) {
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  force(expression)
}

# Every Monte Carlo task below receives an explicit seed from the common,
# injective seed registry.  L'Ecuyer-CMRG is used so that the declared RNG
# family is also suitable for process-level parallel execution.
RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
set.seed(dti_simulation_seed(
  "spd", "validity", design = "balanced", n_index = 1L,
  scenario = 1L, replicate = 1L, stream = 0L
))

# -----------------------------------------------------------------------------
# Output and Monte Carlo configuration
# -----------------------------------------------------------------------------

SMOKE_SIM <- identical(Sys.getenv("SMOKE_SIM"), "1")
FAST_SIM <- identical(Sys.getenv("FAST_SIM"), "1")
FULL_SIM <- identical(Sys.getenv("FULL_SIM"), "1")
RUN_NONFLAT_VALIDATION <- identical(Sys.getenv("NONFLAT_CAT0_SIM"), "1")
SIMULATION_MODE_FLAGS <- c(
  smoke = SMOKE_SIM,
  fast = FAST_SIM,
  full = FULL_SIM
)
if (sum(SIMULATION_MODE_FLAGS) > 1L) {
  stop("Set at most one of SMOKE_SIM=1, FAST_SIM=1, and FULL_SIM=1.")
}
RUN_MODE <- if (SMOKE_SIM) {
  "smoke"
} else if (FAST_SIM) {
  "fast"
} else if (FULL_SIM) {
  "full"
} else {
  "default"
}
SCRIPT_NAME <- "spd_log_cholesky_intrinsic_rigorous_final.R"
SCRIPT_PATH <- normalizePath(
  file.path(script_directory, SCRIPT_NAME), mustWork = TRUE
)
SCRIPT_CHECKSUM <- unname(tools::md5sum(SCRIPT_PATH))
LIMIT_HELPER_CHECKSUM <- unname(tools::md5sum(
  normalizePath(limit_helper_path, mustWork = TRUE)
))
COMPARISON_HELPER_CHECKSUM <- unname(tools::md5sum(
  normalizePath(comparison_helper_path, mustWork = TRUE)
))
SIMULATION_HELPER_CHECKSUM <- unname(tools::md5sum(
  normalizePath(simulation_helper_path, mustWork = TRUE)
))
R_VERSION_STRING <- R.version.string
RNG_KIND_SIGNATURE <- paste(RNGkind(), collapse = ",")

OUTPUT_DIRECTORY_NAME <- if (FULL_SIM) {
  "spd_log_cholesky_positive_control_output"
} else if (SMOKE_SIM) {
  "spd_log_cholesky_positive_control_smoke_output"
} else if (FAST_SIM) {
  "spd_log_cholesky_positive_control_fast_output"
} else {
  "spd_log_cholesky_positive_control_development_output"
}
OUTPUT_ROOT <- Sys.getenv("DTI_OUTPUT_ROOT", script_directory)
if (!dir.exists(OUTPUT_ROOT)) {
  dir.create(OUTPUT_ROOT, recursive = TRUE, showWarnings = FALSE)
}
OUTDIR <- file.path(OUTPUT_ROOT, OUTPUT_DIRECTORY_NAME)
FIGDIR <- file.path(OUTDIR, "figures")
TABDIR <- file.path(OUTDIR, "tables")
dir.create(FIGDIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABDIR, recursive = TRUE, showWarnings = FALSE)
CHECKPOINT_DIRECTORY <- file.path(OUTDIR, "checkpoints")
dir.create(CHECKPOINT_DIRECTORY, recursive = TRUE, showWarnings = FALSE)
RESET_SIM_CHECKPOINT <- identical(Sys.getenv("RESET_SIM_CHECKPOINT"), "1")
COMPLETION_SENTINEL <- file.path(OUTDIR, "RUN_COMPLETED")
if (file.exists(COMPLETION_SENTINEL)) unlink(COMPLETION_SENTINEL)
NONFLAT_OUTPUT_FILE <- file.path(TABDIR, "nonflat_airm_angle_validation.csv")
if (!RUN_NONFLAT_VALIDATION && file.exists(NONFLAT_OUTPUT_FILE)) {
  unlink(NONFLAT_OUTPUT_FILE)
}

# The default settings are meant to finish in a reasonable time on a laptop.
# FULL_SIM increases Monte Carlo precision. FAST_SIM is for syntax/runtime checks.
if (SMOKE_SIM) {
  CFG <- list(n_show = 30, Breference = 19, Bbridge = 499,
              Bspectral = 99, bridge_grid = 200,
              Bmc = 4, Bprofile = 2, Bclassification = 2, Benergy = 19,
              n_seq = c(30), alpha = 0.05)
} else if (FAST_SIM) {
  CFG <- list(n_show = 80, Breference = 199, Bbridge = 4999,
              Bspectral = 399, bridge_grid = 2048,
              Bmc = 60, Bprofile = 20, Bclassification = 30, Benergy = 199,
              n_seq = c(40, 80), alpha = 0.05)
} else if (FULL_SIM) {
  # Publication run: the three numerical reference-law counts are independent
  # of the repetitions used to estimate rejection and prediction summaries.
  CFG <- list(n_show = 300, Breference = 1200, Bbridge = 20000,
              Bspectral = 5000, bridge_grid = 8192,
              Bmc = dti_environment_integer(
                "FULL_REJECTION_REPS", 1000L, maximum = 10000L
              ),
              Bprofile = dti_environment_integer(
                "FULL_PROFILE_REPS", 100L, maximum = 10000L
              ),
              Bclassification = dti_environment_integer(
                "FULL_CLASSIFICATION_REPS", 100L, maximum = 10000L
              ),
              Benergy = 499, n_seq = c(50, 100, 200, 300, 400), alpha = 0.05)
} else {
  CFG <- list(n_show = 300, Breference = 499, Bbridge = 10000,
              Bspectral = 999, bridge_grid = 4096,
              Bmc = 250, Bprofile = 80, Bclassification = 50, Benergy = 499,
              n_seq = c(50, 100, 200, 300), alpha = 0.05)
}

X_LEVELS <- c(0.25, 0.50, 0.75)
X_PROFILE <- seq(0.10, 0.90, length.out = 41)
P <- 3
Q <- P * (P + 1) / 2
COMPETITOR_PERMUTATIONS <- dti_positive_integer(
  suppressWarnings(as.numeric(Sys.getenv(
    "COMPETITOR_PERMUTATIONS",
    if (SMOKE_SIM) "99" else if (FULL_SIM) "999" else "199"
  ))),
  "COMPETITOR_PERMUTATIONS"
)

# Test 2 follows the rate separation in the manuscript with p = 1 and s = 2:
# sqrt(n_eval) [{log(N)/N}^(1/2) + b^2 + {log(N)/(N b)}^(1/2)] -> 0.
# Taking N_train = ceiling(n_eval^1.6) and b = {log(N)/N}^{1/5} satisfies
# the nonparametric part of this restriction asymptotically.  FULL_SIM is
# therefore intentionally expensive; SMOKE_SIM keeps only a few Monte Carlo
# repetitions and fewer limiting-law draws, not a 50/50 split.
RESIDUAL_TRAIN_EXPONENT <- 1.6
RESIDUAL_SMOOTHNESS <- 2
ANGLE_BW_EXPONENT <- 0.40
ANGLE_BW_CONSTANT <- 0.80
DIAGNOSTIC_BW_EXPONENT <- 0.20

GROUP_COLS <- c("1" = "#1f77b4", "2" = "#ff7f0e")
TEST_COLS <- c("mean/variance" = "#1F4E79",
               "residual" = "#4F7F52",
               "angle-based" = "#7F3C8D")
CLASSIFIER_LABELS <- c(
  target_risk = "mean/variance",
  residual_law = "residual",
  directional = "angle-based"
)
CLASSIFIER_COLS <- setNames(unname(TEST_COLS), unname(CLASSIFIER_LABELS))

# Parallel Monte Carlo configuration.  In a SLURM job, the default is the
# number of CPUs allocated to the single R task.  Outside SLURM, the default is
# at most eight physical cores, leaving one core free.  An explicit SIM_CORES
# value is honored up to the relevant allocation/hardware limit.
positive_integer_prefix <- function(value) {
  if (!length(value) || is.na(value[1L]) || !nzchar(value[1L])) return(NA_integer_)
  match <- regexec("^[[:space:]]*([0-9]+)", value[1L])
  pieces <- regmatches(value[1L], match)[[1L]]
  if (length(pieces) < 2L) return(NA_integer_)
  answer <- suppressWarnings(as.integer(pieces[2L]))
  if (is.na(answer) || answer < 1L) NA_integer_ else answer
}

SLURM_CPU_VARIABLES <- c(
  "SLURM_CPUS_PER_TASK", "SLURM_CPUS_ON_NODE", "SLURM_JOB_CPUS_PER_NODE"
)
SLURM_CPU_CANDIDATES <- vapply(
  SLURM_CPU_VARIABLES,
  function(variable) positive_integer_prefix(Sys.getenv(variable, "")),
  integer(1L)
)
SLURM_CPU_INDEX <- which(!is.na(SLURM_CPU_CANDIDATES))[1L]
SLURM_ALLOCATED_CORES <- if (length(SLURM_CPU_INDEX)) {
  unname(SLURM_CPU_CANDIDATES[SLURM_CPU_INDEX])
} else {
  NA_integer_
}
IN_SLURM <- nzchar(Sys.getenv("SLURM_JOB_ID", "")) ||
  !is.na(SLURM_ALLOCATED_CORES)
DETECTED_PHYSICAL_CORES <- suppressWarnings(parallel::detectCores(logical = FALSE))
if (length(DETECTED_PHYSICAL_CORES) != 1L || is.na(DETECTED_PHYSICAL_CORES) ||
    DETECTED_PHYSICAL_CORES < 1L) {
  DETECTED_PHYSICAL_CORES <- 1L
}
MAX_SAFE_SIMULATION_CORES <- if (IN_SLURM && !is.na(SLURM_ALLOCATED_CORES)) {
  SLURM_ALLOCATED_CORES
} else {
  max(1L, DETECTED_PHYSICAL_CORES - 1L)
}
DEFAULT_SIMULATION_CORES <- if (IN_SLURM && !is.na(SLURM_ALLOCATED_CORES)) {
  min(30L, MAX_SAFE_SIMULATION_CORES)
} else {
  max(1L, min(8L, MAX_SAFE_SIMULATION_CORES))
}
SIMULATION_CORES_TEXT <- Sys.getenv("SIM_CORES", "")
SIMULATION_CORES <- if (nzchar(SIMULATION_CORES_TEXT)) {
  suppressWarnings(as.integer(SIMULATION_CORES_TEXT))
} else {
  DEFAULT_SIMULATION_CORES
}
if (length(SIMULATION_CORES) != 1L || is.na(SIMULATION_CORES) ||
    SIMULATION_CORES < 1L) {
  stop("SIM_CORES must be a positive integer.")
}
if (SIMULATION_CORES > MAX_SAFE_SIMULATION_CORES &&
    !identical(Sys.getenv("SIM_ALLOW_OVERSUBSCRIBE"), "1")) {
  warning("SIM_CORES=", SIMULATION_CORES,
          " exceeds the available SLURM/hardware CPU limit; using ",
          MAX_SAFE_SIMULATION_CORES,
          ". Set SIM_ALLOW_OVERSUBSCRIBE=1 only if intentional.")
  SIMULATION_CORES <- MAX_SAFE_SIMULATION_CORES
}
if (.Platform$OS.type == "windows" && SIMULATION_CORES > 1L) {
  warning("Fork-based parallelism is unavailable on Windows; using one worker.")
  SIMULATION_CORES <- 1L
}

parallel_simulation_lapply <- function(X, FUN) {
  if (!length(X)) return(list())
  workers <- min(SIMULATION_CORES, length(X))
  if (workers <= 1L) return(lapply(X, FUN))
  tasks_per_worker_text <- Sys.getenv("SIM_TASKS_PER_WORKER", "2")
  tasks_per_worker <- suppressWarnings(as.integer(tasks_per_worker_text))
  if (length(tasks_per_worker) != 1L || is.na(tasks_per_worker) ||
      tasks_per_worker < 1L) {
    stop("SIM_TASKS_PER_WORKER must be a positive integer.")
  }
  batch_size <- workers * tasks_per_worker
  batches <- split(seq_along(X), ceiling(seq_along(X) / batch_size))
  result <- vector("list", length(X))
  for (batch_index in seq_along(batches)) {
    take <- batches[[batch_index]]
    current <- parallel::mclapply(
      X[take], FUN, mc.cores = min(workers, length(take)),
      mc.preschedule = TRUE, mc.set.seed = FALSE
    )
    failed <- vapply(current, inherits, logical(1L), what = "try-error")
    if (any(failed)) {
      stop("A parallel simulation worker failed: ",
           as.character(current[[which(failed)[1L]]]))
    }
    result[take] <- current
    message("  completed parallel batch ", batch_index, "/", length(batches),
            " (", max(take), "/", length(X), " tasks)")
  }
  result
}

atomic_save_rds <- function(object, path) {
  temporary <- tempfile("checkpoint_", dirname(path), ".rds")
  saveRDS(object, temporary)
  if (!file.rename(temporary, path)) {
    unlink(temporary)
    stop("Could not atomically write checkpoint: ", path)
  }
  invisible(path)
}

# Run independent tasks in bounded parallel batches and save each completed
# batch.  A stopped run resumes only when the code checksum, task grid, and
# stage-specific configuration match exactly.  The partial CSV is immediately
# inspectable while the full simulation is still running.
checkpointed_parallel_rows <- function(stage, tasks, signature_extra, FUN) {
  if (!is.data.frame(tasks) || !nrow(tasks)) stop("tasks must be nonempty.")
  task_id <- do.call(paste, c(lapply(tasks, as.character), sep = "|"))
  if (anyDuplicated(task_id)) stop("Checkpoint task identifiers are not unique.")
  path <- file.path(CHECKPOINT_DIRECTORY, paste0(stage, "_checkpoint.rds"))
  partial_csv <- file.path(TABDIR, paste0(stage, "_partial.csv"))
  if (RESET_SIM_CHECKPOINT && file.exists(path)) unlink(path)
  signature <- list(
    version = 3L, script_md5 = SCRIPT_CHECKSUM,
    limiting_law_helper_md5 = LIMIT_HELPER_CHECKSUM,
    comparison_helper_md5 = COMPARISON_HELPER_CHECKSUM,
    simulation_design_helper_md5 = SIMULATION_HELPER_CHECKSUM,
    R_version = R_VERSION_STRING, RNG_kind = RNG_KIND_SIGNATURE, stage = stage,
    tasks = tasks, extra = signature_extra
  )
  state <- list(signature = signature, results = list())
  if (file.exists(path)) {
    recovered <- readRDS(path)
    if (!is.list(recovered) || !identical(recovered$signature, signature) ||
        !is.list(recovered$results)) {
      stop("Incompatible checkpoint for stage '", stage,
           "'. Set RESET_SIM_CHECKPOINT=1 to restart this design.")
    }
    state <- recovered
    message("Recovered ", length(state$results), "/", nrow(tasks),
            " tasks for stage ", stage, ".")
  }
  pending <- which(!task_id %in% names(state$results))
  tasks_per_worker <- suppressWarnings(as.integer(
    Sys.getenv("SIM_CHECKPOINT_TASKS_PER_WORKER", "1")
  ))
  if (length(tasks_per_worker) != 1L || is.na(tasks_per_worker) ||
      tasks_per_worker < 1L) {
    stop("SIM_CHECKPOINT_TASKS_PER_WORKER must be a positive integer.")
  }
  batch_size <- SIMULATION_CORES * tasks_per_worker
  batches <- split(pending, ceiling(seq_along(pending) / batch_size))
  for (take in batches) {
    current <- parallel_simulation_lapply(as.list(take), FUN)
    names(current) <- task_id[take]
    state$results[names(current)] <- current
    atomic_save_rds(state, path)
    partial <- do.call(rbind, unname(state$results))
    rownames(partial) <- NULL
    write.csv(partial, partial_csv, row.names = FALSE)
    message("Checkpointed stage ", stage, ": ", length(state$results),
            "/", nrow(tasks), " tasks complete.")
  }
  ordered <- state$results[task_id]
  if (any(vapply(ordered, is.null, logical(1L)))) {
    stop("Stage ", stage, " has incomplete checkpoint results.")
  }
  result <- do.call(rbind, unname(ordered))
  rownames(result) <- NULL
  result
}

# -----------------------------------------------------------------------------
# Section 1. Log-Cholesky geometry for SPD matrices
# -----------------------------------------------------------------------------

# Purpose:
#   Map an SPD matrix S to log-Cholesky coordinates.  If S = L L^T is the
#   Cholesky decomposition with L lower triangular and positive diagonal, the
#   coordinate vector is
#       psi(S) = (L21, L31, L32, log L11, log L22, log L33).
#   The log-Cholesky squared distance between S and T is the Euclidean squared
#   distance between psi(S) and psi(T).  This is not ordinary Euclidean matrix
#   distance; it is a nonlinear metric on the SPD cone.
spd_to_lc <- function(S) {
  L <- t(chol(S))
  z <- numeric(Q)
  k <- 1
  for (i in 2:P) {
    for (j in 1:(i - 1)) {
      z[k] <- L[i, j]
      k <- k + 1
    }
  }
  for (i in 1:P) {
    z[k] <- log(L[i, i])
    k <- k + 1
  }
  z
}

# Purpose:
#   Inverse log-Cholesky map.  Any real vector z in R^6 is mapped to a valid SPD
#   matrix by filling the lower triangular Cholesky factor and exponentiating the
#   diagonal entries.  Therefore every simulated response in this script is SPD
#   by construction.
lc_to_spd <- function(z) {
  L <- matrix(0, P, P)
  k <- 1
  for (i in 2:P) {
    for (j in 1:(i - 1)) {
      L[i, j] <- z[k]
      k <- k + 1
    }
  }
  for (i in 1:P) {
    L[i, i] <- exp(z[k])
    k <- k + 1
  }
  L %*% t(L)
}

# Purpose:
#   Log-Cholesky squared distance.  All Fréchet means, risks, residuals and
#   angles below use this metric through the coordinate representation.
lc_dist2 <- function(z1, z2) {
  sum((z1 - z2)^2)
}

# Purpose:
#   A quick sanity check: a matrix is SPD iff all eigenvalues are positive.  This
#   is used only for verification tables, not for repairing generated data.
is_spd <- function(S) {
  all(eigen(S, symmetric = TRUE, only.values = TRUE)$values > 0)
}

# -----------------------------------------------------------------------------
# Section 2. Covariate basis and population DGM in log-Cholesky coordinates
# -----------------------------------------------------------------------------

# Purpose:
#   Smooth primitive basis used by the DGM.  The fitted global Fréchet
#   regression uses the common exact-loss expansion defined below.
bump <- function(x, center, width = 0.18) {
  exp(-((x - center) / width)^2)
}

lc_mean_basis <- function(x) {
  x <- as.numeric(x)
  cbind(Intercept = 1,
        x = x,
        b25 = bump(x, 0.25),
        b50 = bump(x, 0.50),
        b75 = bump(x, 0.75))
}

# The common global-Fréchet regression design is defined below after all group
# mean and scale functions have been declared.  This is necessary because exact
# correct specification concerns the complete conditional squared loss, not
# merely the conditional mean.

# Purpose:
#   Common baseline Fréchet regression function in log-Cholesky coordinates.
#   Since the log-Cholesky map is an isometry to R^6, this coordinate vector is
#   the population Fréchet mean under the null and under the radial/directional
#   alternatives.  Its inverse is a valid SPD matrix for every x.
mu0_lc <- function(x) {
  B <- lc_mean_basis(x)
  COEF <- rbind(
    c( 0.08,  0.22, -0.06,  0.05,  0.10),  # L21
    c(-0.05,  0.10,  0.05, -0.02,  0.04),  # L31
    c( 0.03, -0.06,  0.02,  0.08, -0.03),  # L32
    c( 0.18,  0.18,  0.08,  0.00, -0.03),  # log L11
    c( 0.02,  0.10, -0.03,  0.10,  0.04),  # log L22
    c(-0.16,  0.07,  0.02, -0.03,  0.09)   # log L33
  )
  as.vector(B %*% t(COEF))
}

mu0_lc_matrix <- function(x) {
  B <- lc_mean_basis(x)
  COEF <- rbind(
    c( 0.08,  0.22, -0.06,  0.05,  0.10),
    c(-0.05,  0.10,  0.05, -0.02,  0.04),
    c( 0.03, -0.06,  0.02,  0.08, -0.03),
    c( 0.18,  0.18,  0.08,  0.00, -0.03),
    c( 0.02,  0.10, -0.03,  0.10,  0.04),
    c(-0.16,  0.07,  0.02, -0.03,  0.09)
  )
  B %*% t(COEF)
}

unit_vec <- function(v) {
  nrm <- sqrt(sum(v^2))
  if (nrm <= 0) stop("Zero vector cannot be normalized.")
  v / nrm
}

# Coordinate axes.  In this coordinate order, e1/e2/e3 control lower-triangular
# Cholesky off-diagonal entries, while e4/e5/e6 control log diagonal entries.
E <- diag(Q)
e1 <- E[, 1]; e2 <- E[, 2]; e3 <- E[, 3]
e4 <- E[, 4]; e5 <- E[, 5]; e6 <- E[, 6]

# Purpose:
#   Smooth covariate-dependent mean separation for the mean/risk alternative.
#   The shift is large at all x in [0,1], so the Fréchet mean comparison should
#   reject at x = 0.25, 0.50 and 0.75.
mean_shift_lc <- function(x) {
  (0.85 + 0.10 * x) * e4 +
    (0.58 + 0.10 * (1 - x)) * e1 +
    (0.32 + 0.05 * bump(x, 0.50)) * e5
}

mean_shift_lc_matrix <- function(x) {
  x <- as.numeric(x)
  out <- matrix(0, length(x), Q)
  out[, 4L] <- 0.85 + 0.10 * x
  out[, 1L] <- 0.58 + 0.10 * (1 - x)
  out[, 5L] <- 0.32 + 0.05 * bump(x, 0.50)
  out
}

# Purpose:
#   Group-specific Fréchet mean in log-Cholesky coordinates for each scenario.
#   Under radial and directional alternatives, the two groups have identical
#   Fréchet means.  Under mean_risk, group 2 is shifted strongly.
mu_group_lc <- function(x, group, scenario) {
  base <- mu0_lc(x)
  if (scenario %in% c("mean_risk", "combined") && group == 2) {
    base + mean_shift_lc(x)
  } else {
    base
  }
}

mu_group_lc_matrix <- function(x, group, scenario) {
  base <- mu0_lc_matrix(x)
  if (scenario %in% c("mean_risk", "combined") && group == 2) {
    base + mean_shift_lc_matrix(x)
  } else {
    base
  }
}

# Purpose:
#   Group-specific radial scale.  Since residual vectors have the form
#       sigma_g(x) R U,
#   and E(R^2)=1 in all main scenarios, the Fréchet risk is sigma_g(x)^2.
#   Under mean_risk, sigma differs strongly. Under radial and directional,
#   sigma is common so the mean/risk test is not the target.
sigma_group <- function(x, group, scenario) {
  base <- 0.24 + 0.025 * bump(x, 0.50) + 0.015 * x
  if (scenario %in% c("mean_risk", "combined") && group == 1) {
    0.17 + 0.015 * x
  } else if (scenario %in% c("mean_risk", "combined") && group == 2) {
    0.50 + 0.020 * (1 - x)
  } else {
    base
  }
}

# Common prespecified predictor expansion for exact global-Fréchet regression.
# For every candidate object omega,
#   E{d^2(Y,omega)|X=x,G=g}
#     = c_{g,s}(x) - 2 omega^T m_{g,s}(x) + ||omega||^2,
# where c_{g,s}(x)=||m_{g,s}(x)||^2+sigma_{g,s}(x)^2.  The base columns span
# every coordinate of m_{g,s}; adding the finite library of c_{g,s} functions
# therefore spans the complete conditional loss for every simulated group and
# scenario.  A deterministic QR screen removes exact dependencies while always
# retaining the mean basis.  A fixed reference whitening improves numerical
# conditioning but does not change the function span.
LC_DESIGN_SCENARIOS <- c("null", "mean_risk", "radial", "directional", "combined")

lc_loss_candidate_design <- function(x) {
  x <- as.numeric(x)
  out <- lc_mean_basis(x)
  for (sc in LC_DESIGN_SCENARIOS) {
    for (g in 1:2) {
      M <- mu_group_lc_matrix(x, g, sc)
      offset <- rowSums(M^2) + sigma_group(x, g, sc)^2
      out <- cbind(out, offset)
      colnames(out)[ncol(out)] <- paste0("loss_", sc, "_g", g)
    }
  }
  out
}

select_fixed_loss_design <- function() {
  grid <- seq(0, 1, length.out = 2001)
  candidate <- lc_loss_candidate_design(grid)
  keep <- seq_len(ncol(lc_mean_basis(grid)))
  current_rank <- qr(candidate[, keep, drop = FALSE], tol = 1e-10)$rank
  for (j in setdiff(seq_len(ncol(candidate)), keep)) {
    proposed <- c(keep, j)
    proposed_rank <- qr(candidate[, proposed, drop = FALSE], tol = 1e-10)$rank
    if (proposed_rank > current_rank) {
      keep <- proposed
      current_rank <- proposed_rank
    }
  }
  keep
}

LC_DESIGN_KEEP <- select_fixed_loss_design()
LC_REFERENCE_GRID <- seq(0, 1, length.out = 4001)
LC_REFERENCE_RAW <- lc_loss_candidate_design(LC_REFERENCE_GRID)[, LC_DESIGN_KEEP,
                                                                 drop = FALSE]
LC_REFERENCE_CENTER <- colMeans(LC_REFERENCE_RAW[, -1, drop = FALSE])
LC_REFERENCE_COV <- crossprod(
  sweep(LC_REFERENCE_RAW[, -1, drop = FALSE], 2, LC_REFERENCE_CENTER, "-")
) / nrow(LC_REFERENCE_RAW)
LC_REFERENCE_EIGEN <- eigen(LC_REFERENCE_COV, symmetric = TRUE)
LC_REFERENCE_WHITENER <- LC_REFERENCE_EIGEN$vectors %*%
  diag(1 / sqrt(LC_REFERENCE_EIGEN$values)) %*%
  t(LC_REFERENCE_EIGEN$vectors)

lc_design <- function(x) {
  selected <- lc_loss_candidate_design(x)[, LC_DESIGN_KEEP, drop = FALSE]
  covariates <- sweep(selected[, -1, drop = FALSE], 2, LC_REFERENCE_CENTER, "-") %*%
    LC_REFERENCE_WHITENER
  colnames(covariates) <- paste0("w", seq_len(ncol(covariates)))
  cbind(Intercept = 1, covariates)
}

# Purpose:
#   Draw a radial factor R with E(R^2)=1.  In the radial alternative, group 2
#   has a bounded continuous two-component law for S=R^2 with exactly matched
#   first moment.  Its component densities are continuous and bounded, which
#   supplies the residual-CDF regularity required by the fitted-residual plug-in
#   theory while retaining a strongly separated radial positive control.
SPD_RADIAL_P_LOW <- 0.88
SPD_BASE_S_HALF_WIDTH <- sqrt(3 / 55)
SPD_RADIAL_LOW_MEAN <- 0.25^2
SPD_RADIAL_LOW_HALF_WIDTH <- 0.02
SPD_RADIAL_HIGH_MEAN <-
  (1 - SPD_RADIAL_P_LOW * SPD_RADIAL_LOW_MEAN) / (1 - SPD_RADIAL_P_LOW)
SPD_RADIAL_HIGH_HALF_WIDTH <- 0.05

check_spd_radial_mixture <- function() {
  baseline_mean <- 1
  baseline_variance <- SPD_BASE_S_HALF_WIDTH^2 / 3
  expected_S <- SPD_RADIAL_P_LOW * SPD_RADIAL_LOW_MEAN +
    (1 - SPD_RADIAL_P_LOW) * SPD_RADIAL_HIGH_MEAN
  lower_endpoints <- c(
    1 - SPD_BASE_S_HALF_WIDTH,
    SPD_RADIAL_LOW_MEAN - SPD_RADIAL_LOW_HALF_WIDTH,
    SPD_RADIAL_HIGH_MEAN - SPD_RADIAL_HIGH_HALF_WIDTH
  )
  if (min(lower_endpoints) <= 0 || abs(expected_S - 1) > 1e-14 ||
      abs(baseline_variance - 1 / 55) > 1e-14) {
    stop("The bounded SPD radial laws failed a positivity or moment check.")
  }
  data.frame(
    baseline_interval_left = 1 - SPD_BASE_S_HALF_WIDTH,
    baseline_interval_right = 1 + SPD_BASE_S_HALF_WIDTH,
    baseline_expected_squared_radius = baseline_mean,
    baseline_squared_radius_variance = baseline_variance,
    low_probability = SPD_RADIAL_P_LOW,
    low_interval_left = SPD_RADIAL_LOW_MEAN - SPD_RADIAL_LOW_HALF_WIDTH,
    low_interval_right = SPD_RADIAL_LOW_MEAN + SPD_RADIAL_LOW_HALF_WIDTH,
    high_interval_left = SPD_RADIAL_HIGH_MEAN - SPD_RADIAL_HIGH_HALF_WIDTH,
    high_interval_right = SPD_RADIAL_HIGH_MEAN + SPD_RADIAL_HIGH_HALF_WIDTH,
    expected_squared_radius = expected_S,
    continuous_bounded_density = TRUE
  )
}

SPD_RADIAL_MIXTURE_CHECK <- check_spd_radial_mixture()

draw_radius <- function(group, scenario) {
  if (scenario %in% c("radial", "combined") && group == 2) {
    squared_radius <- if (runif(1) < SPD_RADIAL_P_LOW) {
      runif(1, SPD_RADIAL_LOW_MEAN - SPD_RADIAL_LOW_HALF_WIDTH,
            SPD_RADIAL_LOW_MEAN + SPD_RADIAL_LOW_HALF_WIDTH)
    } else {
      runif(1, SPD_RADIAL_HIGH_MEAN - SPD_RADIAL_HIGH_HALF_WIDTH,
            SPD_RADIAL_HIGH_MEAN + SPD_RADIAL_HIGH_HALF_WIDTH)
    }
    sqrt(squared_radius)
  } else {
    # If S=R^2 is Uniform(1-a,1+a) with a=sqrt(3/55), then E(S)=1
    # and Var(S)=1/55, exactly matching the first two moments of a
    # Gamma(55,55) law while satisfying the bounded metric-envelope assumption.
    sqrt(runif(1, 1 - SPD_BASE_S_HALF_WIDTH,
               1 + SPD_BASE_S_HALF_WIDTH))
  }
}

# Vectorized version used by the simulation engine.  It generates exactly the
# same squared-radius laws as draw_radius(), but avoids one R function call per
# observation.
draw_radius_vector <- function(n, group, scenario) {
  n <- as.integer(n)
  if (scenario %in% c("radial", "combined") && group == 2) {
    use_low <- runif(n) < SPD_RADIAL_P_LOW
    squared_radius <- numeric(n)
    n_low <- sum(use_low)
    if (n_low) {
      squared_radius[use_low] <- runif(
        n_low,
        SPD_RADIAL_LOW_MEAN - SPD_RADIAL_LOW_HALF_WIDTH,
        SPD_RADIAL_LOW_MEAN + SPD_RADIAL_LOW_HALF_WIDTH
      )
    }
    if (n_low < n) {
      squared_radius[!use_low] <- runif(
        n - n_low,
        SPD_RADIAL_HIGH_MEAN - SPD_RADIAL_HIGH_HALF_WIDTH,
        SPD_RADIAL_HIGH_MEAN + SPD_RADIAL_HIGH_HALF_WIDTH
      )
    }
    sqrt(squared_radius)
  } else {
    sqrt(runif(
      n, 1 - SPD_BASE_S_HALF_WIDTH, 1 + SPD_BASE_S_HALF_WIDTH
    ))
  }
}

# Purpose:
#   Uniform random direction on the unit sphere in log-Cholesky coordinates.
#   Used when the alternative should not have angular structure.
draw_uniform_direction <- function() {
  z <- rnorm(Q)
  unit_vec(z)
}

# Purpose:
#   Covariate-dependent pair of orthogonal axial directions.  They lie in the
#   span of a Cholesky off-diagonal coordinate and a log-diagonal coordinate, so
#   they are interpretable as orientation/anisotropy changes in the SPD response.
directional_axes <- function(x) {
  theta <- pi / 8 + pi * x / 2
  a <- cos(theta) * e1 + sin(theta) * e4
  b <- -sin(theta) * e1 + cos(theta) * e4
  list(a = unit_vec(a), b = unit_vec(b))
}

# Purpose:
#   Draw a sign-symmetric direction concentrated around an axis.  The sign
#   symmetry is essential: E(U)=0, so the residual direction does not create a
#   hidden mean shift.  The same radial law is used in both groups for the pure
#   directional alternative.
draw_axial_direction <- function(axis, noise_sd = 0.045) {
  eps <- rnorm(Q, sd = noise_sd)
  eps <- eps - sum(eps * axis) * axis
  u <- unit_vec(axis + eps)
  if (runif(1) < 0.5) -u else u
}

# Purpose:
#   Scenario-specific residual direction.  In the directional alternative,
#   group 1 concentrates around axis a(x), group 2 around the orthogonal axis
#   b(x).  In all other scenarios directions are uniform, unless combined is
#   used for a full visual showcase.
draw_direction <- function(x, group, scenario) {
  if (scenario %in% c("directional", "combined")) {
    ax <- directional_axes(x)
    if (group == 1) draw_axial_direction(ax$a) else draw_axial_direction(ax$b)
  } else {
    draw_uniform_direction()
  }
}

# Vectorized residual directions.  Under the directional alternative, each row
# is a normalized tangent perturbation of the appropriate covariate-dependent
# axis followed by an independent equiprobable sign.  In all other scenarios,
# rows are independent uniform directions on S^5.
draw_direction_matrix <- function(x, group, scenario, noise_sd = 0.045) {
  x <- as.numeric(x)
  n <- length(x)
  if (scenario %in% c("directional", "combined")) {
    theta <- pi / 8 + pi * x / 2
    axis <- matrix(0, n, Q)
    if (group == 1) {
      axis[, 1L] <- cos(theta)
      axis[, 4L] <- sin(theta)
    } else {
      axis[, 1L] <- -sin(theta)
      axis[, 4L] <- cos(theta)
    }
    perturbation <- matrix(rnorm(n * Q, sd = noise_sd), n, Q)
    perturbation <- perturbation -
      axis * rowSums(perturbation * axis)
    direction <- axis + perturbation
    direction <- direction / sqrt(rowSums(direction^2))
    direction * sample(c(-1, 1), n, replace = TRUE)
  } else {
    direction <- matrix(rnorm(n * Q), n, Q)
    direction / sqrt(rowSums(direction^2))
  }
}

# Purpose:
#   Generate one observation in log-Cholesky coordinates and as an SPD matrix.
#   The SPD matrix is obtained by inverse log-Cholesky transformation, not by
#   treating the response as an unconstrained Euclidean vector.
draw_one_response <- function(x, group, scenario) {
  mu <- mu_group_lc(x, group, scenario)
  sig <- sigma_group(x, group, scenario)
  R <- draw_radius(group, scenario)
  U <- draw_direction(x, group, scenario)
  z <- mu + sig * R * U
  S <- lc_to_spd(z)
  list(z = z, S = S, R = R, U = U)
}

# Purpose:
#   Generate a two-group SPD-valued dataset.  n_per_group is the sample size in
#   each group.  Balanced x is used for the main operating-characteristic study.
#   Imbalanced x is used only for the covariate-confounding diagnostic.
make_spd_data <- function(n_per_group, scenario = "null",
                          x_mode = c("balanced", "imbalanced"), seed = NULL) {
  x_mode <- match.arg(x_mode)
  if (!is.null(seed)) set.seed(seed)
  n_per_group <- as.integer(n_per_group)
  rows <- vector("list", 2L)
  for (g in 1:2) {
    if (x_mode == "balanced") {
      x <- runif(n_per_group, 0, 1)
    } else {
      beta_draw <- if (g == 1) rbeta(n_per_group, 2, 5) else
        rbeta(n_per_group, 5, 2)
      use_uniform <- runif(n_per_group) <= 0.10
      x <- ifelse(use_uniform, runif(n_per_group), beta_draw)
    }
    mean_matrix <- mu_group_lc_matrix(x, g, scenario)
    scale <- sigma_group(x, g, scenario)
    radius <- draw_radius_vector(n_per_group, g, scenario)
    direction <- draw_direction_matrix(x, g, scenario)
    Z <- mean_matrix + direction * (scale * radius)
    rows[[g]] <- data.frame(
      id = (g - 1L) * n_per_group + seq_len(n_per_group),
      group = factor(g, levels = 1:2), x = x, Z,
      check.names = FALSE
    )
    names(rows[[g]])[4:(3 + Q)] <- paste0("z", seq_len(Q))
  }
  dat <- do.call(rbind, rows)
  rownames(dat) <- NULL
  dat
}

get_Z <- function(dat) {
  as.matrix(dat[, paste0("z", 1:Q)])
}

# Numerical algebra check of the global-Fréchet correct-specification condition.
# For every fixed candidate omega,
#   E{d^2(Y, omega) | X=x} = ||m_g(x)-omega||^2 + sigma_g(x)^2,
# because E(R^2)=1 and ||U||=1.  The common expanded predictor basis must span
# this function in every group and scenario, including under imbalanced X.
check_global_correct_specification <- function() {
  grid <- seq(0, 1, length.out = 1001)
  B <- lc_design(grid)
  scenarios <- c("null", "mean_risk", "radial", "directional", "combined")
  omega_library <- list(rep(0, Q), mu0_lc(0.25), mu0_lc(0.75) + 0.2 * e2)
  rows <- list(); idx <- 1L
  for (sc in scenarios) {
    for (g in 1:2) {
      M <- t(vapply(grid, function(xx) mu_group_lc(xx, g, sc), numeric(Q)))
      sig2 <- vapply(grid, function(xx) sigma_group(xx, g, sc)^2, numeric(1))
      for (oo in seq_along(omega_library)) {
        omega <- omega_library[[oo]]
        loss <- rowSums((M - matrix(omega, nrow(M), Q, byrow = TRUE))^2) + sig2
        coef <- qr.solve(B, loss, tol = 1e-10)
        err <- max(abs(loss - as.numeric(B %*% coef)))
        rows[[idx]] <- data.frame(
          scenario = sc, group = g, omega_id = oo,
          design_dimension = ncol(B), max_abs_error = err,
          exact_to_tolerance = err < 1e-8
        )
        idx <- idx + 1L
      }
    }
  }
  do.call(rbind, rows)
}

# Purpose:
#   Verify that generated responses are valid SPD matrices after inverse mapping.
#   This table is a sanity check for the non-Euclidean response construction.
spd_validity_table <- function(dat, n_check = 50) {
  n_check <- min(n_check, nrow(dat))
  Z <- get_Z(dat[seq_len(n_check), ])
  ok <- apply(Z, 1, function(z) is_spd(lc_to_spd(z)))
  data.frame(n_checked = n_check,
             n_valid_spd = sum(ok),
             all_valid = all(ok))
}

# -----------------------------------------------------------------------------
# Section 3. Fitting groupwise global Fréchet regression under log-Cholesky
# -----------------------------------------------------------------------------

# Purpose:
#   Fit group-specific global Fréchet regression.  Under the log-Cholesky metric,
#   the Fréchet regression target is the inverse map of the linear least-squares
#   target in log-Cholesky coordinates.  The fitted object remains SPD after the
#   inverse transformation.
fit_lc_regression <- function(dat) {
  Z <- get_Z(dat)
  groups <- levels(dat$group)
  out <- list()
  for (g in groups) {
    idx <- which(dat$group == g)
    X <- lc_design(dat$x[idx])
    beta <- moore_penrose_inverse(X) %*% Z[idx, , drop = FALSE]
    fitted <- X %*% beta
    resid <- Z[idx, , drop = FALSE] - fitted
    res2 <- rowSums(resid^2)
    out[[g]] <- list(beta = beta,
                     x = dat$x[idx],
                     covariates = X[, -1, drop = FALSE],
                     Z = Z[idx, , drop = FALSE],
                     resid = resid,
                     res2 = res2,
                     indices = idx)
  }
  out
}

# Purpose:
#   Predict the log-Cholesky Fréchet regression target for a group at x0.
predict_mu_lc <- function(fit, group, x0) {
  as.vector(lc_design(x0) %*% fit[[as.character(group)]]$beta)
}

# Purpose:
#   Compactly supported Epanechnikov smoothing.  All inferential bandwidths are
#   sample-size dependent.  The nearest observation fallback is used only on a
#   finite-sample zero-denominator event; under the design assumptions its
#   probability vanishes.
epanechnikov_kernel <- function(u) {
  0.75 * pmax(1 - u^2, 0) * (abs(u) <= 1)
}

compact_kernel_weights <- function(x, x0, bw) {
  raw <- epanechnikov_kernel((x - x0) / bw)
  if (sum(raw) <= 0) {
    raw <- as.numeric(abs(x - x0) == min(abs(x - x0)))
  }
  raw / sum(raw)
}

# Compatibility wrapper for ancillary plots and classifiers.  It is also
# compactly supported and sample-size dependent.
kernel_weights <- function(x, x0, bw = NULL) {
  if (is.null(bw)) bw <- diagnostic_bandwidth(length(x))
  compact_kernel_weights(x, x0, bw)
}

diagnostic_bandwidth <- function(n) {
  0.70 * max(n, 2)^(-DIAGNOSTIC_BW_EXPONENT)
}

angle_bandwidth <- function(n_eval_per_group) {
  ANGLE_BW_CONSTANT * max(n_eval_per_group, 2)^(-ANGLE_BW_EXPONENT)
}

residual_bandwidth <- function(n_train) {
  (log(max(n_train, 3)) / max(n_train, 3))^(1 / (2 * RESIDUAL_SMOOTHNESS + 1))
}

residual_scale_floor <- function(n_train) {
  max(n_train, 1)^(-3 / 2)
}

residual_training_size <- function(n_eval) {
  as.integer(ceiling(n_eval^RESIDUAL_TRAIN_EXPONENT))
}

local_risk <- function(fit, group, x0, bw = NULL) {
  g <- as.character(group)
  if (is.null(bw)) bw <- diagnostic_bandwidth(length(fit[[g]]$x))
  w <- compact_kernel_weights(fit[[g]]$x, x0, bw)
  sum(w * fit[[g]]$res2)
}

# Purpose:
#   Estimate rho_g(X_i) for every observation in the fitted group and compute
#   standardized squared radial residuals epsilon_i =
#   d^2(Y_i, mhat_g(X_i)) / rhohat_g(X_i) - 1.
standardized_residuals <- function(fit, bw = NULL) {
  out <- list()
  for (g in names(fit)) {
    x <- fit[[g]]$x
    rho <- numeric(length(x))
    bw_g <- if (is.null(bw)) diagnostic_bandwidth(length(x)) else bw
    for (i in seq_along(x)) rho[i] <- local_risk(fit, g, x[i], bw_g)
    eps <- fit[[g]]$res2 / pmax(rho, 1e-10) - 1
    dir <- fit[[g]]$resid
    nrm <- sqrt(rowSums(dir^2))
    dir <- dir / pmax(nrm, 1e-12)
    out[[g]] <- list(x = x, eps = eps, dir = dir, res2 = fit[[g]]$res2,
                     rho = rho, indices = fit[[g]]$indices)
  }
  out
}

# -----------------------------------------------------------------------------
# Section 4. Theorem-aligned statistics and null reference laws
# -----------------------------------------------------------------------------

reference_summary <- function(observed, draws, alpha = CFG$alpha) {
  summary <- .finite_reference_upper_tail(observed, draws, alpha)
  list(
    p_value = summary$p_value,
    critical = summary$critical_value,
    reject = summary$reject
  )
}

# ---- Test 1: intrinsic global Fréchet risk and plug-in Gaussian law --------

mv_group_at_x <- function(fit, group, x0) {
  g <- as.character(group)
  obj <- fit[[g]]
  C <- obj$covariates
  n_g <- nrow(C)
  mu_x <- colMeans(C)
  Qx <- sweep(C, 2, mu_x, "-")
  Sigma_x <- crossprod(Qx) / n_g
  A_x <- moore_penrose_inverse(Sigma_x)
  target_x <- as.numeric(lc_design(x0)[1, -1])
  v_x <- target_x - mu_x
  s <- as.numeric(1 + Qx %*% A_x %*% v_x)
  m_hat <- predict_mu_lc(fit, g, x0)
  H <- rowSums((obj$Z - matrix(m_hat, n_g, Q, byrow = TRUE))^2)
  V_hat <- mean(s * H)

  mean_shift <- sweep(C, 2, target_x - 2 * mu_x, "+")
  b_mu <- -colMeans((mean_shift %*% t(A_x)) * H)
  left <- as.numeric(A_x %*% colMeans(Qx * H))
  right <- as.numeric(A_x %*% v_x)
  B_sigma_raw <- outer(left, right)
  B_sigma <- -(B_sigma_raw + t(B_sigma_raw)) / 2

  phi <- s * H - V_hat + as.numeric(Qx %*% b_mu)
  phi <- phi + rowSums((Qx %*% B_sigma) * Qx) - sum(B_sigma * Sigma_x)
  phi <- phi - mean(phi)
  tau2 <- mean(phi^2)
  list(mean = m_hat, risk = V_hat, influence = phi, tau2 = tau2)
}

mv_test_analysis <- function(
    dat, x_grid = X_LEVELS, Breference = CFG$Breference,
    reference_seed = SPD_DEFAULT_REFERENCE_SEEDS[["test1_reference"]]) {
  fit <- fit_lc_regression(dat)
  groups <- names(fit)
  n_g <- vapply(fit, function(z) length(z$x), numeric(1))
  n_total <- sum(n_g)
  gamma <- n_g / n_total
  L <- length(x_grid)
  info <- vector("list", L)
  pointwise <- data.frame(x = x_grid, test = "mean/variance", stat = NA_real_)

  for (ell in seq_len(L)) {
    gi <- lapply(groups, function(g) mv_group_at_x(fit, g, x_grid[ell]))
    names(gi) <- groups
    risks <- vapply(gi, function(z) z$risk, numeric(1))
    tau2 <- vapply(gi, function(z) z$tau2, numeric(1))
    precision <- ifelse(tau2 > 0, gamma / tau2, 1)
    risk_bar <- sum(precision * risks) / sum(precision)
    QV <- n_total * sum(precision * (risks - risk_bar)^2)
    means <- lapply(gi, function(z) z$mean)
    pooled_mean <- Reduce(`+`, Map(function(w, z) w * z, gamma, means))
    delta_M <- sum(vapply(seq_along(groups), function(j) {
      gamma[j] * sum((means[[j]] - pooled_mean)^2)
    }, numeric(1)))
    b_M <- sum(gamma^2 * tau2)
    Q_M <- if (b_M > 0) n_total * delta_M^2 / b_M else 0
    pointwise$stat[ell] <- QV + Q_M
    info[[ell]] <- list(group = gi, precision = precision)
  }

  # Each group contributes one jointly Gaussian vector over the fixed predictor
  # grid.  Its covariance is the empirical covariance of the complete plug-in
  # influence function, divided by the limiting group fraction.  Drawing from
  # this matrix law directly retains cross-grid dependence without random
  # observation weights.
  gaussian_group_draws <- with_preserved_random_seed({
    set.seed(reference_seed)
    lapply(seq_along(groups), function(j) {
      influence_matrix <- vapply(
        info,
        function(z) z$group[[j]]$influence,
        numeric(n_g[j])
      )
      covariance <- crossprod(influence_matrix) /
        (n_g[j] * gamma[j])
      .gaussian_draws_from_covariance(covariance, Breference)
    })
  })
  gaussian_reference_by_x <- matrix(0, Breference, L)
  for (ell in seq_len(L)) {
    Zstar <- matrix(0, Breference, length(groups))
    for (j in seq_along(groups)) {
      Zstar[, j] <- gaussian_group_draws[[j]][, ell]
    }
    a <- info[[ell]]$precision
    zbar <- as.numeric(Zstar %*% a) / sum(a)
    gaussian_reference_by_x[, ell] <- rowSums(
      sweep((Zstar - zbar)^2, 2, a, "*")
    )
  }

  for (ell in seq_len(L)) {
    sm <- reference_summary(
      pointwise$stat[ell], gaussian_reference_by_x[, ell]
    )
    pointwise$p_value[ell] <- sm$p_value
    pointwise$critical_0.95[ell] <- sm$critical
    pointwise$reject[ell] <- sm$reject
  }
  global_stat <- max(pointwise$stat)
  global_draws <- apply(gaussian_reference_by_x, 1, max)
  gsm <- reference_summary(global_stat, global_draws)
  global <- data.frame(
    test = "mean/variance", stat = global_stat, p_value = gsm$p_value,
    critical_0.95 = gsm$critical, reject = gsm$reject,
    critical_value_method =
      "plug-in multivariate-Gaussian influence-function law"
  )
  list(pointwise = pointwise, global = global, fit = fit,
       gaussian_reference_draws = gaussian_reference_by_x)
}

# ---- Test 2: independent-training residual EDF and Brownian-bridge law ------

local_linear_scalar <- function(x, y, x0, bw) {
  u <- (x - x0) / bw
  w <- epanechnikov_kernel(u)
  Xloc <- cbind(1, u)
  XtWX <- crossprod(Xloc, Xloc * w)
  as.numeric(
    moore_penrose_inverse(XtWX) %*% crossprod(Xloc, w * y)
  )[1L]
}

# Exact batched local-linear intercepts.  The 2 x 2 weighted normal equations
# are evaluated by sufficient sums for a block of target points, avoiding an R
# loop over evaluation observations and repeated SVDs.  Numerically singular
# blocks fall back to local_linear_scalar(), preserving its Moore--Penrose
# convention.
local_linear_scalar_many <- function(x, y, x0, bw, block_size = 64L) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  x0 <- as.numeric(x0)
  if (length(x) != length(y) || !length(x) || any(!is.finite(c(x, y, x0))) ||
      !is.finite(bw) || bw <= 0) {
    stop("Invalid input to local_linear_scalar_many().")
  }
  answer <- numeric(length(x0))
  blocks <- split(seq_along(x0), ceiling(seq_along(x0) / block_size))
  for (take in blocks) {
    u <- outer(x, x0[take], "-") / bw
    weight <- 0.75 * pmax(1 - u^2, 0) * (abs(u) <= 1)
    s0 <- colSums(weight)
    s1 <- colSums(weight * u)
    s2 <- colSums(weight * u^2)
    t0 <- colSums(weight * y)
    t1 <- colSums(weight * u * y)
    determinant <- s0 * s2 - s1^2
    scale <- pmax(1, abs(s0 * s2), s1^2)
    regular <- abs(determinant) >
      MOORE_PENROSE_RELATIVE_TOLERANCE * scale
    if (any(regular)) {
      answer[take[regular]] <-
        (s2[regular] * t0[regular] - s1[regular] * t1[regular]) /
        determinant[regular]
    }
    if (any(!regular)) {
      answer[take[!regular]] <- vapply(
        x0[take[!regular]],
        function(target) local_linear_scalar(x, y, target, bw),
        numeric(1L)
      )
    }
  }
  answer
}

fit_honest_residuals <- function(training, evaluation) {
  fit <- fit_lc_regression(training)
  Z_eval <- get_Z(evaluation)
  groups <- levels(evaluation$group)
  out <- list()
  bw <- residual_bandwidth(min(table(training$group)))
  for (g in groups) {
    idx <- which(evaluation$group == g)
    x_eval <- evaluation$x[idx]
    mu_eval <- lc_design(x_eval) %*% fit[[g]]$beta
    d2_eval <- rowSums((Z_eval[idx, , drop = FALSE] - mu_eval)^2)
    train_obj <- fit[[g]]
    rho <- local_linear_scalar_many(
      train_obj$x, train_obj$res2, x_eval, bw
    )
    # Deterministic vanishing positivity truncation, as in the theorem.
    # It is asymptotically inactive because the population scale is bounded
    # away from zero in every simulated scenario.
    floor_scale <- residual_scale_floor(length(train_obj$x))
    rho <- pmax(rho, floor_scale)
    out[[g]] <- list(x = x_eval, eps = d2_eval / rho, rho = rho,
                     res2 = d2_eval, indices = idx)
  }
  attr(out, "bandwidth") <- bw
  attr(out, "scale_floor") <- residual_scale_floor(min(table(training$group)))
  out
}

residual_stat_components <- function(res) {
  groups <- names(res)
  n_g <- vapply(res, function(z) length(z$eps), numeric(1))
  n_total <- sum(n_g)
  gamma <- n_g / n_total
  thresholds <- sort(unique(unlist(lapply(res, function(z) z$eps))))
  Fhat <- vapply(res, function(z) {
    vapply(thresholds, function(tt) mean(z$eps <= tt), numeric(1))
  }, numeric(length(thresholds)))
  if (is.null(dim(Fhat))) Fhat <- matrix(Fhat, ncol = length(groups))
  Fpool <- as.numeric(Fhat %*% gamma)
  Z <- sweep(Fhat, 2, sqrt(n_g), "*") -
    outer(Fpool, sqrt(n_g))
  ks <- sum(apply(abs(Z), 2, max))
  pooled_eps <- unlist(lapply(res, function(z) z$eps))
  pooled_index <- match(pooled_eps, thresholds)
  cvm <- sum(vapply(seq_along(groups), function(j) {
    mean(Z[pooled_index, j]^2)
  }, numeric(1)))
  list(combined = ks + cvm, ks = ks, cvm = cvm, thresholds = thresholds,
       Fhat = Fhat, Z = Z, gamma = gamma, n_g = n_g,
       pooled_index = pooled_index)
}

residual_test_analysis <- function(
    training, evaluation, x_grid = X_LEVELS,
    reference_seed = SPD_DEFAULT_REFERENCE_SEEDS[["test2_reference"]]) {
  res <- fit_honest_residuals(training, evaluation)
  obs <- residual_stat_components(res)
  limit_result <- with_preserved_random_seed(
    residual_limit_critical_values(
      observed_ks = obs$ks,
      observed_cvm = obs$cvm,
      group_sizes = obs$n_g,
      alpha = CFG$alpha,
      number_of_draws = CFG$Bbridge,
      grid_size = CFG$bridge_grid,
      seed = reference_seed
    )
  )

  # Test 2 is a single marginal residual-law test.  Repeating its result at the
  # display grid preserves the evidence-table schema without attaching an
  # unsupported pointwise null law to an ancillary local residual curve.
  pointwise <- data.frame(
    x = x_grid, test = "residual",
    stat = rep(unname(limit_result$statistic[["Combined"]]), length(x_grid)),
    p_value = rep(unname(limit_result$p_value[["Combined"]]), length(x_grid)),
    critical_0.95 = rep(
      unname(limit_result$critical_value[["Combined"]]), length(x_grid)
    ),
    reject = rep(unname(limit_result$reject[["Combined"]]), length(x_grid)),
    scope = "marginal inferential statistic repeated across x for display"
  )
  global <- data.frame(
    test = "residual",
    stat = unname(limit_result$statistic[["Combined"]]),
    p_value = unname(limit_result$p_value[["Combined"]]),
    critical_0.95 = unname(limit_result$critical_value[["Combined"]]),
    reject = unname(limit_result$reject[["Combined"]]),
    critical_value_method = "projected Brownian-bridge limiting law"
  )
  diagnostics <- data.frame(
    n_train_per_group = min(table(training$group)),
    n_eval_per_group = min(table(evaluation$group)),
    bandwidth = attr(res, "bandwidth"),
    scale_floor = attr(res, "scale_floor"),
    ks = obs$ks,
    ks_critical_0.95 = unname(limit_result$critical_value[["KS"]]),
    ks_p_value = unname(limit_result$p_value[["KS"]]),
    ks_reject = unname(limit_result$reject[["KS"]]),
    cvm = obs$cvm,
    cvm_critical_0.95 = unname(limit_result$critical_value[["CvM"]]),
    cvm_p_value = unname(limit_result$p_value[["CvM"]]),
    cvm_reject = unname(limit_result$reject[["CvM"]]),
    bridge_reference_draws = CFG$Bbridge,
    bridge_grid_intervals = CFG$bridge_grid,
    exact_two_group_ks_critical_value =
      limit_result$exact_two_group_ks_critical_value,
    simulated_minus_exact_ks_critical_value =
      limit_result$simulated_minus_exact_ks_critical_value
  )
  list(pointwise = pointwise, global = global, residuals = res,
       diagnostics = diagnostics,
       limiting_law = list(
         group_proportions = limit_result$group_proportions,
         critical_value = limit_result$critical_value,
         exact_two_group_ks_critical_value =
           limit_result$exact_two_group_ks_critical_value,
         simulated_minus_exact_ks_critical_value =
           limit_result$simulated_minus_exact_ks_critical_value
       ))
}

# ---- Test 3: fixed raw-response Alexandrov caps and spectral law -------------

make_angle_library <- function(x_grid = X_LEVELS, n_plane = 12,
                               probe_distance = 0.35,
                               cap_radii = c(pi / 12, pi / 8, pi / 6)) {
  plane_theta <- seq(0, 2 * pi, length.out = n_plane + 1)[-(n_plane + 1)]
  directions <- lapply(plane_theta, function(th) cos(th) * e1 + sin(th) * e4)
  for (axis in list(e2, e3, e5, e6)) {
    directions <- c(directions, list(axis, -axis))
  }
  rows <- list(); idx <- 1L
  for (xa in x_grid) {
    anchor <- mu0_lc(xa)
    for (direction in directions) {
      probe <- anchor + probe_distance * unit_vec(direction)
      for (rr in cap_radii) {
        rows[[idx]] <- list(anchor = anchor, probe = probe, radius = rr,
                            anchor_x = xa)
        idx <- idx + 1L
      }
    }
  }
  rows
}

ANGLE_LIBRARY <- make_angle_library()

alexandrov_angle_lc <- function(y, anchor, probe) {
  d_ty2 <- lc_dist2(anchor, y)
  d_ta2 <- lc_dist2(anchor, probe)
  if (d_ty2 <= 1e-20 || d_ta2 <= 1e-20) return(NA_real_)
  d_ya2 <- lc_dist2(y, probe)
  cosine <- (d_ty2 + d_ta2 - d_ya2) / (2 * sqrt(d_ty2 * d_ta2))
  acos(max(-1, min(1, cosine)))
}

intrinsic_angle_cap_matrix <- function(Z, library = ANGLE_LIBRARY) {
  Z <- as.matrix(Z)
  anchors <- do.call(rbind, lapply(library, `[[`, "anchor"))
  probe_difference <- do.call(rbind, lapply(library, function(theta) {
    theta$probe - theta$anchor
  }))
  probe_norm <- sqrt(rowSums(probe_difference^2))
  if (any(probe_norm <= 1e-10)) {
    stop("The fixed angle library contains an anchor equal to its probe.")
  }
  probe_direction <- probe_difference / probe_norm
  squared_distance <- outer(rowSums(Z^2), rowSums(anchors^2), "+") -
    2 * Z %*% t(anchors)
  squared_distance <- pmax(squared_distance, 0)
  numerator <- Z %*% t(probe_direction) -
    matrix(rowSums(anchors * probe_direction), nrow(Z), nrow(anchors),
           byrow = TRUE)
  valid <- squared_distance > 1e-20
  cosine <- matrix(1, nrow(Z), length(library))
  cosine[valid] <- numerator[valid] / sqrt(squared_distance[valid])
  angle <- acos(pmin(pmax(cosine, -1), 1))
  radius <- vapply(library, `[[`, numeric(1L), "radius")
  (valid & sweep(angle, 2L, radius, "<=")) * 1
}

angle_test_analysis <- function(dat, x_grid = X_LEVELS,
                                library = ANGLE_LIBRARY,
                                number_of_draws = CFG$Bspectral,
                                reference_seed =
                                  SPD_DEFAULT_REFERENCE_SEEDS[["test3_reference"]]) {
  groups <- levels(dat$group)
  n_g <- as.numeric(table(dat$group)[groups])
  h <- angle_bandwidth(min(n_g))
  features <- lapply(groups, function(g) {
    intrinsic_angle_cap_matrix(get_Z(dat[dat$group == g, , drop = FALSE]), library)
  })
  x_group <- lapply(groups, function(g) dat$x[dat$group == g])

  spectral_result <- with_preserved_random_seed(
    spectral_angular_cap_test(
      cap_features = features,
      predictor_values = x_group,
      predictor_grid = x_grid,
      bandwidth = h,
      predictor_dimension = 1L,
      alpha = CFG$alpha,
      number_of_draws = number_of_draws,
      seed = reference_seed
    )
  )
  pointwise <- data.frame(
    x = spectral_result$pointwise$x,
    test = "angle-based",
    stat = spectral_result$pointwise$statistic,
    p_value = spectral_result$pointwise$p_value,
    critical_0.95 = spectral_result$pointwise$critical_value,
    reject = spectral_result$pointwise$reject
  )
  global <- data.frame(
    test = "angle-based",
    stat = spectral_result$global$statistic,
    p_value = spectral_result$global$p_value,
    critical_0.95 = spectral_result$global$critical_value,
    reject = spectral_result$global$reject,
    critical_value_method = "plug-in spectral Gaussian quadratic-form law"
  )
  list(pointwise = pointwise, global = global, bandwidth = h,
       eigenvalues = spectral_result$eigenvalues,
       local_probabilities = spectral_result$local_probabilities,
       local_weights = spectral_result$local_weights,
       number_of_reference_draws = number_of_draws)
}

# Purpose:
#   Run all three procedures on one evaluation dataset.  Test 2 receives a
#   separate, larger training dataset from the same group laws.
analyze_spd_dataset <- function(dat, scenario, x_mode = "balanced",
                                x_grid = X_LEVELS,
                                Breference = CFG$Breference,
                                residual_training = NULL,
                                reference_seeds = SPD_DEFAULT_REFERENCE_SEEDS) {
  required_reference_seeds <- c(
    "test1_reference", "test2_reference", "test3_reference"
  )
  if (!all(required_reference_seeds %in% names(reference_seeds))) {
    stop("reference_seeds must contain Test 1, Test 2, and Test 3 seeds.")
  }
  n_eval <- min(table(dat$group))
  if (is.null(residual_training)) {
    residual_training <- make_spd_data(
      residual_training_size(n_eval), scenario = scenario, x_mode = x_mode
    )
  }
  mv <- mv_test_analysis(
    dat, x_grid, Breference,
    reference_seed = reference_seeds[["test1_reference"]]
  )
  residual <- residual_test_analysis(
    residual_training, dat, x_grid,
    # The projected Brownian-bridge law is pivotal here: it depends on the
    # group proportions and numerical draw/grid settings, not on this data
    # set.  A single fixed seed therefore makes every call use the reference
    # sample precomputed in the parent process before the workers are forked.
    reference_seed = SPD_DEFAULT_REFERENCE_SEEDS[["test2_reference"]]
  )
  angle <- angle_test_analysis(
    dat, x_grid,
    reference_seed = reference_seeds[["test3_reference"]]
  )
  mv$pointwise$scope <- "pointwise inferential statistic"
  angle$pointwise$scope <- "pointwise inferential statistic"
  pointwise <- rbind(mv$pointwise, residual$pointwise, angle$pointwise)
  global <- rbind(mv$global, residual$global, angle$global)
  list(pointwise = pointwise, global = global,
       residual_diagnostics = residual$diagnostics,
       components = list(mv = mv, residual = residual, angle = angle))
}

# -----------------------------------------------------------------------------
# Section 6. Classification rules based on the three feature layers
# -----------------------------------------------------------------------------

# Purpose:
#   Kernel density score with safe lower bound.  Used by the residual-CDF
#   classifier to choose the group whose fitted residual law better explains the
#   held-out object's standardized radial residual.
safe_density_at <- function(train_values, value) {
  if (length(unique(train_values)) < 3) return(1e-8)
  d <- density(train_values, n = 256, from = 0, to = max(train_values, value, 1) * 1.1)
  approx(d$x, d$y, xout = value, rule = 2)$y + 1e-8
}

# Purpose:
#   Axial angular feature in the e1/e4 plane.  The doubled-angle map identifies
#   u and -u, matching the sign-symmetric directional DGM.
axial_feature <- function(dir) {
  a <- sum(dir * e1)
  b <- sum(dir * e4)
  phi <- atan2(b, a)
  c(cos(2 * phi), sin(2 * phi))
}

# Purpose:
#   Compute held-out classification error for each of the three diagnostic
#   layers.  The mean/risk classifier uses distance to fitted Fréchet mean and
#   fitted risk; the residual classifier uses standardized residual density;
#   the angle classifier uses nearest axial-direction prototype.
classification_errors_once <- function(n_train = 200, n_test = 200, scenario = "mean_risk") {
  train <- make_spd_data(n_train, scenario = scenario, x_mode = "balanced")
  test <- make_spd_data(n_test, scenario = scenario, x_mode = "balanced")
  fit <- fit_lc_regression(train)
  train_res <- standardized_residuals(fit)
  Ztest <- get_Z(test)

  # Training residual CDF/density ingredients.
  eps_train <- list("1" = train_res[["1"]]$eps, "2" = train_res[["2"]]$eps)

  # Training angular prototypes.
  proto <- list()
  for (g in c("1", "2")) {
    Fmat <- t(apply(train_res[[g]]$dir, 1, axial_feature))
    p <- colMeans(Fmat)
    proto[[g]] <- p / pmax(sqrt(sum(p^2)), 1e-12)
  }

  pred_mv <- pred_res <- pred_ang <- character(nrow(test))
  for (i in seq_len(nrow(test))) {
    x0 <- test$x[i]
    z <- Ztest[i, ]
    score_mv <- score_res <- score_ang <- numeric(2)
    names(score_mv) <- names(score_res) <- names(score_ang) <- c("1", "2")
    for (g in c("1", "2")) {
      mu <- predict_mu_lc(fit, g, x0)
      d2 <- sum((z - mu)^2)
      v <- local_risk(fit, g, x0)
      eps <- d2 / pmax(v, 1e-10) - 1
      score_mv[g] <- (eps + 1) + log(pmax(v, 1e-10))
      # Evaluate the original nonnegative ratio scale.  Adding one back is an
      # exact translation and preserves the supplied density-classifier score.
      score_res[g] <- -log(safe_density_at(eps_train[[g]] + 1, eps + 1))
      dir <- unit_vec(z - mu)
      f <- axial_feature(dir)
      f <- f / pmax(sqrt(sum(f^2)), 1e-12)
      score_ang[g] <- sum((f - proto[[g]])^2)
    }
    pred_mv[i] <- names(which.min(score_mv))
    pred_res[i] <- names(which.min(score_res))
    pred_ang[i] <- names(which.min(score_ang))
  }
  truth <- as.character(test$group)
  data.frame(scenario = scenario,
             classifier = unname(CLASSIFIER_LABELS),
             error = c(mean(pred_mv != truth),
                       mean(pred_res != truth),
                       mean(pred_ang != truth)),
             n_train_per_group = n_train,
             n_test_per_group = n_test,
             diagnostic_scope =
               "ancillary held-out feature classification; not an inferential test",
             stringsAsFactors = FALSE)
}

# -----------------------------------------------------------------------------
# Section 7. Plotting utilities
# -----------------------------------------------------------------------------

# Purpose:
#   Produce ellipse coordinates from the leading 2 x 2 block of a 3 x 3 SPD
#   matrix.  This is a visualization only.  The tests use the full 3 x 3 matrix
#   through all six log-Cholesky coordinates.
ellipse_df_from_spd <- function(S, center_x = 0, center_y = 0, scale = 1,
                                n = 200, group = "1", x_level = 0.5,
                                label = "") {
  A <- S[1:2, 1:2]
  ev <- eigen(A, symmetric = TRUE)
  th <- seq(0, 2 * pi, length.out = n)
  circ <- rbind(cos(th), sin(th))
  ell <- ev$vectors %*% diag(sqrt(pmax(ev$values, 1e-10))) %*% circ
  data.frame(x = center_x + scale * ell[1, ],
             y = center_y + scale * ell[2, ],
             group = factor(group),
             x_level = factor(sprintf("x = %.2f", x_level), levels = sprintf("x = %.2f", X_LEVELS)),
             label = label)
}

# Purpose:
#   Main-paper plot 1A: target separation for the mean/risk alternative.
#   It displays fitted population Fréchet mean ellipses in the SPD space.  Clear
#   separation means the mean/risk test has an interpretable target.
plot_mean_risk_ellipses <- function() {
  rows <- list(); idx <- 1
  for (x0 in X_LEVELS) {
    for (g in 1:2) {
      S <- lc_to_spd(mu_group_lc(x0, g, "mean_risk"))
      rows[[idx]] <- ellipse_df_from_spd(S, group = as.character(g), x_level = x0,
                                         scale = 0.75, label = "Population Fréchet mean")
      idx <- idx + 1
    }
  }
  edf <- do.call(rbind, rows)
  p <- ggplot(edf, aes(x, y, colour = group, group = interaction(group, x_level))) +
    geom_path(linewidth = 1.1) +
    facet_wrap(~ x_level, nrow = 1) +
    coord_equal() +
    scale_colour_manual(values = GROUP_COLS, labels = c("Group 1", "Group 2")) +
    labs(title = "SPD log-Cholesky data: population Fréchet mean separation",
         subtitle = "Mean/risk alternative: the group-specific Fréchet mean tensors differ at all displayed covariate values.",
         x = "First coordinate of 2D tensor projection", y = "Second coordinate",
         colour = "Group") +
    theme_bw(base_size = 11) +
    theme(panel.grid = element_blank())
  ggsave(file.path(FIGDIR, "figure1a_spd_mean_risk_ellipses.png"), p, width = 8.5, height = 3.3, dpi = 300)
  p
}

# Purpose:
#   Main-paper plot 1B: residual CDF separation for the radial alternative.
#   It shows that after fitting the same Fréchet mean and risk, the standardized
#   residual distributions are visibly different.
plot_radial_residual_cdfs <- function(dat = make_spd_data(CFG$n_show, "radial"),
                                      training = NULL) {
  if (is.null(training)) {
    training <- make_spd_data(residual_training_size(min(table(dat$group))), "radial")
  }
  res <- fit_honest_residuals(training, dat)
  rows <- list(); idx <- 1
  for (x0 in X_LEVELS) {
    for (g in c("1", "2")) {
      w <- kernel_weights(res[[g]]$x, x0)
      eps <- res[[g]]$eps
      thr <- seq(0, quantile(c(res[["1"]]$eps, res[["2"]]$eps), 0.98), length.out = 160)
      Fhat <- sapply(thr, function(t) sum(w * (eps <= t)))
      rows[[idx]] <- data.frame(x_level = sprintf("x = %.2f", x0), group = factor(g),
                                residual = thr, cdf = Fhat)
      idx <- idx + 1
    }
  }
  cdf <- do.call(rbind, rows)
  cdf$x_level <- factor(cdf$x_level, levels = sprintf("x = %.2f", X_LEVELS))
  p <- ggplot(cdf, aes(residual, cdf, colour = group)) +
    geom_line(linewidth = 1.05) +
    facet_wrap(~ x_level, nrow = 1) +
    scale_colour_manual(values = GROUP_COLS, labels = c("Group 1", "Group 2")) +
    labs(title = "Standardized residual CDFs with independent nuisance fitting",
         subtitle = "The Fréchet means and risks are matched, but the residual law is deliberately different.",
         x = "Standardized squared log-Cholesky residual", y = "Local empirical CDF",
         colour = "Group") +
    theme_bw(base_size = 11)
  ggsave(file.path(FIGDIR, "figure1b_radial_residual_cdfs.png"), p, width = 8.5, height = 3.3, dpi = 300)
  p
}

# Purpose:
#   Main-paper plot 1C: residual angle clouds for the directional alternative.
#   Residual directions are projected onto the e1/e4 plane.  The two groups have
#   the same mean, risk and radial law, but are concentrated around orthogonal
#   axes, making the angle test the intended detector.
plot_direction_clouds <- function(dat = make_spd_data(CFG$n_show, "directional")) {
  fit <- fit_lc_regression(dat)
  res <- standardized_residuals(fit)
  rows <- list(); idx <- 1
  for (x0 in X_LEVELS) {
    for (g in c("1", "2")) {
      w <- exp(-0.5 * ((res[[g]]$x - x0) / 0.11)^2)
      take <- order(w, decreasing = TRUE)[seq_len(min(80, length(w)))]
      D <- res[[g]]$dir[take, , drop = FALSE]
      rows[[idx]] <- data.frame(x_level = sprintf("x = %.2f", x0), group = factor(g),
                                u1 = D[, 1], u4 = D[, 4])
      idx <- idx + 1
    }
  }
  dd <- do.call(rbind, rows)
  dd$x_level <- factor(dd$x_level, levels = sprintf("x = %.2f", X_LEVELS))
  circle <- data.frame(t = seq(0, 2 * pi, length.out = 240), x = cos(seq(0, 2 * pi, length.out = 240)),
                       y = sin(seq(0, 2 * pi, length.out = 240)))
  p <- ggplot(dd, aes(u1, u4, colour = group)) +
    geom_path(data = circle, aes(x, y), inherit.aes = FALSE, colour = "grey70") +
    geom_hline(yintercept = 0, colour = "grey85") +
    geom_vline(xintercept = 0, colour = "grey85") +
    geom_point(alpha = 0.70, size = 1.7) +
    facet_wrap(~ x_level, nrow = 1) +
    coord_equal(xlim = c(-1.05, 1.05), ylim = c(-1.05, 1.05)) +
    scale_colour_manual(values = GROUP_COLS, labels = c("Group 1", "Group 2")) +
    labs(title = "Residual direction clouds under the angular alternative",
         subtitle = "The groups have matched Fréchet mean, risk and radial residual law, but different residual directions.",
         x = "Projection on Cholesky off-diagonal direction e1", y = "Projection on log-diagonal direction e4",
         colour = "Group") +
    theme_bw(base_size = 11)
  ggsave(file.path(FIGDIR, "figure1c_direction_clouds.png"), p, width = 8.5, height = 3.3, dpi = 300)
  p
}

# Purpose:
#   Evidence profile plot.  Each ratio uses the theorem-specific critical value:
#   Test 1 uses its plug-in Gaussian vector law, Test 2 its projected
#   Brownian-bridge law, and Test 3 its plug-in spectral law.  Because Test 2 is
#   marginal rather than pointwise, its valid evidence ratio is repeated across
#   the display grid.
make_evidence_profiles <- function(scenarios = c("mean_risk", "radial", "directional"),
                                   B = CFG$Bprofile, n_per_group = CFG$n_show,
                                   Breference = CFG$Breference) {
  tasks <- expand.grid(replicate=seq_len(B),scenario_index=seq_along(scenarios),
                       KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE)
  message("SPD evidence profiles: ",nrow(tasks),
          " independent replicates across ",SIMULATION_CORES," worker(s).")
  rows <- checkpointed_parallel_rows(
    "evidence_profiles", tasks,
    list(B = B, n_per_group = n_per_group, Breference = Breference,
         Bbridge = CFG$Bbridge, Bspectral = CFG$Bspectral),
    function(task_index) {
      scenario_index <- as.integer(tasks$scenario_index[task_index])
      b <- as.integer(tasks$replicate[task_index])
      sc <- scenarios[scenario_index]
      task_seeds <- spd_task_seeds(
        "profile", design = "balanced", n_index = 1L,
        scenario = scenario_index, replicate = b
      )
      set.seed(task_seeds[["data"]])
      dat <- make_spd_data(n_per_group, scenario = sc)
      set.seed(task_seeds[["training"]])
      training <- make_spd_data(
        residual_training_size(n_per_group), scenario = sc
      )
      ans <- analyze_spd_dataset(dat, scenario = sc, x_grid = X_PROFILE,
                                 Breference = Breference,
                                 residual_training = training,
                                 reference_seeds = task_seeds)
      st <- ans$pointwise
      data.frame(scenario=sc,replicate=b,x=st$x,test=st$test,
                 ratio=st$stat/pmax(st$critical_0.95,1e-10),
                 data_seed = task_seeds[["data"]],
                 training_seed = task_seeds[["training"]])
    }
  )
  prof <- rows
  summar <- aggregate(ratio ~ scenario + x + test, prof,
                      FUN = function(z) c(q25 = quantile(z, 0.25), med = median(z), q75 = quantile(z, 0.75)))
  summar <- data.frame(summar[, 1:3], summar$ratio)
  names(summar)[4:6] <- c("q25", "median", "q75")
  write.csv(summar, file.path(TABDIR, "evidence_profiles.csv"), row.names = FALSE)
  summar$scenario <- factor(summar$scenario,
                            levels = scenarios,
                            labels = c("Mean/risk alternative", "Residual-CDF alternative", "Directional alternative"))
  p <- ggplot(summar, aes(x, median, colour = test, fill = test)) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +
    geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.14, colour = NA) +
    geom_line(linewidth = 1.0) +
    facet_wrap(~ scenario, ncol = 1) +
    scale_colour_manual(values = TEST_COLS, name = NULL) +
    scale_fill_manual(values = TEST_COLS, name = NULL) +
    labs(title = "Evidence profiles across covariates",
         subtitle = paste("Ratios use the 95% critical value from each test's",
                          "proved null reference law; Test 2 is marginal."),
         x = "Covariate x", y = "Evidence ratio", colour = NULL, fill = NULL) +
    theme_bw(base_size = 11)
  ggsave(file.path(FIGDIR, "figure2_evidence_profiles.png"), p, width = 7.5, height = 8.5, dpi = 300)
  summar
}

# Purpose:
#   Simulate rejection probabilities under feature-isolation designs.  Each
#   scenario changes one additional layer of the conditional object law while
#   retaining the lower-order features stated by the generator.  Each rejection
#   uses the null reference law proved for that test.
simulate_size_power <- function(n_seq = CFG$n_seq,
                                Breference = CFG$Breference,
                                Bmc = CFG$Bmc) {
  scenarios <- c("null", "mean_risk", "radial", "directional")
  tasks <- expand.grid(
    n_per_group = as.integer(n_seq),
    scenario_index = seq_along(scenarios),
    replicate = seq_len(Bmc),
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  message("Limiting-law simulation study: ", nrow(tasks),
          " independent replicates across ", SIMULATION_CORES, " worker(s).")
  raw <- checkpointed_parallel_rows(
    "size_power", tasks,
    list(n_seq = as.integer(n_seq), Breference = Breference, Bmc = Bmc,
         Bbridge = CFG$Bbridge, Bspectral = CFG$Bspectral,
         competitor_permutations = COMPETITOR_PERMUTATIONS),
    function(task_index) {
    task <- tasks[task_index, , drop = FALSE]
    npg <- as.integer(task$n_per_group)
    scenario_index <- as.integer(task$scenario_index)
    b <- as.integer(task$replicate)
    sc <- scenarios[scenario_index]
    n_train <- residual_training_size(npg)
    n_index <- match(npg, as.integer(n_seq))
    task_seeds <- spd_task_seeds(
      "size_power", design = "balanced", n_index = n_index,
      scenario = scenario_index, replicate = b
    )
    set.seed(task_seeds[["data"]])
    dat <- make_spd_data(npg, scenario = sc)
    set.seed(task_seeds[["training"]])
    training <- make_spd_data(n_train, scenario = sc)
    ans <- analyze_spd_dataset(
      dat, scenario = sc, x_grid = X_LEVELS,
      Breference = Breference, residual_training = training,
      reference_seeds = task_seeds
    )
    residual_values <- ans$components$residual$residuals
    residual_cvm <- dti_residual_cvm(
      residual_values[[1L]]$eps,
      residual_values[[2L]]$eps,
      permutations = COMPETITOR_PERMUTATIONS,
      alpha = CFG$alpha,
      seed = task_seeds[["residual_comparator"]]
    )
    gl <- ans$global
    data.frame(
      n_per_group = npg,
      n_eval_per_group = npg,
      n_train_per_group_test2 = n_train,
      scenario = sc,
      replicate = b,
      test = gl$test,
      reject = as.integer(gl$reject),
      p_value = gl$p_value,
      critical_value_method = gl$critical_value_method,
      residual_cvm_statistic = residual_cvm$statistic,
      residual_cvm_p_value = residual_cvm$p_value,
      residual_cvm_reject = as.integer(residual_cvm$reject),
      data_seed = task_seeds[["data"]],
      training_seed = task_seeds[["training"]],
      test1_reference_seed = task_seeds[["test1_reference"]],
      test2_reference_seed =
        SPD_DEFAULT_REFERENCE_SEEDS[["test2_reference"]],
      test3_reference_seed = task_seeds[["test3_reference"]],
      residual_comparator_seed = task_seeds[["residual_comparator"]],
      stringsAsFactors = FALSE
    )
    }
  )
  raw <- raw[
    order(match(raw$n_per_group, n_seq), match(raw$scenario, scenarios),
          raw$replicate, match(raw$test, names(TEST_COLS))),
    , drop = FALSE
  ]
  rownames(raw) <- NULL
  write.csv(raw, file.path(TABDIR, "size_power_raw.csv"), row.names = FALSE)
  residual_cvm_raw <- unique(raw[, c(
    "n_per_group", "n_eval_per_group", "n_train_per_group_test2",
    "scenario", "replicate", "residual_cvm_statistic",
    "residual_cvm_p_value", "residual_cvm_reject"
  )])
  residual_cvm_raw$test <- "residual CvM permutation"
  residual_cvm_raw$benchmark_family <- "same fitted metric residuals"
  residual_cvm_raw$proposed_target <- "residual"
  residual_cvm_raw$reference_draws <- COMPETITOR_PERMUTATIONS
  write.csv(
    residual_cvm_raw,
    file.path(TABDIR, "residual_cvm_comparator_raw.csv"),
    row.names = FALSE
  )
  residual_cvm_summary <- aggregate(
    residual_cvm_reject ~ n_per_group + n_eval_per_group +
      n_train_per_group_test2 + scenario + test + benchmark_family +
      proposed_target + reference_draws,
    residual_cvm_raw, mean
  )
  names(residual_cvm_summary)[
    names(residual_cvm_summary) == "residual_cvm_reject"
  ] <- "rejection_probability"
  residual_cvm_summary$mc_se <- sqrt(
    residual_cvm_summary$rejection_probability *
      (1 - residual_cvm_summary$rejection_probability) / Bmc
  )
  residual_cvm_summary$replicate_count <- Bmc
  residual_cvm_summary$success_count <- as.integer(round(
    residual_cvm_summary$rejection_probability * Bmc
  ))
  residual_cvm_interval <- dti_wilson_interval(
    residual_cvm_summary$success_count, residual_cvm_summary$replicate_count
  )
  residual_cvm_summary$ci_lower <- residual_cvm_interval[, "lower"]
  residual_cvm_summary$ci_upper <- residual_cvm_interval[, "upper"]
  residual_cvm_summary$truth_status <- dti_method_truth_status(
    residual_cvm_summary$test, residual_cvm_summary$scenario,
    x_design = "balanced"
  )
  write.csv(
    residual_cvm_summary,
    file.path(TABDIR, "residual_cvm_comparator_summary.csv"),
    row.names = FALSE
  )
  summar <- aggregate(
    reject ~ n_per_group + n_eval_per_group + n_train_per_group_test2 +
      scenario + test,
    raw, mean
  )
  names(summar)[names(summar) == "reject"] <- "rejection_probability"
  summar$mc_se <- sqrt(summar$rejection_probability * (1 - summar$rejection_probability) / Bmc)
  summar$replicate_count <- Bmc
  summar$success_count <- as.integer(round(summar$rejection_probability * Bmc))
  interval <- dti_wilson_interval(summar$success_count, summar$replicate_count)
  summar$ci_lower <- interval[, "lower"]
  summar$ci_upper <- interval[, "upper"]
  summar$truth_status <- dti_method_truth_status(
    summar$test, summar$scenario, x_design = "balanced"
  )
  write.csv(summar, file.path(TABDIR, "empirical_size_and_power.csv"), row.names = FALSE)

  plotdat <- summar
  plotdat$scenario <- factor(plotdat$scenario,
                             levels = scenarios,
                             labels = c("Conditional null", "Mean/risk alternative",
                                        "Residual-CDF alternative", "Directional alternative"))
  p <- ggplot(plotdat, aes(n_per_group, rejection_probability, colour = test)) +
    geom_hline(yintercept = 0.05, linetype = "dashed", colour = "grey45")
  if (length(unique(plotdat$n_per_group)) > 1L) {
    p <- p + geom_line(linewidth = 0.95)
  }
  p <- p +
    geom_point(size = 1.7) +
    geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper), width = 0) +
    facet_wrap(~ scenario, nrow = 2) +
    scale_colour_manual(values = TEST_COLS, name = NULL) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(title = "Empirical size and power under feature-isolated SPD alternatives",
         subtitle = "Each procedure uses its theorem-specific null reference law.",
         x = "Sample size per group", y = "Rejection probability", colour = NULL) +
    theme_bw(base_size = 11)
  ggsave(file.path(FIGDIR, "figure3_empirical_size_power.png"), p, width = 8.5, height = 6.5, dpi = 300)
  summar
}

# Purpose:
#   Monte Carlo average classification errors for the three feature-based
#   classifiers.  These descriptive rules show which feature layer contains
#   group information; they are not inferential competitors or test-power
#   estimates.
simulate_classification <- function(
    B = CFG$Bclassification,
    n_train = CFG$n_show, n_test = CFG$n_show) {
  scenarios <- c("mean_risk", "radial", "directional")
  tasks <- expand.grid(replicate=seq_len(B),scenario_index=seq_along(scenarios),
                       KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE)
  message("SPD classification: ",nrow(tasks),
          " independent replicates across ",SIMULATION_CORES," worker(s).")
  raw <- checkpointed_parallel_rows(
    "classification", tasks,
    list(B = B, n_train = n_train, n_test = n_test),
    function(task_index) {
      scenario_index <- as.integer(tasks$scenario_index[task_index])
      b <- as.integer(tasks$replicate[task_index])
      sc <- scenarios[scenario_index]
      task_seeds <- spd_task_seeds(
        "classification", design = "balanced", n_index = 1L,
        scenario = scenario_index, replicate = b
      )
      set.seed(task_seeds[["data"]])
      er <- classification_errors_once(n_train, n_test, sc)
      er$replicate <- b
      er$data_seed <- task_seeds[["data"]]
      er
    }
  )
  write.csv(raw, file.path(TABDIR, "classification_error_raw.csv"), row.names = FALSE)
  summar <- aggregate(
    error ~ scenario + classifier + n_train_per_group + n_test_per_group,
    raw, mean
  )
  se <- aggregate(
    error ~ scenario + classifier + n_train_per_group + n_test_per_group,
    raw,
    function(z) if (length(z) > 1L) sd(z) / sqrt(length(z)) else 0
  )
  summar$mc_se <- se$error
  summar$replicate_count <- B
  summar$diagnostic_scope <-
    "ancillary held-out feature classification; not an inferential test"
  write.csv(summar, file.path(TABDIR, "classification_error_summary.csv"), row.names = FALSE)

  plotdat <- summar
  plotdat$scenario <- factor(plotdat$scenario,
                             levels = scenarios,
                             labels = c("Mean/risk alternative", "Residual-CDF alternative", "Directional alternative"))
  p <- ggplot(plotdat, aes(classifier, error, fill = classifier)) +
    geom_col(width = 0.65) +
    geom_errorbar(aes(ymin = pmax(0, error - 1.96 * mc_se), ymax = pmin(1, error + 1.96 * mc_se)), width = 0.15) +
    facet_wrap(~ scenario, nrow = 1) +
    scale_fill_manual(values = CLASSIFIER_COLS, name = NULL) +
    coord_cartesian(ylim = c(0, 0.55)) +
    labs(title = "Held-out group-label prediction error",
         subtitle = "Ancillary feature classifiers; the directional prototype is not the raw-cap Test 3 statistic.",
         x = "Feature classifier", y = "Misclassification error",
         fill = NULL) +
    theme_bw(base_size = 11) +
    theme(axis.text.x = element_text(angle = 25, hjust = 1))
  ggsave(file.path(FIGDIR, "figure4_classification_errors.png"), p, width = 8.5, height = 3.8, dpi = 300)
  summar
}

# Purpose:
#   Simple unadjusted energy-distance statistic in log-Cholesky coordinates.
#   This is intentionally unsupervised: it ignores x and is used only to show
#   covariate confounding when X distributions differ by group.
energy_stat_unadjusted <- function(dat) {
  Z <- get_Z(dat)
  D <- as.matrix(dist(Z))
  id1 <- which(dat$group == "1")
  energy_stat_from_distance(D, id1)
}

energy_stat_from_distance <- function(distance_matrix, group1_indices) {
  total_size <- nrow(distance_matrix)
  n1 <- length(group1_indices)
  n2 <- total_size - n1
  if (n1 < 1L || n2 < 1L || ncol(distance_matrix) != total_size) {
    stop("Invalid distance matrix or group indices for the energy statistic.")
  }
  within1 <- sum(distance_matrix[group1_indices, group1_indices, drop = FALSE])
  selected_row_sum <- sum(rowSums(distance_matrix)[group1_indices])
  cross <- selected_row_sum - within1
  within2 <- sum(distance_matrix) - within1 - 2 * cross
  2 * cross / (n1 * n2) - within1 / n1^2 - within2 / n2^2
}

# The distance matrix is invariant under label permutations and is therefore
# computed once.  Batched indicator-matrix multiplication evaluates all
# within-group sums without repeatedly calling dist().
energy_permutation_pvalue <- function(dat, Bperm = CFG$Benergy,
                                      permutation_batch_size = 100L) {
  Z <- get_Z(dat)
  distance_matrix <- as.matrix(dist(Z))
  total_size <- nrow(distance_matrix)
  original_group1 <- which(dat$group == "1")
  n1 <- length(original_group1)
  n2 <- total_size - n1
  observed <- energy_stat_from_distance(distance_matrix, original_group1)
  row_sum <- rowSums(distance_matrix)
  total_sum <- sum(row_sum)
  permuted <- numeric(Bperm)
  batches <- split(seq_len(Bperm),
                   ceiling(seq_len(Bperm) / permutation_batch_size))
  for (take in batches) {
    membership <- matrix(0, length(take), total_size)
    for (r in seq_along(take)) {
      membership[r, sample.int(total_size, n1, replace = FALSE)] <- 1
    }
    within1 <- rowSums((membership %*% distance_matrix) * membership)
    selected_row_sum <- as.numeric(membership %*% row_sum)
    cross <- selected_row_sum - within1
    within2 <- total_sum - within1 - 2 * cross
    permuted[take] <- 2 * cross / (n1 * n2) -
      within1 / n1^2 - within2 / n2^2
  }
  (1 + sum(permuted >= observed)) / (Bperm + 1)
}

# Purpose:
#   Confounding check under all four scenarios required by the manuscript table.
#   Under the conditional null with imbalanced covariates, an unadjusted test can
#   reject because it compares marginal SPD distributions.  The supervised tests
#   use their theorem-specific null reference laws and target their stated
#   covariate-adjusted features.  The unadjusted energy diagnostic uses a standard
#   label-permutation reference for the marginal-law null.
simulate_confounding_check <- function(n_per_group = CFG$n_show,
                                       Breference = CFG$Breference,
                                       Bmc = CFG$Bmc) {
  scenarios <- c("null", "mean_risk", "radial", "directional")
  n_train_per_group <- residual_training_size(n_per_group)
  tasks <- expand.grid(replicate=seq_len(Bmc),scenario_index=seq_along(scenarios),
                       KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE)
  message("SPD confounding simulation: ",nrow(tasks),
          " independent replicates across ",SIMULATION_CORES," worker(s).")
  raw <- checkpointed_parallel_rows(
    "confounding", tasks,
    list(n_per_group = n_per_group, Breference = Breference,
         Benergy = CFG$Benergy, Bmc = Bmc, Bbridge = CFG$Bbridge,
         Bspectral = CFG$Bspectral),
    function(task_index) {
      scenario_index <- as.integer(tasks$scenario_index[task_index])
      b <- as.integer(tasks$replicate[task_index])
      sc <- scenarios[scenario_index]
      task_seeds <- spd_task_seeds(
        "confounding", design = "imbalanced", n_index = 1L,
        scenario = scenario_index, replicate = b
      )
      set.seed(task_seeds[["data"]])
      dat <- make_spd_data(
        n_per_group,
        scenario = sc,
        x_mode = "imbalanced"
      )

      est <- energy_stat_unadjusted(dat)
      p_energy <- with_preserved_random_seed({
        set.seed(task_seeds[["energy_reference"]])
        energy_permutation_pvalue(dat, Bperm = CFG$Benergy)
      })
      energy_row <- data.frame(
        scenario = sc,
        test = "Unadjusted energy",
        replicate = b,
        reject = as.integer(p_energy <= CFG$alpha),
        p_value = p_energy,
        n_eval_per_group = n_per_group,
        n_train_per_group_test2 = n_train_per_group,
        data_seed = task_seeds[["data"]],
        training_seed = task_seeds[["training"]],
        reference_seed = task_seeds[["energy_reference"]],
        stringsAsFactors = FALSE
      )

      set.seed(task_seeds[["training"]])
      residual_training <- make_spd_data(
        n_train_per_group, scenario = sc,
        x_mode = "imbalanced"
      )
      gl <- analyze_spd_dataset(
        dat, scenario = sc, x_mode = "imbalanced", x_grid = X_LEVELS,
        Breference = Breference, residual_training = residual_training,
        reference_seeds = task_seeds
      )$global
      test_rows <- lapply(seq_len(nrow(gl)),function(i) {
        data.frame(
          scenario = sc,
          test = gl$test[i],
          replicate = b,
          reject = as.integer(gl$reject[i]),
          p_value = gl$p_value[i],
          n_eval_per_group = n_per_group,
          n_train_per_group_test2 = n_train_per_group,
          data_seed = task_seeds[["data"]],
          training_seed = task_seeds[["training"]],
          reference_seed = switch(
            gl$test[i],
            "mean/variance" = task_seeds[["test1_reference"]],
            "residual" =
              SPD_DEFAULT_REFERENCE_SEEDS[["test2_reference"]],
            "angle-based" = task_seeds[["test3_reference"]]
          ),
          stringsAsFactors = FALSE
        )
      })
      do.call(rbind,c(list(energy_row),test_rows))
    }
  )
  rownames(raw) <- NULL
  write.csv(raw, file.path(TABDIR, "confounding_check_raw.csv"), row.names = FALSE)

  summar <- aggregate(
    reject ~ scenario + test + n_eval_per_group + n_train_per_group_test2,
    raw, mean
  )
  names(summar)[names(summar) == "reject"] <- "rejection_probability"
  se <- aggregate(
    reject ~ scenario + test + n_eval_per_group + n_train_per_group_test2,
    raw,
    function(z) {
      phat <- mean(z)
      sqrt(phat * (1 - phat) / length(z))
    }
  )
  names(se)[names(se) == "reject"] <- "mc_se"
  summar <- merge(
    summar, se,
    by = c("scenario", "test", "n_eval_per_group",
           "n_train_per_group_test2"),
    sort = FALSE
  )
  summar$replicate_count <- Bmc
  summar$success_count <- as.integer(round(
    summar$rejection_probability * summar$replicate_count
  ))
  confounding_interval <- dti_wilson_interval(
    summar$success_count, summar$replicate_count
  )
  summar$ci_lower <- confounding_interval[, "lower"]
  summar$ci_upper <- confounding_interval[, "upper"]
  summar$truth_status <- dti_method_truth_status(
    summar$test, summar$scenario, x_design = "imbalanced"
  )

  scenario_order <- c("null", "mean_risk", "radial", "directional")
  test_order <- c("Unadjusted energy", "mean/variance", "residual", "angle-based")
  summar$scenario <- factor(summar$scenario, levels = scenario_order)
  summar$test <- factor(summar$test, levels = test_order)
  summar <- summar[order(summar$scenario, summar$test), , drop = FALSE]
  summar$scenario <- as.character(summar$scenario)
  summar$test <- as.character(summar$test)
  rownames(summar) <- NULL

  write.csv(summar, file.path(TABDIR, "confounding_check_summary.csv"), row.names = FALSE)

  plotdat <- summar
  plotdat$scenario_label <- factor(
    plotdat$scenario,
    levels = scenario_order,
    labels = c(
      "Conditional null",
      "Mean/risk alternative",
      "Radial-residual alternative",
      "Directional alternative"
    )
  )

  p <- ggplot(plotdat, aes(test, rejection_probability, fill = test)) +
    geom_col(width = 0.65) +
    geom_errorbar(
      aes(
        ymin = ci_lower,
        ymax = ci_upper
      ),
      width = 0.14
    ) +
    geom_hline(yintercept = CFG$alpha, linetype = "dashed", colour = "grey45") +
    facet_wrap(~ scenario_label, nrow = 2) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(
      title = "Covariate-confounding check",
      subtitle = paste(
        "The unadjusted energy test compares marginal log-Cholesky laws;",
        "the supervised procedures adjust for the covariate."
      ),
      x = "Method",
      y = "Rejection probability",
      fill = NULL
    ) +
    theme_bw(base_size = 11) +
    theme(
      axis.text.x = element_text(angle = 30, hjust = 1),
      legend.position = "none"
    )

  ggsave(
    file.path(FIGDIR, "figure5_covariate_confounding_check.png"),
    p,
    width = 9.0,
    height = 6.5,
    dpi = 300
  )

  summar
}

# -----------------------------------------------------------------------------
# Section 7A. Paste-ready LaTeX tables
# -----------------------------------------------------------------------------

format_latex_estimate_se <- function(estimate, se, digits = 3L) {
  sprintf(paste0("%.", digits, "f\\,(%.", digits, "f)"), estimate, se)
}

write_spd_operating_table <- function(n0 = NULL, digits = 3L) {
  size_power <- read.csv(
    file.path(TABDIR, "empirical_size_and_power.csv"),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  required_columns <- c("scenario", "test", "rejection_probability", "mc_se",
                        "truth_status", "ci_lower", "ci_upper")
  if (length(setdiff(required_columns, names(size_power)))) {
    stop("Operating-table summary is missing truth-status or Wilson-interval columns.")
  }

  if (is.null(n0)) n0 <- max(size_power$n_per_group)
  sp <- size_power[size_power$n_per_group == n0, , drop = FALSE]
  N0 <- unique(sp$n_train_per_group_test2)
  if (length(N0) != 1L) {
    stop("Expected one Test-2 nuisance-training size at n_per_group = ", n0, ".")
  }

  extract_entry <- function(data, scenario, test, value_col, se_col) {
    z <- data[data$scenario == scenario & data$test == test, , drop = FALSE]
    if (nrow(z) != 1L) {
      stop("Expected one row for scenario='", scenario,
           "', test='", test, "'; found ", nrow(z), ".")
    }
    sprintf(paste0("%s: %.", digits, "f [%.", digits, "f, %.", digits,
                   "f]\\,(%.", digits, "f)"),
            z$truth_status[1L], z[[value_col]][1L], z$ci_lower[1L],
            z$ci_upper[1L], z[[se_col]][1L])
  }

  rej <- function(sc, tt) extract_entry(
    sp, sc, tt, "rejection_probability", "mc_se"
  )

  rows <- data.frame(
    label = c(
      "Conditional null",
      "Mean--risk alternative",
      "Radial-residual alternative",
      "Directional alternative"
    ),
    mv_rej = c(rej("null", "mean/variance"), rej("mean_risk", "mean/variance"),
               rej("radial", "mean/variance"), rej("directional", "mean/variance")),
    res_rej = c(rej("null", "residual"), rej("mean_risk", "residual"),
                rej("radial", "residual"), rej("directional", "residual")),
    ang_rej = c(rej("null", "angle-based"), rej("mean_risk", "angle-based"),
                rej("radial", "angle-based"), rej("directional", "angle-based")),
    stringsAsFactors = FALSE
  )

  latex_rows <- vapply(seq_len(nrow(rows)), function(i) {
    paste0(
      rows$label[i], " & ", rows$mv_rej[i], " & ", rows$res_rej[i], " & ",
      rows$ang_rej[i], " \\\\"
    )
  }, character(1L))

  latex <- c(
    "\\begin{table}[t]",
    "\\centering",
    sprintf(paste0(
      "\\caption{Empirical rejection rates for SPD responses under the ",
      "log--Cholesky metric with evaluation size $m=%d$ and independent ",
      "Test~2 nuisance-training size $N=%d$ per group. Each procedure uses ",
      "the reference distribution described in the manuscript. Entries are rejection ",
      "rates [95\\%% Wilson intervals] (MCSE), prefixed by each method's ",
      "truth status. Null-status entries are null rejection rates and ",
      "alternative-status entries are alternative rejection rates; mixed-method ",
      "rows are not all called power.}"), n0, N0),
    "\\label{tab:spd-operating}",
    "\\small",
    "\\resizebox{\\linewidth}{!}{%",
    "\\begin{tabular}{lccc}",
    "\\toprule",
    paste0("Scenario & Test~1 (target--risk) & Test~2 (residual distribution) ",
           "& Test~3 (angle-based) \\\\"),
    "\\midrule",
    latex_rows,
    "\\bottomrule",
    "\\end{tabular}%",
    "}",
    "\\end{table}"
  )

  outfile <- file.path(TABDIR, "spd_operating_characteristics_table.tex")
  writeLines(latex, outfile, useBytes = TRUE)
  message("SPD operating table written to: ", outfile)
  invisible(latex)
}

write_spd_classification_table <- function(digits = 3L) {
  classification <- read.csv(
    file.path(TABDIR, "classification_error_summary.csv"),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  required <- c(
    "scenario", "classifier", "error", "mc_se", "n_train_per_group",
    "n_test_per_group", "replicate_count"
  )
  if (length(setdiff(required, names(classification))) > 0L) {
    stop("classification_error_summary.csv has an incompatible schema.")
  }
  n_train <- unique(classification$n_train_per_group)
  n_test <- unique(classification$n_test_per_group)
  B <- unique(classification$replicate_count)
  if (length(n_train) != 1L || length(n_test) != 1L || length(B) != 1L) {
    stop("Classification summary must have one train size, test size, and replicate count.")
  }
  get_error <- function(sc, classifier) {
    z <- classification[
      classification$scenario == sc & classification$classifier == classifier,
      , drop = FALSE
    ]
    if (nrow(z) != 1L) {
      stop("Expected one classification row for scenario='", sc,
           "' and classifier='", classifier, "'.")
    }
    format_latex_estimate_se(z$error[1L], z$mc_se[1L], digits)
  }
  scenarios <- c("mean_risk", "radial", "directional")
  labels <- c("Mean--risk alternative", "Radial-residual alternative",
              "Directional alternative")
  latex_rows <- vapply(seq_along(scenarios), function(i) {
    paste0(
      labels[i], " & ",
      get_error(scenarios[i], CLASSIFIER_LABELS[["target_risk"]]), " & ",
      get_error(scenarios[i], CLASSIFIER_LABELS[["residual_law"]]), " & ",
      get_error(scenarios[i], CLASSIFIER_LABELS[["directional"]]), " \\\\"
    )
  }, character(1L))
  latex <- c(
    "\\begin{table}[t]", "\\centering",
    sprintf(paste0(
      "\\caption{Ancillary held-out feature-classification errors for SPD ",
      "responses, using %d training and %d test observations per group over ",
      "%d Monte Carlo replicates. Entries are errors with Monte Carlo standard ",
      "errors in parentheses. These classifiers are not Tests~1--3; in ",
      "particular, the directional-prototype classifier is not the raw-cap ",
      "Test~3 statistic.}"), n_train, n_test, B),
    "\\label{tab:spd-classification-diagnostic}", "\\small",
    "\\resizebox{\\linewidth}{!}{%", "\\begin{tabular}{lccc}",
    "\\toprule",
    paste0("Scenario & Target--risk features & Residual-law features ",
           "& Directional-prototype features \\\\"),
    "\\midrule", latex_rows, "\\bottomrule", "\\end{tabular}%", "}",
    "\\end{table}"
  )
  outfile <- file.path(TABDIR, "spd_classification_diagnostic_table.tex")
  writeLines(latex, outfile, useBytes = TRUE)
  message("SPD classification diagnostic table written to: ", outfile)
  invisible(latex)
}

write_spd_confounding_table <- function(digits = 3L) {
  conf <- read.csv(
    file.path(TABDIR, "confounding_check_summary.csv"),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  get_prob <- function(sc, tt) {
    z <- conf[conf$scenario == sc & conf$test == tt, , drop = FALSE]
    if (nrow(z) != 1L) {
      stop("Expected one confounding result for scenario='", sc,
           "', test='", tt, "'; found ", nrow(z), ".")
    }
    format_latex_estimate_se(
      z$rejection_probability[1L], z$mc_se[1L], digits
    )
  }
  n_eval <- unique(conf$n_eval_per_group)
  n_train <- unique(conf$n_train_per_group_test2)
  B <- unique(conf$replicate_count)
  if (length(n_eval) != 1L || length(n_train) != 1L || length(B) != 1L) {
    stop("SPD confounding summary has inconsistent sample sizes or replicate counts.")
  }

  rows <- data.frame(
    label = c(
      "Conditional null",
      "Mean--risk alternative",
      "Radial-residual alternative",
      "Directional alternative"
    ),
    energy = c(get_prob("null", "Unadjusted energy"),
               get_prob("mean_risk", "Unadjusted energy"),
               get_prob("radial", "Unadjusted energy"),
               get_prob("directional", "Unadjusted energy")),
    mv = c(get_prob("null", "mean/variance"), get_prob("mean_risk", "mean/variance"),
           get_prob("radial", "mean/variance"), get_prob("directional", "mean/variance")),
    residual = c(get_prob("null", "residual"),
                 get_prob("mean_risk", "residual"),
                 get_prob("radial", "residual"),
                 get_prob("directional", "residual")),
    angle = c(get_prob("null", "angle-based"), get_prob("mean_risk", "angle-based"),
              get_prob("radial", "angle-based"), get_prob("directional", "angle-based")),
    stringsAsFactors = FALSE
  )

  latex_rows <- vapply(seq_len(nrow(rows)), function(i) {
    paste0(rows$label[i], " & ", rows$energy[i], " & ", rows$mv[i], " & ",
           rows$residual[i], " & ", rows$angle[i], " \\\\ ")
  }, character(1L))
  # Remove the harmless terminal space after each row terminator.
  latex_rows <- sub(" $", "", latex_rows)

  latex <- c(
    "\\begin{table}[t]",
    "\\centering",
    paste0(
      "\\caption{Covariate-confounding diagnostic for SPD responses under the ",
      "log--Cholesky metric with $X\\mid G=1$ distributed as 0.10 Uniform$(0,1)$ ",
      "plus 0.90 Beta$(2,5)$, and the group-2 beta component reversed. Entries are empirical ",
      "rejection probabilities with Monte Carlo standard errors in parentheses, ",
      "using $m=", n_eval, "$ evaluation and $N=", n_train,
      "$ Test~2 training observations per group over $B=", B, "$ replicates. ",
      "The unadjusted energy test compares marginal ",
      "object laws; the proposed procedures target covariate-adjusted features.}"
    ),
    "\\label{tab:spd-confounding}",
    "\\small",
    "\\resizebox{0.96\\linewidth}{!}{%",
    "\\begin{tabular}{lcccc}",
    "\\toprule",
    paste0("Scenario & Unadjusted energy & Test~1 (target--risk) ",
           "& Test~2 (residual distribution) & Test~3 (angular caps) \\\\"),
    "\\midrule",
    latex_rows,
    "\\bottomrule",
    "\\end{tabular}%",
    "}",
    "\\end{table}"
  )

  outfile <- file.path(TABDIR, "spd_covariate_confounding_table.tex")
  writeLines(latex, outfile, useBytes = TRUE)
  message("SPD confounding table written to: ", outfile)
  invisible(latex)
}

# -----------------------------------------------------------------------------
# Section 8. Pointwise evidence table and null overlay data
# -----------------------------------------------------------------------------

# Purpose:
#   A compact pointwise evidence table at x = 0.25, 0.50, 0.75 for each targeted
#   alternative.  It reports statistic, critical value, p-value and rejection.
make_pointwise_evidence_tables <- function(n_per_group = CFG$n_show,
                                           Breference = CFG$Breference) {
  scenarios <- c("mean_risk", "radial", "directional")
  rows <- list(); global_rows <- list(); diagnostic_rows <- list(); idx <- 1
  for (scenario_index in seq_along(scenarios)) {
    sc <- scenarios[scenario_index]
    task_seeds <- spd_task_seeds(
      "pointwise", design = "balanced", n_index = 1L,
      scenario = scenario_index, replicate = 1L
    )
    set.seed(task_seeds[["data"]])
    dat <- make_spd_data(n_per_group, scenario = sc)
    set.seed(task_seeds[["training"]])
    training <- make_spd_data(residual_training_size(n_per_group), scenario = sc)
    ans <- analyze_spd_dataset(dat, scenario = sc, x_grid = X_LEVELS,
                               Breference = Breference,
                               residual_training = training,
                               reference_seeds = task_seeds)
    ev <- ans$pointwise
    ev$scenario <- sc
    rows[[idx]] <- ev
    gl <- ans$global
    gl$scenario <- sc
    global_rows[[idx]] <- gl
    dg <- ans$residual_diagnostics
    dg$scenario <- sc
    diagnostic_rows[[idx]] <- dg
    idx <- idx + 1
  }
  out <- do.call(rbind, rows)
  out <- out[, intersect(c("scenario", "x", "test", "stat", "critical_0.95",
                           "p_value", "reject", "scope"), names(out))]
  write.csv(out, file.path(TABDIR, "pointwise_rejection_evidence.csv"), row.names = FALSE)
  global_out <- do.call(rbind, global_rows)
  write.csv(global_out, file.path(TABDIR, "global_rejection_evidence.csv"), row.names = FALSE)
  write.csv(do.call(rbind, diagnostic_rows),
            file.path(TABDIR, "honest_residual_diagnostics.csv"),
            row.names = FALSE)

  # Retain the historical filename, but identify the theorem-specific reference
  # law.  No DGM-generated null sample enters this table.
  overlay <- out[, intersect(c("scenario", "x", "test", "stat",
                               "critical_0.95", "p_value"), names(out))]
  names(overlay)[names(overlay) == "stat"] <- "observed"
  overlay$reference <- ifelse(
    overlay$test == "mean/variance",
    "plug-in multivariate-Gaussian influence-function law",
    ifelse(
      overlay$test == "residual",
      "projected Brownian-bridge limiting law",
      "plug-in spectral Gaussian quadratic-form law"
    )
  )
  write.csv(overlay, file.path(TABDIR, "null_overlay_summary.csv"), row.names = FALSE)
  out
}

# -----------------------------------------------------------------------------
# Section 8A. Optional nonflat CAT(0) validation under the affine-invariant metric
# -----------------------------------------------------------------------------

# The log-Cholesky experiment is flat.  Setting NONFLAT_CAT0_SIM=1 additionally
# runs a compact 2 x 2 SPD experiment under the affine-invariant Riemannian
# metric.  This SPD manifold is a nonflat Hadamard space.  The validation uses
# raw responses, fixed intrinsic anchors/caps and the same plug-in spectral law
# as Test 3.  It is deliberately separate from the retained DGM.

sym_matrix_function <- function(A, fun) {
  ee <- eigen((A + t(A)) / 2, symmetric = TRUE)
  ee$vectors %*% diag(fun(ee$values), nrow = length(ee$values)) %*% t(ee$vectors)
}

spd_sqrtm <- function(A) sym_matrix_function(A, sqrt)
spd_invsqrtm <- function(A) sym_matrix_function(A, function(z) 1 / sqrt(z))
spd_logm <- function(A) sym_matrix_function(A, log)
spd_expm <- function(A) sym_matrix_function(A, exp)

airm_dist <- function(A, B) {
  Aih <- spd_invsqrtm(A)
  L <- spd_logm(Aih %*% B %*% Aih)
  sqrt(sum(L^2))
}

airm_log <- function(A, B) {
  Ah <- spd_sqrtm(A); Aih <- spd_invsqrtm(A)
  Ah %*% spd_logm(Aih %*% B %*% Aih) %*% Ah
}

airm_exp <- function(A, V) {
  Ah <- spd_sqrtm(A); Aih <- spd_invsqrtm(A)
  Ah %*% spd_expm(Aih %*% V %*% Aih) %*% Ah
}

airm_inner <- function(A, U, V) {
  Ai <- solve(A)
  sum((Ai %*% U %*% Ai) * V)
}

airm_angle <- function(Y, anchor, probe) {
  U <- airm_log(anchor, Y)
  V <- airm_log(anchor, probe)
  nu <- sqrt(max(airm_inner(anchor, U, U), 0))
  nv <- sqrt(max(airm_inner(anchor, V, V), 0))
  if (nu <= 1e-12 || nv <= 1e-12) return(NA_real_)
  cs <- airm_inner(anchor, U, V) / (nu * nv)
  acos(max(-1, min(1, cs)))
}

airm_base <- function(x) {
  th <- 0.30 * x
  R <- matrix(c(cos(th), -sin(th), sin(th), cos(th)), 2, 2)
  R %*% diag(c(exp(0.35 * x), exp(-0.20 * x))) %*% t(R)
}

AIRM_H1 <- diag(c(1, -1)) / sqrt(2)
AIRM_H2 <- matrix(c(0, 1, 1, 0), 2, 2) / sqrt(2)

draw_airm_response <- function(x, group, scenario) {
  center <- airm_base(x)
  axis <- if (scenario == "directional" && group == 2) AIRM_H2 else AIRM_H1
  if (scenario == "null" && runif(1) < 0.5) axis <- AIRM_H2
  sign <- sample(c(-1, 1), 1)
  noise <- matrix(rnorm(4, sd = 0.035), 2, 2)
  noise <- (noise + t(noise)) / 2
  H <- sign * 0.32 * axis + noise
  Ch <- spd_sqrtm(center)
  airm_exp(center, Ch %*% H %*% Ch)
}

make_airm_data <- function(n_per_group, scenario = c("null", "directional")) {
  scenario <- match.arg(scenario)
  group <- factor(rep(1:2, each = n_per_group))
  x <- runif(2 * n_per_group)
  Y <- lapply(seq_along(x), function(i) {
    draw_airm_response(x[i], as.integer(group[i]), scenario)
  })
  dat <- data.frame(id = seq_along(x), group = group, x = x)
  dat$Y <- I(Y)
  dat
}

make_airm_angle_library <- function(x_grid = X_LEVELS) {
  directions <- list(AIRM_H1, -AIRM_H1, AIRM_H2, -AIRM_H2,
                     unit_vec(as.vector(AIRM_H1 + AIRM_H2)),
                     unit_vec(as.vector(AIRM_H1 - AIRM_H2)))
  directions <- lapply(directions, function(z) matrix(z, 2, 2))
  rows <- list(); idx <- 1L
  for (xx in x_grid) {
    anchor <- airm_base(xx)
    Ah <- spd_sqrtm(anchor)
    for (H in directions) {
      probe <- airm_exp(anchor, Ah %*% (0.55 * H) %*% Ah)
      for (rr in c(pi / 12, pi / 6, pi / 4)) {
        rows[[idx]] <- list(anchor = anchor, probe = probe, radius = rr)
        idx <- idx + 1L
      }
    }
  }
  rows
}

airm_cap_matrix <- function(Y, library) {
  out <- matrix(0, length(Y), length(library))
  for (r in seq_along(library)) {
    theta <- library[[r]]
    ang <- vapply(Y, airm_angle, numeric(1),
                  anchor = theta$anchor, probe = theta$probe)
    out[, r] <- as.numeric(!is.na(ang) & ang <= theta$radius)
  }
  out
}

airm_angle_test <- function(
    dat, x_grid = X_LEVELS,
    number_of_draws = if (SMOKE_SIM) 99L else CFG$Bspectral,
    reference_seed = SPD_DEFAULT_REFERENCE_SEEDS[["test3_reference"]]) {
  library <- make_airm_angle_library(x_grid)
  groups <- levels(dat$group)
  n_g <- as.numeric(table(dat$group)[groups])
  h <- angle_bandwidth(min(n_g))
  feature <- lapply(groups, function(g) {
    airm_cap_matrix(dat$Y[dat$group == g], library)
  })
  x_group <- lapply(groups, function(g) dat$x[dat$group == g])
  spectral_result <- with_preserved_random_seed(
    spectral_angular_cap_test(
      cap_features = feature,
      predictor_values = x_group,
      predictor_grid = x_grid,
      bandwidth = h,
      predictor_dimension = 1L,
      alpha = CFG$alpha,
      number_of_draws = number_of_draws,
      seed = reference_seed
    )
  )
  data.frame(
    stat = spectral_result$global$statistic,
    critical_0.95 = spectral_result$global$critical_value,
    p_value = spectral_result$global$p_value,
    reject = spectral_result$global$reject,
    n_eval_per_group = min(n_g),
    bandwidth = h,
    B_spectral_reference = number_of_draws,
    critical_value_method = "plug-in spectral Gaussian quadratic-form law"
  )
}

run_optional_nonflat_validation <- function() {
  n0 <- if (SMOKE_SIM) 20 else if (FAST_SIM) 50 else 80
  nonflat_scenarios <- c("null", "directional")
  rows <- lapply(seq_along(nonflat_scenarios), function(scenario_index) {
    sc <- nonflat_scenarios[scenario_index]
    task_seeds <- spd_task_seeds(
      "validity", design = "balanced", n_index = 2L,
      scenario = scenario_index, replicate = 1L
    )
    set.seed(task_seeds[["data"]])
    ans <- airm_angle_test(
      make_airm_data(n0, sc),
      reference_seed = task_seeds[["test3_reference"]]
    )
    ans$scenario <- sc
    ans
  })
  out <- do.call(rbind, rows)
  write.csv(out, file.path(TABDIR, "nonflat_airm_angle_validation.csv"),
            row.names = FALSE)
  out
}

# -----------------------------------------------------------------------------
# Section 9. Main driver
# -----------------------------------------------------------------------------

message("Generating SPD log-Cholesky positive-control simulation outputs...")
RUN_STARTED <- file.path(OUTDIR, "RUN_STARTED")
writeLines(
  c("status=running", paste0("run_mode=", RUN_MODE),
    paste0("workers=", SIMULATION_CORES), paste0("started=", Sys.time())),
  RUN_STARTED, useBytes = TRUE
)
message("Effective workers: ", SIMULATION_CORES,
        "; checkpoints: ", CHECKPOINT_DIRECTORY)
flush.console()

# Sanity check: generated matrices are genuinely SPD after inverse log-Cholesky.
validity_seeds <- spd_task_seeds(
  "validity", design = "balanced", n_index = 1L,
  scenario = 5L, replicate = 1L
)
set.seed(validity_seeds[["data"]])
validity <- spd_validity_table(make_spd_data(30, "combined"), n_check = 60)
write.csv(validity, file.path(TABDIR, "spd_validity_check.csv"), row.names = FALSE)

# Analytic check for the continuous matched-second-moment radial alternative.
write.csv(SPD_RADIAL_MIXTURE_CHECK,
          file.path(TABDIR, "spd_radial_mixture_check.csv"),
          row.names = FALSE)

# Verify the exact global-Fréchet conditional-loss specification induced by the
# common, fixed expanded predictor basis.
correct_spec <- check_global_correct_specification()
write.csv(correct_spec, file.path(TABDIR, "global_frechet_correct_spec_check.csv"),
          row.names = FALSE)
if (!all(correct_spec$exact_to_tolerance)) {
  stop("The prespecified predictor expansion failed the global-Fréchet correct-specification check.")
}

# Main target-separation plots.
plot_mean_risk_ellipses()
radial_plot_seeds <- spd_task_seeds(
  "validity", design = "balanced", n_index = 1L,
  scenario = 3L, replicate = 2L
)
set.seed(radial_plot_seeds[["data"]])
radial_plot_data <- make_spd_data(CFG$n_show, "radial")
set.seed(radial_plot_seeds[["training"]])
radial_plot_training <- make_spd_data(
  residual_training_size(CFG$n_show), "radial"
)
plot_radial_residual_cdfs(radial_plot_data, radial_plot_training)
direction_plot_seeds <- spd_task_seeds(
  "validity", design = "balanced", n_index = 1L,
  scenario = 4L, replicate = 2L
)
set.seed(direction_plot_seeds[["data"]])
plot_direction_clouds(make_spd_data(CFG$n_show, "directional"))

# Test 2's reference law depends only on the equal group proportions and the
# numerical draw/grid settings.  Compute it once in the parent process so forked
# workers inherit the cache instead of independently generating 20,000 bridges.
message("Precomputing the shared projected Brownian-bridge reference...")
invisible(residual_limit_critical_values(
  0, 0, c(CFG$n_show, CFG$n_show), alpha = CFG$alpha,
  number_of_draws = CFG$Bbridge, grid_size = CFG$bridge_grid,
  seed = SPD_DEFAULT_REFERENCE_SEEDS[["test2_reference"]]
))

# Pointwise evidence table.
pointwise <- make_pointwise_evidence_tables()

# Evidence profiles use the theorem-specific critical value for each test.
message("Generating theorem-aligned evidence profiles...")
profiles <- make_evidence_profiles()

# Empirical size and power.
size_power <- simulate_size_power()

# Held-out classification errors.
class_err <- simulate_classification()

# Covariate-confounding diagnostic.
confound <- simulate_confounding_check()

# Optional nonflat CAT(0) validation, requested with NONFLAT_CAT0_SIM=1.
nonflat_validation <- if (RUN_NONFLAT_VALIDATION) {
  message("Running optional nonflat affine-invariant SPD angle validation...")
  run_optional_nonflat_validation()
} else NULL

# Paste-ready main-paper tables.
write_spd_operating_table()
write_spd_classification_table()
write_spd_confounding_table()

message("Done. Figures written to: ", FIGDIR)
message("Tables written to: ", TABDIR)

################################################################################
# End of file
#################################################################################
# Revision notes:
#   - Test 1 uses its plug-in multivariate-Gaussian influence-function law.
#   - Test 2 uses the explicit projected Brownian-bridge limiting law, simulated
#     independently of the observations and cached by group proportions.
#   - Test 3 uses eigenvalues of the plug-in angular-cap covariance matrix and
#     the resulting Gaussian quadratic-form law.
#   - Test 2 uses epsilon = squared distance / rho_hat(X) on an independent
#     evaluation sample and N_train = ceiling(n_eval^1.6) nuisance observations.
#   - Every squared-radius law is bounded and continuous.  The baseline law
#     matches the first two moments of Gamma(55,55), and the radial positive
#     control has E(R^2)=1, so the fitted residual CDFs are Lipschitz.
#   - Test 3 uses raw-response angular caps at fixed anchors and probes; every
#     angle is computed from log-Cholesky metric distances.
#   - Residual directions used in target-separation plots/classifiers are
#     ancillary diagnostics and are not the Test-3 response statistic.

# -----------------------------------------------------------------------------
# Section 10. Reproducibility record
# -----------------------------------------------------------------------------

write_run_manifest <- function() {
  manifest <- data.frame(
    field = c("script", "script_md5", "limiting_law_helper_md5",
              "comparison_helper_md5", "simulation_design_helper_md5",
              "R_version", "RNG_kind",
              "seed", "test1_reference_seed_rule",
              "test2_reference_seed", "test3_reference_seed",
              "nonflat_reference_seed", "run_mode", "simulation_workers", "n_show",
              "slurm_job_id", "slurm_cpu_source", "slurm_allocated_cpus",
              "B_test1_gaussian_reference", "B_test2_bridge_reference",
              "test2_bridge_grid", "B_test3_spectral_reference",
              "B_energy_permutation_reference",
              "B_residual_comparator_permutations",
              "B_evaluation", "B_profile", "sample_size_grid", "alpha",
              "evaluation_points", "residual_training_rule",
              "residual_bandwidth_rule", "residual_scale_floor",
              "radial_alternative_law",
              "angle_bandwidth_rule", "residual_definition", "angle_feature",
              "test2_critical_value_method", "test3_critical_value_method",
              "moore_penrose_relative_tolerance",
              "classification_replicates", "classification_n_train_per_group",
              "classification_n_test_per_group", "classification_status",
              "NONFLAT_CAT0_SIM", "nonflat_output_file",
              "output_directory", "completion_sentinel"),
    value = c(
      SCRIPT_NAME, SCRIPT_CHECKSUM, LIMIT_HELPER_CHECKSUM,
      COMPARISON_HELPER_CHECKSUM, SIMULATION_HELPER_CHECKSUM,
      R_VERSION_STRING, RNG_KIND_SIGNATURE,
      paste("injective dti_simulation_seed registry with geometry=spd;",
            "coordinates are stage, design, sample-size index, scenario,",
            "replicate, and within-task stream"),
      "within-task stream 2; caller RNG state restored after Gaussian draws",
      paste0(
        "fixed projected Brownian-bridge reference seed ",
        SPD_DEFAULT_REFERENCE_SEEDS[["test2_reference"]],
        "; precomputed once and shared by all equal-proportion data sets"
      ),
      "within-task stream 4; fixed spectral law within each Monte Carlo task",
      "stage=validity, n_index=2, streams 0 and 4",
      RUN_MODE,
      as.character(SIMULATION_CORES),
      as.character(CFG$n_show),
      Sys.getenv("SLURM_JOB_ID", ""),
      if (length(SLURM_CPU_INDEX)) SLURM_CPU_VARIABLES[SLURM_CPU_INDEX] else "",
      if (is.na(SLURM_ALLOCATED_CORES)) "" else as.character(SLURM_ALLOCATED_CORES),
      as.character(CFG$Breference),
      as.character(CFG$Bbridge),
      as.character(CFG$bridge_grid),
      as.character(CFG$Bspectral),
      as.character(CFG$Benergy),
      as.character(COMPETITOR_PERMUTATIONS),
      as.character(CFG$Bmc),
      as.character(CFG$Bprofile),
      paste(CFG$n_seq, collapse = ","),
      as.character(CFG$alpha),
      paste(X_LEVELS, collapse = ","),
      "N_train = ceiling(n_eval^1.6) per group",
      "b_N = (log(N_train)/N_train)^(1/5), Epanechnikov local linear",
      "kappa_N = N_train^(-3/2), deterministic and vanishing",
      paste("baseline R^2 is bounded Uniform(1-sqrt(3/55),1+sqrt(3/55));",
            "radial group 2 uses a bounded two-component uniform mixture;",
            "all laws have exact E(R^2)=1"),
      "h_n = 0.80*n_eval^(-0.40), Epanechnikov",
      "epsilon = squared_log_Cholesky_distance / rho_hat(X)",
      "fixed raw-response Alexandrov caps computed from metric distances",
      "projected Brownian-bridge limiting law",
      "plug-in spectral Gaussian quadratic-form law",
      as.character(MOORE_PENROSE_RELATIVE_TOLERANCE),
      as.character(unique(class_err$replicate_count)[1L]),
      as.character(unique(class_err$n_train_per_group)[1L]),
      as.character(unique(class_err$n_test_per_group)[1L]),
      "ancillary held-out feature classification; not an inferential test",
      as.character(RUN_NONFLAT_VALIDATION), NONFLAT_OUTPUT_FILE,
      OUTDIR, COMPLETION_SENTINEL
    ),
    stringsAsFactors = FALSE
  )
  write.csv(manifest, file.path(OUTDIR, "run_manifest.csv"), row.names = FALSE)
  invisible(manifest)
}

saveRDS(
  list(configuration = CFG, x_levels = X_LEVELS,
       residual_bandwidth_rule = "(log(N)/N)^(1/5)",
       angle_bandwidth_rule = "0.80*n_eval^(-0.40)",
       pointwise = if (exists("pointwise")) pointwise else NULL,
       profiles = if (exists("profiles")) profiles else NULL,
       size_power = if (exists("size_power")) size_power else NULL,
       classification = if (exists("class_err")) class_err else NULL,
       confounding = if (exists("confound")) confound else NULL,
       correct_specification = if (exists("correct_spec")) correct_spec else NULL,
       radial_mixture_check = SPD_RADIAL_MIXTURE_CHECK,
       nonflat_validation = if (exists("nonflat_validation")) nonflat_validation else NULL),
  file.path(OUTDIR, "analysis_objects.rds")
)
capture.output(sessionInfo(), file = file.path(OUTDIR, "session_info.txt"))
write_run_manifest()
writeLines(
  c("status=complete", paste0("run_mode=", RUN_MODE),
    paste0("script_md5=", SCRIPT_CHECKSUM),
    paste0("limiting_law_helper_md5=", LIMIT_HELPER_CHECKSUM),
    paste0("comparison_helper_md5=", COMPARISON_HELPER_CHECKSUM),
    paste0("simulation_design_helper_md5=", SIMULATION_HELPER_CHECKSUM),
    paste0("R_version=", R_VERSION_STRING),
    paste0("RNG_kind=", RNG_KIND_SIGNATURE),
    paste0("NONFLAT_CAT0_SIM=", as.integer(RUN_NONFLAT_VALIDATION))),
  COMPLETION_SENTINEL,
  useBytes = TRUE
)
if (file.exists(RUN_STARTED)) unlink(RUN_STARTED)
