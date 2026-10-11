###############################################################################
# Positive-control simulation for compositional random objects on the sphere
#
# Geometry:
#   A three-part composition P=(P1,P2,P3), Pj>0, sum_j Pj=1, is mapped to
#   Y=sqrt(P)=(sqrt(P1),sqrt(P2),sqrt(P3)).  Then Y lies in the positive
#   orthant of the unit sphere S^2_+ in R^3.  The response metric is the
#   spherical geodesic distance
#       d_G(Y,Z) = arccos(<Y,Z>).
#   This is the intrinsic metric used throughout the simulation.  No Euclidean
#   distance between raw compositions is used in the test statistics.
#
# Aim:
#   Construct three feature-isolated two-group alternatives.  Each changes one
#   additional layer of the conditional object law while retaining the
#   lower-order features specified by the generator:
#       1. Fréchet mean / Fréchet variance difference.
#       2. Standardized radial residual CDF difference.
#       3. Conditional directional difference.
#   Critical values are obtained from the limiting laws established for the
#   corresponding procedures.  No DGM-specific null sample is used for any
#   reported supervised test.
#
#
# Revision notes:
#   - Test 1 uses the global Frechet objective with a prespecified nonlinear
#     predictor basis and a plug-in multivariate-Gaussian influence-function law.
#   - Test 2 uses independent nuisance-training and evaluation samples.  Its
#     training size is rate-separated from the evaluation size, its radial
#     scale is fitted by local linear regression, and its KS+CvM statistic is
#     compared with the explicit projected Brownian-bridge limiting law.
#   - Test 3 uses raw-response spherical Alexandrov caps with a deterministic
#     anchor--probe library and the plug-in spectral limiting law.  Because the
#     positive-orthant sphere is positively curved and is not CAT(0), this is
#     explicitly an out-of-theory finite-feature robustness illustration, not
#     validation of the CAT(0) theorem or a claim of omnibus consistency.
#   - All predictor smoothers use compactly supported, sample-size-dependent
#     bandwidths.  The old oracle exact-null critical values are not used.
# Dependencies:
#   ggplot2 and the companion intrinsic_limit_critical_values.R file.  No
#   compositional-data or manifold packages are required.
#
# Run:
#   Rscript outputs/compositional_sphere_intrinsic_rigorous_final.R
###############################################################################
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
Sys.setenv(
  OMP_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  BLAS_NUM_THREADS = "1"
)

# Resolve the companion limiting-law implementation relative to this script,
# while retaining fallbacks for source() and interactive execution.
script_argument <- grep(
  "^--file=", commandArgs(trailingOnly = FALSE), value = TRUE
)
source_directory <- tryCatch(
  dirname(normalizePath(sys.frame(1L)$ofile, mustWork = FALSE)),
  error = function(e) character(0L)
)
script_directory <- if (length(script_argument)) {
  dirname(normalizePath(sub("^--file=", "", script_argument[1L]),
                        mustWork = FALSE))
} else {
  normalizePath(getwd(), mustWork = FALSE)
}
limit_value_candidates <- unique(c(
  if (length(source_directory)) {
    file.path(source_directory, "intrinsic_limit_critical_values.R")
  },
  file.path(script_directory, "intrinsic_limit_critical_values.R"),
  file.path(getwd(), "outputs", "intrinsic_limit_critical_values.R"),
  file.path(getwd(), "intrinsic_limit_critical_values.R")
))
limit_value_file <- limit_value_candidates[file.exists(limit_value_candidates)][1L]
if (is.na(limit_value_file)) {
  stop(
    "Cannot locate intrinsic_limit_critical_values.R. Expected it beside this ",
    "script or in an outputs/ directory below the working directory."
  )
}
source(limit_value_file, local = FALSE)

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
source(simulation_helper_path, local = FALSE)

composition_task_seeds <- function(stage, design = "balanced", n_index = 1L,
                                   scenario = 1L, replicate = 1L) {
  setNames(
    vapply(0:6, function(stream) {
      dti_simulation_seed(
        "composition", stage, design = design, n_index = n_index,
        scenario = scenario, replicate = replicate, stream = stream
      )
    }, integer(1L)),
    c("data", "training", "test1_reference", "test2_reference",
      "test3_reference", "residual_comparator", "energy_reference")
  )
}

COMPOSITION_DEFAULT_REFERENCE_SEEDS <- composition_task_seeds(
  "null_reference", design = "balanced", n_index = 1L,
  scenario = 1L, replicate = 1L
)

comparison_helper_path <- file.path(
  script_directory, "literature_comparators.R"
)
if (!file.exists(comparison_helper_path)) {
  stop("Cannot locate literature_comparators.R beside the simulation script.")
}
source(comparison_helper_path, local = FALSE)

if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("Package 'ggplot2' is required. Install it with install.packages('ggplot2').")
}
library(ggplot2)

# All figures deliberately omit plot titles and subtitles.  This local wrapper
# preserves axis and legend labels while discarding title arguments supplied by
# the plotting functions below.
labs <- function(..., title = NULL, subtitle = NULL) {
  ggplot2::labs(...)
}

with_preserved_random_seed <- function(seed, expression) {
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv,
                                inherits = FALSE)
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(seed)
  force(expression)
}

# -----------------------------------------------------------------------------
# Output and Monte Carlo configuration aligned with the SPD script
# -----------------------------------------------------------------------------

RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
set.seed(dti_simulation_seed(
  "composition", "validity", design = "balanced", n_index = 1L,
  scenario = 1L, replicate = 1L, stream = 0L
))

FAST_SIM <- identical(Sys.getenv("FAST_SIM"), "1")
FULL_SIM <- identical(Sys.getenv("FULL_SIM"), "1")
SMOKE_SIM <- identical(Sys.getenv("SMOKE_SIM"), "1")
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
SCRIPT_NAME <- "compositional_sphere_intrinsic_rigorous_final.R"
SCRIPT_PATH <- normalizePath(
  file.path(script_directory, SCRIPT_NAME), mustWork = TRUE
)
SCRIPT_CHECKSUM <- unname(tools::md5sum(SCRIPT_PATH))
LIMIT_HELPER_CHECKSUM <- unname(tools::md5sum(
  normalizePath(limit_value_file, mustWork = TRUE)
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
  "compositional_sphere_positive_control_output"
} else if (SMOKE_SIM) {
  "compositional_sphere_positive_control_smoke_output"
} else if (FAST_SIM) {
  "compositional_sphere_positive_control_fast_output"
} else {
  "compositional_sphere_positive_control_development_output"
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
COMPLETION_SENTINEL <- file.path(OUTDIR, "RUN_COMPLETED")
if (file.exists(COMPLETION_SENTINEL)) unlink(COMPLETION_SENTINEL)
CHECKPOINT_DIRECTORY <- file.path(OUTDIR, "checkpoints")
dir.create(CHECKPOINT_DIRECTORY, recursive = TRUE, showWarnings = FALSE)
SIZE_POWER_CHECKPOINT_FILE <- file.path(
  CHECKPOINT_DIRECTORY, "size_power_checkpoint.rds"
)
RESET_SIM_CHECKPOINT <- identical(Sys.getenv("RESET_SIM_CHECKPOINT"), "1")
checkpoint_interval_text <- Sys.getenv("SIM_CHECKPOINT_INTERVAL", "1")
SIZE_POWER_CHECKPOINT_INTERVAL <- suppressWarnings(
  as.integer(checkpoint_interval_text)
)
if (length(SIZE_POWER_CHECKPOINT_INTERVAL) != 1L ||
    is.na(SIZE_POWER_CHECKPOINT_INTERVAL) ||
    SIZE_POWER_CHECKPOINT_INTERVAL < 1L) {
  stop("SIM_CHECKPOINT_INTERVAL must be a positive integer.")
}
if (RESET_SIM_CHECKPOINT && file.exists(SIZE_POWER_CHECKPOINT_FILE)) {
  unlink(SIZE_POWER_CHECKPOINT_FILE)
}
# The default, FAST_SIM and FULL_SIM settings match the SPD script.  SMOKE_SIM
# is an additional minimal end-to-end runtime check.
if (SMOKE_SIM) {
  CFG <- list(n_show = 24, Bcal = 19, Bbridge = 99, Bspectral = 99,
              bridge_grid = 200,
              Bmc = 5, Bprofile = 3, Bclassification = 3, Benergy = 19,
              n_seq = c(20, 30), alpha = 0.05)
} else if (FAST_SIM) {
  CFG <- list(n_show = 80, Bcal = 60, Bbridge = 999, Bspectral = 999,
              bridge_grid = 2048,
              Bmc = 60, Bprofile = 20, Bclassification = 30, Benergy = 199,
              n_seq = c(40, 80), alpha = 0.05)
} else if (FULL_SIM) {
  # Publication run: reference-law draws are numerical integrations of the
  # null laws and are not data-generating repetitions.
  CFG <- list(n_show = 300, Bcal = 1200, Bbridge = 20000,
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
  CFG <- list(n_show = 300, Bcal = 300, Bbridge = 1999, Bspectral = 1999,
              bridge_grid = 4096, Bmc = 250, Bprofile = 80,
              Bclassification = 50, Benergy = 499,
              n_seq = c(50, 100, 200, 300), alpha = 0.05)
}

X_LEVELS <- c(0.25, 0.50, 0.75)
X_PROFILE <- seq(0.10, 0.90, length.out = 41)
COMPETITOR_PERMUTATIONS <- dti_positive_integer(
  suppressWarnings(as.numeric(Sys.getenv(
    "COMPETITOR_PERMUTATIONS",
    if (SMOKE_SIM) "99" else if (FULL_SIM) "999" else "199"
  ))),
  "COMPETITOR_PERMUTATIONS"
)
# Legacy plotting/classification helpers below also use a compactly supported
# bandwidth.  It is tied to their sample size instead of being a fixed 0.20.
KERNEL_BW <- 0.80 * CFG$n_show^(-2 / 5)

# Aliases retained for the original geometry-specific functions below.
fast_mode <- FAST_SIM
full_mode <- FULL_SIM
B_calib <- CFG$Bcal
B_eval <- CFG$Bmc
B_evidence <- CFG$Bprofile
B_class <- CFG$Bclassification
n_values <- CFG$n_seq
n_show <- CFG$n_show
x_levels <- X_LEVELS
x_grid_evidence <- X_PROFILE
h_band <- KERNEL_BW
alpha <- CFG$alpha
out_dir <- OUTDIR
fig_dir <- FIGDIR
tab_dir <- TABDIR

GROUP_COLS <- c("1" = "#1f77b4", "2" = "#ff7f0e")
TEST_COLS <- c("mean/variance" = "#1F4E79",
               "residual" = "#4F7F52",
               "angle-based" = "#7F3C8D")

MV_TEST_LABEL <- "mean/variance"
RESIDUAL_TEST_LABEL <- "residual"
ANGLE_TEST_LABEL <- "angle-based"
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
  tasks_per_worker_text <- Sys.getenv("SIM_TASKS_PER_WORKER", "1")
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

atomic_save_stage_checkpoint <- function(object, path) {
  temporary <- tempfile("checkpoint_", dirname(path), ".rds")
  saveRDS(object, temporary)
  if (!file.rename(temporary, path)) {
    unlink(temporary)
    stop("Could not atomically write checkpoint: ", path)
  }
  invisible(path)
}

checkpointed_parallel_rows <- function(stage, tasks, signature_extra, FUN,
                                       use_parallel = TRUE) {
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
  workers <- if (use_parallel) SIMULATION_CORES else 1L
  batch_size <- max(1L, workers * tasks_per_worker)
  batches <- split(pending, ceiling(seq_along(pending) / batch_size))
  runner <- if (use_parallel) parallel_simulation_lapply else lapply
  for (take in batches) {
    current <- runner(as.list(take), FUN)
    names(current) <- task_id[take]
    state$results[names(current)] <- current
    atomic_save_stage_checkpoint(state, path)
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

# Each publication-mode evaluation replicate receives an independent nuisance
# training sample.  Test 1 uses its plug-in Gaussian vector reference; Tests 2
# and 3 use, respectively, the projected Brownian-bridge and plug-in spectral
# limiting laws.  Only SMOKE_SIM reuses one training bank per
# setting, solely to test the code path; its Monte Carlo summaries are
# explicitly non-inferential.
REUSE_TRAINING_BANKS <- SMOKE_SIM
SMOKE_REUSE_NOTE <- if (REUSE_TRAINING_BANKS) {
  "SMOKE mode reuses one nuisance bank per setting; these summaries are runtime checks, not inferential results."
} else ""

training_size_for_evaluation <- function(n_eval) {
  # With p=1, s=2 and b_N=(log N/N)^(1/5), the manuscript requires
  # sqrt(n_eval)[{log(N)/N}^(1/2)+b_N^s+
  #              {log N/(N b_N^p)}^(1/2)] -> 0.
  # The first rate is derived from the population margin and entropy
  # conditions; N=ceil(n_eval^1.6) makes every displayed
  # term vanish.  The smaller SMOKE_SIM value is only a runtime check.
  if (SMOKE_SIM) return(max(60L, ceiling(n_eval^1.20)))
  ceiling(n_eval^1.60)
}

analysis_bandwidth <- function(n_eval) {
  # For Test 3, p=1 and beta=1.  Thus h proportional to n^{-2/5}
  # satisfies nh/log(n) -> infinity and sqrt(nh) h^beta -> 0.
  0.80 * n_eval^(-2 / 5)
}

training_curve_grid_size <- function(n_train) {
  if (SMOKE_SIM) return(17L)
  # The quadratic margin and the Lipschitz change of the global-Frechet weight
  # give d{m(x),m(x')} <= C|x-x'|: apply the two minimizing inequalities and
  # bound the resulting difference of squared-distance losses by
  # C*d{m(x),m(x')}.  Nearest-grid evaluation therefore contributes O(J_N^-1),
  # rather than O(J_N^-1/2).  With N=ceiling(n_eval^1.60) and J_N=N^0.40,
  # sqrt(n_eval)/J_N = O(n_eval^-0.14), so the discretization is negligible at
  # the evaluation root-n scale.  The minimum of 31 retains useful finite-
  # sample resolution at the smaller designs.
  max(31L, ceiling(n_train^0.40))
}

# -----------------------------------------------------------------------------
# Basic geometry on S^2_+ after the square-root map
# -----------------------------------------------------------------------------

clip01 <- function(x) pmin(pmax(x, -1), 1)

l2_norm <- function(v) sqrt(sum(v * v))

normalize_vec <- function(v) {
  nrm <- l2_norm(v)
  if (nrm < 1e-14) stop("Cannot normalize a near-zero vector.")
  v / nrm
}

# Map a composition to the positive unit sphere by square roots.
composition_to_sqrt <- function(p) {
  p <- p / sum(p)
  sqrt(p)
}

# Map a positive unit-sphere point back to the simplex.
sqrt_to_composition <- function(y) {
  p <- y * y
  p / sum(p)
}

# Intrinsic geodesic distance on the unit sphere.
sphere_distance <- function(y, z) {
  acos(clip01(sum(y * z)))
}

# Vectorized geodesic distances from a fixed point to matrix rows.
sphere_distance_to <- function(Y, mu) {
  dots <- as.numeric(Y %*% mu)
  acos(clip01(dots))
}

# Spherical exponential map: Exp_mu(v), where v is tangent at mu.
sphere_exp <- function(mu, v) {
  r <- l2_norm(v)
  if (r < 1e-14) return(mu)
  y <- cos(r) * mu + sin(r) * v / r
  y <- normalize_vec(y)
  if (any(y <= 0)) {
    stop("Generated point left the positive orthant. Reduce radii or mean shifts.")
  }
  y
}

# Spherical logarithm map: Log_mu(y), a tangent vector at mu.
sphere_log <- function(mu, y) {
  dot <- clip01(sum(mu * y))
  th <- acos(dot)
  if (th < 1e-12) return(rep(0, length(mu)))
  th / sin(th) * (y - dot * mu)
}

# Row-wise logarithms, algebraically identical to sphere_log but avoiding an R
# loop in the large nuisance-training fits.
sphere_log_matrix <- function(mu, Y) {
  Y <- as.matrix(Y)
  dots <- clip01(as.numeric(Y %*% mu))
  theta <- acos(dots)
  factor <- rep(1, length(theta))
  away <- theta >= 1e-12
  factor[away] <- theta[away] / sin(theta[away])
  sweep(Y - dots %o% mu, 1, factor, "*")
}

# Tangent orthonormal frame at a point mu in S^2_+.
# The fixed contrasts are projected onto the tangent plane and orthonormalized.
tangent_frame <- function(mu) {
  a <- c(1, -1, 0)
  a <- a - sum(a * mu) * mu
  e1 <- normalize_vec(a)
  b <- c(1, 1, -2)
  b <- b - sum(b * mu) * mu - sum(b * e1) * e1
  e2 <- normalize_vec(b)
  cbind(e1, e2)
}

# Weighted intrinsic Fréchet mean on the sphere using Karcher iteration.
# This minimizes sum_i w_i d_G(Y_i,mu)^2 within the small geodesic ball used here.
frechet_mean_sphere <- function(Y, w = NULL, max_iter = 80, tol = 1e-11) {
  Y <- as.matrix(Y)
  n <- nrow(Y)
  if (is.null(w)) w <- rep(1 / n, n)
  w <- as.numeric(w)
  w <- pmax(w, 0)
  if (sum(w) <= 0) stop("All weights are zero in frechet_mean_sphere.")
  w <- w / sum(w)

  # Intrinsic initialization at an observed object.  This avoids using an
  # ambient Euclidean average even as a computational surrogate.
  mu <- Y[which.max(w), ]

  for (iter in seq_len(max_iter)) {
    logs <- sphere_log_matrix(mu, Y)
    vbar <- colSums(logs * w)
    step_norm <- l2_norm(vbar)
    if (step_norm < tol) break

    # Full Karcher step.  If numerical error approaches the boundary, backtrack.
    step <- 1
    repeat {
      mu_new <- tryCatch(sphere_exp(mu, step * vbar),
                         error = function(e) NULL)
      if (!is.null(mu_new) || step < 1e-4) break
      step <- step / 2
    }
    if (is.null(mu_new)) break
    mu <- mu_new
  }
  mu
}

# Compactly supported Epanechnikov weights for predictor smoothing.
kernel_weights <- function(x, x0, h) {
  if (!is.finite(h) || h <= 0) stop("Bandwidth h must be positive.")
  z <- (x - x0) / h
  w <- 0.75 * pmax(1 - z^2, 0)
  # A nearest-neighbour fallback is used only if a finite sample has no point
  # in the compact kernel window.  With the reported sample sizes and interior
  # evaluation grid this event is rare, but the fallback makes the script
  # numerically total without silently switching to a noncompact kernel.
  if (sum(w) <= 0) w[which.min(abs(x - x0))] <- 1
  w
}

# Effective local sample size for normalized weights.
effective_n <- function(w) {
  w <- w / sum(w)
  1 / sum(w^2)
}

# -----------------------------------------------------------------------------
# Positive-control DGM on S^2_+
# -----------------------------------------------------------------------------

# Common covariate-varying baseline composition.  The curve stays well inside
# the simplex so a nontrivial spherical neighborhood remains in S^2_+.
baseline_composition <- function(x) {
  p1 <- 0.34 + 0.06 * sin(2 * pi * x)
  p2 <- 0.33 + 0.05 * cos(2 * pi * x)
  p3 <- 1 - p1 - p2
  c(p1, p2, p3)
}

baseline_mean <- function(x) composition_to_sqrt(baseline_composition(x))

# Exact second moment of a Uniform(a,b) variable.
uniform_second_moment <- function(a, b) (a^2 + a * b + b^2) / 3

# Bounded continuous common radial law with E(R^2)=1, concentrated around 1.
# Short uniform mixture components replace the old two-point law: the resulting
# residual CDF is continuous with a bounded density, as required by the fitted-
# residual plug-in theorem, while radii remain safely inside the orthant.
sample_R_common <- function(n) {
  prob_low <- 0.5
  a1 <- 0.76; b1 <- 0.94
  a2 <- 1.08; b2 <- 1.28
  normalizer <- sqrt(prob_low * uniform_second_moment(a1, b1) +
                       (1 - prob_low) * uniform_second_moment(a2, b2))
  component <- runif(n) < prob_low
  raw <- ifelse(component, runif(n, a1, b1), runif(n, a2, b2))
  raw / normalizer
}

# Bounded continuous heavy-tail radial law with E(R^2)=1, but a CDF radically
# different from the common law.  Both mixture intervals are bounded away from
# zero, so the density of R^2 is also bounded on its support.
sample_R_heavytail <- function(n) {
  prob_small <- 0.88
  a1 <- 0.15; b1 <- 0.29
  a2 <- 2.70; b2 <- 2.90
  normalizer <- sqrt(prob_small * uniform_second_moment(a1, b1) +
                       (1 - prob_small) * uniform_second_moment(a2, b2))
  component <- runif(n) < prob_small
  raw <- ifelse(component, runif(n, a1, b1), runif(n, a2, b2))
  raw / normalizer
}

# Group-specific Fréchet mean on the sphere.
mean_sqrt <- function(x, group, scenario) {
  m0 <- baseline_mean(x)
  if (scenario == "mean_risk" && group == 2) {
    E <- tangent_frame(m0)
    delta <- 0.29 + 0.025 * cos(2 * pi * x)
    return(sphere_exp(m0, delta * E[, 1]))
  }
  m0
}

# Group-specific radial scale.  Since E(R^2)=1, sigma_g(x)^2 is the Fréchet risk.
sigma_fun <- function(x, group, scenario) {
  if (scenario == "mean_risk") {
    if (group == 1) return(0.045 + 0.005 * x)
    if (group == 2) return(0.120 + 0.010 * (1 - x))
  }
  # Common scale for null, radial and directional alternatives.
  0.100 + 0.010 * sin(pi * x)^2
}

# Draw a tangent unit direction.  Uniform directions drive the null, mean/risk,
# and radial-CDF alternatives.  The directional alternative uses sign-symmetric
# axes to preserve the Fréchet mean and radial law while altering geometry.
sample_direction <- function(mu, x, group, scenario) {
  E <- tangent_frame(mu)
  if (scenario == "directional") {
    eps <- rnorm(1, mean = 0, sd = 0.055)
    sgn <- ifelse(runif(1) < 0.5, -1, 1)
    if (group == 1) {
      u <- cos(eps) * E[, 1] + sin(eps) * E[, 2]
    } else {
      u <- cos(eps) * E[, 2] - sin(eps) * E[, 1]
    }
    return(sgn * normalize_vec(u))
  }
  theta <- runif(1, 0, 2 * pi)
  normalize_vec(cos(theta) * E[, 1] + sin(theta) * E[, 2])
}

# Draw the radial factor according to scenario and group.
sample_R <- function(group, scenario) {
  if (scenario == "radial" && group == 2) return(sample_R_heavytail(1))
  sample_R_common(1)
}

# Generate one observation in S^2_+ and return both sqrt and composition coords.
generate_one <- function(x, group, scenario) {
  mu <- mean_sqrt(x, group, scenario)
  sig <- sigma_fun(x, group, scenario)
  R <- sample_R(group, scenario)
  U <- sample_direction(mu, x, group, scenario)
  y <- sphere_exp(mu, sig * R * U)
  p <- sqrt_to_composition(y)
  c(y1 = y[1], y2 = y[2], y3 = y[3], p1 = p[1], p2 = p[2], p3 = p[3])
}

# Main data generator.  x_design="balanced" uses Unif(0,1) in both groups;
# x_design="imbalanced" uses 10% uniform plus opposite beta components for the
# confounding check; the mixture density is bounded below by 0.10.
simulate_compositional_data <- function(n_per_group, scenario = "null",
                                        x_design = "balanced") {
  dat_list <- vector("list", 2 * n_per_group)
  idx <- 1
  for (g in 1:2) {
    if (x_design == "imbalanced") {
      beta_draw <- if (g == 1) rbeta(n_per_group, 2, 5) else
        rbeta(n_per_group, 5, 2)
      use_uniform <- runif(n_per_group) <= 0.10
      x <- ifelse(use_uniform, runif(n_per_group), beta_draw)
    } else {
      x <- runif(n_per_group)
    }
    for (i in seq_len(n_per_group)) {
      yy <- generate_one(x[i], g, scenario)
      dat_list[[idx]] <- data.frame(group = g, x = x[i],
                                    y1 = yy["y1"], y2 = yy["y2"], y3 = yy["y3"],
                                    p1 = yy["p1"], p2 = yy["p2"], p3 = yy["p3"])
      idx <- idx + 1
    }
  }
  dat <- do.call(rbind, dat_list)
  rownames(dat) <- NULL
  dat$group <- factor(dat$group, levels = c(1, 2), labels = c("Group 1", "Group 2"))
  dat
}

Ymat <- function(dat) as.matrix(dat[, c("y1", "y2", "y3")])

# -----------------------------------------------------------------------------
# Legacy local Fréchet summaries used only by descriptive plots/classifiers
# -----------------------------------------------------------------------------

fit_local <- function(dat, x0, h = h_band) {
  Y <- Ymat(dat)
  raw_w <- kernel_weights(dat$x, x0, h)
  if (sum(raw_w) <= 0) stop("Zero local weight.")
  w <- raw_w / sum(raw_w)
  mu <- frechet_mean_sphere(Y, w)
  dist <- sphere_distance_to(Y, mu)
  risk <- sum(w * dist^2)
  list(mu = mu, risk = risk, weights = w, raw_weights = raw_w,
       n_eff = effective_n(raw_w), dist = dist)
}

fit_by_group <- function(dat, x0, group_label, h = h_band) {
  fit_local(dat[dat$group == group_label, ], x0, h)
}

weighted_ecdf_values <- function(values, weights, grid) {
  weights <- weights / sum(weights)
  vapply(grid, function(t) sum(weights[values <= t]), numeric(1))
}

weighted_ks_cvm <- function(e1, w1, e2, w2) {
  w1 <- w1 / sum(w1)
  w2 <- w2 / sum(w2)
  grid <- sort(unique(c(e1, e2)))
  F1 <- weighted_ecdf_values(e1, w1, grid)
  F2 <- weighted_ecdf_values(e2, w2, grid)
  Fp <- 0.5 * (F1 + F2)
  dFp <- c(Fp[1], diff(Fp))
  diffF <- F1 - F2
  ks <- max(abs(diffF))
  cvm <- sum(diffF^2 * pmax(dFp, 0))
  c(KS = ks, CvM = cvm)
}

residual_directions_and_features <- function(Y, mu) {
  E <- tangent_frame(mu)
  n <- nrow(Y)
  dirs <- matrix(0, n, 3)
  feats <- matrix(0, n, 2)
  coords <- matrix(0, n, 2)
  for (i in seq_len(n)) {
    v <- sphere_log(mu, Y[i, ])
    r <- l2_norm(v)
    if (r < 1e-12) {
      dirs[i, ] <- E[, 1]
    } else {
      dirs[i, ] <- v / r
    }
    coords[i, ] <- as.numeric(t(E) %*% dirs[i, ])
    theta <- atan2(coords[i, 2], coords[i, 1])
    # Axial angular features: invariant to direction sign, so ±axis are equivalent.
    feats[i, ] <- c(cos(2 * theta), sin(2 * theta))
  }
  list(dirs = dirs, coords = coords, feats = feats)
}

weighted_mean_vec <- function(M, w) {
  w <- w / sum(w)
  colSums(M * w)
}

weighted_var_vec <- function(M, w) {
  w <- w / sum(w)
  m <- weighted_mean_vec(M, w)
  colSums(((M - matrix(m, nrow(M), length(m), byrow = TRUE))^2) * w)
}

# -----------------------------------------------------------------------------
# Plot helpers for compositional simplex and spherical residual directions
# -----------------------------------------------------------------------------

ternary_xy <- function(p1, p2, p3) {
  data.frame(tx = p2 + 0.5 * p3, ty = sqrt(3) / 2 * p3)
}

ternary_df_from_p <- function(df) {
  xy <- ternary_xy(df$p1, df$p2, df$p3)
  cbind(df, xy)
}

simplex_base <- function() {
  tri <- data.frame(tx = c(0, 1, 0.5, 0), ty = c(0, 0, sqrt(3) / 2, 0))
  ggplot() +
    geom_path(data = tri, aes(tx, ty), linewidth = 0.5) +
    coord_equal() +
    theme_void(base_size = 11) +
    annotate("text", x = -0.035, y = -0.035, label = "P1", size = 3.2) +
    annotate("text", x = 1.035, y = -0.035, label = "P2", size = 3.2) +
    annotate("text", x = 0.5, y = sqrt(3) / 2 + 0.04, label = "P3", size = 3.2)
}


# -----------------------------------------------------------------------------
# Prediction helpers retained from the original script
# -----------------------------------------------------------------------------

fit_bank_for_prediction <- function(train, grid = seq(0.05, 0.95, length.out = 21), h = h_band) {
  groups <- c("Group 1", "Group 2")
  bank <- list(grid = grid, groups = groups, mu = list(), risk = list(), residuals = list(),
               angle_mean = list(), angle_var = list())
  for (g in groups) {
    d <- train[train$group == g, ]
    bank$mu[[g]] <- vector("list", length(grid))
    bank$risk[[g]] <- numeric(length(grid))
    bank$residuals[[g]] <- vector("list", length(grid))
    bank$angle_mean[[g]] <- matrix(0, length(grid), 2)
    bank$angle_var[[g]] <- matrix(0, length(grid), 2)
    for (j in seq_along(grid)) {
      fit <- fit_local(d, grid[j], h)
      bank$mu[[g]][[j]] <- fit$mu
      bank$risk[[g]][j] <- fit$risk
      eps <- fit$dist^2 / (fit$risk + 1e-10)
      bank$residuals[[g]][[j]] <- data.frame(eps = eps, w = fit$weights / sum(fit$weights))
      feats <- residual_directions_and_features(Ymat(d), fit$mu)$feats
      bank$angle_mean[[g]][j, ] <- weighted_mean_vec(feats, fit$weights)
      bank$angle_var[[g]][j, ] <- pmax(weighted_var_vec(feats, fit$weights), 1e-3)
    }
  }
  bank
}

nearest_grid_index <- function(x, grid) which.min(abs(grid - x))

kde_weighted <- function(z, vals, weights, bw = 0.18) {
  weights <- weights / sum(weights)
  dens <- sum(weights * dnorm((z - vals) / bw) / bw)
  max(dens, 1e-12)
}

predict_one <- function(y, x, bank, method) {
  scores <- numeric(length(bank$groups))
  names(scores) <- bank$groups
  j <- nearest_grid_index(x, bank$grid)
  for (g in bank$groups) {
    mu <- bank$mu[[g]][[j]]
    risk <- bank$risk[[g]][j]
    dist2 <- sphere_distance(y, mu)^2
    if (method == "MV") {
      scores[g] <- (dist2 / (risk + 1e-10)) + log(risk + 1e-10)
    } else if (method == "Residual_CDF") {
      eps <- dist2 / (risk + 1e-10)
      rr <- bank$residuals[[g]][[j]]
      scores[g] <- -log(kde_weighted(eps, rr$eps, rr$w, bw = 0.20))
    } else if (method == "Angle") {
      v <- sphere_log(mu, y)
      if (l2_norm(v) < 1e-10) {
        feat <- c(0, 0)
      } else {
        E <- tangent_frame(mu)
        coord <- as.numeric(t(E) %*% (v / l2_norm(v)))
        th <- atan2(coord[2], coord[1])
        feat <- c(cos(2 * th), sin(2 * th))
      }
      m <- bank$angle_mean[[g]][j, ]
      vv <- bank$angle_var[[g]][j, ]
      scores[g] <- sum((feat - m)^2 / vv)
    } else {
      stop("Unknown prediction method.")
    }
  }
  names(which.min(scores))
}


# -----------------------------------------------------------------------------
# Unadjusted energy helper retained from the original script
# -----------------------------------------------------------------------------

pairwise_dist_matrix <- function(Y) {
  dots <- pmin(pmax(Y %*% t(Y), -1), 1)
  acos(dots)
}

energy_statistic <- function(dat) {
  Y <- Ymat(dat)
  D <- pairwise_dist_matrix(Y)
  i1 <- which(dat$group == "Group 1")
  energy_statistic_from_distance(D, i1)
}

energy_statistic_from_distance <- function(distance_matrix, group1_indices) {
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

energy_permutation_pvalue <- function(dat, B = CFG$Benergy,
                                      permutation_batch_size = 100L) {
  Y <- Ymat(dat)
  distance_matrix <- pairwise_dist_matrix(Y)
  total_size <- nrow(distance_matrix)
  original_group1 <- which(dat$group == "Group 1")
  n1 <- length(original_group1)
  n2 <- total_size - n1
  obs <- energy_statistic_from_distance(distance_matrix, original_group1)
  row_sum <- rowSums(distance_matrix)
  total_sum <- sum(row_sum)
  vals <- numeric(B)
  batches <- split(seq_len(B), ceiling(seq_len(B) / permutation_batch_size))
  for (take in batches) {
    membership <- matrix(0, length(take), total_size)
    for (r in seq_along(take)) {
      membership[r, sample.int(total_size, n1, replace = FALSE)] <- 1
    }
    within1 <- rowSums((membership %*% distance_matrix) * membership)
    selected_row_sum <- as.numeric(membership %*% row_sum)
    cross <- selected_row_sum - within1
    within2 <- total_sum - within1 - 2 * cross
    vals[take] <- 2 * cross / (n1 * n2) -
      within1 / n1^2 - within2 / n2^2
  }
  (1 + sum(vals >= obs)) / (B + 1)
}



# -----------------------------------------------------------------------------
# SPD-aligned analysis and output layer
# -----------------------------------------------------------------------------

# Purpose:
#   Verify that generated square-root responses lie in the positive orthant of
#   the unit sphere and map back to valid compositions.
compositional_validity_table <- function(dat, n_check = 60) {
  n_check <- min(n_check, nrow(dat))
  Y <- Ymat(dat[seq_len(n_check), ])
  P <- as.matrix(dat[seq_len(n_check), c("p1", "p2", "p3")])
  norm_error <- abs(rowSums(Y^2) - 1)
  sum_error <- abs(rowSums(P) - 1)
  square_error <- apply(abs(P - Y^2), 1, max)
  valid <- apply(Y, 1, function(y) all(is.finite(y)) && all(y > 0)) &
    apply(P, 1, function(p) all(is.finite(p)) && all(p > 0)) &
    norm_error < 1e-10 & sum_error < 1e-10 & square_error < 1e-10
  data.frame(n_checked = n_check,
             n_valid_compositions = sum(valid),
             all_valid = all(valid),
             minimum_sqrt_coordinate = min(Y),
             minimum_composition_coordinate = min(P),
             maximum_sphere_norm_error = max(norm_error),
             maximum_simplex_sum_error = max(sum_error),
             maximum_square_map_error = max(square_error))
}

# The inferential implementation starts here.  It intentionally does not use
# the legacy local-summary statistics above: Test 1 is global Frechet
# regression, Test 2 has independent rate-separated nuisance training, and the
# sphere version of Test 3 is a raw-response, fixed-cap robustness experiment.

# A fixed nonlinear predictor representation.  The intercept is supplied by
# the Petersen--Mueller weight itself.  These smooth Fourier features are fixed
# before seeing data and are aligned with the periodic simulation design.
gfr_features <- function(x) {
  x <- as.numeric(x)
  s1 <- sin(2 * pi * x)
  cbind(sin_1 = s1,
        cos_1 = cos(2 * pi * x),
        sin_sq = s1^2,
        sin_fourth = s1^4)
}

audit_gfr_feature_covariance <- function(grid_size = 10001L) {
  x <- seq(0, 1, length.out = grid_size)
  Z <- gfr_features(x)
  Q <- sweep(Z, 2L, colMeans(Z), "-")
  covariance <- crossprod(Q) / nrow(Q)
  eigenvalues <- eigen(covariance, symmetric = TRUE, only.values = TRUE)$values
  cutoff <- MOORE_PENROSE_RELATIVE_TOLERANCE * max(eigenvalues)
  rank <- sum(eigenvalues > cutoff)
  if (rank != ncol(Z)) {
    stop("The prespecified global-Frechet feature covariance is rank deficient.")
  }
  data.frame(
    grid_size = grid_size,
    feature_dimension = ncol(Z),
    numerical_rank = rank,
    relative_tolerance = MOORE_PENROSE_RELATIVE_TOLERANCE,
    smallest_eigenvalue = min(eigenvalues),
    largest_eigenvalue = max(eigenvalues),
    condition_number = max(eigenvalues) / min(eigenvalues),
    stringsAsFactors = FALSE
  )
}

GFR_FEATURE_COVARIANCE_AUDIT <- audit_gfr_feature_covariance()

gfr_moments <- function(x) {
  Z <- gfr_features(x)
  zbar <- colMeans(Z)
  Q <- sweep(Z, 2, zbar, "-")
  Sigma <- crossprod(Q) / nrow(Q)
  list(Z = Z, zbar = zbar, Q = Q, Sigma = Sigma,
       A = moore_penrose_inverse(Sigma))
}

gfr_weights <- function(moments, x0) {
  z0 <- as.numeric(gfr_features(x0))
  as.numeric(1 + moments$Q %*% moments$A %*% (z0 - moments$zbar))
}

signed_frechet_objective <- function(mu, Y, w) {
  sum(w * sphere_distance_to(Y, mu)^2)
}

make_signed_optimizer_audit_net <- function() {
  u <- seq(0.04, 0.92, length.out = 7)
  comp <- do.call(rbind, lapply(u, function(p1) {
    do.call(rbind, lapply(u, function(p2) {
      p3 <- 1 - p1 - p2
      if (p3 >= 0.04) c(p1, p2, p3) else NULL
    }))
  }))
  t(apply(comp, 1, composition_to_sqrt))
}

SIGNED_OPTIMIZER_AUDIT_NET <- make_signed_optimizer_audit_net()

# Intrinsic signed-weight Karcher descent.  Petersen--Mueller weights need not
# be nonnegative, so the ordinary positive-weight Frechet routine is not a
# valid optimizer for Test 1 or the nuisance global regression.  This routine
# follows exponential/logarithm steps from the best points in a deterministic
# positive-orthant audit net plus warm/observed starts.  It is a numerical
# approximation to the global argmin, not a theorem that local descent always
# finds it.  Stationarity and dominance over the fixed audit net are returned
# and written to the simulation outputs.  No response chart or Hilbert-space
# test statistic is introduced.
signed_frechet_mean_sphere <- function(Y, w, start = NULL,
                                       max_iter = 120L, tol = 1e-10,
                                       precomputed_net_d2 = NULL) {
  Y <- as.matrix(Y)
  w <- as.numeric(w)
  if (nrow(Y) != length(w) || any(!is.finite(w))) {
    stop("Invalid signed Frechet weights.")
  }
  if (abs(sum(w)) < 1e-10) stop("Signed Frechet weights have near-zero sum.")
  w <- w / sum(w)

  net_d2 <- precomputed_net_d2
  if (is.null(net_d2)) {
    net_d2 <- acos(clip01(Y %*% t(SIGNED_OPTIMIZER_AUDIT_NET)))^2
  } else if (!is.matrix(net_d2) || nrow(net_d2) != nrow(Y) ||
             ncol(net_d2) != nrow(SIGNED_OPTIMIZER_AUDIT_NET) ||
             any(!is.finite(net_d2))) {
    stop("precomputed_net_d2 has incompatible dimensions or nonfinite values.")
  }
  net_objective <- as.numeric(crossprod(w, net_d2))
  best_net <- order(net_objective)[seq_len(min(3L, length(net_objective)))]

  pos <- pmax(w, 0)
  starts <- lapply(best_net, function(j) SIGNED_OPTIMIZER_AUDIT_NET[j, ])
  if (!is.null(start)) {
    starts[[length(starts) + 1L]] <- normalize_vec(start)
  } else {
    starts[[length(starts) + 1L]] <- frechet_mean_sphere(Y)
    if (sum(pos) > 0) {
      starts[[length(starts) + 1L]] <- frechet_mean_sphere(Y, pos)
    }
  }
  starts[[length(starts) + 1L]] <- Y[which.max(w), ]

  descend <- function(mu) {
    old <- signed_frechet_objective(mu, Y, w)
    for (iter in seq_len(max_iter)) {
      logs <- sphere_log_matrix(mu, Y)
      direction <- colSums(logs * w)
      dn <- l2_norm(direction)
      if (!is.finite(dn) || dn < tol) break
      step <- min(1, 0.5 / dn)
      accepted <- FALSE
      while (step >= 2^-18) {
        candidate <- tryCatch(sphere_exp(mu, step * direction),
                              error = function(e) NULL)
        if (!is.null(candidate)) {
          value <- signed_frechet_objective(candidate, Y, w)
          if (is.finite(value) && value <= old - 1e-4 * step * dn^2) {
            mu <- candidate
            old <- value
            accepted <- TRUE
            break
          }
        }
        step <- step / 2
      }
      if (!accepted) break
    }
    list(mu = mu, objective = old)
  }

  candidates <- lapply(starts, descend)
  values <- vapply(candidates, `[[`, numeric(1), "objective")
  if (!any(is.finite(values))) stop("Signed Frechet optimization failed.")
  chosen <- candidates[[which.min(values)]]
  stationarity <- l2_norm(colSums(sphere_log_matrix(chosen$mu, Y) * w))
  mu <- chosen$mu
  attr(mu, "optimizer_diagnostics") <- c(
    stationarity_norm = stationarity,
    objective = chosen$objective,
    best_fixed_net_objective = min(net_objective),
    objective_excess_over_fixed_net = chosen$objective - min(net_objective),
    absolute_weight_sum = sum(abs(w)))
  mu
}

fit_global_frechet <- function(dat, moments, x0, start = NULL,
                               compute_influence = FALSE, Y = NULL,
                               precomputed_net_d2 = NULL,
                               return_distance_vector = TRUE) {
  if (is.null(Y)) Y <- Ymat(dat)
  s <- gfr_weights(moments, x0)
  w <- s / nrow(dat)
  mu <- signed_frechet_mean_sphere(
    Y, w, start = start, precomputed_net_d2 = precomputed_net_d2
  )
  optimizer_diagnostics <- attr(mu, "optimizer_diagnostics")
  attributes(mu) <- NULL
  d2 <- if (compute_influence || return_distance_vector) {
    sphere_distance_to(Y, mu)^2
  } else NULL
  risk <- if (is.null(d2)) {
    unname(optimizer_diagnostics["objective"])
  } else {
    sum(w * d2)
  }
  out <- list(mu = mu, risk = risk, d2 = d2, s = s, weights = w,
              optimizer_diagnostics = optimizer_diagnostics)

  if (compute_influence) {
    Z <- moments$Z
    Q <- moments$Q
    A <- moments$A
    zbar <- moments$zbar
    z0 <- as.numeric(gfr_features(x0))
    v <- z0 - zbar

    mu_terms <- sweep(Z, 2, 2 * zbar, "-")
    mu_terms <- sweep(mu_terms, 2, z0, "+")
    b_mu <- -colMeans((mu_terms %*% t(A)) * d2)

    u <- as.numeric(A %*% colMeans(Q * d2))
    av <- as.numeric(A %*% v)
    raw_B <- u %o% av
    B_sigma <- -(raw_B + t(raw_B)) / 2
    sigma_term <- rowSums((Q %*% B_sigma) * Q) -
      sum(B_sigma * moments$Sigma)

    phi <- s * d2 - risk + as.numeric(Q %*% b_mu) + sigma_term
    phi <- phi - mean(phi)
    tau2 <- mean(phi^2)
    out$phi <- phi
    out$tau2 <- tau2
    out$b_mu <- b_mu
    out$B_sigma <- B_sigma
  }
  out
}

fit_pooled_global_frechet <- function(group_data, group_fits, gamma,
                                      start = NULL) {
  Y <- do.call(rbind, lapply(group_data, Ymat))
  w <- unlist(Map(function(fit, gg) gg * fit$weights, group_fits, gamma),
              use.names = FALSE)
  mu <- signed_frechet_mean_sphere(Y, w, start = start)
  optimizer_diagnostics <- attr(mu, "optimizer_diagnostics")
  attributes(mu) <- NULL
  list(mu = mu, risk = sum(w * sphere_distance_to(Y, mu)^2),
       optimizer_diagnostics = optimizer_diagnostics)
}

# Test 1: manuscript statistic and direct plug-in Gaussian vector law.  Each
# draw is joint over x, preserving the covariance needed by the finite-grid
# maximum reference distribution without random observation weights.
mv_inference <- function(
    dat, x_grid = X_LEVELS, number_of_gaussian_draws = CFG$Bcal,
    reference_seed = COMPOSITION_DEFAULT_REFERENCE_SEEDS[["test1_reference"]]) {
  groups <- levels(dat$group)
  group_data <- lapply(groups, function(g) dat[dat$group == g, , drop = FALSE])
  n_j <- vapply(group_data, nrow, integer(1))
  n_total <- sum(n_j)
  gamma <- n_j / n_total
  moments <- lapply(group_data, function(d) gfr_moments(d$x))

  observed <- numeric(length(x_grid))
  q_mean <- q_risk <- numeric(length(x_grid))
  raw_risk_gap <- numeric(length(x_grid))
  risk1 <- risk2 <- mean_distance <- numeric(length(x_grid))
  optimizer_stationarity <- optimizer_net_excess <- numeric(length(x_grid))
  precision_by_x <- matrix(NA_real_, length(groups), length(x_grid))
  influence_by_group <- lapply(
    n_j,
    function(nn) matrix(NA_real_, nn, length(x_grid))
  )
  previous <- vector("list", length(groups))
  pooled_start <- frechet_mean_sphere(do.call(rbind, lapply(group_data, Ymat)))

  for (ell in seq_along(x_grid)) {
    x0 <- x_grid[ell]
    fits <- lapply(seq_along(groups), function(j) {
      fit_global_frechet(group_data[[j]], moments[[j]], x0,
                         start = previous[[j]], compute_influence = TRUE)
    })
    previous <- lapply(fits, `[[`, "mu")
    pooled <- fit_pooled_global_frechet(group_data, fits, gamma,
                                        start = pooled_start)
    pooled_start <- pooled$mu

    risks <- vapply(fits, `[[`, numeric(1), "risk")
    tau2 <- vapply(fits, `[[`, numeric(1), "tau2")
    raw_risk_gap[ell] <- pooled$risk - sum(gamma * risks)
    if (raw_risk_gap[ell] < -1e-8) {
      warning("Negative empirical Frechet risk gap beyond numerical tolerance at x=",
              x0, "; inspect optimizer diagnostics.")
    }
    delta <- raw_risk_gap[ell]
    b_mean <- sum(gamma^2 * tau2)
    q_mean[ell] <- if (b_mean > 0) n_total * delta^2 / b_mean else 0
    precision <- ifelse(tau2 > 0, gamma / tau2, 1)
    risk_bar <- sum(precision * risks) / sum(precision)
    q_risk[ell] <- n_total * sum(precision * (risks - risk_bar)^2)
    observed[ell] <- q_mean[ell] + q_risk[ell]
    precision_by_x[, ell] <- precision
    for (j in seq_along(groups)) {
      influence_by_group[[j]][, ell] <- fits[[j]]$phi
    }
    risk1[ell] <- risks[1]
    risk2[ell] <- risks[2]
    mean_distance[ell] <- sphere_distance(fits[[1]]$mu, fits[[2]]$mu)
    all_diagnostics <- c(lapply(fits, `[[`, "optimizer_diagnostics"),
                         list(pooled$optimizer_diagnostics))
    optimizer_stationarity[ell] <- max(vapply(
      all_diagnostics, function(z) z["stationarity_norm"], numeric(1)))
    optimizer_net_excess[ell] <- max(vapply(
      all_diagnostics, function(z) z["objective_excess_over_fixed_net"],
      numeric(1)))
  }

  gaussian_group_draws <- with_preserved_random_seed(
    reference_seed,
    lapply(seq_along(groups), function(j) {
      covariance <- crossprod(influence_by_group[[j]]) /
        (n_j[j] * gamma[j])
      .gaussian_draws_from_covariance(
        covariance, number_of_gaussian_draws
      )
    })
  )
  gaussian_reference_draws <- matrix(
    NA_real_, number_of_gaussian_draws, length(x_grid)
  )
  for (ell in seq_along(x_grid)) {
    zstar_matrix <- do.call(
      cbind,
      lapply(gaussian_group_draws, function(z) z[, ell])
    )
    precision <- precision_by_x[, ell]
    zstar_bar <- as.numeric(zstar_matrix %*% precision) / sum(precision)
    gaussian_reference_draws[, ell] <- rowSums(
      sweep(zstar_matrix, 1L, zstar_bar, "-")^2 *
        matrix(
          precision, number_of_gaussian_draws, length(groups), byrow = TRUE
        )
    )
  }

  list(observed = observed,
       gaussian_reference_draws = gaussian_reference_draws,
       details = data.frame(x = x_grid, Q_mean = q_mean, Q_risk = q_risk,
                            raw_risk_gap = raw_risk_gap,
                            mean_distance = mean_distance,
                            risk1 = risk1, risk2 = risk2,
                            optimizer_stationarity = optimizer_stationarity,
                            optimizer_net_excess = optimizer_net_excess))
}

# Nuisance training for Test 2 ------------------------------------------------

scale_bandwidth <- function(n_train) {
  (log(n_train) / n_train)^(1 / 5)
}

interpolate_sphere_curve <- function(grid, mu_grid, x) {
  x <- as.numeric(x)
  ans <- matrix(NA_real_, length(x), ncol(mu_grid))
  left <- x <= grid[1]
  right <- x >= grid[length(grid)]
  if (any(left)) ans[left, ] <- matrix(mu_grid[1, ], sum(left), 3, byrow = TRUE)
  if (any(right)) {
    ans[right, ] <- matrix(mu_grid[nrow(mu_grid), ], sum(right), 3, byrow = TRUE)
  }
  interior <- which(!left & !right)
  if (length(interior)) {
    interval <- findInterval(x[interior], grid, all.inside = TRUE)
    for (j in unique(interval)) {
      take <- interior[interval == j]
      frac <- (x[take] - grid[j]) / (grid[j + 1] - grid[j])
      tangent <- sphere_log(mu_grid[j, ], mu_grid[j + 1, ])
      radius <- l2_norm(tangent)
      if (radius < 1e-14) {
        ans[take, ] <- matrix(mu_grid[j, ], length(take), 3, byrow = TRUE)
      } else {
        ans[take, ] <- cos(frac * radius) *
          matrix(mu_grid[j, ], length(take), 3, byrow = TRUE) +
          (sin(frac * radius) / radius) *
          matrix(tangent, length(take), 3, byrow = TRUE)
      }
    }
  }
  ans
}

# Nearest-grid target evaluation has a direct metric error bound from the
# 1/2-Hölder population target curve and does not rely on any response chart.
nearest_sphere_curve <- function(grid, mu_grid, x) {
  x <- as.numeric(x)
  if (length(grid) == 1L) {
    return(matrix(mu_grid[1L, ], length(x), ncol(mu_grid), byrow = TRUE))
  }
  left_index <- findInterval(x, grid, all.inside = TRUE)
  right_index <- pmin(left_index + 1L, length(grid))
  choose_right <- abs(x - grid[right_index]) < abs(x - grid[left_index])
  selected <- ifelse(choose_right, right_index, left_index)
  mu_grid[selected, , drop = FALSE]
}

interpolate_scalar_curve <- function(grid, values, x) {
  as.numeric(approx(grid, values, xout = x, rule = 2, ties = "ordered")$y)
}

local_linear_predict <- function(x, y, x_grid, bandwidth) {
  vapply(x_grid, function(x0) {
    u <- (x - x0) / bandwidth
    k <- 0.75 * pmax(1 - u^2, 0) * as.numeric(abs(u) <= 1)
    design <- cbind(1, u)
    as.numeric(
      moore_penrose_inverse(crossprod(design, design * k)) %*%
        crossprod(design, k * y)
    )[1L]
  }, numeric(1))
}

fit_training_group <- function(dat_group, grid) {
  moments <- gfr_moments(dat_group$x)
  Y <- Ymat(dat_group)
  # Distances to the fixed audit net do not depend on the predictor target.
  # Computing them once avoids repeating the largest fixed matrix operation at
  # every nuisance-grid point while leaving all optimizer starts and objective
  # comparisons unchanged.
  net_d2 <- acos(clip01(Y %*% t(SIGNED_OPTIMIZER_AUDIT_NET)))^2
  mu_grid <- matrix(NA_real_, length(grid), 3)
  optimizer_stationarity <- optimizer_net_excess <- numeric(length(grid))
  previous <- NULL
  for (j in seq_along(grid)) {
    fit <- fit_global_frechet(
      dat_group, moments, grid[j], start = previous,
      Y = Y, precomputed_net_d2 = net_d2,
      return_distance_vector = FALSE
    )
    mu_grid[j, ] <- fit$mu
    optimizer_stationarity[j] <-
      fit$optimizer_diagnostics["stationarity_norm"]
    optimizer_net_excess[j] <-
      fit$optimizer_diagnostics["objective_excess_over_fixed_net"]
    previous <- fit$mu
  }
  fitted_mu <- nearest_sphere_curve(grid, mu_grid, dat_group$x)
  r2 <- acos(clip01(rowSums(Y * fitted_mu)))^2
  b <- scale_bandwidth(nrow(dat_group))
  rho_grid <- local_linear_predict(dat_group$x, r2, grid, b)
  # Deterministic vanishing positivity truncation.  It is asymptotically
  # inactive when rho is bounded away from zero and introduces no random scale.
  rho_floor <- nrow(dat_group)^(-3 / 2)
  rho_grid <- pmax(rho_grid, rho_floor)
  list(grid = grid, mu = mu_grid, rho = rho_grid, bandwidth = b,
       rho_floor = rho_floor, n_train = nrow(dat_group),
       grid_mesh = max(diff(grid)),
       optimizer_max_stationarity = max(optimizer_stationarity),
       optimizer_max_net_excess = max(optimizer_net_excess))
}

build_training_bank <- function(n_eval, scenario,
                                x_design = c("balanced", "imbalanced")) {
  x_design <- match.arg(x_design)
  n_train <- training_size_for_evaluation(n_eval)
  training <- simulate_compositional_data(n_train, scenario, x_design)
  grid <- seq(0, 1, length.out = training_curve_grid_size(n_train))
  groups <- levels(training$group)
  fits <- setNames(lapply(groups, function(g) {
    fit_training_group(training[training$group == g, , drop = FALSE], grid)
  }), groups)
  optimizer_max_stationarity <- max(vapply(
    fits, `[[`, numeric(1), "optimizer_max_stationarity"))
  optimizer_max_net_excess <- max(vapply(
    fits, `[[`, numeric(1), "optimizer_max_net_excess"))
  list(groups = fits, n_train_per_group = n_train,
       n_eval_per_group = n_eval, scale_bandwidth = scale_bandwidth(n_train),
       rho_truncation = n_train^(-3 / 2),
       optimizer_max_stationarity = optimizer_max_stationarity,
       optimizer_max_net_excess = optimizer_max_net_excess,
       curve_grid_size = length(grid), scenario = scenario,
       x_design = x_design)
}

predict_training_group <- function(fit, x) {
  list(mu = nearest_sphere_curve(fit$grid, fit$mu, x),
       rho = pmax(interpolate_scalar_curve(fit$grid, fit$rho, x),
                  fit$rho_floor))
}

# Test 2: marginal fitted-residual empirical process.  The reported statistic
# is KS+CvM and is compared with the explicit projected Brownian-bridge limit.
# Residuals are d^2/rho (support [0,infinity)), not centered.  There is no
# observation-level random reweighting or data resampling in this function.
residual_inference <- function(dat, training_bank,
                               alpha = CFG$alpha,
                               number_of_draws = CFG$Bbridge,
                               bridge_grid = CFG$bridge_grid,
                               reference_seed =
                                 COMPOSITION_DEFAULT_REFERENCE_SEEDS[["test2_reference"]]) {
  groups <- levels(dat$group)
  n_j <- as.integer(table(dat$group)[groups])
  n_total <- sum(n_j)
  gamma <- n_j / n_total
  eps <- vector("list", length(groups))
  for (j in seq_along(groups)) {
    dg <- dat[dat$group == groups[j], , drop = FALSE]
    nuisance <- predict_training_group(training_bank$groups[[groups[j]]], dg$x)
    Y <- Ymat(dg)
    d2 <- acos(clip01(rowSums(Y * nuisance$mu)))^2
    eps[[j]] <- d2 / nuisance$rho
  }

  threshold <- sort(unique(unlist(eps, use.names = FALSE)))
  indicator <- lapply(eps, function(e) outer(e, threshold, `<=`) * 1)
  Fj <- lapply(indicator, colMeans)
  Fp <- Reduce(`+`, Map(`*`, Fj, gamma))
  dFp <- c(Fp[1], diff(Fp))
  W <- lapply(seq_along(groups), function(j) sqrt(n_j[j]) * (Fj[[j]] - Fp))
  ks <- sum(vapply(W, function(z) max(abs(z)), numeric(1)))
  cvm <- sum(vapply(W, function(z) sum(z^2 * pmax(dFp, 0)), numeric(1)))

  limiting_law <- residual_limit_critical_values(
    observed_ks = ks,
    observed_cvm = cvm,
    group_sizes = n_j,
    alpha = alpha,
    number_of_draws = number_of_draws,
    grid_size = bridge_grid,
    seed = reference_seed
  )
  list(
    observed = unname(limiting_law$statistic["Combined"]),
    critical_value = unname(limiting_law$critical_value["Combined"]),
    p_value = unname(limiting_law$p_value["Combined"]),
    reject = unname(limiting_law$reject["Combined"]),
    components = c(KS = ks, CvM = cvm),
    component_critical_values = limiting_law$critical_value[c("KS", "CvM")],
    component_p_values = limiting_law$p_value[c("KS", "CvM")],
    exact_two_group_ks_critical_value =
      limiting_law$exact_two_group_ks_critical_value,
    simulated_minus_exact_ks_critical_value =
      limiting_law$simulated_minus_exact_ks_critical_value,
    reference_draws = limiting_law$reference_draws[, "Combined"],
    residuals = eps,
    critical_value_method = "projected Brownian-bridge limiting law"
  )
}

# Raw-response spherical cap experiment --------------------------------------

make_spherical_cap_library <- function() {
  anchor_compositions <- rbind(c(0.40, 0.32, 0.28),
                               c(0.30, 0.42, 0.28),
                               c(0.30, 0.30, 0.40))
  anchors <- t(apply(anchor_compositions, 1, composition_to_sqrt))
  directions <- seq(0, 2 * pi, length.out = 9)[-9]
  radii <- c(pi / 4, pi / 2, 3 * pi / 4)
  library <- list(); idx <- 1L
  for (aidx in seq_len(nrow(anchors))) {
    t0 <- anchors[aidx, ]
    E <- tangent_frame(t0)
    for (theta in directions) {
      direction <- as.numeric(E %*% c(cos(theta), sin(theta)))
      probe <- sphere_exp(t0, 0.16 * direction)
      for (r in radii) {
        library[[idx]] <- list(anchor = t0, probe = probe, radius = r,
                               anchor_id = aidx, direction = theta)
        idx <- idx + 1L
      }
    }
  }
  library
}

CAP_LIBRARY <- make_spherical_cap_library()

spherical_angle_at <- function(anchor, y, probe) {
  u <- sphere_log(anchor, y)
  v <- sphere_log(anchor, probe)
  nu <- l2_norm(u); nv <- l2_norm(v)
  if (nu < 1e-12 || nv < 1e-12) return(0)
  acos(clip01(sum(u * v) / (nu * nv)))
}

spherical_cap_matrix <- function(Y, library = CAP_LIBRARY) {
  Y <- as.matrix(Y)
  out <- matrix(0, nrow(Y), length(library))
  anchor_ids <- sort(unique(vapply(library, `[[`, integer(1), "anchor_id")))
  log_cache <- setNames(lapply(anchor_ids, function(aidx) {
    cap <- library[[which(vapply(library, function(z) z$anchor_id == aidx,
                                logical(1)))[1]]]
    sphere_log_matrix(cap$anchor, Y)
  }), as.character(anchor_ids))
  for (r in seq_along(library)) {
    cap <- library[[r]]
    U <- log_cache[[as.character(cap$anchor_id)]]
    v <- sphere_log(cap$anchor, cap$probe)
    denom <- sqrt(rowSums(U^2)) * l2_norm(v)
    cosine <- rep(1, nrow(Y))
    valid <- denom >= 1e-12
    cosine[valid] <- as.numeric(U[valid, , drop = FALSE] %*% v) / denom[valid]
    angles <- acos(clip01(cosine))
    out[, r] <- as.numeric(valid & angles <= cap$radius)
  }
  out
}

# This uses the fixed-library spectral angular-cap calculation.  Its use on the
# positive-orthant sphere is deliberately and prominently labelled outside the
# theorem: the sphere is positively curved and is not CAT(0).  The output is a
# finite-feature robustness illustration, not CAT(0) theorem validation and
# not an omnibus conditional-law test.
angle_robustness_inference <- function(dat, x_grid = X_LEVELS,
                                       number_of_draws = CFG$Bspectral,
                                       h = analysis_bandwidth(min(table(dat$group))),
                                       reference_seed =
                                         COMPOSITION_DEFAULT_REFERENCE_SEEDS[["test3_reference"]]) {
  groups <- levels(dat$group)
  group_data <- lapply(groups, function(g) dat[dat$group == g, , drop = FALSE])
  requested_h <- h
  cap_features <- lapply(group_data, function(d) {
    spherical_cap_matrix(Ymat(d))
  })
  result <- spectral_angular_cap_test(
    cap_features = cap_features,
    predictor_values = lapply(group_data, `[[`, "x"),
    predictor_grid = x_grid,
    bandwidth = h,
    predictor_dimension = 1L,
    alpha = CFG$alpha,
    number_of_draws = number_of_draws,
    seed = reference_seed
  )
  result$theory_scope <- paste(
    "OUTSIDE TEST 3 THEOREM: the positive-orthant sphere is not CAT(0);",
    "finite spherical-cap robustness illustration only; no omnibus claim"
  )
  result$critical_value_method <- "plug-in spectral weighted-chi-square limiting law"
  result$requested_bandwidth <- requested_h
  result$zero_window_convention <-
    "fixed uniform probability weights; asymptotically inactive"
  result
}

summarize_test1_gaussian_reference <- function(
    observed, gaussian_draws, x_grid, test, theory_scope,
    alpha = CFG$alpha) {
  # This helper summarizes direct draws from the finite-grid plug-in Gaussian
  # law used by Test 1.
  if (is.null(dim(gaussian_draws))) {
    gaussian_draws <- matrix(gaussian_draws, ncol = 1)
  }
  if (ncol(gaussian_draws) == 1L && length(observed) > 1L) {
    gaussian_draws <- matrix(
      rep(gaussian_draws[, 1], length(observed)),
      nrow(gaussian_draws), length(observed)
    )
  }
  point_summary <- lapply(seq_along(observed), function(j) {
    .finite_reference_upper_tail(observed[j], gaussian_draws[, j], alpha)
  })
  critical <- vapply(point_summary, `[[`, numeric(1L), "critical_value")
  p_value <- vapply(point_summary, `[[`, numeric(1L), "p_value")
  point_reject <- vapply(point_summary, `[[`, logical(1L), "reject")
  pointwise <- data.frame(
    x = x_grid, test = test, stat = observed,
    critical_0.95 = as.numeric(critical), p_value = p_value,
    reject = point_reject,
    reference_mean = colMeans(gaussian_draws),
    reference_sd = apply(gaussian_draws, 2, sd),
    critical_value_method =
      "plug-in multivariate-Gaussian influence-function law",
    theory_scope = theory_scope,
    stringsAsFactors = FALSE)

  maximum_gaussian_draw <- apply(gaussian_draws, 1, max)
  global_stat <- max(observed)
  global_summary <- .finite_reference_upper_tail(
    global_stat, maximum_gaussian_draw, alpha
  )
  global <- data.frame(
    test = test, stat = global_stat,
    critical_0.95 = global_summary$critical_value,
    p_value = global_summary$p_value,
    reject = global_summary$reject,
    reference_mean = mean(maximum_gaussian_draw),
    reference_sd = stats::sd(maximum_gaussian_draw),
    critical_value_method =
      "plug-in multivariate-Gaussian influence-function law",
    theory_scope = theory_scope,
    stringsAsFactors = FALSE)
  list(
    pointwise = pointwise,
    global = global,
    gaussian_reference_draws = gaussian_draws
  )
}

# Complete per-data-set analysis.  Only Test 2 receives a nuisance bank, and
# that bank is generated independently of dat with N_train >> n_eval.
analyze_dataset <- function(dat, training_bank, x_grid = X_LEVELS,
                            number_of_gaussian_draws = CFG$Bcal,
                            alpha = CFG$alpha,
                            reference_seeds =
                              COMPOSITION_DEFAULT_REFERENCE_SEEDS) {
  required_reference_seeds <- c(
    "test1_reference", "test2_reference", "test3_reference"
  )
  if (!all(required_reference_seeds %in% names(reference_seeds))) {
    stop("reference_seeds must contain Test 1, Test 2, and Test 3 seeds.")
  }
  n_eval <- min(table(dat$group))
  if (training_bank$n_eval_per_group != n_eval) {
    stop("Training bank and evaluation sample sizes do not match.")
  }
  mv <- mv_inference(
    dat, x_grid, number_of_gaussian_draws,
    reference_seed = reference_seeds[["test1_reference"]]
  )
  residual <- residual_inference(
    dat, training_bank, alpha = alpha,
    number_of_draws = CFG$Bbridge, bridge_grid = CFG$bridge_grid,
    # The projected Brownian-bridge law is pivotal here: it depends on the
    # group proportions and numerical draw/grid settings, not on this data
    # set.  A single fixed seed therefore makes every call use the reference
    # sample precomputed in the parent process before the workers are forked.
    reference_seed =
      COMPOSITION_DEFAULT_REFERENCE_SEEDS[["test2_reference"]]
  )
  angle <- angle_robustness_inference(dat, x_grid,
                                      number_of_draws = CFG$Bspectral,
                                      h = analysis_bandwidth(n_eval),
                                      reference_seed =
                                        reference_seeds[["test3_reference"]])

  mv_cal <- summarize_test1_gaussian_reference(
    mv$observed, mv$gaussian_reference_draws, x_grid, MV_TEST_LABEL,
    "general-metric Test 1; intrinsic distance statistic", alpha)
  residual_reference_mean <- mean(residual$reference_draws)
  residual_reference_sd <- stats::sd(residual$reference_draws)
  residual_cal <- list(
    pointwise = data.frame(
      x = x_grid, test = RESIDUAL_TEST_LABEL,
      stat = rep(residual$observed, length(x_grid)),
      critical_0.95 = rep(residual$critical_value, length(x_grid)),
      p_value = rep(residual$p_value, length(x_grid)),
      reject = rep(residual$reject, length(x_grid)),
      reference_mean = rep(residual_reference_mean, length(x_grid)),
      reference_sd = rep(residual_reference_sd, length(x_grid)),
      critical_value_method = residual$critical_value_method,
      theory_scope = paste(
        "general-metric Test 2; independent rate-separated nuisance training;",
        "projected Brownian-bridge null law"
      ), stringsAsFactors = FALSE
    ),
    global = data.frame(
      test = RESIDUAL_TEST_LABEL, stat = residual$observed,
      critical_0.95 = residual$critical_value,
      p_value = residual$p_value, reject = residual$reject,
      reference_mean = residual_reference_mean,
      reference_sd = residual_reference_sd,
      critical_value_method = residual$critical_value_method,
      theory_scope = paste(
        "general-metric Test 2; independent rate-separated nuisance training;",
        "projected Brownian-bridge null law"
      ), stringsAsFactors = FALSE
    )
  )
  angle_cal <- list(
    pointwise = data.frame(
      x = angle$pointwise$x, test = ANGLE_TEST_LABEL,
      stat = angle$pointwise$statistic,
      critical_0.95 = angle$pointwise$critical_value,
      p_value = angle$pointwise$p_value,
      reject = angle$pointwise$reject,
      reference_mean = colMeans(angle$pointwise_reference_draws),
      reference_sd = apply(angle$pointwise_reference_draws, 2L, stats::sd),
      critical_value_method = angle$critical_value_method,
      theory_scope = angle$theory_scope,
      stringsAsFactors = FALSE
    ),
    global = data.frame(
      test = ANGLE_TEST_LABEL, stat = angle$global$statistic,
      critical_0.95 = angle$global$critical_value,
      p_value = angle$global$p_value, reject = angle$global$reject,
      reference_mean = mean(angle$global_reference_draws),
      reference_sd = stats::sd(angle$global_reference_draws),
      critical_value_method = angle$critical_value_method,
      theory_scope = angle$theory_scope,
      stringsAsFactors = FALSE
    )
  )

  pointwise <- rbind(mv_cal$pointwise, residual_cal$pointwise,
                     angle_cal$pointwise)
  global <- rbind(mv_cal$global, residual_cal$global, angle_cal$global)
  rownames(pointwise) <- rownames(global) <- NULL
  list(pointwise = pointwise, global = global,
       mv_details = mv$details, residual_components = residual$components,
       residual_values = residual$residuals,
       n_eval_per_group = n_eval,
       n_train_per_group = training_bank$n_train_per_group,
       scale_bandwidth = training_bank$scale_bandwidth,
       rho_truncation = training_bank$rho_truncation,
       angle_bandwidth = angle$bandwidth,
       n_caps = angle$number_of_caps,
       mv_min_raw_risk_gap = min(mv$details$raw_risk_gap),
       optimizer_max_stationarity = max(
         training_bank$optimizer_max_stationarity,
         mv$details$optimizer_stationarity),
       optimizer_max_net_excess = max(
         training_bank$optimizer_max_net_excess,
         mv$details$optimizer_net_excess))
}

new_training_bank <- function(n_eval, scenario,
                              x_design = c("balanced", "imbalanced"),
                              replicate = NULL) {
  x_design <- match.arg(x_design)
  if (is.null(replicate) || replicate == 1L || replicate %% 25L == 0L) {
    message("  independent nuisance training",
            if (!is.null(replicate)) paste0(" for replicate ", replicate) else "",
            ": scenario=", scenario, ", n_eval=", n_eval,
            ", N_train=", training_size_for_evaluation(n_eval))
  }
  build_training_bank(n_eval, scenario, x_design)
}

# Purpose:
#   Independent training/test classification experiment with the same schema as
#   the SPD output.
classification_errors_once <- function(n_train = CFG$n_show,
                                       n_test = CFG$n_show,
                                       scenario = "mean_risk") {
  train <- simulate_compositional_data(n_train, scenario)
  test <- simulate_compositional_data(n_test, scenario)
  grid <- seq(0.05, 0.95, length.out = if (SMOKE_SIM) 9 else 21)
  bank <- fit_bank_for_prediction(train, grid = grid,
                                  h = analysis_bandwidth(n_train))
  Yt <- Ymat(test)
  method_code <- c("MV", "Residual_CDF", "Angle")
  classifier_label <- unname(CLASSIFIER_LABELS)
  errors <- numeric(3)
  for (j in seq_along(method_code)) {
    pred <- vapply(seq_len(nrow(test)), function(i) {
      predict_one(Yt[i, ], test$x[i], bank, method_code[j])
    }, character(1))
    errors[j] <- mean(pred != as.character(test$group))
  }
  data.frame(
    scenario = scenario,
    classifier = classifier_label,
    error = errors,
    n_train_per_group = n_train,
    n_test_per_group = n_test,
    diagnostic_scope = "ancillary held-out feature classification; not an inferential test",
    stringsAsFactors = FALSE
  )
}

# -----------------------------------------------------------------------------
# Geometry-specific versions of the five SPD displays
# -----------------------------------------------------------------------------

# Purpose:
#   Figure 1A.  Display the population Fréchet mean compositions at x=0.25,
#   0.50 and 0.75 in repeated ternary-simplex panels, paralleling the three SPD
#   mean-tensor panels.
plot_mean_risk_simplex <- function() {
  means <- list(); idx <- 1L
  for (x0 in X_LEVELS) {
    for (g in 1:2) {
      pcomp <- sqrt_to_composition(mean_sqrt(x0, g, "mean_risk"))
      xy <- ternary_xy(pcomp[1], pcomp[2], pcomp[3])
      means[[idx]] <- data.frame(
        x_level = factor(sprintf("x = %.2f", x0),
                         levels = sprintf("x = %.2f", X_LEVELS)),
        group = factor(g), p1 = pcomp[1], p2 = pcomp[2], p3 = pcomp[3],
        tx = xy$tx, ty = xy$ty)
      idx <- idx + 1L
    }
  }
  mdf <- do.call(rbind, means)
  tri0 <- data.frame(tx = c(0, 1, 0.5, 0),
                     ty = c(0, 0, sqrt(3) / 2, 0))
  tri <- do.call(rbind, lapply(levels(mdf$x_level), function(xl) {
    transform(tri0, x_level = factor(xl, levels = levels(mdf$x_level)))
  }))
  corners0 <- data.frame(tx = c(-0.025, 1.025, 0.5),
                         ty = c(-0.025, -0.025, sqrt(3) / 2 + 0.035),
                         label = c("P1", "P2", "P3"))
  corners <- do.call(rbind, lapply(levels(mdf$x_level), function(xl) {
    transform(corners0, x_level = factor(xl, levels = levels(mdf$x_level)))
  }))
  p <- ggplot() +
    geom_path(data = tri, aes(tx, ty, group = x_level), linewidth = 0.55) +
    geom_line(data = mdf, aes(tx, ty, group = x_level),
              colour = "grey65", linewidth = 0.7) +
    geom_point(data = mdf, aes(tx, ty, colour = group), size = 3.1) +
    geom_text(data = corners, aes(tx, ty, label = label), size = 3.1) +
    facet_wrap(~ x_level, nrow = 1) +
    coord_equal(xlim = c(-0.06, 1.06),
                ylim = c(-0.06, sqrt(3) / 2 + 0.07)) +
    scale_colour_manual(values = GROUP_COLS,
                        labels = c("Group 1", "Group 2")) +
    labs(title = "Compositional data: population Fréchet mean separation",
         subtitle = "Mean/risk alternative: square-root-spherical Fréchet means differ at every displayed covariate value.",
         colour = "Group") +
    theme_void(base_size = 11) +
    theme(strip.text = element_text(size = 10),
          plot.title = element_text(size = 12),
          plot.subtitle = element_text(size = 10),
          legend.position = "right")
  ggsave(file.path(FIGDIR, "figure1a_compositional_mean_risk_simplex.png"),
         p, width = 8.5, height = 3.3, dpi = 300)
  p
}

# Purpose:
#   Figure 1B.  Fitted local standardized geodesic-residual CDFs at the same
#   three covariate levels as the SPD display.
plot_radial_residual_cdfs <- function(dat = simulate_compositional_data(CFG$n_show, "radial")) {
  rows <- list(); idx <- 1L
  for (x0 in X_LEVELS) {
    d1 <- dat[dat$group == "Group 1", ]
    d2 <- dat[dat$group == "Group 2", ]
    f1 <- fit_local(d1, x0, KERNEL_BW)
    f2 <- fit_local(d2, x0, KERNEL_BW)
    e1 <- f1$dist^2 / pmax(f1$risk, 1e-10)
    e2 <- f2$dist^2 / pmax(f2$risk, 1e-10)
    upper <- as.numeric(quantile(c(e1, e2), 0.98, type = 8))
    thr <- seq(0, upper, length.out = 160)
    rows[[idx]] <- data.frame(
      x_level = factor(sprintf("x = %.2f", x0),
                       levels = sprintf("x = %.2f", X_LEVELS)),
      group = factor(1), residual = thr,
      cdf = weighted_ecdf_values(e1, f1$weights, thr))
    idx <- idx + 1L
    rows[[idx]] <- data.frame(
      x_level = factor(sprintf("x = %.2f", x0),
                       levels = sprintf("x = %.2f", X_LEVELS)),
      group = factor(2), residual = thr,
      cdf = weighted_ecdf_values(e2, f2$weights, thr))
    idx <- idx + 1L
  }
  cdf <- do.call(rbind, rows)
  p <- ggplot(cdf, aes(residual, cdf, colour = group)) +
    geom_line(linewidth = 1.05) +
    facet_wrap(~ x_level, nrow = 1) +
    scale_colour_manual(values = GROUP_COLS,
                        labels = c("Group 1", "Group 2")) +
    labs(title = "Fitted standardized residual CDFs under the radial alternative",
         subtitle = "The spherical Fréchet means and risks are matched, but the standardized geodesic residual law is different.",
         x = "Standardized squared geodesic residual", y = "Local empirical CDF",
         colour = "Group") +
    theme_bw(base_size = 11)
  ggsave(file.path(FIGDIR, "figure1b_radial_residual_cdfs.png"),
         p, width = 8.5, height = 3.3, dpi = 300)
  p
}

# Purpose:
#   Figure 1C.  Residual tangent directions in the local fitted tangent frames.
plot_direction_clouds <- function(dat = simulate_compositional_data(CFG$n_show, "directional")) {
  rows <- list(); idx <- 1L
  for (x0 in X_LEVELS) {
    for (g_label in c("Group 1", "Group 2")) {
      dg <- dat[dat$group == g_label, ]
      fit <- fit_local(dg, x0, KERNEL_BW)
      af <- residual_directions_and_features(Ymat(dg), fit$mu)
      take <- order(fit$raw_weights, decreasing = TRUE)[seq_len(min(80, nrow(dg)))]
      gnum <- if (g_label == "Group 1") 1 else 2
      rows[[idx]] <- data.frame(
        x_level = factor(sprintf("x = %.2f", x0),
                         levels = sprintf("x = %.2f", X_LEVELS)),
        group = factor(gnum), u1 = af$coords[take, 1],
        u2 = af$coords[take, 2])
      idx <- idx + 1L
    }
  }
  dd <- do.call(rbind, rows)
  circle <- data.frame(t = seq(0, 2 * pi, length.out = 240))
  p <- ggplot(dd, aes(u1, u2, colour = group)) +
    geom_path(data = circle, aes(cos(t), sin(t)), inherit.aes = FALSE,
              colour = "grey70") +
    geom_hline(yintercept = 0, colour = "grey85") +
    geom_vline(xintercept = 0, colour = "grey85") +
    geom_point(alpha = 0.70, size = 1.7) +
    facet_wrap(~ x_level, nrow = 1) +
    coord_equal(xlim = c(-1.05, 1.05), ylim = c(-1.05, 1.05)) +
    scale_colour_manual(values = GROUP_COLS,
                        labels = c("Group 1", "Group 2")) +
    labs(title = "Residual direction clouds under the angular alternative",
         subtitle = "The groups have matched spherical mean, risk and radial law, but nearly orthogonal tangent axes.",
         x = "First tangent-frame coordinate",
         y = "Second tangent-frame coordinate", colour = "Group") +
    theme_bw(base_size = 11)
  ggsave(file.path(FIGDIR, "figure1c_direction_clouds.png"),
         p, width = 8.5, height = 3.3, dpi = 300)
  p
}

# Purpose:
#   Figure 2 and the evidence-profile CSV in the same schema and layout as SPD.
make_evidence_profiles <- function(scenarios = c("mean_risk", "radial", "directional"),
                                   B = CFG$Bprofile,
                                   n_eval_per_group = CFG$n_show,
                                   number_of_gaussian_draws = CFG$Bcal) {
  tasks <- expand.grid(
    replicate = seq_len(B),
    scenario_index = seq_along(scenarios),
    KEEP.OUT.ATTRS = FALSE
  )
  shared_banks <- if (REUSE_TRAINING_BANKS) {
    setNames(
      lapply(seq_along(scenarios), function(scenario_index) {
        sc <- scenarios[scenario_index]
        shared_seeds <- composition_task_seeds(
          "profile", design = "balanced", n_index = 1L,
          scenario = scenario_index, replicate = 1L
        )
        set.seed(shared_seeds[["training"]])
        new_training_bank(n_eval_per_group, sc, "balanced")
      }),
      scenarios
    )
  } else NULL
  message(
    "Compositional evidence profiles: ", nrow(tasks),
    " independent tasks; workers=", if (REUSE_TRAINING_BANKS) 1L else SIMULATION_CORES
  )
  prof <- checkpointed_parallel_rows(
    "evidence_profiles", tasks,
    list(B = B, n_eval_per_group = n_eval_per_group,
         Bcal = number_of_gaussian_draws, Bbridge = CFG$Bbridge,
         Bspectral = CFG$Bspectral, reuse_training = REUSE_TRAINING_BANKS),
    function(task_index) {
    b <- tasks$replicate[task_index]
    scenario_index <- tasks$scenario_index[task_index]
    sc <- scenarios[scenario_index]
    task_seeds <- composition_task_seeds(
      "profile", design = "balanced", n_index = 1L,
      scenario = scenario_index, replicate = b
    )
    set.seed(task_seeds[["data"]])
    dat <- simulate_compositional_data(n_eval_per_group, sc)
    bank <- if (REUSE_TRAINING_BANKS) {
      shared_banks[[sc]]
    } else {
      set.seed(task_seeds[["training"]])
      new_training_bank(n_eval_per_group, sc, "balanced", b)
    }
    bank_id <- if (REUSE_TRAINING_BANKS) 1L else b
    fit <- analyze_dataset(
      dat, bank, X_PROFILE, number_of_gaussian_draws,
      reference_seeds = task_seeds
    )
    st <- fit$pointwise
    data.frame(
      scenario = sc, replicate = b, training_bank = bank_id,
      n_eval_per_group = n_eval_per_group,
      n_train_per_group = fit$n_train_per_group,
      scale_bandwidth = fit$scale_bandwidth,
      rho_truncation = fit$rho_truncation,
      angle_bandwidth = fit$angle_bandwidth,
      optimizer_max_stationarity = fit$optimizer_max_stationarity,
      optimizer_max_net_excess = fit$optimizer_max_net_excess,
      x = st$x, test = st$test,
      ratio = st$stat / pmax(st$critical_0.95, 1e-10),
      data_seed = task_seeds[["data"]],
      training_seed = if (REUSE_TRAINING_BANKS) {
        composition_task_seeds(
          "profile", "balanced", 1L, scenario_index, 1L
        )[["training"]]
      } else task_seeds[["training"]],
      stringsAsFactors = FALSE
    )
    },
    use_parallel = !REUSE_TRAINING_BANKS
  )
  summar <- aggregate(ratio ~ scenario + x + test, prof,
                      FUN = function(z) c(q25 = quantile(z, 0.25),
                                          med = median(z),
                                          q75 = quantile(z, 0.75)))
  summar <- data.frame(summar[, 1:3], summar$ratio)
  names(summar)[4:6] <- c("q25", "median", "q75")
  summar$n_eval_per_group <- n_eval_per_group
  summar$n_train_per_group <- training_size_for_evaluation(n_eval_per_group)
  summar$scale_bandwidth <- scale_bandwidth(summar$n_train_per_group)
  summar$rho_truncation <- summar$n_train_per_group^(-3 / 2)
  summar$angle_bandwidth <- analysis_bandwidth(n_eval_per_group)
  summar$training_design <- if (REUSE_TRAINING_BANKS)
    "SMOKE only: one bank reused; summaries non-inferential" else
    "independent nuisance training for every evaluation replicate"
  summar$optimizer_max_stationarity <- max(prof$optimizer_max_stationarity)
  summar$optimizer_max_net_excess <- max(prof$optimizer_max_net_excess)
  write.csv(summar, file.path(TABDIR, "evidence_profiles.csv"), row.names = FALSE)

  summar$scenario <- factor(
    summar$scenario, levels = scenarios,
    labels = c("Mean/risk alternative", "Residual-CDF alternative",
               "Directional alternative"))
  p <- ggplot(summar, aes(x, median, colour = test, fill = test)) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +
    geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.14, colour = NA) +
    geom_line(linewidth = 1.0) +
    facet_wrap(~ scenario, ncol = 1) +
    scale_colour_manual(values = TEST_COLS, name = NULL) +
    scale_fill_manual(values = TEST_COLS, name = NULL) +
    labs(title = "Evidence profiles across covariates",
         subtitle = paste("Critical values use the Test 1 plug-in Gaussian law,",
                          "the Test 2 projected bridge law, and the spherical-cap spectral law;",
                          "the marginal residual statistic is repeated as a horizontal reference.",
                          SMOKE_REUSE_NOTE),
         x = "Covariate x", y = "Evidence ratio",
         colour = NULL, fill = NULL) +
    theme_bw(base_size = 11)
  ggsave(file.path(FIGDIR, "figure2_evidence_profiles.png"),
         p, width = 7.5, height = 8.5, dpi = 300)
  summar
}

# Purpose:
#   Figure 3 and the SPD-matched raw/summary size-power tables.  Each replicate
#   has its own deterministic RNG stream, so a compatible checkpoint can be
#   resumed without changing the Monte Carlo design or duplicating replicates.
write_size_power_checkpoint <- function(signature, raw) {
  temporary <- tempfile(
    pattern = "size_power_checkpoint_", tmpdir = CHECKPOINT_DIRECTORY,
    fileext = ".rds"
  )
  saveRDS(list(signature = signature, raw = raw), temporary)
  if (!file.rename(temporary, SIZE_POWER_CHECKPOINT_FILE)) {
    unlink(temporary)
    stop("Could not atomically replace the size/power checkpoint.")
  }
  invisible(NULL)
}

simulate_size_power <- function(n_seq = CFG$n_seq,
                                Bcal = CFG$Bcal,
                                Bmc = CFG$Bmc) {
  scenarios <- c("null", "mean_risk", "radial", "directional")
  expected_tests <- c(MV_TEST_LABEL, RESIDUAL_TEST_LABEL, ANGLE_TEST_LABEL)
  signature <- list(
    version = 2L,
    script_md5 = SCRIPT_CHECKSUM,
    limiting_law_helper_md5 = LIMIT_HELPER_CHECKSUM,
    comparison_helper_md5 = COMPARISON_HELPER_CHECKSUM,
    simulation_design_helper_md5 = SIMULATION_HELPER_CHECKSUM,
    R_version = R_VERSION_STRING,
    RNG_kind = RNG_KIND_SIGNATURE,
    run_mode = RUN_MODE,
    n_seq = as.numeric(n_seq),
    Bcal = as.integer(Bcal),
    Bmc = as.integer(Bmc),
    Bbridge = as.integer(CFG$Bbridge),
    Bspectral = as.integer(CFG$Bspectral),
    bridge_grid = as.integer(CFG$bridge_grid),
    alpha = CFG$alpha,
    reuse_training_banks = REUSE_TRAINING_BANKS,
    competitor_permutations = COMPETITOR_PERMUTATIONS
  )
  raw <- NULL
  if (file.exists(SIZE_POWER_CHECKPOINT_FILE)) {
    checkpoint <- tryCatch(
      readRDS(SIZE_POWER_CHECKPOINT_FILE),
      error = function(e) stop(
        "Cannot read the size/power checkpoint; rerun with ",
        "RESET_SIM_CHECKPOINT=1. Original error: ", conditionMessage(e)
      )
    )
    if (!is.list(checkpoint) ||
        !identical(checkpoint$signature, signature) ||
        !(is.null(checkpoint$raw) || is.data.frame(checkpoint$raw))) {
      stop(
        "The existing size/power checkpoint is incompatible with this run. ",
        "Set RESET_SIM_CHECKPOINT=1 to start this design from replicate 1."
      )
    }
    raw <- checkpoint$raw
  }

  replicate_key <- function(npg, sc, b) paste(npg, sc, b, sep = "|")
  if (!is.null(raw) && nrow(raw) > 0L) {
    keys <- replicate_key(raw$n_per_group, raw$scenario, raw$replicate)
    key_counts <- table(keys)
    if (any(key_counts != length(expected_tests))) {
      stop(
        "The size/power checkpoint contains an incomplete replicate. ",
        "Set RESET_SIM_CHECKPOINT=1 to discard it."
      )
    }
    test_counts <- aggregate(
      test ~ n_per_group + scenario + replicate, raw,
      function(z) length(unique(z))
    )
    if (any(test_counts$test != length(expected_tests)) ||
        any(!raw$test %in% expected_tests)) {
      stop(
        "The size/power checkpoint has inconsistent test rows. ",
        "Set RESET_SIM_CHECKPOINT=1 to discard it."
      )
    }
  }
  completed <- if (is.null(raw) || nrow(raw) == 0L) character(0L) else
    unique(replicate_key(raw$n_per_group, raw$scenario, raw$replicate))
  completed_since_checkpoint <- 0L
  checkpoint_batch_size <- max(
    1L, SIMULATION_CORES * SIZE_POWER_CHECKPOINT_INTERVAL
  )

  for (npg in n_seq) {
    n_index <- match(as.integer(npg), as.integer(n_seq))
    for (scenario_index in seq_along(scenarios)) {
      sc <- scenarios[scenario_index]
      message("Compositional size/power: n_eval_per_group=", npg,
              ", scenario=", sc, ", workers=", SIMULATION_CORES)
      shared_bank <- if (REUSE_TRAINING_BANKS) {
        shared_seeds <- composition_task_seeds(
          "size_power", design = "balanced", n_index = n_index,
          scenario = scenario_index, replicate = 1L
        )
        set.seed(shared_seeds[["training"]])
        new_training_bank(npg, sc, "balanced")
      } else NULL

      candidate_replicates <- seq_len(Bmc)
      candidate_keys <- replicate_key(npg, sc, candidate_replicates)
      pending_replicates <- candidate_replicates[!candidate_keys %in% completed]
      if (!length(pending_replicates)) next
      replicate_batches <- split(
        pending_replicates,
        ceiling(seq_along(pending_replicates) / checkpoint_batch_size)
      )

      for (current_batch in replicate_batches) {
        batch_results <- parallel_simulation_lapply(
          as.list(current_batch),
          function(b) {
            b <- as.integer(b)
            key <- replicate_key(npg, sc, b)
            task_seeds <- composition_task_seeds(
              "size_power", design = "balanced", n_index = n_index,
              scenario = scenario_index, replicate = b
            )
            set.seed(task_seeds[["data"]])
            dat <- simulate_compositional_data(npg, sc)
            bank <- if (REUSE_TRAINING_BANKS) {
              shared_bank
            } else {
              set.seed(task_seeds[["training"]])
              new_training_bank(npg, sc, "balanced", b)
            }
            bank_id <- if (REUSE_TRAINING_BANKS) 1L else b
            fit <- analyze_dataset(
              dat, bank, X_LEVELS, Bcal, reference_seeds = task_seeds
            )
            gl <- fit$global
            if (!setequal(gl$test, expected_tests) ||
                nrow(gl) != length(expected_tests)) {
              stop("A size/power replicate did not return exactly the three expected tests.")
            }
            residual_cvm <- dti_residual_cvm(
              fit$residual_values[[1L]],
              fit$residual_values[[2L]],
              permutations = COMPETITOR_PERMUTATIONS,
              alpha = CFG$alpha,
              seed = task_seeds[["residual_comparator"]]
            )
            new_rows <- data.frame(
              n_per_group = npg,
              n_eval_per_group = npg,
              n_train_per_group = fit$n_train_per_group,
              training_bank = bank_id,
              training_design = if (REUSE_TRAINING_BANKS)
                "SMOKE reuse; non-inferential" else "independent per replicate",
              data_seed = task_seeds[["data"]],
              training_seed = if (REUSE_TRAINING_BANKS) {
                composition_task_seeds(
                  "size_power", "balanced", n_index, scenario_index, 1L
                )[["training"]]
              } else task_seeds[["training"]],
              test1_reference_seed = task_seeds[["test1_reference"]],
              test2_reference_seed =
                COMPOSITION_DEFAULT_REFERENCE_SEEDS[["test2_reference"]],
              test3_reference_seed = task_seeds[["test3_reference"]],
              residual_comparator_seed = task_seeds[["residual_comparator"]],
              scale_bandwidth = fit$scale_bandwidth,
              rho_truncation = fit$rho_truncation,
              angle_bandwidth = fit$angle_bandwidth,
              optimizer_max_stationarity = fit$optimizer_max_stationarity,
              optimizer_max_net_excess = fit$optimizer_max_net_excess,
              mv_min_raw_risk_gap = fit$mv_min_raw_risk_gap,
              scenario = sc,
              replicate = b,
              test = gl$test,
              reject = as.integer(gl$reject),
              p_value = gl$p_value,
              theory_scope = gl$theory_scope,
              residual_cvm_statistic = residual_cvm$statistic,
              residual_cvm_p_value = residual_cvm$p_value,
              residual_cvm_reject = as.integer(residual_cvm$reject),
              stringsAsFactors = FALSE
            )
            list(key = key, rows = new_rows)
          }
        )
        for (result in batch_results) {
          raw <- if (is.null(raw)) result$rows else rbind(raw, result$rows)
          completed <- c(completed, result$key)
          completed_since_checkpoint <- completed_since_checkpoint + 1L
        }
        if (completed_since_checkpoint >= SIZE_POWER_CHECKPOINT_INTERVAL) {
          write_size_power_checkpoint(signature, raw)
          completed_since_checkpoint <- 0L
        }
      }
    }
  }
  if (is.null(raw)) stop("No size/power replicates were generated or recovered.")
  write_size_power_checkpoint(signature, raw)
  expected_keys <- unlist(lapply(n_seq, function(npg) {
    unlist(lapply(scenarios, function(sc) {
      replicate_key(npg, sc, seq_len(Bmc))
    }), use.names = FALSE)
  }), use.names = FALSE)
  observed_keys <- replicate_key(raw$n_per_group, raw$scenario, raw$replicate)
  if (!setequal(unique(observed_keys), expected_keys) ||
      nrow(raw) != length(expected_keys) * length(expected_tests)) {
    stop("The recovered size/power run does not have the expected complete key set.")
  }
  raw <- raw[order(raw$n_per_group, match(raw$scenario, scenarios),
                   raw$replicate, match(raw$test, expected_tests)), , drop = FALSE]
  rownames(raw) <- NULL
  write.csv(raw, file.path(TABDIR, "size_power_raw.csv"), row.names = FALSE)
  residual_cvm_raw <- unique(raw[, c(
    "n_per_group", "n_eval_per_group", "n_train_per_group",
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
      n_train_per_group + scenario + test + benchmark_family +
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
  residual_interval <- dti_wilson_interval(
    residual_cvm_summary$success_count, residual_cvm_summary$replicate_count
  )
  residual_cvm_summary$ci_lower <- pmin(
    residual_interval[, "lower"], residual_cvm_summary$rejection_probability
  )
  residual_cvm_summary$ci_upper <- pmax(
    residual_interval[, "upper"], residual_cvm_summary$rejection_probability
  )
  residual_cvm_summary$truth_status <- dti_method_truth_status(
    residual_cvm_summary$test, residual_cvm_summary$scenario,
    x_design = "balanced"
  )
  write.csv(
    residual_cvm_summary,
    file.path(TABDIR, "residual_cvm_comparator_summary.csv"),
    row.names = FALSE
  )
  summar <- aggregate(reject ~ n_per_group + scenario + test, raw, mean)
  names(summar)[names(summar) == "reject"] <- "rejection_probability"
  summar$mc_se <- sqrt(summar$rejection_probability *
                         (1 - summar$rejection_probability) / Bmc)
  summar$replicate_count <- Bmc
  summar$success_count <- as.integer(round(summar$rejection_probability * Bmc))
  interval <- dti_wilson_interval(summar$success_count, summar$replicate_count)
  summar$ci_lower <- pmin(interval[, "lower"], summar$rejection_probability)
  summar$ci_upper <- pmax(interval[, "upper"], summar$rejection_probability)
  summar$truth_status <- dti_method_truth_status(
    summar$test, summar$scenario, x_design = "balanced"
  )
  summar$n_eval_per_group <- summar$n_per_group
  summar$n_train_per_group <- vapply(summar$n_eval_per_group,
                                     training_size_for_evaluation, numeric(1))
  summar$scale_bandwidth <- vapply(summar$n_train_per_group,
                                   scale_bandwidth, numeric(1))
  summar$rho_truncation <- summar$n_train_per_group^(-3 / 2)
  summar$angle_bandwidth <- vapply(summar$n_eval_per_group,
                                   analysis_bandwidth, numeric(1))
  summar$training_design <- if (REUSE_TRAINING_BANKS)
    "SMOKE only: one bank reused per setting; non-inferential" else
    "independent nuisance training for every evaluation replicate"
  summar$mc_se_scope <- if (REUSE_TRAINING_BANKS)
    "conditional on reused smoke bank; not a publication uncertainty estimate" else
    "unconditional over independent training/evaluation replicates"
  diag_summary <- aggregate(
    cbind(optimizer_max_stationarity, optimizer_max_net_excess) ~
      n_per_group + scenario + test, raw, max)
  summar <- merge(summar, diag_summary,
                  by = c("n_per_group", "scenario", "test"),
                  all.x = TRUE, sort = FALSE)
  gap_summary <- aggregate(mv_min_raw_risk_gap ~ n_per_group + scenario + test,
                           raw, min)
  summar <- merge(summar, gap_summary,
                  by = c("n_per_group", "scenario", "test"),
                  all.x = TRUE, sort = FALSE)
  write.csv(summar, file.path(TABDIR, "empirical_size_and_power.csv"),
            row.names = FALSE)

  plotdat <- summar
  plotdat$scenario <- factor(
    plotdat$scenario, levels = scenarios,
    labels = c("Exact conditional null", "Mean/risk alternative",
               "Residual-CDF alternative", "Directional alternative"))
  p <- ggplot(plotdat,
              aes(n_per_group, rejection_probability, colour = test)) +
    geom_hline(yintercept = 0.05, linetype = "dashed", colour = "grey45") +
    geom_line(linewidth = 0.95) +
    geom_point(size = 1.7) +
    geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper),
                  width = 0) +
    facet_wrap(~ scenario, nrow = 2) +
    scale_colour_manual(values = TEST_COLS, name = NULL) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(title = "Empirical size and power under feature-isolated compositional alternatives",
         subtitle = paste("Test 1 uses its plug-in Gaussian law and Test 2 uses its projected bridge law;",
                          "the spherical-cap spectral row is explicitly outside CAT(0) theory.",
                          SMOKE_REUSE_NOTE),
         x = "Evaluation sample size per group", y = "Rejection probability",
         colour = NULL) +
    theme_bw(base_size = 11)
  ggsave(file.path(FIGDIR, "figure3_empirical_size_power.png"),
         p, width = 8.5, height = 6.5, dpi = 300)
  summar
}

# Purpose:
#   Figure 4 and the two SPD-matched classification tables.
simulate_classification <- function(B = CFG$Bclassification,
                                    n_train = CFG$n_show,
                                    n_test = CFG$n_show) {
  if (SMOKE_SIM) B <- min(B, 3)
  scenarios <- c("mean_risk", "radial", "directional")
  tasks <- expand.grid(
    replicate = seq_len(B),
    scenario_index = seq_along(scenarios),
    KEEP.OUT.ATTRS = FALSE
  )
  message(
    "Compositional classification study: ", nrow(tasks),
    " independent tasks; workers=", SIMULATION_CORES
  )
  raw <- checkpointed_parallel_rows(
    "classification", tasks,
    list(B = B, n_train = n_train, n_test = n_test),
    function(task_index) {
    b <- tasks$replicate[task_index]
    scenario_index <- tasks$scenario_index[task_index]
    sc <- scenarios[scenario_index]
    task_seeds <- composition_task_seeds(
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
  write.csv(raw, file.path(TABDIR, "classification_error_raw.csv"),
            row.names = FALSE)
  grouping_formula <- error ~ scenario + classifier + n_train_per_group +
    n_test_per_group
  summar <- aggregate(grouping_formula, raw, mean)
  se <- aggregate(grouping_formula, raw,
                  function(z) if (length(z) > 1) sd(z) / sqrt(length(z)) else 0)
  summar$mc_se <- se$error
  summar$replicate_count <- B
  summar$diagnostic_scope <-
    "ancillary held-out feature classification; not an inferential test"
  write.csv(summar, file.path(TABDIR, "classification_error_summary.csv"),
            row.names = FALSE)

  plotdat <- summar
  plotdat$scenario <- factor(
    plotdat$scenario, levels = scenarios,
    labels = c("Mean/risk alternative", "Residual-CDF alternative",
               "Directional alternative"))
  p <- ggplot(plotdat, aes(classifier, error, fill = classifier)) +
    geom_col(width = 0.65) +
    geom_errorbar(aes(ymin = pmax(0, error - 1.96 * mc_se),
                      ymax = pmin(1, error + 1.96 * mc_se)), width = 0.15) +
    facet_wrap(~ scenario, nrow = 1) +
    scale_fill_manual(values = CLASSIFIER_COLS, name = NULL) +
    coord_cartesian(ylim = c(0, 0.55)) +
    labs(title = "Held-out group-label prediction error",
         subtitle = paste(
           "Ancillary feature classifiers, not Tests 1--3;",
           "the directional-prototype classifier is not the raw-cap statistic."
         ),
         x = "Classifier", y = "Misclassification error", fill = NULL) +
    theme_bw(base_size = 11) +
    theme(axis.text.x = element_text(angle = 25, hjust = 1))
  ggsave(file.path(FIGDIR, "figure4_classification_errors.png"),
         p, width = 8.5, height = 3.8, dpi = 300)
  summar
}

# Purpose:
#   Figure 5 and the SPD-matched imbalanced-X raw/summary tables.  Because the
#   finite global-Frechet basis is only a working model under unequal predictor
#   laws, this display is explicitly a stress test and not a null-size check.
simulate_confounding_check <- function(n_per_group = CFG$n_show,
                                       Bcal = CFG$Bcal,
                                       Bmc = CFG$Bmc) {
  # This is a working-model stress test, not a theorem-level size experiment.
  # With imbalanced predictor laws, a fixed finite global-Frechet basis need not
  # make the entire conditional squared-loss exactly affine in the basis.
  scenarios <- c("null", "mean_risk", "radial", "directional")
  tasks <- expand.grid(
    replicate = seq_len(Bmc),
    scenario_index = seq_along(scenarios),
    KEEP.OUT.ATTRS = FALSE
  )
  shared_banks <- if (REUSE_TRAINING_BANKS) {
    setNames(
      lapply(seq_along(scenarios), function(scenario_index) {
        sc <- scenarios[scenario_index]
        shared_seeds <- composition_task_seeds(
          "confounding", design = "imbalanced", n_index = 1L,
          scenario = scenario_index, replicate = 1L
        )
        set.seed(shared_seeds[["training"]])
        new_training_bank(n_per_group, sc, "imbalanced")
      }),
      scenarios
    )
  } else NULL
  message(
    "Compositional imbalanced-X study: ", nrow(tasks),
    " independent tasks; workers=", if (REUSE_TRAINING_BANKS) 1L else SIMULATION_CORES
  )
  raw <- checkpointed_parallel_rows(
    "confounding", tasks,
    list(n_per_group = n_per_group, Bcal = Bcal, Benergy = CFG$Benergy,
         Bmc = Bmc, Bbridge = CFG$Bbridge, Bspectral = CFG$Bspectral,
         reuse_training = REUSE_TRAINING_BANKS),
    function(task_index) {
    b <- tasks$replicate[task_index]
    scenario_index <- tasks$scenario_index[task_index]
    sc <- scenarios[scenario_index]
    task_seeds <- composition_task_seeds(
      "confounding", design = "imbalanced", n_index = 1L,
      scenario = scenario_index, replicate = b
    )
    set.seed(task_seeds[["data"]])
    dat <- simulate_compositional_data(
      n_per_group = n_per_group,
      scenario = sc,
      x_design = "imbalanced"
    )

    # The unadjusted marginal energy comparison obtains its p-value from
    # label permutations within this data set.  Under imbalanced X this
    # deliberately targets marginal, not conditional, equality.
    energy_p <- with_preserved_random_seed(
      task_seeds[["energy_reference"]],
      energy_permutation_pvalue(dat, B = CFG$Benergy)
    )
    result_rows <- list(data.frame(
        scenario = sc,
        test = "Unadjusted energy",
        replicate = b,
        reject = as.integer(energy_p <= CFG$alpha),
        p_value = energy_p,
        n_eval_per_group = n_per_group,
        n_train_per_group = training_size_for_evaluation(n_per_group),
        training_bank = 0L,
        training_design = if (REUSE_TRAINING_BANKS)
          "SMOKE reuse; non-inferential" else "independent per replicate",
        scale_bandwidth = scale_bandwidth(training_size_for_evaluation(n_per_group)),
        rho_truncation = training_size_for_evaluation(n_per_group)^(-3 / 2),
        angle_bandwidth = analysis_bandwidth(n_per_group),
        optimizer_max_stationarity = 0,
        optimizer_max_net_excess = 0,
        data_seed = task_seeds[["data"]],
        training_seed = task_seeds[["training"]],
        reference_seed = task_seeds[["energy_reference"]],
        stringsAsFactors = FALSE
      ))

    bank <- if (REUSE_TRAINING_BANKS) {
      shared_banks[[sc]]
    } else {
      set.seed(task_seeds[["training"]])
      new_training_bank(n_per_group, sc, "imbalanced", b)
    }
    bank_id <- if (REUSE_TRAINING_BANKS) 1L else b
    fit <- analyze_dataset(
      dat, bank, X_LEVELS, Bcal, reference_seeds = task_seeds
    )
    gl <- fit$global

    for (i in seq_len(nrow(gl))) {
      result_rows[[length(result_rows) + 1L]] <- data.frame(
          scenario = sc,
          test = gl$test[i],
          replicate = b,
          reject = as.integer(gl$reject[i]),
          p_value = gl$p_value[i],
          n_eval_per_group = n_per_group,
          n_train_per_group = fit$n_train_per_group,
          training_bank = bank_id,
          training_design = if (REUSE_TRAINING_BANKS)
            "SMOKE reuse; non-inferential" else "independent per replicate",
          scale_bandwidth = fit$scale_bandwidth,
          rho_truncation = fit$rho_truncation,
          angle_bandwidth = fit$angle_bandwidth,
          optimizer_max_stationarity = fit$optimizer_max_stationarity,
          optimizer_max_net_excess = fit$optimizer_max_net_excess,
          data_seed = task_seeds[["data"]],
          training_seed = if (REUSE_TRAINING_BANKS) {
            composition_task_seeds(
              "confounding", "imbalanced", 1L, scenario_index, 1L
            )[["training"]]
          } else task_seeds[["training"]],
          reference_seed = switch(
            gl$test[i],
            "mean/variance" = task_seeds[["test1_reference"]],
            "residual" =
              COMPOSITION_DEFAULT_REFERENCE_SEEDS[["test2_reference"]],
            "angle-based" = task_seeds[["test3_reference"]]
          ),
          stringsAsFactors = FALSE
        )
    }
    do.call(rbind, result_rows)
    },
    use_parallel = !REUSE_TRAINING_BANKS
  )
  rownames(raw) <- NULL
  write.csv(
    raw,
    file.path(TABDIR, "confounding_check_raw.csv"),
    row.names = FALSE
  )

  # Rejection probabilities.
  summar <- aggregate(reject ~ scenario + test, raw, mean)
  names(summar)[names(summar) == "reject"] <- "rejection_probability"

  # Monte Carlo standard errors.
  summar_se <- aggregate(
    reject ~ scenario + test,
    raw,
    function(z) {
      p_hat <- mean(z)
      sqrt(p_hat * (1 - p_hat) / length(z))
    }
  )
  names(summar_se)[names(summar_se) == "reject"] <- "mc_se"

  summar <- merge(
    summar,
    summar_se,
    by = c("scenario", "test"),
    all = TRUE,
    sort = FALSE
  )

  scenario_order <- c("null", "mean_risk", "radial", "directional")
  test_order <- c("Unadjusted energy", MV_TEST_LABEL, RESIDUAL_TEST_LABEL,
                  ANGLE_TEST_LABEL)
  summar$scenario <- factor(summar$scenario, levels = scenario_order)
  summar$test <- factor(summar$test, levels = test_order)
  summar <- summar[order(summar$scenario, summar$test), , drop = FALSE]
  summar$scenario <- as.character(summar$scenario)
  summar$test <- as.character(summar$test)
  summar$n_eval_per_group <- n_per_group
  summar$n_train_per_group <- training_size_for_evaluation(n_per_group)
  summar$replicate_count <- Bmc
  summar$success_count <- as.integer(round(
    summar$rejection_probability * summar$replicate_count
  ))
  interval <- dti_wilson_interval(summar$success_count, summar$replicate_count)
  summar$ci_lower <- pmin(interval[, "lower"], summar$rejection_probability)
  summar$ci_upper <- pmax(interval[, "upper"], summar$rejection_probability)
  summar$truth_status <- dti_method_truth_status(
    summar$test, summar$scenario, x_design = "imbalanced"
  )
  summar$training_design <- if (REUSE_TRAINING_BANKS)
    "SMOKE only: one bank reused per setting; non-inferential" else
    "independent nuisance training for every evaluation replicate"
  summar$mc_se_scope <- if (REUSE_TRAINING_BANKS)
    "conditional on reused smoke bank; non-inferential" else
    "unconditional over independent training/evaluation replicates"
  summar$interpretation <- "working-model stress test; not theorem-level size validation"
  rownames(summar) <- NULL

  write.csv(
    summar,
    file.path(TABDIR, "confounding_check_summary.csv"),
    row.names = FALSE
  )

  # Four-panel figure matching the four rows of the manuscript table.
  plotdat <- summar
  plotdat$scenario_label <- factor(
    plotdat$scenario,
    levels = scenario_order,
    labels = c(
      "Conditional-null DGM, imbalanced X",
      "Mean/risk alternative, imbalanced X",
      "Radial-residual alternative, imbalanced X",
      "Directional alternative, imbalanced X"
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
    geom_hline(
      yintercept = CFG$alpha,
      linetype = "dashed",
      colour = "grey45"
    ) +
    facet_wrap(~ scenario_label, nrow = 2) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(
      title = "Imbalanced-covariate working-model stress test",
      subtitle = paste(
        "Not a theorem-level size check: the fixed global-Frechet basis can be",
        "misspecified. Energy is marginal; supervised rows adjust for X.",
        SMOKE_REUSE_NOTE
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

# Purpose:
#   Pointwise evidence and null-overlay summary tables with the same columns as
#   the SPD output.
make_pointwise_evidence_tables <- function(n_per_group = CFG$n_show,
                                           Bcal = CFG$Bcal) {
  scenarios <- c("mean_risk", "radial", "directional")
  rows <- overlay_rows <- list(); idx <- oidx <- 1L
  for (scenario_index in seq_along(scenarios)) {
    sc <- scenarios[scenario_index]
    task_seeds <- composition_task_seeds(
      "pointwise", design = "balanced", n_index = 1L,
      scenario = scenario_index, replicate = 1L
    )
    set.seed(task_seeds[["training"]])
    bank <- build_training_bank(n_per_group, sc, "balanced")
    set.seed(task_seeds[["data"]])
    dat <- simulate_compositional_data(n_per_group, sc)
    fit <- analyze_dataset(
      dat, bank, X_LEVELS, Bcal, reference_seeds = task_seeds
    )
    ev <- fit$pointwise
    ev$scenario <- sc
    ev$n_eval_per_group <- n_per_group
    ev$n_train_per_group <- fit$n_train_per_group
    ev$scale_bandwidth <- fit$scale_bandwidth
    ev$rho_truncation <- fit$rho_truncation
    ev$angle_bandwidth <- fit$angle_bandwidth
    ev$optimizer_max_stationarity <- fit$optimizer_max_stationarity
    ev$optimizer_max_net_excess <- fit$optimizer_max_net_excess
    ev$mv_min_raw_risk_gap <- fit$mv_min_raw_risk_gap
    rows[[idx]] <- ev
    idx <- idx + 1L

    overlay_rows[[oidx]] <- data.frame(
      scenario = sc, x = ev$x, test = ev$test,
      observed = ev$stat, critical_0.95 = ev$critical_0.95,
      null_mean = ev$reference_mean,
      null_sd = ev$reference_sd,
      n_eval_per_group = n_per_group,
      n_train_per_group = fit$n_train_per_group,
      stringsAsFactors = FALSE)
    oidx <- oidx + 1L
  }
  out <- do.call(rbind, rows)
  out <- out[, c("scenario", "x", "test", "stat", "critical_0.95",
                 "p_value", "reject", "reference_mean", "reference_sd",
                 "critical_value_method",
                 "theory_scope", "n_eval_per_group", "n_train_per_group",
                 "scale_bandwidth", "rho_truncation", "angle_bandwidth",
                 "optimizer_max_stationarity", "optimizer_max_net_excess",
                 "mv_min_raw_risk_gap")]
  write.csv(out, file.path(TABDIR, "pointwise_rejection_evidence.csv"),
            row.names = FALSE)

  overlay <- do.call(rbind, overlay_rows)
  write.csv(overlay, file.path(TABDIR, "null_overlay_summary.csv"),
            row.names = FALSE)
  out
}

# -----------------------------------------------------------------------------
# Paste-ready LaTeX tables
# -----------------------------------------------------------------------------

# Purpose:
#   Construct LaTeX commands without fragile backslash escaping.  intToUtf8(92)
#   is a single backslash; concatenating two copies gives a LaTeX row terminator.
latex_backslash <- function() intToUtf8(92)

latex_estimate_se <- function(estimate, se, digits = 3L) {
  bs <- latex_backslash()
  paste0(
    sprintf(paste0("%.", digits, "f"), estimate),
    bs, ",(",
    sprintf(paste0("%.", digits, "f"), se),
    ")"
  )
}

latex_probability <- function(probability, digits = 3L) {
  sprintf(paste0("%.", digits, "f"), probability)
}

extract_one_row <- function(data, scenario_name, test_name) {
  z <- data[
    data$scenario == scenario_name & data$test == test_name,
    ,
    drop = FALSE
  ]
  if (nrow(z) != 1L) {
    stop(
      "Expected exactly one row for scenario='", scenario_name,
      "' and test='", test_name, "'; found ", nrow(z), "."
    )
  }
  z
}

# Purpose:
#   Table 1.  Report only the inferential operating characteristics.  The
#   ancillary classification experiment is written to a separate table below.
write_compositional_operating_table <- function(
    size_power_file = file.path(TABDIR, "empirical_size_and_power.csv"),
    n0 = NULL,
    digits = 3L,
    output_file = file.path(TABDIR, "compositional_operating_characteristics_table.tex")) {

  if (!file.exists(size_power_file)) {
    stop("Missing file: ", size_power_file)
  }

  size_power <- read.csv(size_power_file, stringsAsFactors = FALSE,
                         check.names = FALSE)

  required_sp <- c("n_per_group", "scenario", "test",
                   "rejection_probability", "mc_se", "truth_status",
                   "ci_lower", "ci_upper")
  if (length(setdiff(required_sp, names(size_power))) > 0L) {
    stop("empirical_size_and_power.csv has an incompatible schema.")
  }

  if (is.null(n0)) n0 <- max(size_power$n_per_group)
  sp0 <- size_power[size_power$n_per_group == n0, , drop = FALSE]
  if (nrow(sp0) == 0L) stop("No size/power rows found for n_per_group = ", n0)
  N0 <- if ("n_train_per_group" %in% names(sp0))
    unique(sp0$n_train_per_group)[1] else training_size_for_evaluation(n0)
  bs <- latex_backslash()

  get_rejection <- function(sc, tt) {
    z <- extract_one_row(sp0, sc, tt)
    sprintf(paste0("%s: %.", digits, "f [%.", digits, "f, %.", digits,
                   "f]", bs, ",(%.", digits, "f)"),
            z$truth_status[1L], z$rejection_probability[1L], z$ci_lower[1L],
            z$ci_upper[1L], z$mc_se[1L])
  }

  tab <- data.frame(
    scenario = c(
      "Exact conditional null",
      "Mean--risk alternative",
      "Radial-residual alternative",
      "Directional alternative"
    ),
    mv_rej = c(
      get_rejection("null", "mean/variance"),
      get_rejection("mean_risk", "mean/variance"),
      get_rejection("radial", "mean/variance"),
      get_rejection("directional", "mean/variance")
    ),
    res_rej = c(
      get_rejection("null", "residual"),
      get_rejection("mean_risk", "residual"),
      get_rejection("radial", "residual"),
      get_rejection("directional", "residual")
    ),
    angle_rej = c(
      get_rejection("null", ANGLE_TEST_LABEL),
      get_rejection("mean_risk", ANGLE_TEST_LABEL),
      get_rejection("radial", ANGLE_TEST_LABEL),
      get_rejection("directional", ANGLE_TEST_LABEL)
    ),
    stringsAsFactors = FALSE
  )

  row_end <- paste0(bs, bs)
  rows <- vapply(seq_len(nrow(tab)), function(i) {
    paste0(
      paste(
        tab$scenario[i], tab$mv_rej[i], tab$res_rej[i], tab$angle_rej[i],
        sep = " & "
      ),
      " ", row_end
    )
  }, character(1L))

  latex <- c(
    paste0(bs, "begin{table}[t]"),
    paste0(bs, "centering"),
    paste0(
      bs, "caption{Empirical rejection rates for compositional responses at ",
      "the principal evaluation size $n_{", bs, "mathrm{eval}}=", n0,
      "$ per group; Test~2 uses an independent nuisance-training size ",
      "$N_{", bs, "mathrm{train}}=", N0, "$ per group. Each procedure uses ",
      "the reference distribution described in the manuscript. Rejection ",
      "rates [95", bs, "% Wilson intervals] (MCSE), prefixed by each method's ",
      "truth status. Null-status entries are null rejection rates and ",
      "alternative-status entries are alternative rejection rates; mixed-method ",
      "rows are not all called power. The finite angle-based rejection column is a positive-",
      "curvature robustness experiment outside the CAT(0) theorem.",
      if (REUSE_TRAINING_BANKS) paste0(" ", SMOKE_REUSE_NOTE) else "",
      "}"
    ),
    paste0(bs, "label{tab:comp-operating}"),
    paste0(bs, "small"),
    paste0(bs, "resizebox{", bs, "linewidth}{!}{%"),
    paste0(bs, "begin{tabular}{lccc}"),
    paste0(bs, "toprule"),
    paste0(
      paste(
        "Scenario", "Test~1 (target--risk)",
        "Test~2 (residual distribution)",
        "Test~3 (angle-based)", sep = " & "
      ),
      " ", row_end
    ),
    paste0(bs, "midrule"),
    rows,
    paste0(bs, "bottomrule"),
    paste0(bs, "end{tabular}%"),
    "}",
    paste0(bs, "end{table}")
  )

  writeLines(latex, output_file, useBytes = TRUE)
  message("Operating-characteristics LaTeX table written to: ", output_file)
  invisible(latex)
}

write_compositional_classification_table <- function(
    classification_file = file.path(TABDIR, "classification_error_summary.csv"),
    digits = 3L,
    output_file = file.path(TABDIR, "compositional_classification_diagnostic_table.tex")) {
  if (!file.exists(classification_file)) stop("Missing file: ", classification_file)
  classification <- read.csv(classification_file, stringsAsFactors = FALSE,
                             check.names = FALSE)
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
      classification$scenario == sc &
        classification$classifier == classifier, , drop = FALSE
    ]
    if (nrow(z) != 1L) {
      stop("Expected one classification row for scenario='", sc,
           "' and classifier='", classifier, "'.")
    }
    latex_estimate_se(z$error[1L], z$mc_se[1L], digits)
  }
  scenarios <- c("mean_risk", "radial", "directional")
  labels <- c("Mean--risk alternative", "Radial-residual alternative",
              "Directional alternative")
  bs <- latex_backslash()
  row_end <- paste0(bs, bs)
  rows <- vapply(seq_along(scenarios), function(i) {
    paste0(
      labels[i], " & ",
      get_error(scenarios[i], CLASSIFIER_LABELS[["target_risk"]]), " & ",
      get_error(scenarios[i], CLASSIFIER_LABELS[["residual_law"]]), " & ",
      get_error(scenarios[i], CLASSIFIER_LABELS[["directional"]]), " ",
      row_end
    )
  }, character(1L))
  latex <- c(
    paste0(bs, "begin{table}[t]"), paste0(bs, "centering"),
    paste0(
      bs, "caption{Ancillary held-out feature-classification errors for ",
      "compositional responses, using ", n_train, " training and ", n_test,
      " test observations per group over ", B, " Monte Carlo replicates. ",
      "Entries are errors with Monte Carlo standard errors in parentheses. ",
      "These classifiers are not Tests~1--3; in particular, the directional-",
      "prototype classifier is not the raw spherical-cap statistic.}"
    ),
    paste0(bs, "label{tab:comp-classification-diagnostic}"),
    paste0(bs, "small"),
    paste0(bs, "resizebox{", bs, "linewidth}{!}{%"),
    paste0(bs, "begin{tabular}{lccc}"), paste0(bs, "toprule"),
    paste0(
      paste("Scenario", "Target--risk features", "Residual-law features",
            "Directional-prototype features", sep = " & "), " ", row_end
    ),
    paste0(bs, "midrule"), rows, paste0(bs, "bottomrule"),
    paste0(bs, "end{tabular}%"), "}", paste0(bs, "end{table}")
  )
  writeLines(latex, output_file, useBytes = TRUE)
  message("Classification diagnostic LaTeX table written to: ", output_file)
  invisible(latex)
}

# Purpose:
#   Table 2.  Read the completed four-scenario confounding summary and write a
#   complete LaTeX table fragment containing all 16 entries.
write_compositional_confounding_table <- function(
    confounding_file = file.path(TABDIR, "confounding_check_summary.csv"),
    digits = 3L,
    output_file = file.path(TABDIR, "compositional_covariate_confounding_table.tex")) {

  if (!file.exists(confounding_file)) {
    stop("Missing file: ", confounding_file)
  }
  conf <- read.csv(confounding_file, stringsAsFactors = FALSE,
                   check.names = FALSE)
  required <- c("scenario", "test", "rejection_probability", "mc_se",
                "replicate_count")
  if (length(setdiff(required, names(conf))) > 0L) {
    stop("confounding_check_summary.csv has an incompatible schema.")
  }
  n_eval0 <- if ("n_eval_per_group" %in% names(conf))
    unique(conf$n_eval_per_group)[1] else CFG$n_show
  n_train0 <- if ("n_train_per_group" %in% names(conf))
    unique(conf$n_train_per_group)[1] else training_size_for_evaluation(n_eval0)
  B0 <- unique(conf$replicate_count)
  if (length(B0) != 1L) {
    stop("Confounding summary must have one Monte Carlo replicate count.")
  }

  scenarios <- c("null", "mean_risk", "radial", "directional")
  tests <- c("Unadjusted energy", MV_TEST_LABEL, RESIDUAL_TEST_LABEL,
             ANGLE_TEST_LABEL)
  expected <- expand.grid(scenario = scenarios, test = tests,
                          stringsAsFactors = FALSE)
  counts <- aggregate(rejection_probability ~ scenario + test, conf, length)
  names(counts)[3] <- "n_rows"
  checked <- merge(expected, counts, by = c("scenario", "test"),
                   all.x = TRUE, sort = FALSE)
  checked$n_rows[is.na(checked$n_rows)] <- 0L
  bad <- checked[checked$n_rows != 1L, , drop = FALSE]
  if (nrow(bad) > 0L) {
    stop(
      "The confounding summary does not contain exactly one row for every ",
      "required scenario-method combination. Rerun simulate_confounding_check()."
    )
  }

  get_prob <- function(sc, tt) {
    z <- extract_one_row(conf, sc, tt)
    latex_estimate_se(z$rejection_probability[1], z$mc_se[1], digits)
  }

  tab <- data.frame(
    scenario = c(
      "Conditional null",
      "Mean--risk alternative",
      "Radial-residual alternative",
      "Directional alternative"
    ),
    energy = c(
      get_prob("null", "Unadjusted energy"),
      get_prob("mean_risk", "Unadjusted energy"),
      get_prob("radial", "Unadjusted energy"),
      get_prob("directional", "Unadjusted energy")
    ),
    mv = c(
      get_prob("null", "mean/variance"),
      get_prob("mean_risk", "mean/variance"),
      get_prob("radial", "mean/variance"),
      get_prob("directional", "mean/variance")
    ),
    residual = c(
      get_prob("null", "residual"),
      get_prob("mean_risk", "residual"),
      get_prob("radial", "residual"),
      get_prob("directional", "residual")
    ),
    angle = c(
      get_prob("null", ANGLE_TEST_LABEL),
      get_prob("mean_risk", ANGLE_TEST_LABEL),
      get_prob("radial", ANGLE_TEST_LABEL),
      get_prob("directional", ANGLE_TEST_LABEL)
    ),
    stringsAsFactors = FALSE
  )

  bs <- latex_backslash()
  row_end <- paste0(bs, bs)
  rows <- vapply(seq_len(nrow(tab)), function(i) {
    paste0(
      paste(tab$scenario[i], tab$energy[i], tab$mv[i], tab$residual[i],
            tab$angle[i], sep = " & "),
      " ", row_end
    )
  }, character(1L))

  latex <- c(
    paste0(bs, "begin{table}[t]"),
    paste0(bs, "centering"),
    paste0(
      bs, "caption{Covariate-confounding diagnostic for compositional ",
      "responses under $X", bs, "mid G=1", bs, "sim", bs,
      "{0.10}", bs, "operatorname{Unif}(0,1)+0.90", bs,
      "operatorname{Beta}(2,5)$; group 2 reverses the beta parameters. Entries are empirical rejection ",
      "probabilities at $n_{", bs, "mathrm{eval}}=", n_eval0,
      "$ and $N_{", bs, "mathrm{train}}=", n_train0,
      "$ per group over $B=", B0, "$ replicates; Monte Carlo standard ",
      "errors are in parentheses. The unadjusted energy test compares marginal object ",
      "laws; the supervised procedures target covariate-adjusted features. ",
      "Because the fixed global Fr", bs, "'echet basis can be misspecified ",
      "under unequal predictor laws, this is a working-model stress test and ",
      "not a theorem-level size validation.",
      if (REUSE_TRAINING_BANKS) paste0(" ", SMOKE_REUSE_NOTE) else "",
      "}"
    ),
    paste0(bs, "label{tab:comp-confounding}"),
    paste0(bs, "small"),
    paste0(bs, "resizebox{0.96", bs, "linewidth}{!}{%"),
    paste0(bs, "begin{tabular}{lcccc}"),
    paste0(bs, "toprule"),
    paste0(
      paste("Scenario", "Unadjusted energy", "Test~1 (target--risk)",
            "Test~2 (residual distribution)",
            "Test~3 (spherical caps)", sep = " & "),
      " ", row_end
    ),
    paste0(bs, "midrule"),
    rows,
    paste0(bs, "bottomrule"),
    paste0(bs, "end{tabular}%"),
    "}",
    paste0(bs, "end{table}")
  )

  writeLines(latex, output_file, useBytes = TRUE)
  message("Covariate-confounding LaTeX table written to: ", output_file)
  invisible(latex)
}

# -----------------------------------------------------------------------------
# Main driver
# -----------------------------------------------------------------------------

message("Generating compositional-sphere outputs aligned with the SPD script...")
RUN_STARTED <- file.path(OUTDIR, "RUN_STARTED")
writeLines(
  c("status=running", paste0("run_mode=", RUN_MODE),
    paste0("workers=", SIMULATION_CORES), paste0("started=", Sys.time())),
  RUN_STARTED, useBytes = TRUE
)
message("Effective workers: ", SIMULATION_CORES,
        "; checkpoints: ", CHECKPOINT_DIRECTORY,
        "; nuisance-grid exponent: 0.40")
flush.console()

validity_seeds <- composition_task_seeds(
  "validity", design = "balanced", n_index = 1L,
  scenario = 4L, replicate = 1L
)
set.seed(validity_seeds[["data"]])
validity <- compositional_validity_table(
  simulate_compositional_data(30, "directional"), n_check = 60)
write.csv(validity, file.path(TABDIR, "compositional_validity_check.csv"),
          row.names = FALSE)
write.csv(
  GFR_FEATURE_COVARIANCE_AUDIT,
  file.path(TABDIR, "global_frechet_feature_covariance_check.csv"),
  row.names = FALSE
)

plot_mean_risk_simplex()
radial_plot_seeds <- composition_task_seeds(
  "validity", design = "balanced", n_index = 1L,
  scenario = 3L, replicate = 2L
)
set.seed(radial_plot_seeds[["data"]])
plot_radial_residual_cdfs(
  simulate_compositional_data(CFG$n_show, "radial")
)
direction_plot_seeds <- composition_task_seeds(
  "validity", design = "balanced", n_index = 1L,
  scenario = 4L, replicate = 2L
)
set.seed(direction_plot_seeds[["data"]])
plot_direction_clouds(
  simulate_compositional_data(CFG$n_show, "directional")
)

message("Precomputing the shared projected Brownian-bridge reference...")
invisible(residual_limit_critical_values(
  0, 0, c(CFG$n_show, CFG$n_show), alpha = CFG$alpha,
  number_of_draws = CFG$Bbridge, grid_size = CFG$bridge_grid,
  seed = COMPOSITION_DEFAULT_REFERENCE_SEEDS[["test2_reference"]]
))

pointwise <- make_pointwise_evidence_tables()
profiles <- make_evidence_profiles()

size_power <- simulate_size_power()
class_err <- simulate_classification()
confound <- simulate_confounding_check()

# Paste-ready manuscript tables.
write_compositional_operating_table()
write_compositional_classification_table()
write_compositional_confounding_table()

message("Done. Figures written to: ", FIGDIR)
message("Tables written to: ", TABDIR)

################################################################################
# End of file
################################################################################

# -----------------------------------------------------------------------------
# Reproducibility record
# -----------------------------------------------------------------------------

write_run_manifest <- function() {
  manifest <- data.frame(
    field = c("script", "script_md5", "limiting_law_helper_md5",
              "comparison_helper_md5", "simulation_design_helper_md5",
              "R_version", "RNG_kind",
              "seed", "test1_reference_seed_rule",
              "test2_reference_seed", "test3_reference_seed",
              "pointwise_seed_rule", "profiles_seed_rule",
              "size_power_seed_rule", "classification_seed_rule",
              "confounding_seed_rule",
              "run_mode", "simulation_workers", "n_show_eval_per_group",
              "slurm_job_id", "slurm_cpu_source", "slurm_allocated_cpus",
              "B_test1_gaussian_reference_per_dataset",
              "B_test2_bridge_reference", "brownian_bridge_grid_intervals",
              "B_test3_spectral_reference",
              "B_energy_permutation_reference",
              "B_residual_comparator_permutations",
              "B_evaluation", "B_profile",
              "sample_size_grid_eval_per_group", "training_size_rule",
              "required_test2_rate",
              "training_bank_design", "alpha", "evaluation_points",
              "angle_kernel", "angle_bandwidth_rule", "scale_kernel",
              "scale_bandwidth_rule", "rho_truncation_rule",
              "nuisance_curve_grid_rule", "radial_law_regularization",
              "global_frechet_predictor_basis",
              "global_frechet_feature_covariance_rank",
              "global_frechet_feature_covariance_min_eigenvalue",
              "global_frechet_optimizer",
              "moore_penrose_relative_tolerance",
              "residual_definition", "angle_feature", "theory_scope",
              "classification_replicates", "classification_n_train_per_group",
              "classification_n_test_per_group", "classification_status",
              "size_power_checkpoint", "size_power_checkpoint_interval",
              "size_power_checkpoint_reset_flag",
              "size_power_replicate_seed_rule",
              "output_directory", "completion_sentinel"),
    value = c(
      SCRIPT_NAME, SCRIPT_CHECKSUM, LIMIT_HELPER_CHECKSUM,
      COMPARISON_HELPER_CHECKSUM, SIMULATION_HELPER_CHECKSUM,
      R_VERSION_STRING, RNG_KIND_SIGNATURE,
      paste("injective dti_simulation_seed registry with geometry=composition;",
            "coordinates are stage, design, sample-size index, scenario,",
            "replicate, and within-task stream"),
      "within-task stream 2; caller RNG state restored after Gaussian draws",
      paste0(
        "fixed projected Brownian-bridge reference seed ",
        COMPOSITION_DEFAULT_REFERENCE_SEEDS[["test2_reference"]],
        "; precomputed once and shared by all equal-proportion data sets"
      ),
      "within-task stream 4; fixed spectral numerical law",
      "stage=pointwise, streams 0:4",
      "stage=profile, streams 0:4",
      "stage=size_power, streams 0:5",
      "stage=classification, stream 0",
      "stage=confounding, design=imbalanced, streams 0:6",
      RUN_MODE,
      as.character(SIMULATION_CORES),
      as.character(CFG$n_show),
      Sys.getenv("SLURM_JOB_ID", ""),
      if (length(SLURM_CPU_INDEX)) SLURM_CPU_VARIABLES[SLURM_CPU_INDEX] else "",
      if (is.na(SLURM_ALLOCATED_CORES)) "" else as.character(SLURM_ALLOCATED_CORES),
      as.character(CFG$Bcal),
      as.character(CFG$Bbridge),
      as.character(CFG$bridge_grid),
      as.character(CFG$Bspectral),
      as.character(CFG$Benergy),
      as.character(COMPETITOR_PERMUTATIONS),
      as.character(CFG$Bmc),
      as.character(CFG$Bprofile),
      paste(CFG$n_seq, collapse = ","),
      if (SMOKE_SIM) "max(60, ceiling(n_eval^1.20)); runtime check only" else
        "ceiling(n_eval^1.60)",
      paste("sqrt(n_eval)*[{log(N)/N}^(1/2) + b_N^s +",
            "{log(N)/(N*b_N^p)}^(1/2) + J_N^(-1)] -> 0; p=1, s=2"),
      if (REUSE_TRAINING_BANKS)
        "SMOKE only: one bank reused per setting; all summaries non-inferential" else
        "one independent nuisance-training sample per evaluation replicate",
      as.character(CFG$alpha),
      paste(X_LEVELS, collapse = ","),
      "Epanechnikov, compact support",
      "h_n = 0.80*n_eval^(-2/5), p=1, beta=1",
      "Epanechnikov local linear smoother of squared distances only",
      "b_N = (log(N_train)/N_train)^(1/5), p=1, s=2",
      "kappa_N = N_train^(-3/2), deterministic and vanishing",
      paste("J_N=max(31, ceiling(N_train^0.40)); nearest-grid target evaluation;",
            "the population target is Lipschitz (smoke override J=17)"),
      "bounded uniform-mixture radii, normalized to E(R^2)=1; continuous bounded residual densities",
      "sin(2*pi*x), cos(2*pi*x), sin(2*pi*x)^2, sin(2*pi*x)^4",
      as.character(GFR_FEATURE_COVARIANCE_AUDIT$numerical_rank),
      format(GFR_FEATURE_COVARIANCE_AUDIT$smallest_eigenvalue,
             scientific = TRUE, digits = 16L),
      paste("numerical intrinsic signed-Karcher approximation from a fixed audit net;",
            "stationarity and objective dominance over that net are reported;",
            "not claimed to be an exact global optimizer"),
      as.character(MOORE_PENROSE_RELATIVE_TOLERANCE),
      "epsilon = squared_spherical_distance / rho_hat(X) (no centering)",
      paste(length(CAP_LIBRARY),
            "fixed raw-response spherical Alexandrov caps; no fitted residual directions"),
      paste("Test 1 uses a plug-in multivariate-Gaussian influence-function law;",
            "Test 2 uses the explicit",
            "projected Brownian-bridge law; the spherical-cap illustration uses",
            "a plug-in spectral weighted-chi-square law and is explicitly",
            "outside the theorem because the positive-orthant sphere is not CAT(0);",
            "the finite cap library carries no omnibus-consistency claim;",
            "no response Hilbert embedding or response chart is used by a test"),
      as.character(unique(class_err$replicate_count)[1L]),
      as.character(unique(class_err$n_train_per_group)[1L]),
      as.character(unique(class_err$n_test_per_group)[1L]),
      "ancillary held-out feature classification; not an inferential test",
      SIZE_POWER_CHECKPOINT_FILE,
      as.character(SIZE_POWER_CHECKPOINT_INTERVAL),
      "RESET_SIM_CHECKPOINT=1 discards an incompatible or unwanted checkpoint",
      paste("dti_simulation_seed(geometry='composition', stage='size_power',",
            "design='balanced', n_index, scenario, replicate, stream)"),
      OUTDIR, COMPLETION_SENTINEL
    ),
    stringsAsFactors = FALSE
  )
  write.csv(manifest, file.path(OUTDIR, "run_manifest.csv"), row.names = FALSE)
  invisible(manifest)
}

saveRDS(
  list(configuration = CFG, x_levels = X_LEVELS,
       critical_value_methods = c(
         Test1 = "plug-in multivariate-Gaussian influence-function law",
         Test2 = "projected Brownian-bridge limiting law",
         Test3_spherical_robustness =
           "plug-in spectral weighted-chi-square limiting law; outside CAT(0) theorem"
       ),
       limiting_law_source = normalizePath(limit_value_file, mustWork = TRUE),
       angle_bandwidth_rule = "0.80*n_eval^(-2/5)",
       scale_bandwidth_rule = "(log(N_train)/N_train)^(1/5)",
       rho_truncation_rule = "N_train^(-3/2)",
       training_size_rule = if (SMOKE_SIM) "runtime override" else "ceiling(n_eval^1.60)",
       training_bank_design = if (REUSE_TRAINING_BANKS)
         "SMOKE reuse; non-inferential" else "independent per evaluation replicate",
       signed_optimizer_audit_net = SIGNED_OPTIMIZER_AUDIT_NET,
       global_frechet_feature_covariance_audit = GFR_FEATURE_COVARIANCE_AUDIT,
       cap_library = CAP_LIBRARY,
       pointwise = if (exists("pointwise")) pointwise else NULL,
       profiles = if (exists("profiles")) profiles else NULL,
       size_power = if (exists("size_power")) size_power else NULL,
       classification = if (exists("class_err")) class_err else NULL,
       confounding = if (exists("confound")) confound else NULL),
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
    paste0("RNG_kind=", RNG_KIND_SIGNATURE)),
  COMPLETION_SENTINEL,
  useBytes = TRUE
)
if (file.exists(RUN_STARTED)) unlink(RUN_STARTED)
