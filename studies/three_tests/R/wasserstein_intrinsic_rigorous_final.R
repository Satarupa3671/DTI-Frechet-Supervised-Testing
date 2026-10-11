###############################################################################

# Simulation mode is controlled by the calling environment.  DTI_SIM_MODE may
# be "full", "fast", "smoke", or "default".  For backward compatibility,
# the three legacy flags are honored when DTI_SIM_MODE is absent.  If neither
# interface is supplied, the publication-scale full run remains the default.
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
# Theorem-aligned Wasserstein simulations for supervised homogeneity testing
#
# This revision retains the original Wasserstein W_2(R) positive-control data
# generators and output organization.  It never estimates a reference law by
# simulating data from the data-generating mechanism.
#
# Reported procedures:
#   1. Global Fréchet mean--risk statistic with the influence-function
#      plug-in multivariate-Gaussian critical values used by the Test 1 theorem.
#   2. Marginal standardized radial-residual EDF test.  The Fréchet regression
#      and radial-scale nuisances are fitted on an independent training sample;
#      residuals are evaluated on a separate sample and equal d^2/rho (no -1).
#      KS, CvM and their sum are compared with the projected Brownian-bridge
#      limiting law proved for Test 2.
#   3. Conditional raw-response Alexandrov-cap statistic on a fixed x grid.
#      Anchors, probes and thresholds are deterministic.  Every response-space
#      operation in the statistic uses Wasserstein distances only.  Critical
#      values are obtained from the plug-in spectral weighted-chi-square law.
#
# Asymptotic training/evaluation design for Test 2:
#   m = evaluation observations per group,
#   N = ceiling(m^1.6) independent training observations per group,
#   b_N = {log(N)/N}^{1/5} (p=1, s=2).
# The population margin and entropy conditions give the global-regression rate
# {log(N)/N}^{1/2}; consequently
# sqrt(m)[{log(N)/N}^{1/2}+b_N^2+{log(N)/(N b_N)}^{1/2}] -> 0.
# SMOKE_SIM deliberately uses a cheaper N and is only a software check.
#
# None of Tests 1--3 reweights or resamples observations.  The unadjusted energy
# procedure in the ancillary confounding experiment uses an ordinary label
# permutation.
###############################################################################

options(stringsAsFactors = FALSE)

resolve_current_script_directory <- function() {
  file_argument <- grep("^--file=", commandArgs(trailingOnly = FALSE),
                        value = TRUE)
  if (length(file_argument)) {
    return(dirname(normalizePath(sub("^--file=", "", file_argument[1L]),
                                  mustWork = TRUE)))
  }
  source_paths <- vapply(sys.frames(), function(frame) {
    if (is.null(frame$ofile)) NA_character_ else as.character(frame$ofile)[1L]
  }, character(1L))
  source_paths <- source_paths[!is.na(source_paths) & nzchar(source_paths)]
  if (length(source_paths)) {
    return(dirname(normalizePath(source_paths[length(source_paths)],
                                  mustWork = TRUE)))
  }
  normalizePath(getwd(), mustWork = TRUE)
}

SCRIPT_DIRECTORY <- resolve_current_script_directory()
LIMIT_REFERENCE_CANDIDATES <- unique(c(
  file.path(SCRIPT_DIRECTORY, "intrinsic_limit_critical_values.R"),
  file.path(getwd(), "outputs", "intrinsic_limit_critical_values.R"),
  file.path(getwd(), "intrinsic_limit_critical_values.R")
))
LIMIT_REFERENCE_FILE <- LIMIT_REFERENCE_CANDIDATES[
  file.exists(LIMIT_REFERENCE_CANDIDATES)
][1L]
if (is.na(LIMIT_REFERENCE_FILE)) {
  stop("Cannot locate intrinsic_limit_critical_values.R. Searched: ",
       paste(LIMIT_REFERENCE_CANDIDATES, collapse = ", "))
}
source(LIMIT_REFERENCE_FILE, local = globalenv())

COMPARISON_HELPER_FILE <- file.path(
  SCRIPT_DIRECTORY, "literature_comparators.R"
)
if (!file.exists(COMPARISON_HELPER_FILE)) {
  stop("Cannot locate literature_comparators.R beside the simulation script.")
}
source(COMPARISON_HELPER_FILE, local = globalenv())

SIMULATION_DESIGN_HELPER_FILE <- file.path(
  SCRIPT_DIRECTORY, "simulation_design_helpers.R"
)
if (!file.exists(SIMULATION_DESIGN_HELPER_FILE)) {
  stop("Cannot locate simulation_design_helpers.R beside the simulation script.")
}
source(SIMULATION_DESIGN_HELPER_FILE, local = globalenv())

if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("Package 'ggplot2' is required. Install it with install.packages('ggplot2').")
}
suppressPackageStartupMessages(library(ggplot2))

# All figures deliberately omit plot titles and subtitles.  This local wrapper
# preserves axis and legend labels while discarding title arguments supplied by
# the plotting functions below.
labs <- function(..., title = NULL, subtitle = NULL) {
  ggplot2::labs(...)
}

RNGkind("L'Ecuyer-CMRG", normal.kind = "Inversion", sample.kind = "Rejection")
set.seed(dti_simulation_seed("wasserstein", "validity"))

SCRIPT_NAME <- "wasserstein_intrinsic_rigorous_final.R"
SMOKE_SIM <- identical(Sys.getenv("SMOKE_SIM"), "1")
FAST_SIM <- identical(Sys.getenv("FAST_SIM"), "1")
FULL_SIM <- identical(Sys.getenv("FULL_SIM"), "1")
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
SCRIPT_PATH <- normalizePath(
  file.path(SCRIPT_DIRECTORY, SCRIPT_NAME), mustWork = TRUE
)
SCRIPT_CHECKSUM <- unname(tools::md5sum(SCRIPT_PATH))
LIMIT_HELPER_CHECKSUM <- unname(tools::md5sum(
  normalizePath(LIMIT_REFERENCE_FILE, mustWork = TRUE)
))
COMPARISON_HELPER_CHECKSUM <- unname(tools::md5sum(
  normalizePath(COMPARISON_HELPER_FILE, mustWork = TRUE)
))
SIMULATION_DESIGN_HELPER_CHECKSUM <- unname(tools::md5sum(
  normalizePath(SIMULATION_DESIGN_HELPER_FILE, mustWork = TRUE)
))
R_VERSION_STRING <- R.version.string
RNG_KIND_SIGNATURE <- paste(RNGkind(), collapse = ",")

OUTPUT_DIRECTORY_NAME <- if (FULL_SIM) {
  "wasserstein_theorem_aligned_output"
} else if (SMOKE_SIM) {
  "wasserstein_theorem_aligned_smoke_output"
} else if (FAST_SIM) {
  "wasserstein_theorem_aligned_fast_output"
} else {
  "wasserstein_theorem_aligned_development_output"
}
OUTPUT_ROOT <- Sys.getenv("DTI_OUTPUT_ROOT", SCRIPT_DIRECTORY)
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
RESET_SIM_CHECKPOINT <- identical(Sys.getenv("RESET_SIM_CHECKPOINT", "0"), "1")
COMPLETION_SENTINEL <- file.path(OUTDIR, "RUN_COMPLETED")
if (file.exists(COMPLETION_SENTINEL)) unlink(COMPLETION_SENTINEL)

if (SMOKE_SIM) {
  CFG <- list(n_eval_show = 16L, Breference = 19L, Bbridge = 499L,
              Bspectral = 499L, bridge_grid = 300L,
              Bmc = 2L, Bprofile = 2L, Bclassification = 3L,
              n_eval_seq = c(14L, 18L), alpha = 0.05)
} else if (FAST_SIM) {
  CFG <- list(n_eval_show = 80L, Breference = 60L, Bbridge = 20000L,
              Bspectral = 2000L, bridge_grid = 2048L,
              Bmc = 60L, Bprofile = 20L, Bclassification = 30L,
              n_eval_seq = c(40L, 80L), alpha = 0.05)
} else if (FULL_SIM) {
  # Publication run: data repetitions and numerical null-law draws are
  # deliberately separate.  Bmc controls rejection-frequency repetitions;
  # Bprofile and Bclassification control two distinct descriptive studies.
  CFG <- list(n_eval_show = 300L, Breference = 1200L, Bbridge = 20000L,
              Bspectral = 5000L, bridge_grid = 8192L,
              Bmc = dti_environment_integer("FULL_REJECTION_REPS", 1000L),
              Bprofile = dti_environment_integer("FULL_PROFILE_REPS", 100L),
              Bclassification = dti_environment_integer(
                "FULL_CLASSIFICATION_REPS", 100L
              ),
              n_eval_seq = c(50L, 100L, 200L, 300L, 400L), alpha = 0.05)
} else {
  CFG <- list(n_eval_show = 300L, Breference = 300L, Bbridge = 20000L,
              Bspectral = 5000L, bridge_grid = 4096L, Bmc = 250L,
              Bprofile = 80L, Bclassification = 50L,
              n_eval_seq = c(50L, 100L, 200L, 300L), alpha = 0.05)
}

X_LEVELS <- c(0.25, 0.50, 0.75)
X_PROFILE <- seq(0.10, 0.90, length.out = if (SMOKE_SIM) 5L else 41L)
ALPHA <- CFG$alpha
COVARIANCE_TOLERANCE <- MOORE_PENROSE_RELATIVE_TOLERANCE
RESIDUAL_LIMIT_DRAWS <- CFG$Bbridge
RESIDUAL_BRIDGE_GRID_SIZE <- CFG$bridge_grid
ANGLE_SPECTRAL_DRAWS <- CFG$Bspectral
COMPETITOR_PERMUTATIONS <- dti_positive_integer(
  suppressWarnings(as.numeric(Sys.getenv(
    "COMPETITOR_PERMUTATIONS",
    if (SMOKE_SIM) "99" else if (FULL_SIM) "999" else "199"
  ))),
  "COMPETITOR_PERMUTATIONS"
)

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

# Parallel Monte Carlo configuration.  SIM_CORES may be set before running the
# script; otherwise up to four physical cores are used, leaving one core free.
# Inside SLURM, an explicit request is capped at the CPU allocation unless the
# user deliberately sets SIM_ALLOW_OVERSUBSCRIBE=1.
positive_integer_prefix <- function(value) {
  if (!length(value) || is.na(value[1L]) || !nzchar(value[1L])) {
    return(NA_integer_)
  }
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
  min(40L, MAX_SAFE_SIMULATION_CORES)
} else {
  max(1L, min(4L, MAX_SAFE_SIMULATION_CORES))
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
  result <- parallel::mclapply(
    X, FUN, mc.cores = workers, mc.preschedule = TRUE, mc.set.seed = FALSE
  )
  failed <- vapply(result, inherits, logical(1L), what = "try-error")
  if (any(failed)) {
    stop("A parallel simulation worker failed: ",
         as.character(result[[which(failed)[1L]]]))
  }
  result
}

atomic_save_rds <- function(object, path) {
  temporary <- tempfile(
    pattern = "checkpoint_", tmpdir = dirname(path), fileext = ".rds"
  )
  on.exit(if (file.exists(temporary)) unlink(temporary), add = TRUE)
  saveRDS(object, temporary)
  if (!file.rename(temporary, path)) {
    stop("Could not atomically write checkpoint: ", path)
  }
  invisible(path)
}

# Run the expensive rejection study in bounded parallel batches.  A completed
# batch is committed atomically, so resubmission after a SLURM timeout resumes
# only when the code checksums, task grid and numerical settings agree exactly.
checkpointed_parallel_rows <- function(stage, tasks, signature_extra, FUN) {
  if (!is.data.frame(tasks) || !nrow(tasks)) stop("tasks must be nonempty.")
  task_id <- do.call(paste, c(lapply(tasks, as.character), sep = "|"))
  if (anyDuplicated(task_id)) stop("Checkpoint task identifiers are not unique.")
  path <- file.path(CHECKPOINT_DIRECTORY, paste0(stage, "_checkpoint.rds"))
  partial_csv <- file.path(TABDIR, paste0(stage, "_partial.csv"))
  if (RESET_SIM_CHECKPOINT && file.exists(path)) unlink(path)
  signature <- list(
    version = 2L,
    script_md5 = SCRIPT_CHECKSUM,
    limiting_law_helper_md5 = LIMIT_HELPER_CHECKSUM,
    comparison_helper_md5 = COMPARISON_HELPER_CHECKSUM,
    R_version = R_VERSION_STRING,
    RNG_kind = RNG_KIND_SIGNATURE,
    stage = stage,
    tasks = tasks,
    extra = signature_extra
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

training_size <- function(n_eval) {
  n_eval <- as.integer(n_eval)
  if (SMOKE_SIM) {
    # Software-only override.  It is intentionally not advertised as satisfying
    # the asymptotic rate separation.
    return(max(24L, as.integer(ceiling(n_eval^1.2))))
  }
  as.integer(ceiling(n_eval^1.6))
}

residual_bandwidth <- function(N_train) {
  (log(max(N_train, 3L)) / N_train)^(1 / 5)
}

residual_floor <- function(N_train) N_train^(-1)

angle_bandwidth <- function(n_eval) {
  # For p=1 and Lipschitz conditional laws, h=c*n^{-2/5} satisfies
  # h -> 0, n h -> infinity and the required undersmoothing inequalities.
  1.25 * n_eval^(-2 / 5)
}

message("Writing theorem-aligned Wasserstein output to: ", OUTDIR)

###############################################################################
# 1. Quantile representation of W_2(R)
###############################################################################

M <- 201L
u_grid <- (seq_len(M) - 0.5) / M
w_grid <- rep(1 / M, M)

w_inner <- function(a, b) {
  if (is.null(dim(a)) && is.null(dim(b))) return(sum(w_grid * a * b))
  rowSums(sweep(a * b, 2, w_grid, `*`))
}

w_norm2 <- function(a) {
  if (is.null(dim(a))) return(sum(w_grid * a^2))
  rowSums(sweep(a^2, 2, w_grid, `*`))
}

w_dist2 <- function(a, b) {
  if (is.null(dim(a)) && is.null(dim(b))) {
    return(sum(w_grid * (a - b)^2))
  }
  if (is.null(dim(b))) {
    return(rowSums(sweep((a - matrix(b, nrow(a), M, byrow = TRUE))^2,
                         2, w_grid, `*`)))
  }
  rowSums(sweep((a - b)^2, 2, w_grid, `*`))
}

normalize_l2 <- function(v) {
  v <- v - sum(w_grid * v)
  v / sqrt(sum(w_grid * v^2))
}

v1 <- normalize_l2(sin(2 * pi * u_grid))
v2_raw <- normalize_l2(sin(4 * pi * u_grid))
v2 <- v2_raw - sum(w_grid * v2_raw * v1) * v1
v2 <- v2 / sqrt(sum(w_grid * v2^2))

# Two small, common, bounded coordinates give each main conditional law a
# density on the fixed four-dimensional affine response span.  This avoids the
# total-variation singularity that would arise if smoothly changing means moved
# a purely two-dimensional residual plane through the ambient quantile space.
# The four directions are W_2-orthonormal, so the exact mean/risk/radial/
# directional identities remain transparent.
e3 <- rep(1, M)
e4 <- u_grid - 0.5
for (vv in list(e3, v1, v2)) e4 <- e4 - w_inner(e4, vv) * vv
e4 <- e4 / sqrt(w_norm2(e4))
if (max(abs(c(w_inner(e3, v1), w_inner(e3, v2), w_inner(e3, e4),
              w_inner(e4, v1), w_inner(e4, v2)))) > 1e-10) {
  stop("The prespecified Wasserstein DGM directions are not orthogonal.")
}
DGM_FILLER_AMPLITUDE <- 0.04

project_to_quantile <- function(q) {
  if (all(diff(q) >= -1e-10)) return(as.numeric(q))
  as.numeric(stats::isoreg(u_grid, q)$yf)
}

project_matrix_to_quantile <- function(Q) {
  if (is.null(dim(Q))) return(matrix(project_to_quantile(Q), nrow = 1L))
  t(apply(Q, 1L, project_to_quantile))
}

assert_quantile_matrix <- function(Q, label = "Q") {
  if (!is.matrix(Q) || ncol(Q) != M) stop(label, " has the wrong dimensions.")
  min_diff <- min(apply(Q, 1L, function(q) min(diff(q))))
  if (!is.finite(min_diff) || min_diff < -1e-8) {
    stop(label, " contains non-monotone quantile vectors; minimum increment = ",
         min_diff)
  }
  invisible(TRUE)
}

###############################################################################
# 2. Original positive-control data-generating mechanisms
###############################################################################

raw_analysis_basis <- function(x) {
  x <- as.numeric(x)
  cbind(
    x = x,
    sin2 = sin(2 * pi * x),
    cos2 = cos(2 * pi * x),
    x2 = x^2,
    x_sin2 = x * sin(2 * pi * x),
    x_cos2 = x * cos(2 * pi * x),
    sin4 = sin(4 * pi * x),
    cos4 = cos(4 * pi * x),
    cos8 = cos(8 * pi * x)
  )
}

# This explicit basis is linearly independent.  A fixed QR transformation on a
# deterministic grid improves numerical conditioning without changing its span;
# unlike ridge regularization, it preserves the theorem's nonsingular-covariance
# target exactly.
BASIS_REFERENCE_X <- seq(0, 1, length.out = 2001L)
BASIS_REFERENCE_RAW <- raw_analysis_basis(BASIS_REFERENCE_X)
BASIS_CENTER <- colMeans(BASIS_REFERENCE_RAW)
BASIS_REFERENCE_CENTERED <- sweep(BASIS_REFERENCE_RAW, 2, BASIS_CENTER, "-")
BASIS_R <- qr.R(qr(BASIS_REFERENCE_CENTERED))
if (qr(BASIS_REFERENCE_CENTERED)$rank != ncol(BASIS_REFERENCE_CENTERED)) {
  stop("The prespecified global-regression basis is linearly dependent.")
}
BASIS_TRANSFORM <- solve(BASIS_R) * sqrt(nrow(BASIS_REFERENCE_CENTERED))

analysis_covariates <- function(x) {
  sweep(raw_analysis_basis(x), 2, BASIS_CENTER, "-") %*% BASIS_TRANSFORM
}

design_features <- function(x) cbind(intercept = 1, analysis_covariates(x))

base_quantile <- function(x) {
  loc <- 1.50 * x + 0.25 * sin(2 * pi * x)
  # The slope is deliberately large enough to dominate every bounded shape and
  # residual deformation below.  Thus the DGM produces quantile functions
  # without a projection that could alter its exact mean/risk identities.
  slope <- 18.0 + 0.50 * cos(2 * pi * x)
  shape1 <- 0.16 * sin(2 * pi * x)
  shape2 <- 0.10 * cos(2 * pi * x)
  as.numeric(loc + slope * (u_grid - 0.5) + shape1 * v1 + shape2 * v2)
}

sigma_base <- function(x) 0.20 + 0.03 * sin(2 * pi * x)^2
axis_angle <- function(x) pi / 8 + pi * x / 2

radial_draw <- function(n, type) {
  # Every law is bounded and satisfies E(R^2)=1 exactly.  Bounded support is
  # essential: an unbounded gamma radius can activate monotone-cone projection
  # with positive probability and thereby destroy exact feature isolation.
  if (type == "concentrated") {
    # Var(R^2)=0.03, close to Gamma(35,35), but now bounded.
    return(sqrt(stats::runif(n, 0.70, 1.30)))
  }
  if (type == "moderate") {
    return(sqrt(stats::runif(n, 0.65, 1.35)))
  }
  if (type == "radial_g1") {
    # Var(R^2)=0.64^2/12, close to Gamma(30,30), but now bounded.
    return(sqrt(stats::runif(n, 0.68, 1.32)))
  }
  if (type == "radial_g2") {
    p_low <- 0.82
    s_low <- 0.30^2
    s_high <- (1 - p_low * s_low) / (1 - p_low)
    # Smooth the original two-point law into two short uniform components.
    # Their component means are unchanged, so E(R^2)=1 exactly, while the
    # residual CDF is continuous and Lipschitz as required by Test 2 theory.
    low_component <- stats::runif(n, s_low - 0.02, s_low + 0.02)
    high_component <- stats::runif(n, s_high - 0.05, s_high + 0.05)
    squared_radius <- ifelse(stats::runif(n) < p_low,
                             low_component, high_component)
    return(sqrt(squared_radius))
  }
  stop("Unknown radial draw type: ", type)
}

verify_radial_moments <- function() {
  p_radial <- 0.82
  s_radial_low <- 0.30^2
  s_radial_high <- (1 - p_radial * s_radial_low) / (1 - p_radial)
  p_showcase <- 0.70
  s_showcase_low <- 0.30^2
  s_showcase_high <-
    (1 - p_showcase * s_showcase_low) / (1 - p_showcase)
  ans <- data.frame(
    law = c("concentrated", "moderate", "radial_group1",
            "radial_group2", "showcase_group2"),
    expected_R2 = c(mean(c(0.70, 1.30)), mean(c(0.65, 1.35)),
                    mean(c(0.68, 1.32)),
                    p_radial * s_radial_low +
                      (1 - p_radial) * s_radial_high,
                    p_showcase * s_showcase_low +
                      (1 - p_showcase) * s_showcase_high),
    continuous_R2_cdf = c(TRUE, TRUE, TRUE, TRUE, FALSE),
    main_inferential_DGM = c(TRUE, TRUE, TRUE, TRUE, FALSE),
    stringsAsFactors = FALSE)
  if (max(abs(ans$expected_R2 - 1)) > 1e-14) {
    stop("A radial DGM fails the exact E(R^2)=1 identity.")
  }
  ans
}

RADIAL_MOMENT_CHECK <- verify_radial_moments()

verify_dgm_monotonicity_bound <- function() {
  du <- 1 / M
  dv1 <- diff(v1)
  dv2 <- diff(v2)
  s_radial_g2 <- (1 - 0.82 * 0.30^2) / (1 - 0.82)
  r_radial_g2 <- sqrt(s_radial_g2 + 0.05)
  r_showcase <- sqrt((1 - 0.70 * 0.30^2) / (1 - 0.70))
  R_max <- max(sqrt(1.35), r_radial_g2, r_showcase)
  direction_increment <- max(sqrt(dv1^2 + dv2^2))
  filler_increment <- DGM_FILLER_AMPLITUDE / sqrt(2) * sqrt(3) *
    max(abs(diff(e4)))
  radial_fraction <- sqrt(1 - DGM_FILLER_AMPLITUDE^2)
  base_margin <- 17.50 * du -
    0.16 * max(abs(dv1)) - 0.10 * max(abs(dv2))
  # Use attainable scenario-specific products.  In particular, the extreme
  # radial-mixture radius is never paired with the larger mean-risk scale.
  bounds <- c(
    null = base_margin - 0.23 *
      (radial_fraction * sqrt(1.30) * direction_increment + filler_increment),
    mean_risk_group1 = base_margin - 0.23 *
      (radial_fraction * sqrt(1.35) * direction_increment + filler_increment),
    mean_risk_group2 = base_margin - 0.38 * max(abs(dv1)) -
      0.37 * (radial_fraction * sqrt(1.35) * direction_increment + filler_increment),
    radial_group1 = base_margin - 0.23 *
      (radial_fraction * sqrt(1.32) * direction_increment + filler_increment),
    radial_group2 = base_margin - 0.23 *
      (radial_fraction * r_radial_g2 * direction_increment + filler_increment),
    directional = base_margin - 0.23 *
      (radial_fraction * sqrt(1.30) * direction_increment + filler_increment),
    showcase_group1 = base_margin - 0.23 *
      (radial_fraction * sqrt(1.35) * direction_increment + filler_increment),
    showcase_group2 = base_margin - 0.30 * max(abs(dv1)) -
      0.30 * (radial_fraction * r_showcase * direction_increment + filler_increment))
  lower_bound <- min(bounds)
  if (!(lower_bound > 0)) {
    stop("The deterministic DGM monotonicity bound is not positive: ",
         lower_bound)
  }
  data.frame(bound = lower_bound,
             limiting_case = names(which.min(bounds)),
             R_max = R_max, sigma_max = 0.37, mean_shape_max = 0.38,
             filler_amplitude = DGM_FILLER_AMPLITUDE,
             expected_standardized_squared_norm = 1)
}

DGM_MONOTONICITY <- verify_dgm_monotonicity_bound()

simulate_wasserstein <- function(
    n_per_group = 120L,
    alternative = c("null", "mean_risk", "radial", "directional", "showcase"),
    seed = NULL,
    imbalanced_x = FALSE,
    fixed_x = NULL) {
  alternative <- match.arg(alternative)
  if (!is.null(seed)) set.seed(seed)

  x_all <- numeric(2L * n_per_group)
  g_all <- integer(2L * n_per_group)
  Q_all <- matrix(NA_real_, 2L * n_per_group, M)
  radial_all <- theta_all <- filler3_all <- filler4_all <-
    numeric(2L * n_per_group)

  row_id <- 1L
  for (g in 1:2) {
    if (!is.null(fixed_x)) {
      x <- fixed_x[[g]]
      if (length(x) != n_per_group) stop("fixed_x has an incorrect length.")
    } else if (imbalanced_x) {
      # The 10% uniform component keeps the predictor density bounded away
      # from zero, as required by the local-polynomial theorem, while the
      # opposite beta components retain a pronounced group imbalance.
      beta_draw <- if (g == 1L) stats::rbeta(n_per_group, 2, 5) else
        stats::rbeta(n_per_group, 5, 2)
      use_uniform <- stats::runif(n_per_group) <= 0.10
      x <- ifelse(use_uniform, stats::runif(n_per_group), beta_draw)
    } else {
      x <- stats::runif(n_per_group)
    }

    for (i in seq_len(n_per_group)) {
      xi <- x[i]
      mu <- base_quantile(xi)
      sig <- sigma_base(xi)

      if (alternative == "null") {
        R <- radial_draw(1L, "concentrated")
        theta <- stats::runif(1L, 0, 2 * pi)
      }
      if (alternative == "mean_risk") {
        if (g == 2L) {
          mu <- mu + 1.05 + 0.15 * cos(2 * pi * xi) +
            (0.32 + 0.06 * sin(2 * pi * xi)) * v1
          sig <- 0.34 + 0.03 * cos(2 * pi * xi)^2
        }
        R <- radial_draw(1L, "moderate")
        theta <- stats::runif(1L, 0, 2 * pi)
      }
      if (alternative == "radial") {
        R <- if (g == 1L) radial_draw(1L, "radial_g1") else
          radial_draw(1L, "radial_g2")
        theta <- stats::runif(1L, 0, 2 * pi)
      }
      if (alternative == "directional") {
        R <- radial_draw(1L, "concentrated")
        phi <- axis_angle(xi) + ifelse(g == 1L, 0, pi / 2)
        theta <- phi + stats::rnorm(1L, 0, 0.06) +
          ifelse(stats::runif(1L) < 0.5, 0, pi)
      }
      if (alternative == "showcase") {
        if (g == 2L) {
          mu <- mu + 1.00 + 0.30 * v1
          sig <- 0.30
          p_low <- 0.70
          r_low <- 0.30
          r_high <- sqrt((1 - p_low * r_low^2) / (1 - p_low))
          R <- ifelse(stats::runif(1L) < p_low, r_low, r_high)
          theta <- axis_angle(xi) + pi / 2 + stats::rnorm(1L, 0, 0.08) +
            ifelse(stats::runif(1L) < 0.5, 0, pi)
        } else {
          R <- radial_draw(1L, "moderate")
          theta <- axis_angle(xi) + stats::rnorm(1L, 0, 0.08) +
            ifelse(stats::runif(1L) < 0.5, 0, pi)
        }
      }

      filler3 <- stats::runif(1L, -sqrt(3), sqrt(3))
      filler4 <- stats::runif(1L, -sqrt(3), sqrt(3))
      standardized_deformation <-
        sqrt(1 - DGM_FILLER_AMPLITUDE^2) * R *
        (cos(theta) * v1 + sin(theta) * v2) +
        DGM_FILLER_AMPLITUDE / sqrt(2) *
        (filler3 * e3 + filler4 * e4)
      q <- as.numeric(mu + sig * standardized_deformation)
      if (min(diff(q)) < -1e-10) {
        stop("The raw Wasserstein DGM produced a non-monotone quantile; ",
             "feature matching must not be repaired by projection.")
      }
      x_all[row_id] <- xi
      g_all[row_id] <- g
      Q_all[row_id, ] <- q
      radial_all[row_id] <- R
      theta_all[row_id] <- theta %% (2 * pi)
      filler3_all[row_id] <- filler3
      filler4_all[row_id] <- filler4
      row_id <- row_id + 1L
    }
  }

  assert_quantile_matrix(Q_all, "Simulated Wasserstein responses")
  list(x = x_all,
       group = factor(g_all, levels = c(1, 2),
                      labels = c("Group 1", "Group 2")),
       g = g_all, Q = Q_all, radial = radial_all, theta = theta_all,
       filler3 = filler3_all, filler4 = filler4_all,
       alternative = alternative, n_per_group = n_per_group,
       imbalanced_x = imbalanced_x)
}

simulate_train_eval <- function(n_eval, alternative, imbalanced_x = FALSE,
                                seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  N_train <- training_size(n_eval)
  # Separate calls consume disjoint iid draws; neither sample is reused.
  train <- simulate_wasserstein(N_train, alternative,
                                imbalanced_x = imbalanced_x)
  eval <- simulate_wasserstein(n_eval, alternative,
                               imbalanced_x = imbalanced_x)
  list(train = train, eval = eval, N_train = N_train, n_eval = n_eval)
}

population_mean_dgm <- function(x, group, scenario) {
  mu <- base_quantile(x)
  if (scenario == "mean_risk" && group == 2L) {
    mu <- mu + 1.05 + 0.15 * cos(2 * pi * x) +
      (0.32 + 0.06 * sin(2 * pi * x)) * v1
  }
  mu
}

population_sigma_dgm <- function(x, group, scenario) {
  # The standardized deformation has exact second moment one, including the
  # two bounded filler coordinates, hence rho_g(x)=sigma_g(x)^2 exactly.
  if (scenario == "mean_risk" && group == 2L) {
    return(0.34 + 0.03 * cos(2 * pi * x)^2)
  }
  sigma_base(x)
}

verify_global_correct_specification <- function() {
  # In flat W_2 quantile coordinates,
  # g_omega(x)=||m(x)-omega||_W^2+rho(x).  The mean m(x) uses
  # {1,x,sin(2pi x),cos(2pi x)}.  Its squared norm therefore adds
  # {x^2,x sin(2pi x),x cos(2pi x),sin(4pi x),cos(4pi x)}.
  # Both scale squares add cos(8pi x).  These are precisely the independent
  # raw basis functions above, so g_omega is affine in the prespecified
  # analysis covariate for every omega.  Therefore the Petersen--Muller moment
  # reproduction identity holds separately for both imbalanced beta predictor
  # marginals as well as for the uniform design.  Positivity of all three
  # predictor densities on (0,1), together with linear independence of the
  # basis, gives a nonsingular population covariance.  The numerical calculation
  # below is a runtime implementation check, not the mathematical justification.
  xx <- seq(0.01, 0.99, length.out = 401L)
  X <- cbind(1, analysis_covariates(xx))
  omega <- list(base_quantile(0.20), base_quantile(0.50),
                base_quantile(0.80) + 0.17 * v1 - 0.11 * v2)
  scenarios <- c("null", "mean_risk", "radial", "directional")
  errors <- numeric(0)
  for (sc in scenarios) for (g in 1:2) for (om in omega) {
    loss <- vapply(xx, function(x0) {
      w_dist2(population_mean_dgm(x0, g, sc), om) +
        population_sigma_dgm(x0, g, sc)^2
    }, numeric(1L))
    coef <- qr.coef(qr(X), loss)
    errors <- c(errors, max(abs(loss - as.numeric(X %*% coef))))
  }
  max_error <- max(errors)
  if (!is.finite(max_error) || max_error > 1e-8) {
    stop("The global Fréchet correct-specification check failed: ", max_error)
  }
  data.frame(
    raw_basis_dimension = ncol(raw_analysis_basis(0.5)),
    deterministic_QR_rank = qr(BASIS_REFERENCE_CENTERED)$rank,
    maximum_loss_representation_error = max_error,
    ridge_used = FALSE,
    exact_DGM_statement = TRUE,
    valid_for_imbalanced_beta_marginals = TRUE)
}

GLOBAL_CORRECT_SPEC <- verify_global_correct_specification()

###############################################################################
# 3. Global Fréchet regression primitives and theorem-aligned Test 1
###############################################################################

safe_inverse <- function(S, tolerance = COVARIANCE_TOLERANCE) {
  moore_penrose_inverse(S, relative_tolerance = tolerance)
}

fit_pm_group <- function(x, Q) {
  Z <- analysis_covariates(x)
  mu <- colMeans(Z)
  Zc <- sweep(Z, 2, mu, "-")
  Sigma <- crossprod(Zc) / nrow(Zc)
  A <- safe_inverse(Sigma)
  Qbar <- colMeans(Q)
  cross_ZQ <- crossprod(Zc, Q) / nrow(Zc)
  list(x = x, Q = Q, Z = Z, Zc = Zc, mu = mu,
       Sigma = Sigma, A = A, Qbar = Qbar, cross_ZQ = cross_ZQ,
       n = nrow(Q))
}

pm_unprojected_target <- function(fit, x_new) {
  Znew <- analysis_covariates(x_new)
  V <- sweep(Znew, 2, fit$mu, "-")
  pred <- matrix(fit$Qbar, nrow(Znew), M, byrow = TRUE) +
    V %*% fit$A %*% fit$cross_ZQ
  pred
}

predict_pm_target <- function(fit, x_new) {
  project_matrix_to_quantile(pm_unprojected_target(fit, x_new))
}

pm_weights <- function(fit, x0) {
  v <- as.numeric(analysis_covariates(x0) - fit$mu)
  s <- 1 + as.numeric(fit$Zc %*% fit$A %*% v)
  # Enforce the exact empirical identity mean(s)=1 up to roundoff.
  s / mean(s)
}

fit_pm_all_groups <- function(dat) {
  out <- lapply(1:2, function(g) {
    id <- dat$g == g
    fit_pm_group(dat$x[id], dat$Q[id, , drop = FALSE])
  })
  names(out) <- c("1", "2")
  out
}

mv_group_at_x <- function(fit, x0) {
  m <- as.numeric(predict_pm_target(fit, x0))
  s <- pm_weights(fit, x0)
  h <- w_dist2(fit$Q, m)
  Vhat <- mean(s * h)

  z0 <- as.numeric(analysis_covariates(x0))
  v <- z0 - fit$mu
  weighted_q <- colMeans(fit$Zc * h)
  b_mu <- -as.numeric(fit$A %*%
                        colMeans((fit$Z + matrix(z0 - 2 * fit$mu,
                                                fit$n, length(z0),
                                                byrow = TRUE)) * h))
  u <- as.numeric(fit$A %*% weighted_q)
  Av <- as.numeric(fit$A %*% v)
  B_sigma <- -0.5 * (tcrossprod(u, Av) + tcrossprod(Av, u))

  linear_mu <- as.numeric(fit$Zc %*% b_mu)
  quadratic <- rowSums((fit$Zc %*% B_sigma) * fit$Zc) -
    sum(B_sigma * fit$Sigma)
  phi <- s * h - Vhat + linear_mu + quadratic

  list(m = m, unprojected = as.numeric(pm_unprojected_target(fit, x0)),
       V = Vhat, phi = phi, tau2 = mean(phi^2), s = s, h = h)
}

mv_test_prepare <- function(dat, x_grid = X_LEVELS) {
  fits <- fit_pm_all_groups(dat)
  n_g <- vapply(fits, `[[`, numeric(1L), "n")
  n_total <- sum(n_g)
  gamma <- n_g / n_total
  nx <- length(x_grid)

  group_results <- lapply(fits, function(fit) {
    lapply(x_grid, function(x0) mv_group_at_x(fit, x0))
  })

  phi <- lapply(1:2, function(g) {
    do.call(cbind, lapply(group_results[[g]], `[[`, "phi"))
  })
  tau2 <- do.call(rbind, lapply(group_results, function(rr) {
    vapply(rr, `[[`, numeric(1L), "tau2")
  }))
  V <- do.call(rbind, lapply(group_results, function(rr) {
    vapply(rr, `[[`, numeric(1L), "V")
  }))

  observed <- matrix(NA_real_, nx, 5L,
                     dimnames = list(NULL,
                                     c("stat", "QV", "QM", "risk_gap",
                                       "target_distance2")))
  a_mat <- matrix(NA_real_, 2L, nx)
  for (r in seq_len(nx)) {
    pooled_center <- gamma[1] * group_results[[1]][[r]]$unprojected +
      gamma[2] * group_results[[2]][[r]]$unprojected
    mp <- project_to_quantile(pooled_center)
    Vp <- sum(vapply(1:2, function(g) {
      mean(group_results[[g]][[r]]$s * w_dist2(fits[[g]]$Q, mp)) * gamma[g]
    }, numeric(1L)))
    delta <- Vp - sum(gamma * V[, r])
    a <- ifelse(tau2[, r] > 0, gamma / tau2[, r], 1)
    Vbar <- sum(a * V[, r]) / sum(a)
    QV <- n_total * sum(a * (V[, r] - Vbar)^2)
    bM <- sum(gamma^2 * tau2[, r])
    QM <- if (bM > 0) n_total * delta^2 / bM else 0
    observed[r, ] <- c(QV + QM, QV, QM, delta,
                       w_dist2(group_results[[1]][[r]]$m,
                               group_results[[2]][[r]]$m))
    a_mat[, r] <- a
  }

  list(fits = fits, x_grid = x_grid, n_g = n_g, n_total = n_total,
       gamma = gamma, phi = phi, tau2 = tau2, a = a_mat,
       observed = observed)
}

mv_gaussian_reference <- function(prep, B = CFG$Breference, seed = NULL) {
  # Under the joint mean--risk null, Q_M is second order and o_p(1); the revised
  # theorem compares T=Q_V+Q_M with the first-order Q_V Gaussian limit.  On the
  # fixed grid, each group vector is drawn directly from the empirical plug-in
  # covariance law; no observation is randomly reweighted.
  if (!is.null(seed)) set.seed(seed)
  nx <- length(prep$x_grid)
  Z <- vector("list", 2L)
  for (g in 1:2) {
    covariance <- crossprod(prep$phi[[g]]) /
      (prep$n_g[g] * prep$gamma[g])
    Z[[g]] <- .gaussian_draws_from_covariance(covariance, B)
  }
  draws <- matrix(NA_real_, B, nx)
  for (r in seq_len(nx)) {
    zz <- cbind(Z[[1]][, r], Z[[2]][, r])
    a <- prep$a[, r]
    zbar <- as.numeric(zz %*% a) / sum(a)
    draws[, r] <- rowSums(sweep(zz, 1, zbar, "-")^2 *
                            matrix(a, B, 2L, byrow = TRUE))
  }
  obs <- prep$observed[, "stat"]
  point_summary <- lapply(seq_len(nx), function(r) {
    .finite_reference_upper_tail(obs[r], draws[, r], ALPHA)
  })
  point_p <- vapply(point_summary, `[[`, numeric(1L), "p_value")
  point_crit <- vapply(point_summary, `[[`, numeric(1L), "critical_value")
  global_draw <- apply(draws, 1, max)
  global_obs <- max(obs)
  global_summary <- .finite_reference_upper_tail(
    global_obs, global_draw, ALPHA
  )
  list(point_draws = draws, global_draws = global_draw,
       point_p = point_p, point_crit = point_crit,
       global_stat = global_obs,
       global_p = global_summary$p_value,
       global_crit = global_summary$critical_value)
}

###############################################################################
# 4. Independent-training residual EDF Test 2
###############################################################################

epanechnikov <- function(u) {
  0.75 * pmax(1 - u^2, 0) * as.numeric(abs(u) <= 1)
}

local_linear_predict <- function(x, y, x_new, bandwidth,
                                 floor_value = residual_floor(length(x))) {
  ans <- numeric(length(x_new))
  for (r in seq_along(x_new)) {
    dx <- x - x_new[r]
    u <- dx / bandwidth
    k <- epanechnikov(u)
    design <- cbind(1, u)
    gram <- crossprod(design, design * k)
    right_hand_side <- crossprod(design, k * y)
    ans[r] <- as.numeric(
      moore_penrose_inverse(gram) %*% right_hand_side
    )[1L]
  }
  pmax(ans, floor_value)
}

fit_residual_nuisance <- function(train) {
  fits <- fit_pm_all_groups(train)
  out <- vector("list", 2L)
  for (g in 1:2) {
    id <- train$g == g
    fit <- fits[[g]]
    pred <- predict_pm_target(fit, train$x[id])
    r2 <- w_dist2(train$Q[id, , drop = FALSE], pred)
    N <- sum(id)
    out[[g]] <- list(fit = fit, x = train$x[id], r2 = r2,
                     bandwidth = residual_bandwidth(N), N = N)
  }
  names(out) <- c("1", "2")
  out
}

evaluate_standardized_residuals <- function(nuisance, eval) {
  eps <- vector("list", 2L)
  rho <- r2 <- vector("list", 2L)
  for (g in 1:2) {
    id <- eval$g == g
    ng <- nuisance[[g]]
    pred <- predict_pm_target(ng$fit, eval$x[id])
    r2[[g]] <- w_dist2(eval$Q[id, , drop = FALSE], pred)
    rho[[g]] <- local_linear_predict(ng$x, ng$r2, eval$x[id],
                                     ng$bandwidth)
    # The manuscript definition: epsilon = d^2 / rho.  There is no translation.
    eps[[g]] <- r2[[g]] / rho[[g]]
  }
  names(eps) <- names(rho) <- names(r2) <- c("1", "2")
  list(eps = eps, rho = rho, r2 = r2)
}

residual_process_prepare <- function(train, eval) {
  nuisance <- fit_residual_nuisance(train)
  ev <- evaluate_standardized_residuals(nuisance, eval)
  m_g <- vapply(ev$eps, length, integer(1L))
  m_total <- sum(m_g)
  gamma <- m_g / m_total

  grid <- sort(unique(unlist(ev$eps, use.names = FALSE)))
  indicator <- lapply(ev$eps, function(e) outer(e, grid, `<=`) * 1)
  Fg <- lapply(indicator, colMeans)
  Fpool <- gamma[1] * Fg[[1]] + gamma[2] * Fg[[2]]
  integrator_mass <- diff(c(0, Fpool))
  Z <- lapply(1:2, function(g) sqrt(m_g[g]) * (Fg[[g]] - Fpool))
  KS <- sum(vapply(Z, function(z) max(abs(z)), numeric(1L)))
  CvM <- sum(vapply(Z, function(z) {
    sum(z^2 * integrator_mass)
  }, numeric(1L)))

  list(nuisance = nuisance, evaluation = ev, m_g = m_g,
       m_total = m_total, gamma = gamma, grid = grid,
       indicator = indicator, Fg = Fg, Fpool = Fpool,
       integrator_mass = integrator_mass, Z = Z,
       KS = KS, CvM = CvM, combined = KS + CvM)
}

residual_limit_reference <- function(prep) {
  # The null law depends on the limiting group proportions only.  A fixed seed
  # permits the helper's cache to reuse the same high-accuracy bridge reference
  # across Monte Carlo data sets with the same group sizes.
  residual_limit_critical_values(
    observed_ks = prep$KS,
    observed_cvm = prep$CvM,
    group_sizes = prep$m_g,
    alpha = ALPHA,
    number_of_draws = RESIDUAL_LIMIT_DRAWS,
    grid_size = RESIDUAL_BRIDGE_GRID_SIZE,
    seed = dti_simulation_seed(
      "wasserstein", "null_reference", stream = 3L
    )
  )
}

###############################################################################
# 5. Fixed raw-response Alexandrov-cap Test 3
###############################################################################

alexandrov_angle_from_distances <- function(d_ty2, d_ta2, d_ya2,
                                            tolerance = 1e-12) {
  # In W_2(R), quantile geodesics are straight segments in the convex quantile
  # cone, so the Alexandrov angle equals this endpoint comparison angle.  The
  # implemented feature therefore needs only the three intrinsic W_2 distances.
  den <- 2 * sqrt(d_ty2 * d_ta2)
  out <- rep(NA_real_, length(d_ty2))
  good <- den > tolerance
  cs <- (d_ty2[good] + d_ta2 - d_ya2[good]) / den[good]
  out[good] <- acos(pmin(1, pmax(-1, cs)))
  out
}

build_fixed_angle_design <- function() {
  anchor_x <- X_LEVELS
  probe_phi <- seq(0, 2 * pi, length.out = 9L)[-9L]
  thresholds <- c(pi / 8, pi / 4, 3 * pi / 8, pi / 2)
  rows <- list()
  pos <- 1L
  for (xa in anchor_x) {
    t <- base_quantile(xa)
    for (phi in probe_phi) {
      # Fixed quantile probes.  They are deterministic and chosen before any
      # simulated data set is generated.
      a <- as.numeric(t + 0.28 * (cos(phi) * v1 + sin(phi) * v2))
      if (min(diff(a)) < -1e-10) stop("A fixed angle probe is not monotone.")
      for (r in thresholds) {
        rows[[pos]] <- list(anchor = t, probe = a, threshold = r,
                            anchor_x = xa, probe_phi = phi)
        pos <- pos + 1L
      }
    }
  }
  rows
}

FIXED_ANGLE_DESIGN <- build_fixed_angle_design()

raw_angle_cap_features <- function(Q, design = FIXED_ANGLE_DESIGN) {
  out <- matrix(0, nrow(Q), length(design))
  # Cache repeated anchor--response and probe--response distances.
  anchor_keys <- vapply(design, function(z) sprintf("%.8f", z$anchor_x), "")
  probe_keys <- vapply(design, function(z) {
    paste(sprintf("%.8f", z$anchor_x), sprintf("%.8f", z$probe_phi), sep = ":")
  }, "")
  d_ty_cache <- list()
  d_ya_cache <- list()
  for (key in unique(anchor_keys)) {
    j <- which(anchor_keys == key)[1L]
    d_ty_cache[[key]] <- w_dist2(Q, design[[j]]$anchor)
  }
  for (key in unique(probe_keys)) {
    j <- which(probe_keys == key)[1L]
    d_ya_cache[[key]] <- w_dist2(Q, design[[j]]$probe)
  }
  for (j in seq_along(design)) {
    z <- design[[j]]
    d_ty2 <- d_ty_cache[[anchor_keys[j]]]
    d_ya2 <- d_ya_cache[[probe_keys[j]]]
    d_ta2 <- w_dist2(z$anchor, z$probe)
    ang <- alexandrov_angle_from_distances(d_ty2, d_ta2, d_ya2)
    # Undefined directions occur only at an anchor.  The model is continuous,
    # but keeping the explicit zero convention makes the implementation total.
    out[, j] <- as.numeric(!is.na(ang) & ang <= z$threshold)
  }
  out
}

local_weights <- function(x, x0, bandwidth) {
  k <- epanechnikov((x - x0) / bandwidth)
  if (sum(k) <= 0) return(rep(1 / length(x), length(x)))
  k / sum(k)
}

angle_test_prepare <- function(dat, x_grid = X_LEVELS) {
  feature <- raw_angle_cap_features(dat$Q)
  group_feature <- lapply(1:2, function(g) feature[dat$g == g, , drop = FALSE])
  group_x <- lapply(1:2, function(g) dat$x[dat$g == g])
  n_g <- vapply(group_x, length, integer(1L))
  n_total <- sum(n_g)
  gamma <- n_g / n_total
  h <- angle_bandwidth(min(n_g))
  nx <- length(x_grid)
  observed <- numeric(nx)
  weights <- means <- vector("list", 2L)
  weights <- lapply(1:2, function(g) matrix(NA_real_, n_g[g], nx))
  means <- lapply(1:2, function(g) matrix(NA_real_, nx, ncol(feature)))

  for (r in seq_len(nx)) {
    for (g in 1:2) {
      w <- local_weights(group_x[[g]], x_grid[r], h)
      weights[[g]][, r] <- w
      means[[g]][r, ] <- colSums(group_feature[[g]] * w)
    }
    pooled_mean <- gamma[1] * means[[1]][r, ] +
      gamma[2] * means[[2]][r, ]
    # Manuscript statistic: n_total*h times the gamma-pooled quadratic form.
    # For two equally sized groups this is
    # n_total*h*(1/4)*mean_theta{(p_1-p_2)^2}.
    observed[r] <- n_total * h * sum(vapply(1:2, function(g) {
      gamma[g] * mean((means[[g]][r, ] - pooled_mean)^2)
    }, numeric(1L)))
  }

  list(x_grid = x_grid, feature = group_feature, x = group_x, n_g = n_g,
       n_total = n_total, gamma = gamma, bandwidth = h,
       weights = weights, means = means, observed = observed)
}

angle_spectral_reference <- function(
    prep,
    seed = dti_simulation_seed(
      "wasserstein", "null_reference", stream = 4L
    )) {
  spectral_angular_cap_test(
    cap_features = prep$feature,
    predictor_values = prep$x,
    predictor_grid = prep$x_grid,
    bandwidth = prep$bandwidth,
    predictor_dimension = 1L,
    alpha = ALPHA,
    number_of_draws = ANGLE_SPECTRAL_DRAWS,
    seed = seed
  )
}

###############################################################################
# 6. Joint per-data-set analysis
###############################################################################

analyze_bundle <- function(bundle, x_grid = X_LEVELS,
                           Breference = CFG$Breference,
                           seed = NULL) {
  # Callers pass the stream-2 seed for this data set.  Streams 2 and 4 are
  # reserved for the Test 1 Gaussian and Test 3 spectral calculations,
  # respectively.  The two-unit increment is therefore part of the documented
  # mixed-radix seed map, rather than an unregistered decimal offset.
  seed1 <- seed
  seed3 <- if (is.null(seed)) NULL else seed + 2L

  mv_prep <- mv_test_prepare(bundle$eval, x_grid)
  mv_cal <- mv_gaussian_reference(mv_prep, Breference, seed1)

  res_prep <- residual_process_prepare(bundle$train, bundle$eval)
  res_ref <- residual_limit_reference(res_prep)

  ang_prep <- angle_test_prepare(bundle$eval, x_grid)
  ang_ref <- angle_spectral_reference(
    ang_prep,
    seed = if (is.null(seed3)) {
      dti_simulation_seed("wasserstein", "null_reference", stream = 4L)
    } else seed3
  )

  pointwise <- rbind(
    data.frame(
      x = x_grid, test = "mean/variance",
      statistic = mv_prep$observed[, "stat"],
      critical_value = mv_cal$point_crit,
      p_value = mv_cal$point_p,
      component_KS = NA_real_, component_CvM = NA_real_,
      reference_method = "conditional Gaussian influence-function law",
      stringsAsFactors = FALSE),
    data.frame(
      x = NA_real_, test = "residual",
      statistic = unname(res_ref$statistic["Combined"]),
      critical_value = unname(res_ref$critical_value["Combined"]),
      p_value = unname(res_ref$p_value["Combined"]),
      component_KS = unname(res_ref$statistic["KS"]),
      component_CvM = unname(res_ref$statistic["CvM"]),
      reference_method = "projected Brownian-bridge limiting law",
      stringsAsFactors = FALSE),
    data.frame(
      x = x_grid, test = "angle-based",
      statistic = ang_ref$pointwise$statistic,
      critical_value = ang_ref$pointwise$critical_value,
      p_value = ang_ref$pointwise$p_value,
      component_KS = NA_real_, component_CvM = NA_real_,
      reference_method = "plug-in spectral weighted-chi-square limiting law",
      stringsAsFactors = FALSE)
  )
  pointwise$reject <- pointwise$p_value <= ALPHA
  pointwise$scope <- ifelse(
    pointwise$test == "residual",
    "marginal standardized residual law",
    "fixed predictor grid")

  global <- data.frame(
    test = c("mean/variance", "residual", "angle-based"),
    statistic = c(mv_cal$global_stat,
                  unname(res_ref$statistic["Combined"]),
                  ang_ref$global$statistic),
    critical_value = c(mv_cal$global_crit,
                       unname(res_ref$critical_value["Combined"]),
                       ang_ref$global$critical_value),
    p_value = c(mv_cal$global_p,
                unname(res_ref$p_value["Combined"]),
                ang_ref$global$p_value),
    reference_method = c(
      "conditional Gaussian influence-function law",
      "projected Brownian-bridge limiting law",
      "plug-in spectral weighted-chi-square limiting law"),
    stringsAsFactors = FALSE)
  global$reject <- global$p_value <= ALPHA

  rates <- data.frame(
    n_eval_per_group = bundle$n_eval,
    N_train_per_group = bundle$N_train,
    scale_bandwidth_group1 = res_prep$nuisance[[1]]$bandwidth,
    scale_bandwidth_group2 = res_prep$nuisance[[2]]$bandwidth,
    angle_bandwidth = ang_prep$bandwidth,
    bridge_grid_intervals = res_ref$bridge_grid_intervals,
    exact_two_group_ks_critical_value =
      res_ref$exact_two_group_ks_critical_value,
    simulated_minus_exact_ks_critical_value =
      res_ref$simulated_minus_exact_ks_critical_value,
    rate_proxy_group1 = sqrt(bundle$n_eval) *
      (sqrt(log(bundle$N_train) / bundle$N_train) +
         res_prep$nuisance[[1]]$bandwidth^2 +
         sqrt(log(bundle$N_train) /
                (bundle$N_train * res_prep$nuisance[[1]]$bandwidth))),
    smoke_rate_override = SMOKE_SIM)

  list(pointwise = pointwise, global = global, rates = rates,
       mv = list(prep = mv_prep, reference = mv_cal),
       residual = list(prep = res_prep, reference = res_ref),
       angle = list(prep = ang_prep, reference = ang_ref))
}

###############################################################################
# 7. Output diagnostics (descriptive; they do not determine critical values)
###############################################################################

wasserstein_validity_table <- function(dat, n_check = 60L) {
  n_check <- min(n_check, nrow(dat$Q))
  Q <- dat$Q[seq_len(n_check), , drop = FALSE]
  min_inc <- apply(Q, 1L, function(q) min(diff(q)))
  data.frame(
    n_checked = n_check,
    n_valid_quantiles = sum(min_inc >= -1e-10),
    all_valid = all(min_inc >= -1e-10),
    sampled_minimum_adjacent_increment = min(min_inc),
    deterministic_lower_bound = DGM_MONOTONICITY$bound,
    maximum_radius_in_all_DGMs = DGM_MONOTONICITY$R_max,
    projection_used_in_DGM = FALSE)
}

population_mean_quantile <- function(x, group, scenario = "mean_risk") {
  mu <- population_mean_dgm(x, group, scenario)
  if (min(diff(mu)) < -1e-10) stop("A population mean is non-monotone.")
  mu
}

plot_mean_risk_quantiles <- function() {
  rows <- list(); pos <- 1L
  for (x0 in X_LEVELS) for (g in 1:2) {
    rows[[pos]] <- data.frame(
      u = u_grid, quantile = population_mean_quantile(x0, g),
      group = factor(g), x_level = factor(sprintf("x = %.2f", x0),
                                           levels = sprintf("x = %.2f", X_LEVELS)))
    pos <- pos + 1L
  }
  dd <- do.call(rbind, rows)
  p <- ggplot(dd, aes(u, quantile, colour = group)) +
    geom_line(linewidth = 1.0) + facet_wrap(~x_level, nrow = 1) +
    scale_colour_manual(values = GROUP_COLS,
                        labels = c("Group 1", "Group 2")) +
    labs(title = "Population Wasserstein-Fréchet means",
         subtitle = "Descriptive target check; it does not determine a critical value.",
         x = "Quantile index u", y = "Conditional mean quantile",
         colour = "Group") + theme_bw(base_size = 11)
  ggsave(file.path(FIGDIR, "figure1a_wasserstein_mean_risk_quantiles.png"),
         p, width = 8.5, height = 3.3, dpi = 220)
  invisible(p)
}

plot_residual_cdfs <- function(bundle) {
  prep <- residual_process_prepare(bundle$train, bundle$eval)
  rows <- list()
  for (g in 1:2) {
    e <- sort(prep$evaluation$eps[[g]])
    rows[[g]] <- data.frame(residual = e, cdf = seq_along(e) / length(e),
                            group = factor(g))
  }
  dd <- do.call(rbind, rows)
  p <- ggplot(dd, aes(residual, cdf, colour = group)) +
    geom_step(linewidth = 1.0) +
    scale_colour_manual(values = GROUP_COLS,
                        labels = c("Group 1", "Group 2")) +
    labs(title = "Independent-evaluation standardized residual CDFs",
         subtitle = "Residual = squared Wasserstein distance / independently fitted radial scale; descriptive only.",
         x = expression(d[W]^2 / hat(rho)(X)), y = "Empirical CDF",
         colour = "Group") + theme_bw(base_size = 11)
  ggsave(file.path(FIGDIR, "figure1b_radial_residual_cdfs.png"),
         p, width = 6.4, height = 4.0, dpi = 220)
  invisible(p)
}

plot_angle_cap_contrasts <- function(dat) {
  prep <- angle_test_prepare(dat, X_LEVELS)
  rows <- list(); pos <- 1L
  for (r in seq_along(X_LEVELS)) {
    gap <- prep$means[[2]][r, ] - prep$means[[1]][r, ]
    rows[[pos]] <- data.frame(
      cap = seq_along(gap), contrast = gap,
      x_level = factor(sprintf("x = %.2f", X_LEVELS[r]),
                       levels = sprintf("x = %.2f", X_LEVELS)))
    pos <- pos + 1L
  }
  dd <- do.call(rbind, rows)
  p <- ggplot(dd, aes(cap, contrast)) + geom_hline(yintercept = 0,
                                                    colour = "grey70") +
    geom_point(size = 1.0, alpha = 0.75, colour = TEST_COLS[["angle-based"]]) +
    facet_wrap(~x_level, nrow = 1) +
    labs(title = "Raw-response fixed Alexandrov-cap contrasts",
         subtitle = "All angles are computed from three Wasserstein distances; descriptive only.",
         x = "Fixed anchor--probe--threshold index",
         y = "Group 2 minus Group 1 cap probability") +
    theme_bw(base_size = 11)
  ggsave(file.path(FIGDIR, "figure1c_angle_cap_contrasts.png"),
         p, width = 8.5, height = 3.3, dpi = 220)
  invisible(p)
}

###############################################################################
# 8. Reported Monte Carlo experiments: theorem-specific reference laws
###############################################################################

make_pointwise_evidence_tables <- function(n_eval = CFG$n_eval_show,
                                           Breference = CFG$Breference) {
  scenarios <- c("mean_risk", "radial", "directional")
  point <- glob <- rates <- list()
  for (s in seq_along(scenarios)) {
    sc <- scenarios[s]
    data_seed <- dti_simulation_seed(
      "wasserstein", "pointwise", scenario = s, stream = 0L
    )
    reference_seed <- dti_simulation_seed(
      "wasserstein", "pointwise", scenario = s, stream = 2L
    )
    bundle <- simulate_train_eval(n_eval, sc, seed = data_seed)
    ans <- analyze_bundle(bundle, X_LEVELS, Breference, seed = reference_seed)
    z <- ans$pointwise; z$scenario <- sc; point[[s]] <- z
    z <- ans$global; z$scenario <- sc; glob[[s]] <- z
    z <- ans$rates; z$scenario <- sc; rates[[s]] <- z
  }
  point <- do.call(rbind, point)
  glob <- do.call(rbind, glob)
  rates <- do.call(rbind, rates)
  write.csv(point, file.path(TABDIR, "pointwise_rejection_evidence.csv"),
            row.names = FALSE)
  write.csv(glob, file.path(TABDIR, "global_rejection_evidence.csv"),
            row.names = FALSE)
  write.csv(rates, file.path(TABDIR, "training_evaluation_rates.csv"),
            row.names = FALSE)
  list(pointwise = point, global = glob, rates = rates)
}

make_evidence_profiles <- function(B = CFG$Bprofile,
                                   n_eval = CFG$n_eval_show,
                                   Breference = CFG$Breference) {
  scenarios <- c("mean_risk", "radial", "directional")
  tasks <- expand.grid(replicate=seq_len(B),scenario_index=seq_along(scenarios),
                       KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE)
  message("Evidence profiles: ",nrow(tasks)," independent replicates across ",
          SIMULATION_CORES," worker(s).")
  rows <- parallel_simulation_lapply(seq_len(nrow(tasks)),function(task_index) {
    s <- as.integer(tasks$scenario_index[task_index])
    b <- as.integer(tasks$replicate[task_index])
    sc <- scenarios[s]
    data_seed <- dti_simulation_seed(
      "wasserstein", "profile", scenario = s, replicate = b, stream = 0L
    )
    reference_seed <- dti_simulation_seed(
      "wasserstein", "profile", scenario = s, replicate = b, stream = 2L
    )
    bundle <- simulate_train_eval(n_eval, sc, seed = data_seed)
    ans <- analyze_bundle(bundle, X_PROFILE, Breference, seed = reference_seed)
    pp <- ans$pointwise
    # Mean-risk and angle are functions of x.  The residual test is marginal;
    # retain it as one explicitly labelled global point rather than fabricating
    # a covariate-indexed residual curve.
    pp$ratio <- pp$statistic / pmax(pp$critical_value, 1e-12)
    pp$replicate <- b
    pp$scenario <- sc
    pp[, c("scenario", "replicate", "x", "test", "scope", "ratio")]
  })
  raw <- do.call(rbind, rows)
  write.csv(raw, file.path(TABDIR, "evidence_profiles_raw.csv"), row.names = FALSE)
  key <- interaction(raw$scenario, raw$test,
                     ifelse(is.na(raw$x), "marginal", sprintf("%.8f", raw$x)),
                     drop = TRUE)
  spl <- split(raw, key)
  summar <- do.call(rbind, lapply(spl, function(z) data.frame(
    scenario = z$scenario[1], x = z$x[1], test = z$test[1], scope = z$scope[1],
    q25 = unname(quantile(z$ratio, 0.25)), median = median(z$ratio),
    q75 = unname(quantile(z$ratio, 0.75)))))
  rownames(summar) <- NULL
  write.csv(summar, file.path(TABDIR, "evidence_profiles.csv"), row.names = FALSE)

  curves <- summar[!is.na(summar$x), , drop = FALSE]
  if (nrow(curves)) {
    curves$scenario <- factor(curves$scenario, levels = scenarios,
                              labels = c("Mean/risk alternative",
                                         "Radial alternative",
                                         "Directional alternative"))
    p <- ggplot(curves, aes(x, median, colour = test, fill = test)) +
      geom_hline(yintercept = 1, linetype = "dashed", colour = "grey45") +
      geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.13,
                  colour = NA) + geom_line(linewidth = 0.9) +
      facet_wrap(~scenario, ncol = 1) +
      scale_colour_manual(values = TEST_COLS, name = NULL) +
      scale_fill_manual(values = TEST_COLS, name = NULL) +
      labs(title = "Evidence profiles relative to theorem-specific critical values",
           subtitle = "The marginal residual test is reported separately in the CSV and is not plotted as an x-indexed curve.",
           x = "Covariate x", y = "Statistic / 95% critical value",
           colour = NULL, fill = NULL) + theme_bw(base_size = 11)
    ggsave(file.path(FIGDIR, "figure2_evidence_profiles.png"),
           p, width = 7.5, height = 8.0, dpi = 220)
  }
  summar
}

###############################################################################
# Ancillary held-out classification diagnostic (not an inferential test)
###############################################################################

kernel_density_at <- function(x, sample_values) {
  sample_values <- as.numeric(sample_values)
  if (length(unique(sample_values)) < 2L) {
    return(ifelse(abs(x - sample_values[1]) < 1e-8, 1e6, 1e-8))
  }
  bw <- max(stats::bw.nrd0(sample_values),
            0.05 * stats::sd(sample_values), 1e-4)
  mean(stats::dnorm((x - sample_values) / bw) / bw)
}

classification_errors_once <- function(n_train = CFG$n_eval_show,
                                       n_test = CFG$n_eval_show,
                                       scenario = "mean_risk",
                                       seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  train <- simulate_wasserstein(n_train, scenario)
  test <- simulate_wasserstein(n_test, scenario)
  nuisance <- fit_residual_nuisance(train)

  eps_train <- vector("list", 2L)
  cap_train <- raw_angle_cap_features(train$Q)
  cap_centroid <- vector("list", 2L)
  for (g in 1:2) {
    id <- train$g == g
    ng <- nuisance[[g]]
    pred <- predict_pm_target(ng$fit, train$x[id])
    r2 <- w_dist2(train$Q[id, , drop = FALSE], pred)
    rho <- local_linear_predict(ng$x, ng$r2, train$x[id], ng$bandwidth)
    eps_train[[g]] <- r2 / rho
    cap_centroid[[g]] <- colMeans(cap_train[id, , drop = FALSE])
  }

  cap_test <- raw_angle_cap_features(test$Q)
  pred_mv <- pred_res <- pred_ang <- integer(length(test$g))
  for (i in seq_along(test$g)) {
    score_mv <- score_res <- score_ang <- numeric(2L)
    for (g in 1:2) {
      ng <- nuisance[[g]]
      target <- as.numeric(predict_pm_target(ng$fit, test$x[i]))
      rho <- local_linear_predict(ng$x, ng$r2, test$x[i], ng$bandwidth)
      d2 <- w_dist2(test$Q[i, ], target)
      eps <- d2 / rho
      score_mv[g] <- eps + log(rho)
      score_res[g] <- -log(kernel_density_at(eps, eps_train[[g]]) + 1e-12)
      score_ang[g] <- mean((cap_test[i, ] - cap_centroid[[g]])^2)
    }
    pred_mv[i] <- which.min(score_mv)
    pred_res[i] <- which.min(score_res)
    pred_ang[i] <- which.min(score_ang)
  }

  data.frame(
    scenario = scenario,
    classifier = unname(CLASSIFIER_LABELS),
    error = c(mean(pred_mv != test$g), mean(pred_res != test$g),
              mean(pred_ang != test$g)),
    n_train_per_group = n_train,
    n_test_per_group = n_test,
    diagnostic_status = "ancillary held-out prediction; not an inferential test",
    stringsAsFactors = FALSE)
}

simulate_classification <- function(B = CFG$Bclassification,
                                    n_train = CFG$n_eval_show,
                                    n_test = CFG$n_eval_show) {
  if (SMOKE_SIM) B <- min(B, 3L)
  scenarios <- c("mean_risk", "radial", "directional")
  tasks <- expand.grid(replicate=seq_len(B),scenario_index=seq_along(scenarios),
                       KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE)
  message("Classification: ",nrow(tasks)," independent replicates across ",
          SIMULATION_CORES," worker(s).")
  rows <- parallel_simulation_lapply(seq_len(nrow(tasks)),function(task_index) {
    s <- as.integer(tasks$scenario_index[task_index])
    b <- as.integer(tasks$replicate[task_index])
    data_seed <- dti_simulation_seed(
      "wasserstein", "classification", scenario = s, replicate = b,
      stream = 0L
    )
    z <- classification_errors_once(
      n_train, n_test, scenarios[s], seed = data_seed
    )
    z$replicate <- b
    z
  })
  raw <- do.call(rbind, rows)
  write.csv(raw, file.path(TABDIR, "classification_error_raw.csv"),
            row.names = FALSE)
  summar <- aggregate(error ~ scenario + classifier + n_train_per_group +
                        n_test_per_group, raw, mean)
  se <- aggregate(error ~ scenario + classifier + n_train_per_group +
                    n_test_per_group, raw,
                  function(z) if (length(z) > 1L) sd(z) / sqrt(length(z)) else 0)
  summar$mc_se <- se$error
  summar$replicate_count <- B
  summar$diagnostic_status <-
    "ancillary held-out prediction; no p-values or rejection decisions"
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
    facet_wrap(~scenario, nrow = 1) +
    scale_fill_manual(values = CLASSIFIER_COLS, name = NULL) +
    coord_cartesian(ylim = c(0, 0.55)) +
    labs(title = "Ancillary held-out group-label prediction error",
         subtitle = "Exploratory prediction only; the angle rule uses fixed raw-response cap features and no response coordinates.",
         x = "Feature layer", y = "Misclassification error", fill = NULL) +
    theme_bw(base_size = 11) +
    theme(axis.text.x = element_text(angle = 25, hjust = 1))
  ggsave(file.path(FIGDIR, "figure4_classification_errors.png"),
         p, width = 8.5, height = 3.8, dpi = 220)
  summar
}

simulate_size_power <- function(n_eval_seq = CFG$n_eval_seq,
                                Bmc = CFG$Bmc,
                                Breference = CFG$Breference) {
  scenarios <- c("null", "mean_risk", "radial", "directional")
  tasks <- expand.grid(
    n_eval_per_group = as.integer(n_eval_seq),
    scenario_index = seq_along(scenarios),
    replicate = seq_len(Bmc),
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  message("Size/power: ", nrow(tasks), " independent replicates across ",
          SIMULATION_CORES, " worker(s).")
  raw <- checkpointed_parallel_rows(
    "size_power", tasks,
    list(
      n_eval_seq = as.integer(n_eval_seq), Bmc = as.integer(Bmc),
      Breference = as.integer(Breference),
      Bbridge = as.integer(CFG$Bbridge),
      Bspectral = as.integer(CFG$Bspectral),
      bridge_grid = as.integer(CFG$bridge_grid),
      competitor_permutations = as.integer(COMPETITOR_PERMUTATIONS)
    ),
    function(task_index) {
    task <- tasks[task_index, , drop = FALSE]
    m <- as.integer(task$n_eval_per_group)
    scenario_index <- as.integer(task$scenario_index)
    b <- as.integer(task$replicate)
    sc <- scenarios[scenario_index]
    n_index <- match(m, as.integer(n_eval_seq))
    replicate_seed <- dti_simulation_seed(
      "wasserstein", "size_power", n_index = n_index,
      scenario = scenario_index, replicate = b, stream = 0L
    )
    reference_seed <- dti_simulation_seed(
      "wasserstein", "size_power", n_index = n_index,
      scenario = scenario_index, replicate = b, stream = 2L
    )
    residual_comparator_seed <- dti_simulation_seed(
      "wasserstein", "size_power", n_index = n_index,
      scenario = scenario_index, replicate = b, stream = 5L
    )
    bundle <- simulate_train_eval(m, sc, seed = replicate_seed)
    ans <- analyze_bundle(
      bundle, X_LEVELS, Breference, seed = reference_seed
    )
    residual_cvm <- dti_residual_cvm(
      ans$residual$prep$evaluation$eps[[1L]],
      ans$residual$prep$evaluation$eps[[2L]],
      permutations = COMPETITOR_PERMUTATIONS,
      alpha = ALPHA,
      seed = residual_comparator_seed
    )
    z <- ans$global
    z$n_eval_per_group <- m
    z$N_train_per_group <- bundle$N_train
    z$scenario <- sc
    z$replicate <- b
    z$residual_cvm_statistic <- residual_cvm$statistic
    z$residual_cvm_p_value <- residual_cvm$p_value
    z$residual_cvm_reject <- as.integer(residual_cvm$reject)
    z
    }
  )
  raw <- raw[
    order(match(raw$n_eval_per_group, n_eval_seq),
          match(raw$scenario, scenarios), raw$replicate,
          match(raw$test, names(TEST_COLS))),
    , drop = FALSE
  ]
  rownames(raw) <- NULL
  write.csv(raw, file.path(TABDIR, "size_power_raw.csv"), row.names = FALSE)
  residual_cvm_raw <- unique(raw[, c(
    "n_eval_per_group", "N_train_per_group", "scenario", "replicate",
    "residual_cvm_statistic", "residual_cvm_p_value",
    "residual_cvm_reject"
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
    residual_cvm_reject ~ n_eval_per_group + N_train_per_group +
      scenario + test + benchmark_family + proposed_target + reference_draws,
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
    residual_cvm_summary$success_count,
    residual_cvm_summary$replicate_count
  )
  residual_cvm_summary$ci_lower <- residual_cvm_interval[, "lower"]
  residual_cvm_summary$ci_upper <- residual_cvm_interval[, "upper"]
  residual_cvm_summary$truth_status <- dti_method_truth_status(
    residual_cvm_summary$test, residual_cvm_summary$scenario
  )
  write.csv(
    residual_cvm_summary,
    file.path(TABDIR, "residual_cvm_comparator_summary.csv"),
    row.names = FALSE
  )
  summar <- aggregate(reject ~ n_eval_per_group + N_train_per_group +
                        scenario + test, raw, mean)
  names(summar)[names(summar) == "reject"] <- "rejection_probability"
  summar$mc_se <- sqrt(summar$rejection_probability *
                         (1 - summar$rejection_probability) / Bmc)
  summar$replicate_count <- Bmc
  summar$success_count <- as.integer(round(
    summar$rejection_probability * Bmc
  ))
  interval <- dti_wilson_interval(summar$success_count,
                                  summar$replicate_count)
  summar$ci_lower <- interval[, "lower"]
  summar$ci_upper <- interval[, "upper"]
  summar$truth_status <- dti_method_truth_status(
    summar$test, summar$scenario
  )
  write.csv(summar, file.path(TABDIR, "empirical_size_and_power.csv"),
            row.names = FALSE)

  plotdat <- summar
  plotdat$scenario <- factor(plotdat$scenario, levels = scenarios,
                             labels = c("Conditional null",
                                        "Mean/risk alternative",
                                        "Radial alternative",
                                        "Directional alternative"))
  p <- ggplot(plotdat,
              aes(n_eval_per_group, rejection_probability, colour = test)) +
    geom_hline(yintercept = ALPHA, linetype = "dashed", colour = "grey45") +
    geom_line(linewidth = 0.9) + geom_point(size = 1.6) +
    geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper),
                  width = 0) + facet_wrap(~scenario, nrow = 2) +
    scale_colour_manual(values = TEST_COLS, name = NULL) + coord_cartesian(ylim = c(0, 1)) +
    labs(title = "Empirical size and power using theorem-specific critical values",
         subtitle = "Test 1 uses a conditional Gaussian law, Test 2 a projected Brownian-bridge law, and Test 3 a plug-in spectral law.",
         x = "Evaluation observations per group", y = "Rejection probability",
         colour = NULL) + theme_bw(base_size = 11)
  ggsave(file.path(FIGDIR, "figure3_empirical_size_power.png"),
         p, width = 8.5, height = 6.5, dpi = 220)
  summar
}

###############################################################################
# 9. Ancillary covariate-confounding diagnostic
###############################################################################

pairwise_wasserstein_distances <- function(Q) {
  Qw <- sweep(Q, 2, sqrt(w_grid), `*`)
  ss <- rowSums(Qw^2)
  sqrt(pmax(outer(ss, ss, "+") - 2 * tcrossprod(Qw), 0))
}

energy_from_groups <- function(D, g) {
  id1 <- which(g == 1L); id2 <- which(g == 2L)
  2 * mean(D[id1, id2, drop = FALSE]) -
    mean(D[id1, id1, drop = FALSE]) -
    mean(D[id2, id2, drop = FALSE])
}

energy_permutation_test <- function(dat, B = CFG$Breference, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  D <- pairwise_wasserstein_distances(dat$Q)
  obs <- energy_from_groups(D, dat$g)
  draw <- replicate(B, energy_from_groups(D, sample(dat$g)))
  list(statistic = obs,
       p_value = (1 + sum(draw >= obs)) / (B + 1), draws = draw)
}

simulate_confounding_check <- function(n_eval = CFG$n_eval_show,
                                       Bmc = CFG$Bmc,
                                       Breference = CFG$Breference) {
  # The nine-dimensional prespecified basis is nearly collinear under the two
  # strongly imbalanced beta designs at tiny n.  A smoke run therefore uses 80
  # evaluation observations per group for this ancillary check, rather than
  # silently stabilizing the covariance by a ridge.
  if (SMOKE_SIM) n_eval <- max(n_eval, 80L)
  scenarios <- c("null", "mean_risk", "radial", "directional")
  tasks <- expand.grid(replicate=seq_len(Bmc),scenario_index=seq_along(scenarios),
                       KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE)
  message("Covariate-confounding study: ",nrow(tasks),
          " independent replicates across ",SIMULATION_CORES," worker(s).")
  rows <- parallel_simulation_lapply(seq_len(nrow(tasks)),function(task_index) {
    s <- as.integer(tasks$scenario_index[task_index])
    b <- as.integer(tasks$replicate[task_index])
    sc <- scenarios[s]
    seed <- dti_simulation_seed(
      "wasserstein", "confounding", design = "imbalanced",
      scenario = s, replicate = b, stream = 0L
    )
    energy_seed <- dti_simulation_seed(
      "wasserstein", "confounding", design = "imbalanced",
      scenario = s, replicate = b, stream = 6L
    )
    reference_seed <- dti_simulation_seed(
      "wasserstein", "confounding", design = "imbalanced",
      scenario = s, replicate = b, stream = 2L
    )
    bundle <- simulate_train_eval(n_eval, sc, imbalanced_x = TRUE,
                                  seed = seed)
    en <- energy_permutation_test(bundle$eval, Breference, energy_seed)
    energy_row <- data.frame(
      scenario = sc, test = "Unadjusted energy", replicate = b,
      n_eval_per_group = n_eval, N_train_per_group = bundle$N_train,
      p_value = en$p_value, reject = en$p_value <= ALPHA,
      reference_method = "within-data label permutation; marginal-law null",
      stringsAsFactors = FALSE)

    ans <- analyze_bundle(bundle, X_LEVELS, Breference, reference_seed)
    test_rows <- lapply(seq_len(nrow(ans$global)),function(i) {
      z <- ans$global[i, ]
      data.frame(
        scenario = sc, test = z$test, replicate = b,
        n_eval_per_group = n_eval, N_train_per_group = bundle$N_train,
        p_value = z$p_value, reject = z$reject,
        reference_method = z$reference_method,
        stringsAsFactors = FALSE)
    })
    do.call(rbind,c(list(energy_row),test_rows))
  })
  raw <- do.call(rbind, rows)
  write.csv(raw, file.path(TABDIR, "confounding_check_raw.csv"),
            row.names = FALSE)
  summar <- aggregate(reject ~ scenario + test + n_eval_per_group +
                        N_train_per_group, raw, mean)
  names(summar)[names(summar) == "reject"] <- "rejection_probability"
  summar$mc_se <- sqrt(summar$rejection_probability *
                         (1 - summar$rejection_probability) / Bmc)
  summar$replicate_count <- Bmc
  summar$success_count <- as.integer(round(
    summar$rejection_probability * Bmc
  ))
  interval <- dti_wilson_interval(summar$success_count,
                                  summar$replicate_count)
  summar$ci_lower <- interval[, "lower"]
  summar$ci_upper <- interval[, "upper"]
  summar$truth_status <- dti_method_truth_status(
    summar$test, summar$scenario, x_design = "imbalanced"
  )
  write.csv(summar, file.path(TABDIR, "confounding_check_summary.csv"),
            row.names = FALSE)

  p <- ggplot(summar, aes(test, rejection_probability, fill = test)) +
    geom_col(width = 0.65) +
    geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper),
                  width = 0.14) +
    geom_hline(yintercept = ALPHA, linetype = "dashed", colour = "grey45") +
    facet_wrap(~scenario, nrow = 2) + coord_cartesian(ylim = c(0, 1)) +
    labs(title = "Ancillary covariate-confounding diagnostic",
         subtitle = "Supervised tests use their theorem-specific reference laws; energy uses a marginal-law label permutation.",
         x = "Method", y = "Rejection probability", fill = NULL) +
    theme_bw(base_size = 11) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1),
          legend.position = "none")
  ggsave(file.path(FIGDIR, "figure5_covariate_confounding_check.png"),
         p, width = 9.0, height = 6.5, dpi = 220)
  summar
}

###############################################################################
# 10. Paste-ready LaTeX tables and reproducibility record
###############################################################################

latex_row <- function(values) paste0(paste(values, collapse = " & "), " \\\\")

write_operating_table <- function(summary, digits = 3L) {
  required_columns <- c("scenario", "test", "rejection_probability", "mc_se",
                        "truth_status", "ci_lower", "ci_upper")
  if (length(setdiff(required_columns, names(summary)))) {
    stop("Operating-table summary is missing truth-status or Wilson-interval columns.")
  }
  m0 <- max(summary$n_eval_per_group)
  z <- summary[summary$n_eval_per_group == m0, , drop = FALSE]
  N0 <- unique(z$N_train_per_group)
  getp <- function(sc, tt) {
    q <- z[z$scenario == sc & z$test == tt, , drop = FALSE]
    if (nrow(q) != 1L) stop("Missing operating-table cell.")
    sprintf(paste0("%s: %.", digits, "f [%.", digits, "f, %.", digits,
                   "f]\\,(%.", digits, "f)"),
            q$truth_status, q$rejection_probability, q$ci_lower, q$ci_upper,
            q$mc_se)
  }
  scenarios <- c("null", "mean_risk", "radial", "directional")
  labels <- c("Conditional null", "Mean--risk alternative",
              "Radial-residual alternative", "Directional alternative")
  rows <- lapply(seq_along(scenarios), function(i) c(
    labels[i], getp(scenarios[i], "mean/variance"),
    getp(scenarios[i], "residual"), getp(scenarios[i], "angle-based")))
  out <- c(
    "\\begin{table}[t]", "\\centering",
    paste0("\\caption{Empirical rejection rates for Wasserstein responses with evaluation size $m=", m0,
           "$ and independent training size $N=", N0,
           "$ per group. Each procedure uses the reference distribution described in the manuscript. Each entry is \\emph{truth status}: rejection rate [95\\% Wilson interval] (MCSE). ",
           "Thus null-status entries are null rejection rates and alternative-status entries are alternative rejection rates; ",
           "the table does not relabel all mixed-method rows as power.}"),
    "\\label{tab:wass-operating}", "\\small",
    "\\begin{tabular}{lccc}", "\\toprule",
    paste0(
      "Scenario & Test~1 (target--risk) & Test~2 (residual distribution) ",
      "& Test~3 (angle-based) ", "\\\\"
    ),
    "\\midrule",
    vapply(rows, latex_row, character(1L)), "\\bottomrule",
    "\\end{tabular}", "\\end{table}")
  writeLines(out, file.path(TABDIR,
                            "wasserstein_operating_characteristics_table.tex"),
             useBytes = TRUE)
}

write_confounding_table <- function(summary, digits = 3L) {
  getp <- function(sc, tt) {
    q <- summary[summary$scenario == sc & summary$test == tt, , drop = FALSE]
    if (nrow(q) != 1L) stop("Missing confounding-table cell.")
    sprintf(
      paste0("%.", digits, "f\\,(%.", digits, "f)"),
      q$rejection_probability, q$mc_se
    )
  }
  scenarios <- c("null", "mean_risk", "radial", "directional")
  labels <- c("Conditional null", "Mean--risk alternative",
              "Radial-residual alternative", "Directional alternative")
  tests <- c("Unadjusted energy", "mean/variance", "residual", "angle-based")
  rows <- lapply(seq_along(scenarios), function(i) c(
    labels[i], vapply(tests, function(tt) getp(scenarios[i], tt), "")))
  out <- c(
    "\\begin{table}[t]", "\\centering",
    "\\caption{Ancillary covariate-confounding diagnostic. Entries are rejection probabilities with Monte Carlo standard errors in parentheses. Test~1 uses conditional Gaussian critical values, Test~2 uses the projected Brownian-bridge law, Test~3 uses the plug-in spectral law, and the unadjusted energy test uses label permutation and targets marginal equality.}",
    "\\label{tab:wass-confounding}", "\\small",
    "\\begin{tabular}{lcccc}", "\\toprule",
    paste0(
      "Scenario & Unadjusted energy & Test~1 (target--risk) ",
      "& Test~2 (residual distribution) & Test~3 (angular caps) ", "\\\\"
    ),
    "\\midrule", vapply(rows, latex_row, character(1L)), "\\bottomrule",
    "\\end{tabular}", "\\end{table}")
  writeLines(out, file.path(TABDIR,
                            "wasserstein_covariate_confounding_table.tex"),
             useBytes = TRUE)
}

write_run_manifest <- function() {
  m <- CFG$n_eval_show
  N <- training_size(m)
  manifest <- data.frame(
    field = c("script", "script_md5", "limiting_law_helper_md5",
              "comparison_helper_md5", "simulation_design_helper_md5",
              "R_version", "RNG_kind",
              "seed", "test1_reference_seed_rule",
              "test2_reference_seed", "test3_reference_seed_rule",
              "run_mode", "simulation_workers", "n_eval_show_per_group",
              "N_train_show_per_group", "training_rule",
              "test1_gaussian_draws_per_dataset",
              "test2_bridge_draws", "test2_bridge_grid_intervals",
              "test3_spectral_draws", "ancillary_energy_permutation_draws",
              "B_evaluation", "B_profile", "evaluation_size_grid",
              "alpha", "evaluation_points", "scale_kernel",
              "scale_bandwidth", "scale_floor", "angle_kernel", "angle_bandwidth",
              "residual_definition", "angle_response_feature",
              "angle_statistic_scaling", "reported_reference_laws",
              "global_frechet_predictor_basis", "predictor_basis_dimension",
              "global_loss_correct_spec_error", "ridge_used_in_regression",
              "moore_penrose_relative_tolerance",
              "DGM_projection", "DGM_monotonicity_lower_bound",
              "DGM_filler_amplitude", "DGM_main_residual_CDFs",
              "classification_replicates", "classification_n_train_per_group",
              "classification_n_test_per_group", "classification_status",
              "output_directory", "completion_sentinel"),
    value = c(
      SCRIPT_NAME, SCRIPT_CHECKSUM, LIMIT_HELPER_CHECKSUM,
      COMPARISON_HELPER_CHECKSUM, SIMULATION_DESIGN_HELPER_CHECKSUM,
      R_VERSION_STRING, RNG_KIND_SIGNATURE,
      "injective mixed-radix map in simulation_design_helpers.R",
      "stream 2 within each data-set seed coordinate",
      "stream 3 for the cached pivotal Brownian-bridge law",
      "stream 4 within each data-set seed coordinate",
      if (SMOKE_SIM) "smoke (software check; rate override)" else
        if (FAST_SIM) "fast" else if (FULL_SIM) "full" else "default",
      SIMULATION_CORES,
      m, N, if (SMOKE_SIM) "smoke N=max(24,ceiling(m^1.2))" else
        "N=ceiling(m^1.6)", CFG$Breference,
      RESIDUAL_LIMIT_DRAWS, RESIDUAL_BRIDGE_GRID_SIZE,
      ANGLE_SPECTRAL_DRAWS, CFG$Breference,
      CFG$Bmc, CFG$Bprofile, paste(CFG$n_eval_seq, collapse = ","), ALPHA,
      paste(X_LEVELS, collapse = ","), "Epanechnikov local linear",
      "b_N={log(N)/N}^{1/5}", "kappa_N=N^{-1}",
      "Epanechnikov local constant",
      "h_m=1.25*m^{-2/5}", "epsilon=d_W^2/rho_hat(X) (no shift)",
      "fixed raw-response Alexandrov caps from Wasserstein distances",
      "n_total*h*sum_g gamma_g*mean_theta[(p_g-p_pool)^2]",
      paste(
        "Test 1: conditional Gaussian influence-function law;",
        "Test 2: projected Brownian-bridge limiting law;",
        "Test 3: plug-in spectral weighted-chi-square limiting law"),
      paste(colnames(raw_analysis_basis(0.5)), collapse = ","),
      ncol(raw_analysis_basis(0.5)),
      GLOBAL_CORRECT_SPEC$maximum_loss_representation_error,
      "false", MOORE_PENROSE_RELATIVE_TOLERANCE,
      "none", DGM_MONOTONICITY$bound,
      DGM_FILLER_AMPLITUDE, "continuous and Lipschitz",
      unique(classification$replicate_count)[1L],
      unique(classification$n_train_per_group)[1L],
      unique(classification$n_test_per_group)[1L],
      "ancillary held-out prediction; not an inferential test", OUTDIR,
      COMPLETION_SENTINEL),
    stringsAsFactors = FALSE)
  write.csv(manifest, file.path(OUTDIR, "run_manifest.csv"), row.names = FALSE)
  manifest
}

writeLines(c(
  "ANCILLARY-DIAGNOSTIC NOTE",
  "The descriptive target/CDF/cap figures and held-out classification experiment do not determine critical values.",
  "Classification outputs contain no p-values or rejection decisions.",
  "Test 1 uses a conditional Gaussian influence-function law computed from each data set.",
  "Test 2 uses the projected Brownian-bridge limiting law and no data resampling.",
  "Tests 1--3 evaluate their stated limiting laws without observation-level random reweighting or data resampling.",
  "No DGM-specific exact-null reference is generated or used."
), file.path(OUTDIR, "ancillary_diagnostics_note.txt"))

###############################################################################
# 11. Main driver
###############################################################################

message("Generating validity and descriptive target checks...")
set.seed(dti_simulation_seed("wasserstein", "validity", scenario = 1L))
validity <- wasserstein_validity_table(simulate_wasserstein(30L, "showcase"))
write.csv(validity, file.path(TABDIR, "wasserstein_validity_check.csv"),
          row.names = FALSE)
write.csv(GLOBAL_CORRECT_SPEC,
          file.path(TABDIR, "global_frechet_correct_specification_check.csv"),
          row.names = FALSE)
write.csv(RADIAL_MOMENT_CHECK,
          file.path(TABDIR, "dgm_radial_moment_check.csv"),
          row.names = FALSE)

plot_mean_risk_quantiles()
radial_bundle <- simulate_train_eval(
  CFG$n_eval_show, "radial",
  seed = dti_simulation_seed("wasserstein", "validity", scenario = 3L)
)
plot_residual_cdfs(radial_bundle)
directional_eval <- simulate_wasserstein(CFG$n_eval_show, "directional",
  seed = dti_simulation_seed("wasserstein", "validity", scenario = 4L)
)
plot_angle_cap_contrasts(directional_eval)

message("Generating per-data-set pointwise/global evidence...")
pointwise <- make_pointwise_evidence_tables()

message("Generating per-data-set evidence profiles...")
profiles <- make_evidence_profiles()

message("Generating ancillary held-out classification check...")
classification <- simulate_classification()

message("Generating size and power from theorem-specific reference laws...")
size_power <- simulate_size_power()

message("Generating ancillary confounding check...")
confounding <- simulate_confounding_check()

write_operating_table(size_power)
write_confounding_table(confounding)

saveRDS(list(configuration = CFG, monotonicity = DGM_MONOTONICITY,
             radial_moments = RADIAL_MOMENT_CHECK,
             correct_specification = GLOBAL_CORRECT_SPEC,
             pointwise = pointwise, profiles = profiles,
             classification = classification,
             size_power = size_power, confounding = confounding),
        file.path(OUTDIR, "analysis_objects.rds"))

capture.output(sessionInfo(), file = file.path(OUTDIR, "session_info.txt"))
manifest <- write_run_manifest()

writeLines(
  c("status=complete", paste0("run_mode=", RUN_MODE),
    paste0("script_md5=", SCRIPT_CHECKSUM),
    paste0("limiting_law_helper_md5=", LIMIT_HELPER_CHECKSUM),
    paste0("comparison_helper_md5=", COMPARISON_HELPER_CHECKSUM),
    paste0("R_version=", R_VERSION_STRING),
    paste0("RNG_kind=", RNG_KIND_SIGNATURE)),
  COMPLETION_SENTINEL,
  useBytes = TRUE
)

message("Done. Figures: ", FIGDIR)
message("Done. Tables: ", TABDIR)
