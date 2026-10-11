# Sequential launcher for the optimized publication simulations.
#
# Recommended execution from RStudio:
#   source("run_optimized_spd_compositional_full.R")
#
# Recommended execution from a terminal:
#   Rscript run_optimized_spd_compositional_full.R spd
#   Rscript run_optimized_spd_compositional_full.R compositional
#   Rscript run_optimized_spd_compositional_full.R spd compositional
#
# The two object types are run sequentially to avoid competing worker pools.
# Each object-specific script parallelizes its independent Monte Carlo tasks.
# Existing compatible checkpoints are resumed automatically.  Set
# RESET_SIM_CHECKPOINT=1 before launching only when a deliberate restart is
# required.

script_argument <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
source_file <- tryCatch(sys.frame(1L)$ofile, error = function(e) NULL)
script_directory <- if (length(script_argument)) {
  dirname(normalizePath(sub("^--file=", "", script_argument[1L]),
                        mustWork = FALSE))
} else if (!is.null(source_file) && length(source_file) == 1L &&
           nzchar(source_file)) {
  dirname(normalizePath(source_file, mustWork = FALSE))
} else {
  normalizePath(getwd(), mustWork = TRUE)
}

requested <- tolower(commandArgs(trailingOnly = TRUE))
if (!length(requested)) requested <- c("spd", "compositional")
allowed <- c("spd", "compositional")
if (any(!requested %in% allowed)) {
  stop("Arguments must be drawn from: ", paste(allowed, collapse = ", "))
}
requested <- unique(requested)

positive_integer_prefix <- function(value) {
  if (!length(value) || is.na(value[1L]) || !nzchar(value[1L])) return(NA_integer_)
  match <- regexec("^[[:space:]]*([0-9]+)", value[1L])
  pieces <- regmatches(value[1L], match)[[1L]]
  if (length(pieces) < 2L) return(NA_integer_)
  answer <- suppressWarnings(as.integer(pieces[2L]))
  if (is.na(answer) || answer < 1L) NA_integer_ else answer
}

slurm_cpu_variables <- c(
  "SLURM_CPUS_PER_TASK", "SLURM_CPUS_ON_NODE", "SLURM_JOB_CPUS_PER_NODE"
)
slurm_cpu_candidates <- vapply(
  slurm_cpu_variables,
  function(variable) positive_integer_prefix(Sys.getenv(variable, "")),
  integer(1L)
)
slurm_cpu_index <- which(!is.na(slurm_cpu_candidates))[1L]
slurm_allocated_cores <- if (length(slurm_cpu_index)) {
  unname(slurm_cpu_candidates[slurm_cpu_index])
} else {
  NA_integer_
}

physical_cores <- suppressWarnings(parallel::detectCores(logical = FALSE))
if (length(physical_cores) != 1L || is.na(physical_cores) ||
    physical_cores < 1L) physical_cores <- 1L
if (!nzchar(Sys.getenv("SIM_CORES", ""))) {
  default_workers <- if (!is.na(slurm_allocated_cores)) {
    min(30L, slurm_allocated_cores)
  } else {
    max(1L, min(8L, physical_cores - 1L))
  }
  Sys.setenv(SIM_CORES = as.character(default_workers))
}
Sys.setenv(
  SIM_TASKS_PER_WORKER = Sys.getenv("SIM_TASKS_PER_WORKER", "1"),
  SIM_CHECKPOINT_TASKS_PER_WORKER =
    Sys.getenv("SIM_CHECKPOINT_TASKS_PER_WORKER", "1"),
  OMP_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  BLAS_NUM_THREADS = "1"
)

scripts <- c(
  spd = "spd_log_cholesky_intrinsic_rigorous_final.R",
  compositional = "compositional_sphere_intrinsic_rigorous_final.R"
)
script_paths <- file.path(script_directory, scripts[requested])
if (any(!file.exists(script_paths))) {
  stop("The launcher must be kept beside both object-specific scripts.")
}

message("Publication simulation workers per object: ", Sys.getenv("SIM_CORES"))
if (!is.na(slurm_allocated_cores)) {
  message("SLURM allocation detected from ",
          slurm_cpu_variables[slurm_cpu_index], ": ",
          slurm_allocated_cores, " CPUs on this node.")
}
if (!is.na(slurm_allocated_cores) && slurm_allocated_cores < 30L) {
  warning("The SLURM allocation has fewer than the requested 30 CPUs; using ",
          slurm_allocated_cores, " workers.")
}
message("Objects will run sequentially: ", paste(requested, collapse = ", "))

for (object in requested) {
  path <- file.path(script_directory, scripts[[object]])
  message("\nStarting ", object, " simulation at ", Sys.time())
  status <- system2(
    command = file.path(R.home("bin"), "Rscript"),
    args = shQuote(path),
    stdout = "",
    stderr = "",
    wait = TRUE
  )
  if (!identical(as.integer(status), 0L)) {
    stop(object, " simulation failed with status ", status,
         ". Retain its checkpoint directory before diagnosing the error.")
  }
  message("Completed ", object, " simulation at ", Sys.time())
}

message("All requested object simulations completed successfully.")
