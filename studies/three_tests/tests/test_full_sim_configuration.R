# Static and executable checks of the publication-mode configuration.
# This file does not run a data-generating experiment or write simulation output.

script_argument <- grep("^--file=",commandArgs(trailingOnly=FALSE),value=TRUE)
test_directory <- if (length(script_argument)) dirname(normalizePath(
  sub("^--file=","",script_argument[1L]))) else getwd()
base_directory <- normalizePath(file.path(test_directory, "..", "R"),
                                mustWork = TRUE)

scripts <- c(
  wasserstein=file.path(base_directory,"wasserstein_intrinsic_rigorous_final.R"),
  spd=file.path(base_directory,"spd_log_cholesky_intrinsic_rigorous_final.R"),
  compositional=file.path(base_directory,"compositional_sphere_intrinsic_rigorous_final.R")
)
if (any(!file.exists(scripts))) stop("Run this check from beside the three scripts.")

extract_full_cfg <- function(path) {
  lines <- readLines(path,warn=FALSE)
  starts <- grep("^if \\(SMOKE_SIM\\) \\{$",lines)
  starts <- starts[vapply(starts,function(i)
    any(grepl("CFG <- list",lines[i:min(length(lines),i+20L)],fixed=TRUE)),logical(1L))]
  if (length(starts)!=1L) stop("Could not isolate the configuration block in ",path)
  ends <- grep("^X_LEVELS <-",lines)
  ends <- ends[ends>starts][1L]-1L
  environment <- new.env(parent=baseenv())
  environment$SMOKE_SIM <- FALSE
  environment$FAST_SIM <- FALSE
  environment$FULL_SIM <- TRUE
  environment$dti_environment_integer <- function(name, default, ...) {
    as.integer(default)
  }
  eval(parse(text=lines[starts:ends]),envir=environment)
  environment$CFG
}

expected <- list(
  wasserstein=list(Breference=1200L,Bbridge=20000L,Bspectral=5000L,
    bridge_grid=8192L,Bmc=1000L,Bprofile=100L,Bclassification=100L,
    n_eval_seq=c(50L,100L,200L,300L,400L)),
  spd=list(Breference=1200L,Bbridge=20000L,Bspectral=5000L,bridge_grid=8192L,
    Benergy=499L,
    Bmc=1000L,Bprofile=100L,Bclassification=100L,
    n_seq=c(50L,100L,200L,300L,400L)),
  compositional=list(Bcal=1200L,Bbridge=20000L,Bspectral=5000L,bridge_grid=8192L,
    Benergy=499L,
    Bmc=1000L,Bprofile=100L,Bclassification=100L,
    n_seq=c(50L,100L,200L,300L,400L))
)

for (object in names(scripts)) {
  invisible(parse(scripts[[object]]))
  cfg <- extract_full_cfg(scripts[[object]])
  for (field in names(expected[[object]])) {
    if (!identical(as.integer(cfg[[field]]),as.integer(expected[[object]][[field]])))
      stop(object,": incorrect ",field)
  }
  source_text <- paste(readLines(scripts[[object]],warn=FALSE),collapse="\n")
  if (!grepl('configure_simulation_mode <- function(default = "full")',
             source_text, fixed = TRUE))
    stop(object,": full mode is not the script default.")
  if (!grepl("B = CFG$Bclassification",source_text,fixed=TRUE))
    stop(object,": classification does not use Bclassification.")
  # One definition plus four uses: evidence profiles, rejection study,
  # classification study, and unequal-covariate study.
  parallel_mentions <- lengths(regmatches(
    source_text,
    gregexpr("parallel_simulation_lapply",source_text,fixed=TRUE)
  ))
  checkpoint_mentions <- lengths(regmatches(
    source_text,
    gregexpr("checkpointed_parallel_rows",source_text,fixed=TRUE)
  ))
  if (parallel_mentions + checkpoint_mentions < 5L)
    stop(object,": not every repetition-heavy study uses the parallel runner.")
  if (!grepl("mc.set.seed = FALSE",source_text,fixed=TRUE))
    stop(object,": deterministic worker seeding is not configured.")
}

wasserstein_text <- paste(readLines(scripts[["wasserstein"]],warn=FALSE),collapse="\n")
stopifnot(grepl("B = CFG$Bprofile",wasserstein_text,fixed=TRUE),
          grepl("Bmc = CFG$Bmc",wasserstein_text,fixed=TRUE),
          grepl("B = CFG$Breference",wasserstein_text,fixed=TRUE),
          grepl("number_of_draws = RESIDUAL_LIMIT_DRAWS",wasserstein_text,fixed=TRUE),
          grepl("number_of_draws = ANGLE_SPECTRAL_DRAWS",wasserstein_text,fixed=TRUE),
          grepl("RESIDUAL_BRIDGE_GRID_SIZE <- CFG$bridge_grid",wasserstein_text,
                fixed=TRUE))

spd_text <- paste(readLines(scripts[["spd"]],warn=FALSE),collapse="\n")
stopifnot(grepl("B = CFG$Bprofile",spd_text,fixed=TRUE),
          grepl("Bmc = CFG$Bmc",spd_text,fixed=TRUE),
          grepl("Breference = CFG$Breference",spd_text,fixed=TRUE),
          grepl("number_of_draws = CFG$Bbridge",spd_text,fixed=TRUE),
          grepl("number_of_draws = CFG$Bspectral",spd_text,fixed=TRUE),
          grepl("checkpointed_parallel_rows",spd_text,fixed=TRUE),
          grepl(
            'reference_seed = SPD_DEFAULT_REFERENCE_SEEDS[["test2_reference"]]',
            spd_text, fixed = TRUE
          ),
          !grepl(
            'reference_seed = reference_seeds[["test2_reference"]]',
            spd_text, fixed = TRUE
          ),
          !grepl('Sys.setenv(SIM_CORES = "10")',spd_text,fixed=TRUE))

compositional_text <- paste(readLines(scripts[["compositional"]],warn=FALSE),collapse="\n")
stopifnot(!grepl("Blimit",compositional_text,fixed=TRUE),
          grepl("B = CFG$Bprofile",compositional_text,fixed=TRUE),
          grepl("Bmc = CFG$Bmc",compositional_text,fixed=TRUE),
          grepl("number_of_draws = CFG$Bbridge",compositional_text,fixed=TRUE),
          grepl("number_of_draws = CFG$Bspectral",compositional_text,fixed=TRUE),
          grepl("n_train^0.40",compositional_text,fixed=TRUE),
          grepl("checkpointed_parallel_rows",compositional_text,fixed=TRUE),
          grepl(
            'COMPOSITION_DEFAULT_REFERENCE_SEEDS[["test2_reference"]]',
            compositional_text, fixed = TRUE
          ),
          !grepl(
            'reference_seed = reference_seeds[["test2_reference"]]',
            compositional_text, fixed = TRUE
          ),
          !grepl('Sys.setenv(SIM_CORES = "10")',compositional_text,fixed=TRUE))

cat(paste(
  "PASS: all three scripts select the requested FULL-SIM design, parse,",
  "and parallelize every repetition-heavy study.\n"
))
