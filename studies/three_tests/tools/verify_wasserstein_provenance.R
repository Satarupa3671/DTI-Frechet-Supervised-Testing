# Verify provenance without executing either simulation script.
# Usage: Rscript tools/verify_wasserstein_provenance.R [original_path]
#        [package_root] [--require-snapshot]

provenance_fail <- function(...) stop(..., call. = FALSE)

provenance_sha256 <- function(path) {
  candidates <- list(sha256sum = shQuote(path),
                     shasum = c("-a", "256", shQuote(path)),
                     openssl = c("dgst", "-sha256", shQuote(path)))
  for (program in names(candidates)) {
    executable <- Sys.which(program)
    if (!nzchar(executable)) next
    output <- tryCatch(
      suppressWarnings(system2(executable, candidates[[program]],
                               stdout = TRUE, stderr = TRUE)),
      error = function(e) character())
    status <- attr(output, "status")
    if (!is.null(status) && status != 0L) next
    matches <- unlist(regmatches(output, gregexpr("[[:xdigit:]]{64}", output)),
                      use.names = FALSE)
    if (length(matches) == 1L) return(tolower(matches))
  }
  NA_character_
}

provenance_normalize <- function(expression) {
  paste(deparse(expression, width.cutoff = 500L,
                control = c("keepInteger", "quoteExpressions")), collapse = "\n")
}

provenance_lhs <- function(expression) {
  if (is.call(expression) && length(expression) == 3L &&
      as.character(expression[[1L]]) %in% c("<-", "=") &&
      is.symbol(expression[[2L]])) as.character(expression[[2L]]) else ""
}

provenance_assignments <- function(expressions) {
  lhs <- vapply(expressions, provenance_lhs, character(1L))
  selected <- expressions[nzchar(lhs)]
  names(selected) <- lhs[nzchar(lhs)]
  selected
}

provenance_compare_core <- function(original, packaged) {
  original_expressions <- parse(original, keep.source = FALSE)
  packaged_expressions <- parse(packaged, keep.source = FALSE)
  original_assignments <- provenance_assignments(original_expressions)
  packaged_assignments <- provenance_assignments(packaged_expressions)
  functions <- c(
    "training_size", "w_inner", "w_norm2", "w_dist2", "normalize_l2",
    "project_to_quantile", "project_matrix_to_quantile", "assert_quantile_matrix",
    "raw_analysis_basis", "analysis_covariates", "design_features",
    "base_quantile", "sigma_base", "axis_angle", "radial_draw",
    "verify_radial_moments", "verify_dgm_monotonicity_bound",
    "simulate_wasserstein", "simulate_train_eval", "population_mean_dgm",
    "population_sigma_dgm", "verify_global_correct_specification")
  for (name in functions) {
    for (assignments in list(original_assignments, packaged_assignments)) {
      positions <- which(names(assignments) == name)
      if (length(positions) != 1L) provenance_fail("Missing or ambiguous core DGM function: ", name)
      definition <- assignments[[positions]][[3L]]
      if (!is.call(definition) || !identical(definition[[1L]], as.name("function"))) {
        provenance_fail("Core DGM function is not a function definition: ", name)
      }
    }
    left <- provenance_normalize(original_assignments[[name]][[3L]])
    right <- provenance_normalize(packaged_assignments[[name]][[3L]])
    if (!identical(left, right)) provenance_fail("Core DGM function changed: ", name)
    cat("FUNCTION_MATCH ", name, "\n", sep = "")
  }
  fixed_block <- function(expressions) {
    lhs <- vapply(expressions, provenance_lhs, character(1L))
    start <- which(lhs == "M"); end <- which(lhs == "GLOBAL_CORRECT_SPEC")
    if (length(start) != 1L || length(end) != 1L || start >= end) {
      provenance_fail("Cannot identify unique fixed DGM-support block.")
    }
    vapply(expressions[start:end], provenance_normalize, character(1L))
  }
  if (!identical(fixed_block(original_expressions), fixed_block(packaged_expressions))) {
    provenance_fail("Fixed DGM-support block changed (constants, directions, basis, or definitions).")
  }
  cat("FIXED_DGM_SUPPORT_BLOCK_MATCH\n")
  invisible(TRUE)
}

provenance_main <- function(args = commandArgs(trailingOnly = TRUE)) {
  strict_snapshot <- "--require-snapshot" %in% args
  args <- args[args != "--require-snapshot"]
  if (length(args) > 2L) provenance_fail("Expected [original_path] [package_root] [--require-snapshot].")
  file_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  default_root <- if (length(file_argument)) {
    dirname(dirname(normalizePath(sub("^--file=", "", file_argument[1L]), mustWork = TRUE)))
  } else getwd()
  root <- normalizePath(if (length(args) >= 2L) args[2L] else default_root, mustWork = TRUE)
  records <- utils::read.csv(file.path(root, "provenance", "source_hashes.csv"),
                             stringsAsFactors = FALSE)
  required <- c("role", "path", "path_kind", "sha256", "md5", "captured_utc")
  if (!all(required %in% names(records))) provenance_fail("Invalid provenance CSV schema.")
  original_record <- records[records$role == "original", , drop = FALSE]
  package_record <- records[records$role == "packaged", , drop = FALSE]
  if (nrow(original_record) != 1L || nrow(package_record) != 1L) {
    provenance_fail("Provenance CSV must have one original and one packaged record.")
  }
  original <- if (length(args) >= 1L) args[1L] else original_record$path
  if (!file.exists(original)) {
    provenance_fail("Original source unavailable: ", original,
                    ". Supply its location as the first argument; DGM invariance is not verified.")
  }
  packaged <- file.path(root, package_record$path)
  if (!file.exists(packaged)) provenance_fail("Packaged source unavailable: ", packaged)
  original_md5 <- unname(tools::md5sum(original))
  if (is.na(original_md5) || !identical(tolower(original_md5), tolower(original_record$md5))) {
    provenance_fail("Original MD5 mismatch: source bytes differ from the recorded original.")
  }
  cat("ORIGINAL_MD5_MATCH\n")
  original_sha <- provenance_sha256(original)
  if (is.na(original_sha)) {
    cat("ORIGINAL_SHA256_UNAVAILABLE: no working system SHA-256 tool; MD5 checked.\n")
  } else if (!identical(original_sha, tolower(original_record$sha256))) {
    provenance_fail("Original SHA-256 mismatch: source bytes differ from the recorded original.")
  } else cat("ORIGINAL_SHA256_MATCH\n")
  packaged_md5 <- unname(tools::md5sum(packaged))
  packaged_sha <- provenance_sha256(packaged)
  if (is.na(packaged_md5)) provenance_fail("Cannot compute packaged MD5.")
  snapshot_matches <- identical(tolower(packaged_md5), tolower(package_record$md5)) &&
    (is.na(packaged_sha) || identical(packaged_sha, tolower(package_record$sha256)))
  if (!snapshot_matches && strict_snapshot) provenance_fail("Packaged full-file snapshot hash changed.")
  if (snapshot_matches) cat("PACKAGED_SNAPSHOT_MATCH\n") else {
    cat("PACKAGED_SNAPSHOT_CHANGED: checking DGM invariance against original.\n")
  }
  provenance_compare_core(original, packaged)
  cat("WASSERSTEIN_PROVENANCE_VERIFIED: original authenticated; normalized core DGM source matches.\n")
  invisible(TRUE)
}

if (sys.nframe() == 0L) provenance_main()
