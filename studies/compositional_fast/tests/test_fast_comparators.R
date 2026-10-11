# Direct preservation checks against the immutable comparator definitions.
t12_test_file <- tryCatch(
  normalizePath(sys.frame(1L)$ofile, mustWork = TRUE),
  error = function(error) normalizePath("tests/test_fast_comparators.R", mustWork = TRUE)
)
t12_project_root <- dirname(dirname(t12_test_file))
source(file.path(t12_project_root, "R", "test12_methods.R"), local = TRUE)
legacy <- new.env(parent = globalenv())
source(file.path(t12_project_root, "R", "legacy", "literature_comparators.R"),
       local = legacy)
source(file.path(t12_project_root, "R", "test12_fast_comparators.R"), local = TRUE)
fast <- new.env(parent = legacy)
t12_install_fast_comparators(fast)

# Add only an observation of the local reference vector; do not replace any
# original computation. Both functions end in dti_with_seed(seed, {...}).
capture_reference <- function(fun) {
  code <- body(fun)
  seed_call <- code[[length(code)]]
  block <- seed_call[[3L]]
  last <- block[[length(block)]]
  block[[length(block)]] <- substitute({
    answer <- LAST
    attr(answer, "permutation_reference") <- reference
    answer
  }, list(LAST = last))
  seed_call[[3L]] <- block
  code[[length(code)]] <- seed_call
  body(fun) <- code
  fun
}
legacy_cvm <- capture_reference(legacy$dti_residual_cvm)
legacy_db <- capture_reference(legacy$dti_adjusted_dbrda)
old_reference_option <- getOption("test12.fast.keep_reference")
options(test12.fast.keep_reference = TRUE)

assert_same <- function(old, new, arguments) {
  set.seed(781)
  seed_before <- .Random.seed
  result_old <- do.call(old, arguments)
  stopifnot(identical(seed_before, .Random.seed))
  result_new <- do.call(new, arguments)
  stopifnot(identical(seed_before, .Random.seed),
            identical(result_old, result_new))
  invisible(result_new)
}

# Untied, heavily tied, unequal, constant and very small residual groups.
set.seed(7281)
cvm_fixtures <- list(
  list(rnorm(50), rnorm(50)),
  list(rnorm(400), rnorm(400)),
  list(c(0, 0, 1, 2), c(0, 1, 1, 2, 3, 3, 3)),
  list(rep(1, 4), rep(1, 7)),
  list(c(-1e200, 1e200), c(-1e-200, 1e-200)),
  list(sample(0:5, 71, TRUE), sample(0:5, 39, TRUE))
)
for (fixture in cvm_fixtures) {
  for (seed in c(0L, 17L, 172L)) {
    answer <- assert_same(legacy_cvm, fast$dti_residual_cvm,
      list(fixture[[1]], fixture[[2]], permutations = 999L, seed = seed))
    pooled <- c(fixture[[1]], fixture[[2]])
    empirical <- length(fixture[[1]]) * length(fixture[[2]]) / length(pooled)^2 *
      sum((stats::ecdf(fixture[[1]])(pooled) -
           stats::ecdf(fixture[[2]])(pooled))^2)
    stopifnot(isTRUE(all.equal(answer$statistic, empirical, tolerance = 1e-14)),
              length(attr(answer, "permutation_reference")) == 999L)
  }
}

set.seed(298)
db_fixtures <- lapply(c(50L, 400L), function(m) {
  n <- 2L * m
  x <- runif(n)
  nuisance <- cbind(x, x^2)
  group <- rep(c("A", "B"), each = m)
  latent <- matrix(rnorm(n * 4L), n, 4L)
  list(Z = latent, nuisance_basis = nuisance, group = group)
})
# Rank reduction, duplicate/zero nuisance columns, non-applicability, zero
# response variation, and perfect nuisance/group explanations.
db_fixtures[[3L]] <- db_fixtures[[1L]]
db_fixtures[[3L]]$Z <- db_fixtures[[1L]]$Z %*%
  matrix(rnorm(4L * 201L), 4L, 201L)
db_fixtures[[4L]] <- db_fixtures[[1L]]
db_fixtures[[4L]]$nuisance_basis <- cbind(
  db_fixtures[[1L]]$nuisance_basis, 0, db_fixtures[[1L]]$nuisance_basis[, 1L])
db_fixtures[[5L]] <- list(Z = matrix(1, 4, 1),
                         nuisance_basis = diag(4), group = c(1, 1, 2, 2))
db_fixtures[[6L]] <- db_fixtures[[1L]]
db_fixtures[[6L]]$Z[,] <- 1
db_fixtures[[7L]] <- db_fixtures[[1L]]
db_fixtures[[7L]]$Z <- cbind(1, db_fixtures[[7L]]$nuisance_basis)
db_fixtures[[8L]] <- db_fixtures[[1L]]
db_fixtures[[8L]]$Z <- matrix(as.numeric(db_fixtures[[8L]]$group == "A"), ncol = 1)
for (fixture in db_fixtures) {
  for (seed in c(0L, 33L, 517L))
    assert_same(legacy_db, fast$dti_adjusted_dbrda,
                c(fixture, list(permutations = 999L, seed = seed)))
}

# Invalid inputs retain failure behavior; no silent dropping or score refit.
for (fixture in list(list(c(1, NA), c(1, 2)),
                     list(c(1, Inf), c(1, 2)),
                     list(1, c(1, 2)), list(c(1, 2), c(1, 2), permutations = 0))) {
  stopifnot(inherits(try(do.call(legacy_cvm, fixture), silent = TRUE), "try-error"),
            inherits(try(do.call(fast$dti_residual_cvm, fixture), silent = TRUE), "try-error"))
}

# RNG restoration also holds for nondefault RNG kinds and an absent seed.
saved_kind <- RNGkind()
RNGkind("L'Ecuyer-CMRG")
assert_same(legacy_cvm, fast$dti_residual_cvm, list(1:5, 2:8, permutations = 39L))
do.call(RNGkind, as.list(saved_kind))
saved_seed <- .Random.seed
rm(".Random.seed", envir = .GlobalEnv)
invisible(fast$dti_residual_cvm(1:5, 2:8, permutations = 39L))
stopifnot(!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
assign(".Random.seed", saved_seed, envir = .GlobalEnv)
options(test12.fast.keep_reference = old_reference_option)

if (identical(Sys.getenv("T12_BENCHMARK"), "1")) {
  elapsed <- function(fun, args) {
    median(replicate(5L, system.time(for (i in seq_len(5L))
      do.call(fun, args))[["elapsed"]] / 5))
  }
  rows <- list()
  for (index in 1:2) {
    m <- c(50L, 400L)[index]
    for (method in c("CvM", "dbRDA")) {
      args <- if (method == "CvM") cvm_fixtures[[index]] else db_fixtures[[index]]
      args <- c(args, list(permutations = 999L, seed = 932L))
      old <- if (method == "CvM") legacy$dti_residual_cvm else legacy$dti_adjusted_dbrda
      new <- if (method == "CvM") fast$dti_residual_cvm else fast$dti_adjusted_dbrda
      seconds_old <- elapsed(old, args)
      seconds_new <- elapsed(new, args)
      rows[[length(rows) + 1L]] <- data.frame(method, m,
        legacy_seconds = seconds_old, fast_seconds = seconds_new,
        speedup = seconds_old / seconds_new)
    }
  }
  print(do.call(rbind, rows), row.names = FALSE)
}
message("test_fast_comparators.R: exact full-reference and RNG checks passed.")
