# Verify that the pivotal Test 2 reference is reused across data sets having
# the same limiting group proportions and numerical settings.
argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
directory <- dirname(normalizePath(sub("^--file=", "", argument[1L])))
source(file.path(dirname(directory), "R", "intrinsic_limit_critical_values.R"))

rm(list = ls(envir = .intrinsic_limit_cache, all.names = TRUE),
   envir = .intrinsic_limit_cache)
seed <- 271828L
first <- residual_limit_critical_values(
  observed_ks = 0.1,
  observed_cvm = 0.2,
  group_sizes = c(10L, 10L),
  number_of_draws = 19L,
  grid_size = 100L,
  seed = seed
)
stopifnot(length(ls(envir = .intrinsic_limit_cache, all.names = TRUE)) == 1L)
second <- residual_limit_critical_values(
  observed_ks = 1.1,
  observed_cvm = 0.7,
  group_sizes = c(400L, 400L),
  number_of_draws = 19L,
  grid_size = 100L,
  seed = seed
)
stopifnot(
  length(ls(envir = .intrinsic_limit_cache, all.names = TRUE)) == 1L,
  identical(first$reference_draws, second$reference_draws)
)

cat("PASS: equal-proportion Test 2 calls reuse one pivotal bridge reference.\n")
