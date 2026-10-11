#!/usr/bin/env Rscript
# Fail before submission if the plotting package or native toolchain is absent.
argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (!length(argument)) stop("Run with Rscript --vanilla R/check_environment.R.")
root <- dirname(dirname(normalizePath(sub("^--file=", "", argument[1L]),
                                     mustWork = TRUE)))
if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("Install ggplot2 into the user library for the selected R module first.")
}
source(file.path(root, "R", "test12_fast_sphere.R"))
backend <- tolower(Sys.getenv("T12_FAST_BACKEND", "native"))
if (!backend %in% c("native", "auto", "reference")) {
  stop("T12_FAST_BACKEND must be native, auto or reference.")
}
if (backend == "reference") {
  message("Preflight passed for explicitly requested slow R reference backend.")
} else {
  native <- t12_prepare_fast_sphere(root, strict = backend == "native")
  message("Preflight passed: R ", getRversion(), "; ggplot2 ",
          utils::packageVersion("ggplot2"), "; requested backend = ", backend,
          "; native available = ", isTRUE(native$available), ".")
}
