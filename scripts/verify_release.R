#!/usr/bin/env Rscript
# Verify the included code and small examples using base R; no simulations run.
argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(argument) != 1L) stop("Run this checker with Rscript.")
root <- dirname(dirname(normalizePath(sub("^--file=", "", argument))))
inventory <- read.csv(file.path(root, "SOURCE_MANIFEST.csv"), stringsAsFactors = FALSE)
if (anyDuplicated(inventory$path) || any(grepl("^/|(^|/)\\.\\.(/|$)", inventory$path))) {
  stop("Invalid manifest paths.")
}
files <- file.path(root, inventory$path)
present <- file.exists(files)
if (!all(present)) stop("Missing release files: ", paste(inventory$path[!present], collapse=", "))
actual <- unname(tools::md5sum(files))
good <- !is.na(actual) & actual == inventory$md5 & file.info(files)$size == inventory$bytes
if (!all(good)) stop("Changed release files: ", paste(inventory$path[!good], collapse=", "))
message("Verified ", nrow(inventory), " code/documentation/smoke files. No full results are required.")
