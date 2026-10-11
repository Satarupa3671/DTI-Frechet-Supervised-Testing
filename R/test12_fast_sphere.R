# Optional native accelerator for the immutable compositional-sphere core.
#
# The native routine is an implementation detail: it uses the same signed
# weights, fixed audit net, starts, tolerances, line search, objective, and
# optimizer diagnostics as the legacy R routine.  t12_install_fast_sphere()
# changes only the binding in the isolated core environment; the snapshot in
# The shared core and saved structural hashes of its method bodies remain intact.

.t12_fast_sphere_state <- new.env(parent = emptyenv())
.t12_fast_sphere_state$dll <- NULL
.t12_fast_sphere_state$symbol <- NULL
.t12_fast_sphere_state$source_md5 <- NA_character_
.t12_fast_sphere_state$build_log <- character()

t12_fast_sphere_source <- function(package_root) {
  normalizePath(file.path(package_root, "R", "t12_fast_sphere.c"),
                mustWork = TRUE)
}

t12_fast_sphere_requested_backend <- function() {
  requested <- tolower(trimws(Sys.getenv("T12_FAST_BACKEND", "auto")))
  if (!requested %in% c("auto", "native", "reference", "legacy")) {
    stop("T12_FAST_BACKEND must be one of: auto, native, reference.")
  }
  if (requested == "legacy") requested <- "reference"
  requested
}

t12_prepare_fast_sphere <- function(package_root, strict = NULL,
                                    quiet = FALSE) {
  requested <- t12_fast_sphere_requested_backend()
  if (is.null(strict)) strict <- identical(requested, "native")
  if (requested == "reference") {
    if (isTRUE(strict)) {
      stop("strict native-sphere preparation conflicts with ",
           "T12_FAST_BACKEND=reference.", call. = FALSE)
    }
    return(list(available = FALSE, backend = "reference-requested",
                source_md5 = NA_character_, build_log = character()))
  }
  if (!is.null(.t12_fast_sphere_state$symbol)) {
    return(list(available = TRUE, backend = "native-c",
                source_md5 = .t12_fast_sphere_state$source_md5,
                build_log = .t12_fast_sphere_state$build_log))
  }

  source_path <- t12_fast_sphere_source(package_root)
  source_md5 <- unname(tools::md5sum(source_path))
  platform_key <- paste(R.version$platform, R.version$arch,
                        .Platform$dynlib.ext, sep = "-")
  build_key <- paste0(
    substr(source_md5, 1L, 12L), "-R-",
    gsub("[^A-Za-z0-9]", "-", as.character(getRversion())), "-",
    gsub("[^A-Za-z0-9]", "-", platform_key)
  )
  build_directory <- file.path(tempdir(), paste0("t12-fast-sphere-", build_key))
  dir.create(build_directory, recursive = TRUE, showWarnings = FALSE)
  copied_source <- file.path(build_directory, "t12_fast_sphere.c")
  shared_library <- file.path(
    build_directory, paste0("t12_fast_sphere", .Platform$dynlib.ext)
  )

  failure <- NULL
  build_log <- character()
  tryCatch({
    if (!file.exists(shared_library)) {
      if (!file.copy(source_path, copied_source, overwrite = TRUE)) {
        stop("could not stage the native C source")
      }
      old_directory <- getwd()
      on.exit(setwd(old_directory), add = TRUE)
      setwd(build_directory)
      r_executable <- file.path(R.home("bin"), "R")
      build_log <- system2(
        r_executable,
        c("CMD", "SHLIB", "-o", basename(shared_library),
          basename(copied_source)), stdout = TRUE, stderr = TRUE
      )
      build_status <- attr(build_log, "status")
      if (!is.null(build_status) && build_status != 0L) {
        stop("R CMD SHLIB exited with status ", build_status,
             if (length(build_log)) paste0(": ", tail(build_log, 1L)) else "")
      }
      if (!file.exists(shared_library)) {
        stop("R CMD SHLIB did not create the expected shared library")
      }
    }
    dll <- dyn.load(shared_library, local = TRUE, now = TRUE)
    symbol <- getNativeSymbolInfo(
      "C_t12_fast_signed_sphere", PACKAGE = dll
    )$address
    .t12_fast_sphere_state$dll <- dll
    .t12_fast_sphere_state$symbol <- symbol
    .t12_fast_sphere_state$source_md5 <- source_md5
    .t12_fast_sphere_state$build_log <- build_log
  }, error = function(error) {
    failure <<- conditionMessage(error)
  })

  if (!is.null(failure)) {
    message <- paste0(
      "FAST SPHERE BACKEND UNAVAILABLE: ", failure,
      ". Falling back to the exact legacy R optimizer; composition runs may ",
      "again require days. Set T12_FAST_BACKEND=native to make this fatal."
    )
    if (isTRUE(strict)) stop(message, call. = FALSE)
    warning(message, call. = FALSE, immediate. = TRUE)
    return(list(available = FALSE, backend = "legacy-fallback",
                source_md5 = source_md5, build_log = build_log,
                failure = failure))
  }
  if (!isTRUE(quiet)) {
    message("Prepared native compositional-sphere optimizer (", build_key, ").")
  }
  list(available = TRUE, backend = "native-c", source_md5 = source_md5,
       build_log = build_log)
}

t12_install_fast_sphere <- function(core, package_root, strict = NULL,
                                    quiet = FALSE) {
  if (!is.environment(core)) stop("core must be an isolated legacy environment.")
  if (!identical(core$.t12_geometry, "composition")) return(invisible(core))
  if (!exists("signed_frechet_mean_sphere", envir = core, inherits = FALSE) ||
      !exists("SIGNED_OPTIMIZER_AUDIT_NET", envir = core, inherits = FALSE)) {
    stop("The composition core lacks the signed spherical optimizer bindings.")
  }

  prepared <- t12_prepare_fast_sphere(package_root, strict = strict, quiet = quiet)
  core$.t12_fast_backend <- prepared$backend
  core$.t12_fast_source_md5 <- prepared$source_md5
  if (!isTRUE(prepared$available)) return(invisible(core))

  if (!exists(".t12_legacy_signed_frechet_mean_sphere", envir = core,
              inherits = FALSE)) {
    core$.t12_legacy_signed_frechet_mean_sphere <-
      core$signed_frechet_mean_sphere
  }
  symbol <- .t12_fast_sphere_state$symbol
  audit_net <- core$SIGNED_OPTIMIZER_AUDIT_NET

  accelerated <- local({
    native_symbol <- symbol
    fixed_audit_net <- audit_net
    function(Y, w, start = NULL, max_iter = 120L, tol = 1e-10,
             precomputed_net_d2 = NULL) {
      Y <- as.matrix(Y)
      if (typeof(Y) != "double") storage.mode(Y) <- "double"
      w <- as.numeric(w)
      if (!is.null(start)) start <- as.numeric(start)
      if (!is.null(precomputed_net_d2)) {
        precomputed_net_d2 <- as.matrix(precomputed_net_d2)
        if (typeof(precomputed_net_d2) != "double") {
          storage.mode(precomputed_net_d2) <- "double"
        }
      }
      answer <- .Call(
        native_symbol, Y, w, start, fixed_audit_net, precomputed_net_d2,
        as.integer(max_iter), as.numeric(tol)
      )
      mu <- answer$mu
      attr(mu, "optimizer_diagnostics") <- answer$diagnostics
      mu
    }
  })
  environment(accelerated) <- environment(accelerated)
  core$signed_frechet_mean_sphere <- accelerated
  core$.t12_fast_wrapper_md5 <- if (exists("t12_function_md5", mode = "function")) {
    t12_function_md5(accelerated)
  } else {
    temporary <- tempfile("t12-fast-wrapper-", fileext = ".rds")
    on.exit(if (file.exists(temporary)) unlink(temporary), add = TRUE)
    saveRDS(list(formals = formals(accelerated), body = body(accelerated)),
            temporary, version = 3L)
    unname(tools::md5sum(temporary))
  }
  invisible(core)
}
