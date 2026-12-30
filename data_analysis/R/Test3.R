# =============================================================================
# Test III: Three-group angular homogeneity test for diffusion tensor fields
# =============================================================================
#
# Dependencies: Matrix; CompQuadForm for spectral_method = "davies".
# Data: a list containing id, cova, and resp_all_voxels (as in data_adni).
# Each response is a list of 3 x 3 matrices in the same voxel order.
# =============================================================================

# ---- Validation, reproducible random numbers, and exact metric functions ----

'%||%' <- function(x, y) if (is.null(x)) y else x

assert_scalar_integer <- function(x, name, lower = 1L) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x < lower || x > .Machine$integer.max || x != floor(x))
    stop(name, " must be one integer >= ", lower, ".", call. = FALSE)
  as.integer(x)
}

assert_probability <- function(x, name = "alpha") {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= 0 || x >= 1)
    stop(name, " must be strictly between zero and one.", call. = FALSE)
  as.numeric(x)
}

dti_positive_scalar <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= 0)
    stop(name, " must be finite and positive.", call. = FALSE)
  as.numeric(x)
}

# Locally reproducible draws, independent of the caller's RNG kind and state.
with_preserved_seed <- function(seed, expression) {
  seed <- assert_scalar_integer(seed, "seed", 0L)
  old_kind <- RNGkind()
  had_seed <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", .GlobalEnv)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) assign(".Random.seed", old_seed, .GlobalEnv)
    else if (exists(".Random.seed", .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(seed)
  force(expression)
}

# Only round-off-scale asymmetry is symmetrised.
spd3_log_cholesky <- function(S, name = "tensor", symmetry_tolerance = 1e-10) {
  if (!is.matrix(S) || !is.numeric(S) || !identical(dim(S), c(3L, 3L)) ||
      any(!is.finite(S)))
    stop(name, " must be a finite numeric 3 x 3 matrix.", call. = FALSE)
  scale <- max(abs(S))
  if (scale == 0 || max(abs(S - t(S))) > symmetry_tolerance * scale)
    stop(name, " is zero or is not symmetric within tolerance.", call. = FALSE)
  R <- tryCatch(chol((S + t(S))/2), error = function(e) NULL)
  if (is.null(R)) stop(name, " is not positive definite.", call. = FALSE)
  c(R[1,2], R[1,3], R[2,3], log(R[1,1]), log(R[2,2]), log(R[3,3]))
}

# Inverse coordinates; useful for creating genuine SPD reference/probe fields.

dti_field_size <- function(field) {
  if (is.list(field) && !is.data.frame(field) && length(field) > 0L)
    return(length(field))
  if (is.array(field) && is.numeric(field) && length(dim(field)) == 3L &&
      all(dim(field)[1:2] == 3L) && dim(field)[3] > 0L)
    return(dim(field)[3])
  stop("A field must be a list of SPD matrices or a 3 x 3 x V array.",
       call. = FALSE)
}

dti_voxel_mask <- function(voxel_indices, V) {
  if (is.null(voxel_indices)) return(seq_len(V))
  if (!is.numeric(voxel_indices) || !length(voxel_indices) ||
      any(!is.finite(voxel_indices)) || any(voxel_indices != floor(voxel_indices)) ||
      any(voxel_indices < 1 | voxel_indices > V) || anyDuplicated(voxel_indices))
    stop("voxel_indices must be distinct valid voxel indices.", call. = FALSE)
  sort(as.integer(voxel_indices))
}

# Six coordinates per voxel, with voxels in the prespecified common order.
dti_field_log_cholesky <- function(field, voxel_indices = NULL,
                                  name = "field") {
  V <- dti_field_size(field)
  mask <- dti_voxel_mask(voxel_indices, V)
  if (is.list(field)) {
    z <- vapply(mask, function(v) spd3_log_cholesky(
      field[[v]], paste0(name, ", voxel ", v)), numeric(6L))
  } else {
    z <- vapply(mask, function(v) spd3_log_cholesky(
      field[,,v], paste0(name, ", voxel ", v)), numeric(6L))
  }
  as.vector(z)
}


# ---- Fixed whole-field anchors, probe directions, and angular thresholds ----

# Six LC-coordinate directions; they are NOT affine-invariant tangent matrices.
default_spd3_log_cholesky_directions <- function(include_negatives = TRUE) {
  out <- lapply(seq_len(6L), function(j) diag(6L)[,j])
  if (isTRUE(include_negatives)) out <- c(out, lapply(out, function(x) -x))
  out
}
# Convert a fixed direction specification into unit vectors for the full field.
# A six-vector repeats at every voxel. A 6 x V matrix / 6V-vector can encode
# a fixed spatial pattern. No empirical variance rescaling is performed.
dti_field_directions <- function(V, directions = NULL,
                                 random_directions = 32L, seed = 20260909L) {
  random_directions <- assert_scalar_integer(random_directions,
                                             "random_directions", 0L)
  if (is.null(directions)) {
    base <- do.call(rbind, lapply(
      default_spd3_log_cholesky_directions(FALSE), function(z) rep(z,V)))
    random <- with_preserved_seed(seed, {
      matrix(stats::rnorm(random_directions * 6 * V),
             nrow = random_directions, ncol = 6L*V)
    })
    base <- rbind(base, random)
    base <- rbind(base, -base)
  } else {
    if (!is.list(directions) || !length(directions))
      stop("directions must be a nonempty list of LC vectors or 6 x V matrices.",
           call. = FALSE)
    base <- do.call(rbind, lapply(directions, function(z) {
      if (!is.numeric(z) || any(!is.finite(z)) ||
          (!is.null(dim(z)) && !identical(dim(z), c(6L, as.integer(V)))))
        stop("Use LC directions, not 3 x 3 affine-invariant tangent matrices.",
             call. = FALSE)
      z <- as.vector(z)
      if (length(z) == 6L) z <- rep(z,V)
      if (length(z) != 6L*V) stop("Direction length must be six or 6V.",
                                call. = FALSE)
      z
    }))
  }
  norms <- sqrt(rowSums(base^2))
  if (any(!is.finite(norms)) || any(norms <= 0))
    stop("Every full-field probe direction must have finite positive norm.",
         call. = FALSE)
  base / norms
}

# The provider is called ONCE per response mask.
# Its coordinates describe whole anchor/probe fields. Materialising all 3x3
# probe tensors would add memory without changing any angle.
dti_make_lc_provider <- function(anchor_coordinates, V, directions = NULL,
                                 random_directions = 32L, cut_angles = NULL,
                                 probe_distance = 0.35, cap_masses = NULL,
                                 seed = 20260909L, description = "") {
  probe_distance <- dti_positive_scalar(probe_distance, "probe_distance")
  force(anchor_coordinates); force(V); force(directions)
  force(random_directions); force(cut_angles); force(cap_masses); force(seed)
  provider <- function(voxel_indices = seq_len(V)) {
    mask <- dti_voxel_mask(voxel_indices,V)
    coords <- as.vector(outer(seq_len(6L), 6L*(mask-1L), "+"))
    anchors <- anchor_coordinates[,coords,drop=FALSE]
    # Explicit full-field directions supplied for the original field are masked
    # consistently with the anchor and response, then renormalised.
    selected_directions <- if (is.null(directions)) NULL else lapply(directions,
      function(z) {
        if (length(z) == 6L && is.null(dim(z))) return(z)
        if (!is.numeric(z) || length(z) != 6L*V ||
            (!is.null(dim(z)) && !identical(dim(z),c(6L,as.integer(V)))))
          stop("A spatial direction must have six coordinates per original voxel.",
               call. = FALSE)
        as.vector(z)[coords]
      })
    D <- dti_field_directions(length(mask), selected_directions,
                              random_directions, seed)
    cuts <- cut_angles
    if (is.null(cuts)) {
      # Broad angles plus cuts near pi/2 for high-dimensional directions.
      # All depend only on V, never on the observed responses.
      cuts <- sort(unique(c(pi/6, pi/3, pi/2, 2*pi/3, 5*pi/6,
                            acos(c(-2,-1,1,2)/sqrt(6*length(mask))))))
    }
    if (!is.numeric(cuts) || !length(cuts) || any(!is.finite(cuts)) ||
        any(cuts <= 0 | cuts >= pi) || is.unsorted(cuts, strictly=TRUE))
      stop("cut_angles must be strictly increasing in (0,pi).", call. = FALSE)
    M <- nrow(anchors)*nrow(D)*length(cuts)
    masses <- cap_masses %||% rep(1/M,M)
    if (!is.numeric(masses) || length(masses) != M ||
        any(!is.finite(masses)) || any(masses <= 0) || !is.finite(sum(masses)))
      stop("cap_masses must be positive finite masses, one for each angular set.",
           call. = FALSE)
    list(anchor_coordinates=anchors, directions=D, cut_angles=cuts,
         masses=masses/sum(masses), probe_distance=probe_distance,
         voxel_indices=mask, description=description,
         metric="l2 product of log-Cholesky metrics")
  }
  class(provider) <- c("dti_lc_field_probe_provider", "function")
  attr(provider,"number_of_voxels") <- V
  provider
}

# Ready-to-use, response-independent reference fields; no atlas/pilot required.
make_dti_default_probe_provider <- function(
    number_of_voxels = 16000L, reference_scale = 1,
    anchor_multipliers = c(0.5,1,2), random_directions = 32L,
    cut_angles = NULL, seed = 20260909L) {
  V <- assert_scalar_integer(number_of_voxels,"number_of_voxels")
  reference_scale <- dti_positive_scalar(reference_scale,"reference_scale")
  if (!is.numeric(anchor_multipliers) || !length(anchor_multipliers) ||
      any(!is.finite(anchor_multipliers)) || any(anchor_multipliers <= 0))
    stop("anchor_multipliers must be finite and positive.", call. = FALSE)
  scales <- reference_scale * anchor_multipliers
  if (any(!is.finite(scales)) || any(scales <= 0))
    stop("Reference scales overflow/underflow.", call. = FALSE)
  anchors <- t(vapply(scales, function(s)
    rep(c(0,0,0,rep(log(s)/2,3L)),V), numeric(6L*V)))
  dti_make_lc_provider(anchors,V,random_directions=random_directions,
    cut_angles=cut_angles,seed=seed,
    description=paste("Fixed isotropic mathematical references; scales:",
                      paste(signif(scales,6),collapse=", ")))
}

# Optional externally specified anatomical fields. 
make_dti_atlas_probe_provider <- function(
    atlas_fields, directions = NULL, cut_angles = NULL,
    probe_distance = 0.35, cap_masses = NULL, random_directions = 32L,
    seed = 20260909L) {
  if (is.array(atlas_fields) || (is.list(atlas_fields) &&
      length(atlas_fields) && is.matrix(atlas_fields[[1L]])))
    atlas_fields <- list(atlas_fields)
  if (!is.list(atlas_fields) || !length(atlas_fields))
    stop("Supply one field or a list of fixed reference fields.", call. = FALSE)
  sizes <- vapply(atlas_fields,dti_field_size,integer(1L))
  if (length(unique(sizes)) != 1L) stop("Reference fields have unequal voxel counts.",
                                       call. = FALSE)
  anchors <- t(vapply(seq_along(atlas_fields),function(a)
    dti_field_log_cholesky(atlas_fields[[a]],name=paste("anchor",a)),
    numeric(6L*sizes[1L])))
  dti_make_lc_provider(anchors,sizes[1L],directions,random_directions,cut_angles,
                      probe_distance,cap_masses,seed,
                      "User-specified fixed whole-field log-Cholesky references")
}

# Materialise a single probe when a user wants to inspect it. This does not
# estimate anything: the endpoint is anchor + distance * unit LC direction.

# Z has one row per SUBJECT and one column per WHOLE-FIELD angular set.
dti_field_cap_features <- function(coordinates, design, zero_distance_tolerance=0) {
  if (!is.matrix(coordinates) || !is.numeric(coordinates) ||
      any(!is.finite(coordinates)) ||
      ncol(coordinates) != ncol(design$anchor_coordinates))
    stop("Response and reference field coordinates are incompatible.",call.=FALSE)
  if (length(zero_distance_tolerance)!=1L ||
      !is.finite(zero_distance_tolerance) || zero_distance_tolerance < 0)
    stop("zero_distance_tolerance must be nonnegative.",call.=FALSE)
  M <- length(design$masses)
  raw <- matrix(FALSE,nrow(coordinates),M)
  metadata <- vector("list",M)
  at_anchor <- matrix(FALSE,nrow(coordinates),nrow(design$anchor_coordinates))
  column <- 0L
  for (a in seq_len(nrow(design$anchor_coordinates))) {
    delta <- sweep(coordinates,2L,design$anchor_coordinates[a,],"-")
    distances <- sqrt(rowSums(delta^2))  # SUM, not mean, across all 6V entries
    if (any(!is.finite(distances))) stop("Full-field norm overflow.",call.=FALSE)
    valid <- distances > zero_distance_tolerance
    at_anchor[,a] <- !valid
    # Dividing by the whole-field norm is required for the product angle.
    delta[valid,] <- delta[valid,,drop=FALSE]/distances[valid]
    delta[!valid,] <- 0
    cosines <- tcrossprod(delta,design$directions)
    cosines[] <- pmax(-1,pmin(1,cosines))
    for (d in seq_len(nrow(design$directions))) {
      for (r in seq_along(design$cut_angles)) {
        column <- column+1L
        raw[,column] <- valid & acos(cosines[,d]) <= design$cut_angles[r]
        metadata[[column]] <- data.frame(cap=column,anchor=a,direction=d,
                                         cut_angle=design$cut_angles[r],
                                         mass=design$masses[column])
      }
    }
  }
  stopifnot(column==M)
  list(features=sweep(raw,2L,sqrt(design$masses),"*"),
       metadata=do.call(rbind,metadata),
       zero_distance_counts=colSums(at_anchor),
       varying_columns=sum(colSums(raw)>0 & colSums(raw)<nrow(raw)))
}


# ---- Subject alignment, covariate profiles and within-group neighbours ----
# Predictors determine neighbours; responses never enter this selection.
# Rows in id, cova and resp_all_voxels must refer to the SAME subject.
extract_dti_data <- function(data_adni) {
  if (!is.list(data_adni) || length(data_adni) < 3L) {
    stop("data_adni must be a list with id, resp_all_voxels, and cova.",
         call. = FALSE)
  }
  ids <- data_adni$id %||% data_adni[[1L]]
  responses <- data_adni$resp_all_voxels %||% data_adni[[2L]]
  cova <- data_adni$cova %||% data_adni[[3L]]
  number_of_subjects <- length(ids)
  if (number_of_subjects < 3L || anyNA(ids) || anyDuplicated(ids)) {
    stop("The id vector must contain at least three unique, nonmissing values.",
         call. = FALSE)
  }
  if (!is.list(responses) || length(responses) != number_of_subjects) {
    stop("resp_all_voxels must be a list with one element per subject.",
         call. = FALSE)
  }
  if (!is.data.frame(cova) || nrow(cova) != number_of_subjects) {
    stop("cova must be a data frame with one row per subject.", call. = FALSE)
  }
  voxel_counts <- vapply(responses, dti_field_size, integer(1L))
  if (anyNA(voxel_counts) || any(voxel_counts < 1L) ||
      length(unique(voxel_counts)) != 1L) {
    stop("Every subject response must be a list with the same positive number of voxels.",
         call. = FALSE)
  }
  list(
    id = ids,
    resp_all_voxels = responses,
    cova = cova,
    number_of_subjects = number_of_subjects,
    number_of_voxels = voxel_counts[1L]
  )
}

resolve_three_groups <- function(group, cova, number_of_subjects,
                                 expected_group_sizes = c(101L, 29L, 39L),
                                 group_levels = NULL) {
  if (is.character(group) && length(group) == 1L && group %in% names(cova)) {
    group <- cova[[group]]
  }
  if (length(group) != number_of_subjects || anyNA(group)) {
    stop("group must supply one nonmissing group label per subject, or name a cova column.",
         call. = FALSE)
  }
  if (is.null(group_levels)) {
    if (is.factor(group)) {
      group_levels <- levels(droplevels(group))
    } else {
      group_levels <- unique(as.character(group))
    }
  }
  if (length(group_levels) != 3L || anyNA(group_levels) ||
      anyDuplicated(group_levels)) {
    stop("Exactly three distinct group levels must be supplied.", call. = FALSE)
  }
  group <- factor(as.character(group), levels = as.character(group_levels))
  if (anyNA(group) || nlevels(group) != 3L) {
    stop("group_levels does not cover exactly the observed three groups.",
         call. = FALSE)
  }
  group_counts <- table(group)
  if (any(group_counts < 3L)) {
    stop("Each of the three groups must contain at least three subjects.",
         call. = FALSE)
  }
  if (!is.null(expected_group_sizes)) {
    if (!is.numeric(expected_group_sizes) || length(expected_group_sizes) != 3L ||
        any(!is.finite(expected_group_sizes)) || any(expected_group_sizes < 1L) ||
        sum(expected_group_sizes) != number_of_subjects ||
        !identical(sort(as.integer(group_counts)),
                   sort(as.integer(expected_group_sizes)))) {
      stop(sprintf(
        "Observed group sizes (%s) do not equal the expected sizes (%s).",
        paste(as.integer(group_counts), collapse = ", "),
        paste(expected_group_sizes, collapse = ", ")
      ), call. = FALSE)
    }
  }
  group
}


# ---- Covariate profiles and standardized Euclidean KNN design --------------

# A response-free reference profile: medians for numeric variables and the
# most frequent level (ties resolved lexicographically) for discrete variables.
make_reference_covariate_profile <- function(cova, covariate_columns) {
  if (!is.data.frame(cova) || !length(covariate_columns) ||
      any(!covariate_columns %in% names(cova))) {
    stop("covariate_columns must name columns in cova.", call. = FALSE)
  }
  values <- lapply(covariate_columns, function(column) {
    x <- cova[[column]]
    if (anyNA(x)) {
      stop(sprintf("Covariate %s contains missing values.", column),
           call. = FALSE)
    }
    if (is.numeric(x) || is.integer(x)) {
      stats::median(x)
    } else {
      x_character <- as.character(x)
      frequencies <- table(x_character)
      sort(names(frequencies)[frequencies == max(frequencies)])[1L]
    }
  })
  names(values) <- covariate_columns
  as.data.frame(values, stringsAsFactors = FALSE, check.names = FALSE)
}

# Construct a common model matrix for subjects and target profiles, then scale
# each expanded design column by its subject-sample standard deviation.  Factor
# variables are expanded before scaling.  This produces the fully specified
# Euclidean distance used to select neighbours.  Missing-value imputation is
# intentionally not performed: an imputation rule must be fixed upstream.
prepare_knn_covariates <- function(cova, covariate_columns, target_profiles) {
  if (!is.character(covariate_columns) || !length(covariate_columns) ||
      anyNA(covariate_columns) || anyDuplicated(covariate_columns) ||
      any(!covariate_columns %in% names(cova))) {
    stop("covariate_columns must be unique names from cova.", call. = FALSE)
  }
  subject_data <- cova[, covariate_columns, drop = FALSE]
  if (!is.data.frame(target_profiles) || nrow(target_profiles) < 1L ||
      any(!covariate_columns %in% names(target_profiles))) {
    stop("target_profiles must be a nonempty data frame containing every covariate column.",
         call. = FALSE)
  }
  target_data <- target_profiles[, covariate_columns, drop = FALSE]
  combined <- rbind(subject_data, target_data)
  if (anyNA(combined)) {
    stop("Selected subject covariates and target profiles must not contain missing values.",
         call. = FALSE)
  }
  unsupported <- vapply(combined, function(x) {
    inherits(x, c("Date", "POSIXct", "POSIXlt")) || is.list(x)
  }, logical(1L))
  if (any(unsupported)) {
    stop(sprintf("Unsupported covariate types: %s.",
                 paste(names(combined)[unsupported], collapse = ", ")),
         call. = FALSE)
  }
  # Drop constants before model.matrix, avoiding one-level-factor errors.
  # A different target value in a constant predictor is outside observed support.
  constant <- vapply(subject_data, function(x) length(unique(x)) == 1L, logical(1L))
  if (any(constant)) {
    for (nm in names(subject_data)[constant]) {
      if (any(as.character(target_data[[nm]]) != as.character(subject_data[[nm]][1L])))
        stop("Target differs from the observed constant covariate ", nm, ".", call.=FALSE)
    }
    combined <- combined[,!constant,drop=FALSE]
  }
  if (!ncol(combined)) stop("At least one covariate must vary.",call.=FALSE)
  for (nm in names(combined)) {
    if (is.character(combined[[nm]]) || is.factor(combined[[nm]])) {
      observed <- unique(as.character(subject_data[[nm]]))
      if (any(!as.character(target_data[[nm]]) %in% observed))
        stop("Target contains an unobserved level of ",nm,".",call.=FALSE)
      combined[[nm]] <- factor(as.character(combined[[nm]]),
                               levels=sort(observed))
    }
  }
  design <- stats::model.matrix(~ . - 1, data = combined,
                                na.action = stats::na.pass)
  if (!is.numeric(design) || any(!is.finite(design))) {
    stop("The expanded covariate model matrix contains nonfinite values.",
         call. = FALSE)
  }
  n <- nrow(subject_data)
  subject_design <- design[seq_len(n), , drop = FALSE]
  target_design <- design[n + seq_len(nrow(target_data)), , drop = FALSE]
  centers <- colMeans(subject_design)
  scales <- apply(subject_design, 2L, stats::sd)
  keep <- is.finite(scales) & scales > 0
  if (!any(keep)) {
    stop("All expanded covariate columns are constant.", call. = FALSE)
  }
  dropped <- colnames(subject_design)[!keep]
  if (length(dropped)) {
    warning(sprintf("Dropping constant expanded covariate columns: %s.",
                    paste(dropped, collapse = ", ")), call. = FALSE)
  }
  subject_design <- subject_design[, keep, drop = FALSE]
  target_design <- target_design[, keep, drop = FALSE]
  centers <- centers[keep]
  scales <- scales[keep]
  subject_design <- sweep(sweep(subject_design, 2L, centers, "-"),
                          2L, scales, "/")
  target_design <- sweep(sweep(target_design, 2L, centers, "-"),
                         2L, scales, "/")
  if (nrow(target_design) > 1L && anyDuplicated(as.data.frame(target_design))) {
    stop("Two target profiles are identical after covariate expansion and scaling.",
         call. = FALSE)
  }
  list(
    subject_design = subject_design,
    target_design = target_design,
    centers = centers,
    scales = scales,
    expanded_column_names = colnames(subject_design),
    target_profiles = target_data
  )
}

# Select exactly q neighbours per group and target.  Ties are resolved by the
# original subject index, which makes the selection deterministic.
make_groupwise_knn_sets <- function(subject_design, target_design, group,
                                    knn_k, require_disjoint_targets = TRUE) {
  knn_k <- assert_scalar_integer(knn_k, "knn_k", lower = 3L)
  group_indices <- split(seq_len(nrow(subject_design)), group, drop = TRUE)
  group_sizes <- vapply(group_indices, length, integer(1L))
  if (knn_k > min(group_sizes)) {
    stop(sprintf(
      "knn_k = %d exceeds the smallest group size %d.",
      knn_k, min(group_sizes)
    ), call. = FALSE)
  }
  number_of_targets <- nrow(target_design)
  neighbours <- vector("list", number_of_targets)
  radii <- matrix(NA_real_, number_of_targets, length(group_indices),
                  dimnames = list(paste0("target_", seq_len(number_of_targets)),
                                  names(group_indices)))
  for (ell in seq_len(number_of_targets)) {
    neighbours[[ell]] <- vector("list", length(group_indices))
    names(neighbours[[ell]]) <- names(group_indices)
    for (g in seq_along(group_indices)) {
      indices <- group_indices[[g]]
      differences <- sweep(subject_design[indices, , drop = FALSE], 2L,
                           target_design[ell, ], "-")
      squared_distance <- rowSums(differences^2)
      ordering <- order(squared_distance, indices)
      selected <- indices[ordering[seq_len(knn_k)]]
      neighbours[[ell]][[g]] <- selected
      radii[ell, g] <- sqrt(max(squared_distance[ordering[seq_len(knn_k)]]))
    }
  }

  overlap_records <- list()
  record_number <- 0L
  if (number_of_targets > 1L) {
    for (g in seq_along(group_indices)) {
      for (ell in seq_len(number_of_targets - 1L)) {
        for (m in (ell + 1L):number_of_targets) {
          record_number <- record_number + 1L
          overlap_records[[record_number]] <- data.frame(
            group = names(group_indices)[g],
            target_1 = ell,
            target_2 = m,
            overlap_count = length(intersect(neighbours[[ell]][[g]],
                                             neighbours[[m]][[g]])),
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }
  overlap <- if (length(overlap_records)) {
    do.call(rbind, overlap_records)
  } else {
    data.frame(group = character(), target_1 = integer(), target_2 = integer(),
               overlap_count = integer(), stringsAsFactors = FALSE)
  }
  if (isTRUE(require_disjoint_targets) && nrow(overlap) &&
      any(overlap$overlap_count > 0L)) {
    offending <- overlap[overlap$overlap_count > 0L, , drop = FALSE]
    stop(sprintf(
      paste0(
        "The KNN sets overlap across target profiles (first conflict: group %s, ",
        "targets %d and %d, overlap %d). Use fewer/more separated prespecified ",
        "targets or reduce knn_k. The independent fixed-grid spectral law is ",
        "not used for overlapping finite-sample neighbourhoods."
      ),
      offending$group[1L], offending$target_1[1L], offending$target_2[1L],
      offending$overlap_count[1L]
    ), call. = FALSE)
  }
  list(
    neighbours = neighbours,
    radii = radii,
    overlap = overlap,
    group_indices = group_indices,
    knn_k = knn_k,
    used_subject_indices = sort(unique(unlist(neighbours, use.names = FALSE)))
  )
}




# ---- Low-rank covariance and direct weighted-chi-square reference laws ----

nonnegative_eigenvalues <- function(covariance_matrix, relative_tolerance=1e-10) {
  if (!is.matrix(covariance_matrix) || any(!is.finite(covariance_matrix)))
    stop("Covariance Gram matrix is not finite.",call.=FALSE)
  values <- eigen((covariance_matrix+t(covariance_matrix))/2,
                  symmetric=TRUE,only.values=TRUE)$values
  scale <- max(abs(values))
  if (scale==0) return(numeric())
  if (min(values) < -relative_tolerance*scale)
    stop("Covariance Gram matrix has a materially negative eigenvalue.",call.=FALSE)
  values[values > relative_tolerance*scale]
}

# Exact Gram identity: block(g,h) = (diag(gamma)-gamma gamma')[g,h] S_g S_h',
# S_g = (Z_g - mean_g)/sqrt(q). No large Kronecker covariance is allocated.
three_group_knn_spectral_components <- function(
    feature_matrix, local_subject_index, neighbours, group_proportions, knn_k) {
  gamma <- group_proportions
  if (length(gamma)!=3L || any(!is.finite(gamma)) || any(gamma<=0) ||
      abs(sum(gamma)-1)>1e-12) stop("Invalid three-group proportions.",call.=FALSE)
  H <- diag(gamma)-tcrossprod(gamma)
  L <- length(neighbours)
  statistics <- discrepancies <- traces <- numeric(L)
  eigenvalues <- means <- vector("list",L)
  for (ell in seq_len(L)) {
    zz <- lapply(seq_len(3L),function(g) {
      rows <- local_subject_index[neighbours[[ell]][[g]]]
      if (anyNA(rows) || any(rows<1L)) stop("Internal subject index error.",call.=FALSE)
      feature_matrix[rows,,drop=FALSE]
    })
    means[[ell]] <- do.call(rbind,lapply(zz,colMeans))
    # The pairwise identity equals the weighted pooled discrepancy, and gives
    # exactly zero when the three feature means agree (no centering roundoff).
    discrepancies[ell] <- sum(vapply(seq_len(2L),function(g)
      sum(vapply(seq.int(g+1L,3L),function(h)
        gamma[g]*gamma[h]*sum((means[[ell]][g,]-means[[ell]][h,])^2),
        numeric(1L))),numeric(1L)))
    statistics[ell] <- knn_k*discrepancies[ell]
    S <- lapply(seq_len(3L),function(g)
      sweep(zz[[g]],2L,means[[ell]][g,],"-")/sqrt(knn_k))
    gram <- matrix(0,3L*knn_k,3L*knn_k)
    for (g in seq_len(3L)) for (h in seq_len(3L)) {
      ii <- (g-1L)*knn_k+seq_len(knn_k)
      jj <- (h-1L)*knn_k+seq_len(knn_k)
      gram[ii,jj] <- H[g,h]*tcrossprod(S[[g]],S[[h]])
    }
    eigenvalues[[ell]] <- nonnegative_eigenvalues(gram)
    traces[ell] <- sum(eigenvalues[[ell]])
  }
  list(statistics=statistics,discrepancies=discrepancies,
       eigenvalues=eigenvalues,covariance_traces=traces,feature_means=means)
}

# Qq from CompQuadForm is already an UPPER tail. Do not apply 1-Qq to obtain p.
# Rescaling by max(lambda) improves numerical conditioning without changing law.
weighted_chisquare_upper_tail <- function(q, lambda, davies_accuracy=1e-7) {
  if (!is.numeric(lambda) || any(!is.finite(lambda)) || any(lambda<=0))
    stop("Positive finite spectral weights are required.",call.=FALSE)
  if (length(q)!=1L || !is.numeric(q) || is.na(q))
    stop("The statistic must be numeric and nonmissing.",call.=FALSE)
  if (q<=0) return(1)
  if (!length(lambda)) return(0)
  if (q==Inf) return(0)
  scale <- max(lambda); q <- q/scale; lambda <- lambda/scale
  if (length(lambda)==1L) return(stats::pchisq(q,df=1L,lower.tail=FALSE))
  if (!requireNamespace("CompQuadForm",quietly=TRUE))
    stop("Install CompQuadForm or use spectral_method='simulation'.",call.=FALSE)
  result <- CompQuadForm::davies(q=q,lambda=lambda,lim=50000L,acc=davies_accuracy)
  if (result$ifault==0L && is.finite(result$Qq) &&
      result$Qq>=-davies_accuracy && result$Qq<=1+davies_accuracy)
    return(max(0,min(1,result$Qq)))
  fallback <- tryCatch(CompQuadForm::imhof(q=q,lambda=lambda,
    epsabs=davies_accuracy,epsrel=davies_accuracy,limit=10000L),
    error=function(e) NULL)
  if (is.null(fallback) || !is.finite(fallback$Qq) ||
      !is.finite(fallback$abserr) ||
      fallback$abserr > max(davies_accuracy, davies_accuracy*abs(fallback$Qq)) ||
      fallback$Qq < -davies_accuracy || fallback$Qq > 1+davies_accuracy)
    stop("Davies/Imhof did not meet the numerical accuracy criterion; ",
         "use direct spectral simulation and report its resolution.",call.=FALSE)
  max(0,min(1,fallback$Qq))
}

finite_draw_upper_tail <- function(observed, draws, alpha) {
  B <- length(draws)
  p_value <- (1+sum(draws>=observed))/(B+1)
  allowed <- floor(alpha*(B+1)-1+1e-12)
  critical <- if (allowed<0L) Inf else sort(draws)[B-allowed]
  list(p_value=p_value,critical_value=critical,reject=p_value<=alpha)
}

dti_spectral_quantile <- function(tail_function, lambda, alpha) {
  if (!length(unlist(lambda,use.names=FALSE))) return(0)
  high <- max(vapply(lambda,sum,numeric(1L)),1e-12)
  for (iteration in seq_len(100L)) {
    if (tail_function(high)<=alpha) break
    high <- high*2
  }
  if (tail_function(high)>alpha) stop("Unable to bracket spectral quantile.",
                                     call.=FALSE)
  stats::uniroot(function(x) tail_function(x)-alpha,c(0,high),
                 tol=max(1e-12,high*1e-8))$root
}

# Multiple profiles: the product maximum law is used ONLY for disjoint KNN sets.
# If overlapping targets are explicitly allowed, use Bonferroni on pointwise
# p-values, not a false independence assumption.
dti_field_spectral_reference <- function(
    components, method=c("davies","simulation"), number_of_draws=99999L,
    alpha=0.05, seed=1L, independent_targets=TRUE) {
  method <- match.arg(method)
  T <- components$statistics
  lambda <- components$eigenvalues
  L <- length(T)
  rank <- lengths(lambda)
  status <- ifelse(rank>0,"nondegenerate",
                    ifelse(T==0,"constant_features_no_evidence",
                           "zero_covariance_positive_statistic"))
  bad <- rank==0L & T>0
  if (any(bad)) warning(
    "Some profiles have zero estimated covariance but positive discrepancy; ",
    "their p-values and the global p-value are NA, not artificial zeros.",
    call.=FALSE)
  # Temporary zero statistics prevent an invalid automatic rejection while
  # retaining valid pointwise output for the other profiles.
  safe_T <- T; safe_T[bad] <- 0
  maximum_tail <- function(q) {
    tails <- vapply(lambda,function(z) weighted_chisquare_upper_tail(q,z),
                    numeric(1L))
    if (any(tails>=1)) return(1)
    -expm1(sum(log1p(-tails)))
  }
  if (method=="davies") {
    point <- vapply(seq_len(L),function(ell)
      weighted_chisquare_upper_tail(safe_T[ell],lambda[[ell]]),numeric(1L))
    point_critical <- vapply(seq_len(L),function(ell)
      dti_spectral_quantile(function(q)
        weighted_chisquare_upper_tail(q,lambda[[ell]]),lambda[ell],alpha),
      numeric(1L))
    if (independent_targets) {
      global <- maximum_tail(max(safe_T))
      critical <- dti_spectral_quantile(maximum_tail,lambda,alpha)
    } else {
      global <- min(1,L*min(point)); critical <- NA_real_
    }
  } else {
    B <- assert_scalar_integer(number_of_draws,"number_of_spectral_draws")
    draws <- with_preserved_seed(seed, {
      result <- matrix(0,B,L)
      # Batches keep memory bounded when B is large.
      for (ell in seq_len(L)) if (length(lambda[[ell]])) {
        for (start in seq.int(1L,B,by=2000L)) {
          ii <- seq.int(start,min(B,start+1999L))
          g <- matrix(stats::rnorm(length(ii)*rank[ell]),nrow=length(ii))
          result[ii,ell] <- as.vector((g^2)%*%lambda[[ell]])
        }
      }
      result
    })
    point <- point_critical <- numeric(L)
    for (ell in seq_len(L)) {
      tmp <- finite_draw_upper_tail(safe_T[ell],draws[,ell],alpha)
      point[ell] <- tmp$p_value; point_critical[ell] <- tmp$critical_value
    }
    if (independent_targets) {
      tmp <- finite_draw_upper_tail(max(safe_T),apply(draws,1L,max),alpha)
      global <- tmp$p_value; critical <- tmp$critical_value
    } else {
      global <- min(1,L*min(point)); critical <- NA_real_
    }
  }
  point[bad] <- NA_real_; point_critical[bad] <- NA_real_
  if (any(bad)) { global <- NA_real_; critical <- NA_real_ }
  list(pointwise_p_value=point,pointwise_critical_value=point_critical,
       global_p_value=global,global_critical_value=critical,status=status,
       combination=if (independent_targets) "maximum: independent limiting laws"
                   else "Bonferroni: overlapping neighbourhoods",
       method=method)
}


# ---- Whole-subject conversion and public analysis entry points -------------

# Parallelise independent subject transformations, not voxelwise hypothesis tests.
dti_encode_chunk <- function(job) {
  out <- t(vapply(seq_along(job$fields), function(i)
    dti_field_log_cholesky(job$fields[[i]],job$mask,
                           name=paste("subject",job$ids[i])),
    numeric(6L*length(job$mask))))
  list(rows=job$rows,coordinates=out)
}

dti_encode_subjects <- function(responses, ids, used, mask, n_cores, chunk_size) {
  groups <- split(seq_along(used), ceiling(seq_along(used)/chunk_size))
  jobs <- lapply(groups,function(ii)
    list(rows=ii,fields=responses[used[ii]],ids=ids[used[ii]],mask=mask))
  # A top-level worker avoids serialising an enclosing environment containing
  # all subject fields to every PSOCK worker.
  n_cores <- min(n_cores,length(jobs))
  if (n_cores>1L) {
    cl <- parallel::makePSOCKcluster(n_cores)
    on.exit(parallel::stopCluster(cl),add=TRUE)
    parallel::clusterExport(cl,c("dti_field_log_cholesky","dti_field_size",
                                 "dti_voxel_mask","spd3_log_cholesky"),
                            envir=environment(dti_field_log_cholesky))
    blocks <- parallel::parLapply(cl,jobs,dti_encode_chunk)
  } else blocks <- lapply(jobs,dti_encode_chunk)
  coordinates <- matrix(0,length(used),6L*length(mask))
  for (block in blocks) coordinates[block$rows,] <- block$coordinates
  coordinates
}

run_dti_test3_three_sample_knn <- function(
    data_adni, group, covariate_columns, target_profiles = NULL,
    knn_k = 10L, probe_provider = NULL, voxel_indices = NULL,
    expected_group_sizes = c(101L,29L,39L), group_levels = NULL,
    alpha = 0.05, spectral_method = c("davies","simulation"),
    number_of_spectral_draws = 99999L, require_disjoint_targets = TRUE,
    p_adjust_methods = c("BH","BY","holm"), n_cores = 1L, chunk_size = 8L,
    seed = 20260828L, output_prefix = NULL, verbose = TRUE,
    reference_scale = 1, random_directions = 32L, cut_angles = NULL,
    keep_features = FALSE, overwrite = FALSE) {
  alpha <- assert_probability(alpha)
  spectral_method <- match.arg(spectral_method)
  n_cores <- assert_scalar_integer(n_cores,"n_cores")
  chunk_size <- assert_scalar_integer(chunk_size,"chunk_size")
  seed <- assert_scalar_integer(seed,"seed",0L)
  number_of_spectral_draws <- assert_scalar_integer(number_of_spectral_draws,
                                                   "number_of_spectral_draws")
  if (spectral_method=="davies" &&
      !requireNamespace("CompQuadForm",quietly=TRUE))
    stop("Install CompQuadForm with install.packages('CompQuadForm'), or use ",
         "spectral_method='simulation'.",call.=FALSE)
  if (length(require_disjoint_targets)!=1L || is.na(require_disjoint_targets) ||
      !is.logical(require_disjoint_targets))
    stop("require_disjoint_targets must be TRUE or FALSE.",call.=FALSE)
  if (!is.character(p_adjust_methods) ||
      any(!p_adjust_methods %in% stats::p.adjust.methods))
    stop("Unknown p_adjust_methods.",call.=FALSE)
  if (!is.null(output_prefix)) {
    if (!is.character(output_prefix) || length(output_prefix)!=1L ||
        is.na(output_prefix) || !nzchar(output_prefix))
      stop("output_prefix must be a nonempty path prefix.",call.=FALSE)
    output_files <- paste0(output_prefix,c("_whole_field.csv","_profiles.csv",
      "_neighbours.csv","_cap_probabilities.csv","_result.rds","_settings.txt"))
    if (!isTRUE(overwrite) && any(file.exists(output_files)))
      stop("Output files already exist. Choose another prefix or set overwrite=TRUE.",
           call.=FALSE)
  }
  parsed <- extract_dti_data(data_adni)
  group_column <- if (is.character(group) && length(group)==1L &&
                       group %in% names(parsed$cova)) group else NULL
  if (!is.null(group_column) && group_column %in% covariate_columns)
    stop("The diagnostic group column must not be an adjustment covariate.",
         call.=FALSE)
  labels <- resolve_three_groups(group,parsed$cova,parsed$number_of_subjects,
                                  expected_group_sizes,group_levels)
  if (is.null(target_profiles)) {
    target_profiles <- make_reference_covariate_profile(parsed$cova,covariate_columns)
    target_source <- "Response-free empirical median/modal covariate profile"
  } else target_source <- "User-specified covariate profiles"
  covariates <- prepare_knn_covariates(parsed$cova,covariate_columns,target_profiles)
  knn <- make_groupwise_knn_sets(covariates$subject_design,covariates$target_design,
                                labels,knn_k,require_disjoint_targets)
  mask <- dti_voxel_mask(voxel_indices,parsed$number_of_voxels)
  if (is.null(probe_provider)) {
    probe_provider <- make_dti_default_probe_provider(
      parsed$number_of_voxels,reference_scale=reference_scale,
      random_directions=random_directions,cut_angles=cut_angles,seed=seed)
  }
  if (!inherits(probe_provider,"dti_lc_field_probe_provider"))
    stop("probe_provider must be a corrected whole-field LC provider, not an ",
         "old voxel-indexed/affine-invariant provider. Omit it for the default.",
         call.=FALSE)
  if (attr(probe_provider,"number_of_voxels") != parsed$number_of_voxels)
    stop("Reference and response fields have different voxel counts.",call.=FALSE)
  design <- probe_provider(mask)
  used <- knn$used_subject_indices
  counts <- as.integer(table(labels))
  gamma <- counts/sum(counts)
  if (knn$knn_k/min(counts)>0.4)
    warning("The smallest-group neighbourhood includes over 40% of that group; ",
            "the local null approximation may be poor.",call.=FALSE)
  if (isTRUE(verbose)) message(sprintf(
    "Whole-field LC test: %d subjects; %d voxels/object; %d selected subjects; ",
    parsed$number_of_subjects,length(mask),length(used)),
    sprintf("%d angular sets; q=%d; %d profile(s).",
            length(design$masses),knn$knn_k,length(knn$neighbours)))
  coordinates <- dti_encode_subjects(parsed$resp_all_voxels,parsed$id,used,mask,
                                     n_cores,chunk_size)
  features <- dti_field_cap_features(coordinates,design)
  if (features$varying_columns==0L)
    warning("All selected angular indicators are constant. The chosen reference ",
            "design gives no evidence; check prespecified physical units/scales.",
            call.=FALSE)
  index <- integer(parsed$number_of_subjects); index[used] <- seq_along(used)
  components <- three_group_knn_spectral_components(
    features$features,index,knn$neighbours,gamma,knn$knn_k)
  disjoint <- !nrow(knn$overlap) || all(knn$overlap$overlap_count==0L)
  reference <- dti_field_spectral_reference(components,spectral_method,
    number_of_spectral_draws,alpha,seed,independent_targets=disjoint)
  pointwise <- data.frame(target=seq_along(knn$neighbours),
    statistic=components$statistics,angular_discrepancy=components$discrepancies,
    critical_value=reference$pointwise_critical_value,
    p_value=reference$pointwise_p_value,
    spectral_rank=lengths(components$eigenvalues),
    covariance_trace=components$covariance_traces,status=reference$status)
  pointwise$reject_unadjusted <- pointwise$p_value<=alpha
  # These adjustments concern PROFILES only; there is no voxelwise p-value.
  for (method in unique(p_adjust_methods)) {
    adjusted <- stats::p.adjust(pointwise$p_value,method=method)
    pointwise[[paste0("p_",method)]] <- adjusted
    pointwise[[paste0("reject_",method)]] <- adjusted<=alpha
  }
  global <- data.frame(number_of_voxels=length(mask),
    number_of_targets=nrow(pointwise),max_statistic=max(pointwise$statistic),
    critical_value=reference$global_critical_value,
    p_value=reference$global_p_value,reject=reference$global_p_value<=alpha,
    combination=reference$combination)
  neighbours <- do.call(rbind,lapply(seq_along(knn$neighbours),function(ell)
    do.call(rbind,lapply(seq_len(3L),function(g) {
      ii <- knn$neighbours[[ell]][[g]]
      data.frame(target=ell,group=levels(labels)[g],subject_index=ii,
        id=as.character(parsed$id[ii]),neighbour_rank=seq_along(ii),
        distance=sqrt(rowSums(sweep(covariates$subject_design[ii,,drop=FALSE],
                                     2L,covariates$target_design[ell,],"-")^2)),
        neighbourhood_radius=knn$radii[ell,g])
    }))))
  cap_probabilities <- do.call(rbind,lapply(seq_along(knn$neighbours),function(ell)
    do.call(rbind,lapply(seq_len(3L),function(g) data.frame(
      target=ell,group=levels(labels)[g],features$metadata,
      probability=components$feature_means[[ell]][g,]/sqrt(design$masses))))))
  diagnostics <- list(
    metric="SUM of squared voxel log-Cholesky distances; no division by V",
    response_unit="one entire tensor field per subject",
    number_of_subjects=parsed$number_of_subjects,group_levels=levels(labels),
    group_sizes=counts,group_proportions=gamma,
    number_of_available_voxels=parsed$number_of_voxels,
    number_of_tested_voxels=length(mask),voxel_indices=mask,
    coordinate_dimension=6L*length(mask),used_subject_indices=used,
    number_of_used_subjects=length(used),knn_k=knn$knn_k,
    knn_fraction_of_each_group=knn$knn_k/counts,
    target_profiles=target_profiles,target_source=target_source,
    covariate_columns=covariate_columns,covariate_centers=covariates$centers,
    covariate_scales=covariates$scales,expanded_covariates=covariates$expanded_column_names,
    groupwise_knn_radii=knn$radii,target_neighbour_overlap=knn$overlap,
    probe_description=design$description,number_of_angular_sets=length(design$masses),
    number_of_varying_angular_sets=features$varying_columns,
    responses_equal_to_anchors=features$zero_distance_counts,
    spectral_method=spectral_method,
    number_of_spectral_draws=if(spectral_method=="simulation")
      number_of_spectral_draws else NA_integer_,
    alpha=alpha,seed=seed,n_cores_requested=n_cores,
    coordinate_matrix_mebibytes=as.numeric(object.size(coordinates))/1024^2,
    inference_scope=paste("Finite-set, whole-field angular comparisons;",
      "KNN spectral null is an asymptotic approximation, not exact at q=10."))
  result <- list(whole_field=global,pointwise=pointwise,neighbours=neighbours,
    cap_probabilities=cap_probabilities,eigenvalues=components$eigenvalues,
    diagnostics=diagnostics,probe_provider=probe_provider,
    session_info=utils::sessionInfo())
  if (isTRUE(keep_features)) result$features <- features$features
  class(result) <- "dti_test3_three_sample_knn"
  if (!is.null(output_prefix)) {
    dir.create(dirname(output_prefix),recursive=TRUE,showWarnings=FALSE)
    utils::write.csv(global,paste0(output_prefix,"_whole_field.csv"),row.names=FALSE)
    utils::write.csv(pointwise,paste0(output_prefix,"_profiles.csv"),row.names=FALSE)
    utils::write.csv(nighbours,paste0(output_prefix,"_neighbours.csv"),row.names=FALSE)
    utils::write.csv(cap_probabilities,paste0(output_prefix,"_cap_probabilities.csv"),
                     row.names=FALSE)
    saveRDS(result,paste0(output_prefix,"_result.rds"))
    writeLines(capture.output(str(diagnostics),print(result$session_info)),
               paste0(output_prefix,"_settings.txt"))
  }
  if (isTRUE(verbose)) print(result)
  result
}

print.dti_test3_three_sample_knn <- function(x, ...) {
  cat("Three-sample whole-field log-Cholesky angular test\n")
  cat("Subjects:",x$diagnostics$number_of_subjects,
      "  group sizes:",paste(x$diagnostics$group_sizes,collapse="/"),"\n")
  cat("Voxels per object:",x$diagnostics$number_of_tested_voxels,
      "  neighbours/group:",x$diagnostics$knn_k,"\n")
  print(x$whole_field,row.names=FALSE)
  cat("This is one field-level comparison, not a voxelwise significance map.\n")
  invisible(x)
}


# ---- ADNI preprocessing and one-call execution ------------------------------

# Apply the same nearPD rule as execute3_final.R to every subject and voxel.
prepare_test3_ydata <- function(responses, verbose = FALSE) {
  if (!requireNamespace("Matrix", quietly = TRUE))
    stop("Package 'Matrix' is required for tensor preprocessing.", call. = FALSE)
  lapply(seq_along(responses), function(i) {
    tensors <- responses[[i]]
    if (isTRUE(verbose)) message("Preparing subject ", i, "/", length(responses))
    lapply(seq_along(tensors), function(j) {
      if (det(tensors[[j]]) < 1e-12 ||
          min(eigen(tensors[[j]])$values) < 1e-12)
        as.matrix(Matrix::nearPD(tensors[[j]])$mat)
      else
        tensors[[j]]
    })
  })
}

# Select the same percentile-indexed covariate profile as execute3_final.R.
# The norm and index-selection expressions are deliberately preserved.
select_test3_adni_profile <- function(cova) {
  norm_vec <- unlist(lapply(seq_len(nrow(cova)), function(i)
    base::norm(as.matrix(cova[i, ]), "F")))
  ind_perc <- c(0.1, 0.5, 0.9)
  indices <- ceiling(length(norm_vec) * ind_perc)
  sorted_norm <- sort(norm_vec)
  ind_percentiles <- unlist(lapply(seq_along(indices), function(i)
    which(norm_vec == sorted_norm[indices[i]])[1]))
  cova[ind_percentiles[1], -18, drop = FALSE]
}

# Run the three-sample Test III with preprocessing integrated.
# The defaults match execute3_final.R. With probe_provider = NULL, fixed
# default probes are constructed. Optionally supply a provider created using
# make_dti_atlas_probe_provider() for externally specified reference fields.
# Supply target_profiles explicitly to
# use another profile, or pass extra arguments to the underlying test function.
# The input data_adni is not modified; only a local copy is preprocessed.
run_adni_test3 <- function(
    data_adni,
    target_profiles = NULL,
    knn_k = 10L,
    reference_scale = 1,
    voxel_indices = seq_len(40998L),
    expected_group_sizes = c(101L, 29L, 39L),
    spectral_method = "davies",
    n_cores = 1L,
    overwrite = FALSE,
    preprocessing_verbose = FALSE,
    probe_provider = NULL,
    ...) {
  if (is.null(data_adni$cova) || is.null(data_adni$resp_all_voxels))
    stop("data_adni must contain cova and resp_all_voxels.", call. = FALSE)
  if (!"Group" %in% names(data_adni$cova))
    stop("data_adni$cova must contain a 'Group' column.", call. = FALSE)

  group_variable <- data_adni$cova$Group
  adjustment_columns <- setdiff(names(data_adni$cova), "Group")

  if (is.null(target_profiles))
    target_profiles <- select_test3_adni_profile(data_adni$cova)

  prepared_data <- data_adni
  prepared_data$resp_all_voxels <- prepare_test3_ydata(
    data_adni$resp_all_voxels, verbose = preprocessing_verbose)

  run_dti_test3_three_sample_knn(
    data_adni = prepared_data,
    group = group_variable,
    covariate_columns = adjustment_columns,
    target_profiles = target_profiles,
    knn_k = knn_k,
    probe_provider = probe_provider,
    reference_scale = reference_scale,
    voxel_indices = voxel_indices,
    expected_group_sizes = expected_group_sizes,
    spectral_method = spectral_method,
    n_cores = n_cores,
    overwrite = overwrite,
    ...
  )
}
