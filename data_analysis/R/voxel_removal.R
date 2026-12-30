# =============================================================================
# ADNI diffusion-tensor preprocessing: remove voxels with small eigenvalues
# =============================================================================
#
# Purpose
# -------
# Starting from `data_final`, remove a voxel from EVERY subject whenever the
# minimum eigenvalue of that voxel's 3 x 3 tensor is below 1e-15 for AT LEAST
# ONE subject. All remaining voxels retain their original relative ordering.
#
# Input
# -----
# An .Rda file containing an object named `data_final` with:
#   data_final$cova            : subject-level covariate data frame
#   data_final$resp_all_voxels : list of subjects; each subject is a list of
#                                3 x 3 diffusion-tensor matrices by voxel
#
# Output
# ------
# An .Rda file containing `data_adni`, a list with:
#   id              : integer subject indices 1, ..., n
#   n               : number of subjects
#   v               : number of retained voxels
#   resp_all_voxels : subject-major list of retained tensors
#   cova            : original covariates, unchanged
#
# Optionally, a separate .Rda file containing `ind_to_remove` may be saved.
# No intermediate files are required.
#
# Example (run from the repository root):
#   source("data_analysis/R/voxel_removal_polished.R")
#   result <- preprocess_adni_voxels(
#     input_file = "data/data.adni.final.Rda",
#     output_file = "data/data.adni.final_removed.Rda",
#     removal_index_file = "data/index.remove.Rda"
#   )
#   length(result$ind_to_remove)
#
# =============================================================================

preprocess_adni_voxels <- function(
    input_file,
    output_file = "data.adni.final_removed.Rda",
    removal_index_file = NULL,
    verbose = TRUE) {

  # Load into a private environment so sourcing this script does not overwrite
  # existing objects in the caller's workspace.
  input_env <- new.env(parent = emptyenv())
  load(input_file, envir = input_env)
  if (!exists("data_final", envir = input_env, inherits = FALSE)) {
    stop("The input .Rda file must contain an object named 'data_final'.")
  }
  data_final <- get("data_final", envir = input_env, inherits = FALSE)

  # Preserve the original covariates and count subjects and original voxels.
  cov_data <- data_final$cova
  n <- length(data_final$resp_all_voxels)
  v <- length(data_final$resp_all_voxels[[1L]])

  # Transpose the nested list from subject-major to voxel-major ordering.
  # new_list[[j]][[i]] is the tensor at voxel j for subject i.
  new_list <- lapply(seq_len(v), function(j) {
    lapply(seq_len(n), function(i) {
      data_final$resp_all_voxels[[i]][[j]]
    })
  })

  # Original removal criterion:
  #   indicator_rm[j] = 1 if ANY subject's minimum tensor eigenvalue at
  #   voxel j is strictly smaller than 1e-15.
  #
  # IMPORTANT: Keep eigen(matrix)$values with its original defaults. In
  # particular, do not change the eigenvalue calculation to a different
  # method or change the strict inequality.
  indicator_rm <- rep(0, v)

  for (j in seq_len(v)) {
    emin <- unlist(lapply(seq_len(n), function(i) {
      min(eigen(new_list[[j]][[i]])$values)
    }))

    if (any(emin < 1e-15)) {
      indicator_rm[j] <- 1
    }

    # As in the original script, report the voxel index followed by the
    # indices of subjects whose tensors fail the eigenvalue criterion.
    if (isTRUE(verbose)) {
      print(c(j, which(emin < 1e-15)))
    }
  }

  ind_to_remove <- which(indicator_rm == 1)

  # Keep the surviving voxels in their original order. Explicit positive
  # indexing also handles the case where no voxels need to be removed.
  retained_indices <- which(indicator_rm == 0)
  y_data_rev <- new_list[retained_indices]
  v_new <- v - length(ind_to_remove)

  # Restore subject-major ordering for the downstream Test I/II/III scripts.
  # y_data[[i]][[j]] is subject i's tensor at retained voxel j.
  y_data <- lapply(seq_len(n), function(i) {
    lapply(seq_len(v_new), function(j) {
      y_data_rev[[j]][[i]]
    })
  })

  # Preserve the structure and field names of the original output object.
  data_adni <- list(
    id = seq_len(n),
    n = n,
    v = v_new,
    resp_all_voxels = y_data,
    cova = cov_data
  )

  save(data_adni, file = output_file)

  # The removal-index file is optional; the original script saved this object
  # separately, but no reload is needed for the preprocessing calculation.
  if (!is.null(removal_index_file)) {
    save(ind_to_remove, file = removal_index_file)
  }

  if (isTRUE(verbose)) {
    message("Original voxels: ", v,
            "; removed: ", length(ind_to_remove),
            "; retained: ", v_new)
    message("Saved preprocessed data to: ", output_file)
  }

  invisible(list(
    data_adni = data_adni,
    ind_to_remove = ind_to_remove,
    retained_indices = retained_indices
  ))
}
