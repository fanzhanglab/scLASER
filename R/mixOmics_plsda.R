#' PLS-DA on the neighborhood abundance matrix
#'
#' @description
#' Fits a partial least squares discriminant analysis ([mixOmics::plsda()])
#' that separates the classes in a metadata column (by default cell types)
#' using the neighborhood abundance matrix in `object@NAM_matrix`, and stores
#' the latent variables (component scores) in `object@plsda_LV`.
#'
#' @details
#' If `multilevel_var` is given, the within-unit variation is extracted with
#' [mixOmics::withinVariation()] before fitting, which removes differences
#' between repeated-measures units (for example samples).
#'
#' If `cv_longitudinal = TRUE`, the number of components is chosen by
#' subject-wise cross-validation: subjects (with all their visits) are split
#' into `cv_K` folds, stratified by class; for 1 to `cv_max_ncomp` components
#' the balanced error rate (BER) of maximum-distance predictions on the
#' held-out folds is computed; the final model is fitted on all cells with the
#' number of components that minimises the BER. Otherwise `ncomp` components
#' are used.
#'
#' @param object A [scLASER][scLASER-class] object with `NAM_matrix` (from
#'   [association_nam_scLASER()]) row-aligned with `metadata`.
#' @param response_var Character. Column of `object@metadata` with the class
#'   labels.
#' @param multilevel_var Optional character. Column of `object@metadata`
#'   identifying repeated-measures units, such as `"sample_id"`. `NULL` skips
#'   the multilevel step.
#' @param ncomp Integer. Number of components, and the upper limit for
#'   cross-validation.
#' @param cv_longitudinal Logical. Choose the number of components by
#'   subject-wise cross-validation (see Details).
#' @param cv_subject_var Character. Column of `object@metadata` identifying
#'   subjects for the cross-validation folds.
#' @param cv_K Integer. Number of cross-validation folds.
#' @param cv_max_ncomp Integer. Largest number of components evaluated in
#'   cross-validation; values above `ncomp` are reduced to `ncomp`.
#' @param cv_seed Optional integer seed for the fold assignment. `NULL` uses
#'   the current random number stream.
#' @param ... Further arguments passed to [mixOmics::plsda()] for the final
#'   fit.
#'
#' @return The input object with `object@plsda_LV` set to the PLS-DA
#'   component scores, a numeric matrix with one row per cell and one column
#'   per component.
#'
#' @references Rohart F, Gautier B, Singh A, Le Cao K-A (2017). mixOmics: an
#'   R package for 'omics feature selection and multiple data integration.
#'   *PLoS Computational Biology* 13(11), e1005752.
#'   \doi{10.1371/journal.pcbi.1005752}
#'
#' @seealso [association_nam_scLASER()], [getROC_patientBootstrap()].
#' @export
#' @importFrom mixOmics plsda withinVariation
#'
#' @examples
#' \donttest{
#' meta <- generate_dummy_data(
#'   n_cells = 20, n_major_cell_types = 3, n_minor_cell_types = 1,
#'   n_individuals = 10, time_points = 2, seed = 1
#' )
#' set.seed(1)
#' pcs <- generate_pseudo_pcs_time(meta, n_pcs = 10, cluster_pcs = 1:10,
#'                                 cluster_ratio = 0.8)
#' obj <- scLASER(metadata = meta, pcs = pcs)
#' obj <- run_harmony(obj, batch_col = "sample_id", plot_convergence = FALSE)
#' obj@metadata$disease <- as.numeric(obj@metadata$disease)
#' obj <- association_nam_scLASER(
#'   obj, test_var = "disease", samplem_key = "sample_id",
#'   graph_use = "RNA_nn", n_pcs = 5, Nnull = 50, verbose = FALSE
#' )
#'
#' obj <- mixOmics_plsda(obj, response_var = "cell_type", ncomp = 2)
#' head(obj@plsda_LV)
#' }
mixOmics_plsda <- function(object,
                           response_var    = "cell_type",
                           multilevel_var  = NULL,
                           ncomp           = 2,
                           cv_longitudinal = FALSE,
                           cv_subject_var  = "subject_id",
                           cv_K            = 5,
                           cv_max_ncomp    = ncomp,
                           cv_seed         = NULL,
                           ...) {

  stopifnot(inherits(object, "scLASER"))

  ## 1. Feature matrix from NAM_matrix ----
  X <- object@NAM_matrix
  if (is.null(X)) {
    stop(
      "object@NAM_matrix is NULL. ",
      "Please compute NAM_matrix before calling mixOmics_plsda()."
    )
  }
  X <- as.matrix(X)

  ## 2. Response from metadata ----
  meta <- object@metadata
  if (!response_var %in% colnames(meta)) {
    stop("response_var '", response_var, "' not found in object@metadata.")
  }
  Y <- factor(meta[[response_var]])

  if (nrow(X) != nrow(meta)) {
    stop(
      "Number of rows in NAM_matrix (", nrow(X),
      ") does not match number of rows in metadata (", nrow(meta), ")."
    )
  }

  ## 3. Optional multilevel design (withinVariation) ----
  if (!is.null(multilevel_var)) {
    if (!multilevel_var %in% colnames(meta)) {
      stop("multilevel_var '", multilevel_var,
           "' not found in object@metadata.")
    }
    design <- data.frame(sample = meta[[multilevel_var]])
    X <- withinVariation(X, design = design)
  }

  ## 4. Optional subject-wise longitudinal CV ----
  if (isTRUE(cv_longitudinal)) {
    if (!cv_subject_var %in% colnames(meta)) {
      stop("cv_subject_var '", cv_subject_var,
           "' not found in object@metadata.")
    }

    # Prepare subject-level table (unique (subject, class) combinations)
    subj_df <- meta[, c(cv_subject_var, response_var)]
    subj_df <- subj_df[!duplicated(subj_df), , drop = FALSE]

    # Randomize order of subjects for fold assignment
    if (!is.null(cv_seed)) {
      set.seed(cv_seed)
    }
    subj_df <- subj_df[sample(nrow(subj_df)), , drop = FALSE]

    # Build fold IDs, stratified by response class
    K <- cv_K
    fold_id <- integer(nrow(subj_df))
    for (cls in unique(subj_df[[response_var]])) {
      idx_cls <- which(subj_df[[response_var]] == cls)
      fold_id[idx_cls] <- rep(seq_len(K), length.out = length(idx_cls))
    }

    # List of subject IDs per fold
    subject_folds <- split(subj_df[[cv_subject_var]], fold_id)

    # Convert subject folds to row index folds (longitudinal, all visits)
    index_folds <- lapply(subject_folds, function(subj_grp) {
      which(meta[[cv_subject_var]] %in% subj_grp)
    })

    # Balanced error rate per number of components
    max_ncomp <- min(cv_max_ncomp, ncomp)
    n         <- nrow(X)
    classes   <- levels(Y)
    ber_cv    <- numeric(max_ncomp)

    for (nc in seq_len(max_ncomp)) {
      class_err_sum <- setNames(numeric(length(classes)), classes)
      class_n_sum   <- setNames(numeric(length(classes)), classes)

      for (fold in seq_along(index_folds)) {
        test_idx  <- index_folds[[fold]]
        train_idx <- setdiff(seq_len(n), test_idx)

        fit_fold <- plsda(
          X[train_idx, , drop = FALSE],
          Y[train_idx],
          ncomp = nc
        )

        pred <- stats::predict(
          fit_fold,
          X[test_idx, , drop = FALSE],
          dist = "max.dist"
        )

        # Safely select available component
        ncomp_fit <- length(pred$class)
        ncomp_use <- min(nc, ncomp_fit)

        y_pred <- pred$class[[ncomp_use]]
        y_true <- Y[test_idx]

        for (cls in classes) {
          idx_cls_fold <- which(y_true == cls)
          if (length(idx_cls_fold) == 0) next

          err <- mean(y_pred[idx_cls_fold] != y_true[idx_cls_fold])
          class_err_sum[cls] <- class_err_sum[cls] + err * length(idx_cls_fold)
          class_n_sum[cls]   <- class_n_sum[cls]   + length(idx_cls_fold)
        }
      }

      class_err   <- class_err_sum / class_n_sum
      ber_cv[nc]  <- mean(class_err, na.rm = TRUE)
    }

    opt_ncomp <- which.min(ber_cv)

    fit <- plsda(X, Y, ncomp = opt_ncomp, ...)

    # Latent variables (scores): n_cells x ncomp
    LV <- fit$variates$X
    object@plsda_LV <- as.matrix(LV)
    return(object)
  } else {
    fit <- plsda(X, Y, ncomp = ncomp, ...)

    # Latent variables (scores): n_cells x ncomp
    LV <- fit$variates$X
    object@plsda_LV <- as.matrix(LV)
    return(object)
  }


}

