#' Estimate NAM PCs for held-out patients by cross-validation
#'
#' Estimates NAM principal components (NAM PCs) from Harmony-corrected
#' embeddings using patient-level cross-validation. The function operates
#' directly on a \code{\linkS4class{scLASER}} object and uses the
#' \code{harmony}, \code{nam_pcs}, and \code{metadata} slots.
#'
#' Patients are randomly assigned to cross-validation folds so that all cells
#' from the same patient remain in the same fold. For each fold, a linear
#' mapping from Harmony embeddings to NAM PCs is estimated using the training
#' patients and then applied to cells from the held-out patients. This produces
#' an out-of-fold estimated NAM PC value for every cell.
#'
#' The function also calculates fold-specific prediction performance metrics,
#' including Pearson correlation, root mean squared error (RMSE), and mean
#' absolute error (MAE) for each NAM PC.
#'
#' @param object A \code{\linkS4class{scLASER}} object containing non-NULL
#'   \code{harmony} and \code{nam_pcs} slots and a populated
#'   \code{metadata} slot. Rows of \code{object@harmony},
#'   \code{object@nam_pcs}, and \code{object@metadata} must correspond to the
#'   same cells in the same order and must have identical row names.
#'
#' @param patient_var Character string specifying the column in
#'   \code{object@metadata} containing patient or subject identifiers.
#'   All cells belonging to the same patient are assigned to the same
#'   cross-validation fold. Default is \code{"Patient"}.
#'
#' @param nfolds Integer specifying the number of patient-level
#'   cross-validation folds. The number of unique patients must be at least
#'   \code{nfolds}. Default is \code{5}.
#'
#' @param seed Integer random seed used when shuffling patients before
#'   assigning them to cross-validation folds. Default is \code{2020}.
#'
#' @param add_intercept Logical indicating whether an intercept should be
#'   included in the linear mapping from Harmony embeddings to NAM PCs.
#'   Default is \code{TRUE}.
#'
#' @return A named list containing:
#' \describe{
#'   \item{\code{estimated_nam}}{
#'     A numeric matrix containing out-of-fold estimated NAM PCs for every
#'     cell. The dimensions and dimnames match \code{object@nam_pcs}.
#'   }
#'   \item{\code{patient_folds}}{
#'     A data.frame containing each patient identifier and its assigned
#'     cross-validation fold.
#'   }
#'   \item{\code{cell_fold}}{
#'     A named integer vector giving the cross-validation fold assigned to
#'     each cell. Names correspond to cell IDs.
#'   }
#'   \item{\code{fold_metrics}}{
#'     A data.frame containing fold-specific prediction metrics for each
#'     NAM PC, including Pearson correlation, RMSE, MAE, and the numbers of
#'     training/test patients and cells.
#'   }
#'   \item{\code{projection_matrices}}{
#'     A list containing the fitted Harmony-to-NAM projection matrix from
#'     each cross-validation fold.
#'   }
#' }
#'
#' @details
#' Cross-validation is performed at the patient level rather than the cell
#' level to prevent cells from the same patient from appearing in both the
#' training and test sets. This helps avoid information leakage when
#' evaluating how well NAM PCs can be estimated for unseen patients.
#'
#' For each fold, the function estimates a multivariate linear mapping of the
#' form:
#'
#' \deqn{NAM = Harmony \times B}
#'
#' or, when \code{add_intercept = TRUE},
#'
#' \deqn{NAM = \beta_0 + Harmony \times B}
#'
#' where \eqn{B} is estimated using cells from patients in the training set.
#' The fitted mapping is then applied to Harmony embeddings from held-out
#' patients to obtain out-of-fold NAM PC estimates.
#'
#' @seealso [association_nam_scLASER()] for the NAM PCs,
#'   [getROC_patientBootstrap()], which uses the estimates.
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
#' rownames(pcs) <- rownames(meta)
#' obj <- scLASER(metadata = meta, pcs = pcs)
#' obj <- run_harmony(obj, batch_col = "sample_id", plot_convergence = FALSE)
#' obj@metadata$disease <- as.numeric(obj@metadata$disease)
#' obj <- association_nam_scLASER(
#'   obj, test_var = "disease", samplem_key = "sample_id",
#'   graph_use = "RNA_nn", n_pcs = 5, Nnull = 50, verbose = FALSE
#' )
#'
#' cv <- getEstimatedNAM_CV(obj, patient_var = "subject_id", nfolds = 5)
#' head(cv$fold_metrics)
#' cv$patient_folds
#' }
#'
#' @export
getEstimatedNAM_CV <- function(
    object,
    patient_var = "Patient",
    nfolds = 5,
    seed = 2020,
    add_intercept = TRUE
) {


  if (!inherits(object, "scLASER")) {
    stop("object must be a scLASER object.")
  }


  if (is.null(object@harmony)) {
    stop("object@harmony is NULL.")
  }

  if (is.null(object@nam_pcs)) {
    stop("object@nam_pcs is NULL.")
  }

  if (nrow(object@metadata) == 0) {
    stop("object@metadata is empty.")
  }


  if (!patient_var %in% colnames(object@metadata)) {
    stop(
      "Patient variable not found in object@metadata: ",
      patient_var
    )
  }


  if (
    nrow(object@harmony) != nrow(object@nam_pcs) ||
    nrow(object@harmony) != nrow(object@metadata)
  ) {
    stop(
      "object@harmony, object@nam_pcs, and object@metadata ",
      "must have the same number of rows."
    )
  }


  if (
    is.null(rownames(object@harmony)) ||
    is.null(rownames(object@nam_pcs)) ||
    is.null(rownames(object@metadata))
  ) {
    stop(
      "object@harmony, object@nam_pcs, and object@metadata ",
      "must all have cell IDs as row names."
    )
  }

  if (!identical(
    rownames(object@harmony),
    rownames(object@nam_pcs)
  )) {
    stop(
      "Row names of object@harmony and object@nam_pcs ",
      "are not identical."
    )
  }

  if (!identical(
    rownames(object@harmony),
    rownames(object@metadata)
  )) {
    stop(
      "Row names of object@harmony and object@metadata ",
      "are not identical."
    )
  }


  if (!is.matrix(object@harmony)) {
    stop("object@harmony must be a matrix.")
  }

  if (!is.matrix(object@nam_pcs)) {
    stop("object@nam_pcs must be a matrix.")
  }

  if (!is.numeric(object@harmony)) {
    stop("object@harmony must be numeric.")
  }

  if (!is.numeric(object@nam_pcs)) {
    stop("object@nam_pcs must be numeric.")
  }


  if (anyNA(object@metadata[[patient_var]])) {
    stop(
      "Missing patient IDs were found in object@metadata[['",
      patient_var,
      "']]."
    )
  }

  if (
    length(unique(object@metadata[[patient_var]])) <
    nfolds
  ) {
    stop(
      "Number of patients must be at least equal to nfolds."
    )
  }


  set.seed(seed)

  patient_folds <- data.frame(
    Patient = sample(
      unique(
        as.character(
          object@metadata[[patient_var]]
        )
      ),
      replace = FALSE
    ),
    stringsAsFactors = FALSE
  )

  patient_folds$fold <- rep(
    seq_len(nfolds),
    length.out = nrow(patient_folds)
  )


  cell_fold <- setNames(
    patient_folds$fold,
    patient_folds$Patient
  )[
    as.character(
      object@metadata[[patient_var]]
    )
  ]

  cell_fold <- unname(cell_fold)

  if (anyNA(cell_fold)) {
    stop(
      "Some cells could not be assigned to a fold."
    )
  }


  estimated_nam <- matrix(
    NA_real_,
    nrow = nrow(object@nam_pcs),
    ncol = ncol(object@nam_pcs),
    dimnames = dimnames(object@nam_pcs)
  )

  fold_metrics <- vector(
    mode = "list",
    length = nfolds
  )

  projection_matrices <- vector(
    mode = "list",
    length = nfolds
  )


  for (fold_i in seq_len(nfolds)) {

    message(
      "Processing fold ",
      fold_i,
      " of ",
      nfolds
    )


    test_index <- which(
      cell_fold == fold_i
    )

    train_index <- which(
      cell_fold != fold_i
    )

    if (
      length(test_index) == 0 ||
      length(train_index) == 0
    ) {
      stop(
        "Fold ",
        fold_i,
        " contains an empty training or test set."
      )
    }


    if (add_intercept) {

      projection_matrices[[fold_i]] <- qr.solve(
        cbind(
          intercept = 1,
          object@harmony[
            train_index,
            ,
            drop = FALSE
          ]
        ),
        object@nam_pcs[
          train_index,
          ,
          drop = FALSE
        ]
      )

      estimated_nam[
        test_index,
      ] <- cbind(
        intercept = 1,
        object@harmony[
          test_index,
          ,
          drop = FALSE
        ]
      ) %*%
        projection_matrices[[fold_i]]

    } else {

      projection_matrices[[fold_i]] <- qr.solve(
        object@harmony[
          train_index,
          ,
          drop = FALSE
        ],
        object@nam_pcs[
          train_index,
          ,
          drop = FALSE
        ]
      )


      estimated_nam[
        test_index,
      ] <- object@harmony[
        test_index,
        ,
        drop = FALSE
      ] %*%
        projection_matrices[[fold_i]]
    }


    fold_metrics[[fold_i]] <- data.frame(

      fold = fold_i,

      NAM_PC = colnames(
        object@nam_pcs
      ),

      correlation = vapply(
        seq_len(
          ncol(object@nam_pcs)
        ),
        function(j) {

          suppressWarnings(
            stats::cor(
              object@nam_pcs[
                test_index,
                j
              ],
              estimated_nam[
                test_index,
                j
              ],
              use = "complete.obs"
            )
          )
        },
        numeric(1)
      ),

      RMSE = vapply(
        seq_len(
          ncol(object@nam_pcs)
        ),
        function(j) {

          sqrt(
            mean(
              (
                estimated_nam[
                  test_index,
                  j
                ] -
                  object@nam_pcs[
                    test_index,
                    j
                  ]
              )^2,
              na.rm = TRUE
            )
          )
        },
        numeric(1)
      ),

      MAE = vapply(
        seq_len(
          ncol(object@nam_pcs)
        ),
        function(j) {

          mean(
            abs(
              estimated_nam[
                test_index,
                j
              ] -
                object@nam_pcs[
                  test_index,
                  j
                ]
            ),
            na.rm = TRUE
          )
        },
        numeric(1)
      ),

      n_train_patients =
        length(
          unique(
            object@metadata[
              train_index,
              patient_var
            ]
          )
        ),

      n_test_patients =
        length(
          unique(
            object@metadata[
              test_index,
              patient_var
            ]
          )
        ),

      n_train_cells =
        length(train_index),

      n_test_cells =
        length(test_index),

      stringsAsFactors = FALSE
    )


    rm(
      train_index,
      test_index
    )

    gc(verbose = FALSE)
  }


  if (anyNA(estimated_nam)) {
    stop(
      "The estimated NAM matrix still contains missing values. ",
      "Some cells may not have received an out-of-fold prediction."
    )
  }


  fold_metrics <- do.call(
    rbind,
    fold_metrics
  )

  rownames(fold_metrics) <- NULL


  return(
    list(
      estimated_nam = estimated_nam,

      patient_folds = patient_folds,

      cell_fold = setNames(
        cell_fold,
        rownames(object@metadata)
      ),

      fold_metrics = fold_metrics,

      projection_matrices = projection_matrices
    )
  )
}