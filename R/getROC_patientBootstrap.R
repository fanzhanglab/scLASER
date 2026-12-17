#' ROC analysis of a cell type with patient-level bootstrap confidence
#' intervals
#'
#' Evaluates the ability of an estimated NAM principal component to
#' distinguish a specified cell type from all other cell types using
#' logistic regression and patient-level cluster bootstrap resampling.
#'
#' The function operates directly on a \code{\linkS4class{scLASER}} object
#' and the output returned by \code{getEstimatedNAM_CV()}. Cell type and
#' patient information are obtained from \code{object@metadata}, while the
#' predictor is taken from \code{estimatedNAM_CV$estimated_nam}.
#'
#' Bootstrap resampling is performed at the patient level so that all cells
#' from a patient are resampled together. Patients sampled multiple times are
#' represented using integer frequency weights rather than by physically
#' duplicating their cells, reducing memory usage for large single-cell
#' datasets.
#'
#' @param object A \code{\linkS4class{scLASER}} object containing a populated
#'   \code{metadata} slot. Rows of \code{object@metadata} must correspond to
#'   the rows of \code{estimatedNAM_CV$estimated_nam}.
#'
#' @param estimatedNAM_CV A named list returned by
#'   \code{getEstimatedNAM_CV()}. The list must contain an
#'   \code{estimated_nam} element consisting of a numeric matrix of
#'   out-of-fold estimated NAM PCs.
#'
#' @param cellType_want Character string specifying the cell type to treat as
#'   the positive class. Cells matching this value are coded as 1 and all
#'   remaining cell types are coded as 0.
#'
#' @param cell_type_var Character string specifying the column in
#'   \code{object@metadata} containing cell-type annotations.
#'   Default is \code{"cell_type"}.
#'
#' @param patient_var Character string specifying the column in
#'   \code{object@metadata} containing patient or subject identifiers.
#'   Bootstrap resampling is performed at this level.
#'   Default is \code{"Patient"}.
#'
#' @param pc Character string specifying the estimated NAM PC to use as the
#'   predictor. The value must correspond to a column of
#'   \code{estimatedNAM_CV$estimated_nam}. Names such as \code{"PC1"} and
#'   \code{"NAM_PC1"} are automatically reconciled when possible.
#'   Default is \code{"PC1"}.
#'
#' @param nboot Integer specifying the number of patient-level bootstrap
#'   iterations used to estimate the confidence interval for the AUC.
#'   Default is \code{2000}.
#'
#' @param seed Integer random seed used for patient-level bootstrap
#'   resampling. Default is \code{2020}.
#'
#' @return A named list containing:
#' \describe{
#'   \item{\code{roc_obj}}{
#'     A \code{roc} object returned by \code{pROC::roc()} for the observed
#'     data.
#'   }
#'   \item{\code{auc}}{
#'     Numeric value giving the observed area under the ROC curve.
#'   }
#'   \item{\code{ci.auc}}{
#'     Named numeric vector containing the lower 95 percent bootstrap
#'     confidence limit, observed AUC estimate, and upper 95 percent
#'     bootstrap confidence limit.
#'   }
#'   \item{\code{auc_boot}}{
#'     Numeric vector containing valid AUC estimates from the patient-level
#'     bootstrap iterations.
#'   }
#'   \item{\code{model}}{
#'     The fitted logistic regression model for the observed data.
#'   }
#'   \item{\code{n_patients}}{
#'     Number of unique patients included in the analysis.
#'   }
#'   \item{\code{n_cells}}{
#'     Number of cells included after removing incomplete observations.
#'   }
#'   \item{\code{n_positive_cells}}{
#'     Number of cells belonging to the requested cell type.
#'   }
#'   \item{\code{n_negative_cells}}{
#'     Number of cells not belonging to the requested cell type.
#'   }
#'   \item{\code{n_valid_boot}}{
#'     Number of bootstrap iterations that produced valid AUC estimates.
#'   }
#'   \item{\code{cell_type}}{
#'     The cell type used as the positive class.
#'   }
#'   \item{\code{cell_type_var}}{
#'     Metadata column used for cell-type annotations.
#'   }
#'   \item{\code{patient_var}}{
#'     Metadata column used for patient identifiers.
#'   }
#'   \item{\code{pc}}{
#'     The resolved estimated NAM PC column used in the analysis.
#'   }
#'   \item{\code{requested_pc}}{
#'     The NAM PC name originally supplied to the \code{pc} argument.
#'   }
#' }
#'
#'
#' @seealso [getEstimatedNAM_CV()], [pROC::roc()].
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
#' roc_res <- getROC_patientBootstrap(
#'   obj,
#'   estimatedNAM_CV = cv,
#'   cellType_want = "A",
#'   cell_type_var = "cell_type",
#'   patient_var = "subject_id",
#'   pc = "PC1",
#'   nboot = 100
#' )
#' roc_res$ci.auc
#' }
#'
#' @export
getROC_patientBootstrap <- function(
    object,
    estimatedNAM_CV,
    cellType_want,
    cell_type_var = "cell_type",
    patient_var = "Patient",
    pc = "PC1",
    nboot = 2000,
    seed = 2020
) {


  if (!inherits(object, "scLASER")) {
    stop("object must be a scLASER object.")
  }

  if (nrow(object@metadata) == 0) {
    stop("object@metadata is empty.")
  }


  if (!is.list(estimatedNAM_CV)) {
    stop(
      "estimatedNAM_CV must be the list returned by ",
      "getEstimatedNAM_CV()."
    )
  }

  if (!"estimated_nam" %in% names(estimatedNAM_CV)) {
    stop(
      "estimatedNAM_CV does not contain an ",
      "'estimated_nam' element."
    )
  }

  if (!is.matrix(estimatedNAM_CV$estimated_nam)) {
    stop(
      "estimatedNAM_CV$estimated_nam must be a matrix."
    )
  }


  if (!cell_type_var %in% colnames(object@metadata)) {
    stop(
      "Cell type variable not found in object@metadata: ",
      cell_type_var
    )
  }

  if (!patient_var %in% colnames(object@metadata)) {
    stop(
      "Patient variable not found in object@metadata: ",
      patient_var
    )
  }


  if (
    nrow(estimatedNAM_CV$estimated_nam) !=
    nrow(object@metadata)
  ) {
    stop(
      "estimatedNAM_CV$estimated_nam and object@metadata ",
      "must have the same number of rows."
    )
  }

  if (
    is.null(rownames(estimatedNAM_CV$estimated_nam)) ||
    is.null(rownames(object@metadata))
  ) {
    stop(
      "estimatedNAM_CV$estimated_nam and object@metadata ",
      "must both have cell IDs as row names."
    )
  }

  if (!identical(
    rownames(estimatedNAM_CV$estimated_nam),
    rownames(object@metadata)
  )) {
    stop(
      "Row names of estimatedNAM_CV$estimated_nam and ",
      "object@metadata are not identical."
    )
  }


  if (is.null(
    colnames(estimatedNAM_CV$estimated_nam)
  )) {
    stop(
      "estimatedNAM_CV$estimated_nam must have column names."
    )
  }

  pc_original <- pc

  if (
    !pc %in%
    colnames(estimatedNAM_CV$estimated_nam)
  ) {

    if (
      startsWith(pc, "NAM_") &&
      sub("^NAM_", "", pc) %in%
      colnames(estimatedNAM_CV$estimated_nam)
    ) {

      pc <- sub("^NAM_", "", pc)

    } else if (
      paste0("NAM_", pc) %in%
      colnames(estimatedNAM_CV$estimated_nam)
    ) {

      pc <- paste0("NAM_", pc)

    } else {

      stop(
        "NAM PC '",
        pc_original,
        "' was not found in ",
        "estimatedNAM_CV$estimated_nam.\n",
        "Available PCs: ",
        paste(
          colnames(
            estimatedNAM_CV$estimated_nam
          ),
          collapse = ", "
        )
      )
    }
  }


  if (
    !cellType_want %in%
    object@metadata[[cell_type_var]]
  ) {
    stop(
      "Cell type '",
      cellType_want,
      "' was not found in object@metadata[['",
      cell_type_var,
      "']]."
    )
  }


  complete_index <- which(
    !is.na(
      object@metadata[[patient_var]]
    ) &
      !is.na(
        object@metadata[[cell_type_var]]
      ) &
      is.finite(
        estimatedNAM_CV$estimated_nam[, pc]
      )
  )

  if (length(complete_index) == 0) {
    stop(
      "No complete observations are available."
    )
  }


  cell_type_outcome <- as.integer(
    object@metadata[
      complete_index,
      cell_type_var
    ] == cellType_want
  )

  if (
    length(unique(cell_type_outcome)) < 2
  ) {
    stop(
      "The selected cell type does not produce ",
      "both outcome classes."
    )
  }


  patient_ids <- as.character(
    object@metadata[
      complete_index,
      patient_var
    ]
  )

  patients <- unique(patient_ids)

  if (length(patients) < 2) {
    stop(
      "At least two patients are required."
    )
  }


  model_data <- data.frame(
    cellType = cell_type_outcome,
    NAM_PC = estimatedNAM_CV$estimated_nam[
      complete_index,
      pc
    ]
  )

  mod <- stats::glm(
    cellType ~ NAM_PC,
    data = model_data,
    family = stats::binomial()
  )


  predicted_probability <- stats::predict(
    mod,
    type = "response"
  )


  roc_obj <- pROC::roc(
    response = cell_type_outcome,
    predictor = predicted_probability,
    quiet = TRUE
  )

  auc_obs <- as.numeric(
    pROC::auc(roc_obj)
  )


  weighted_auc <- function(
    response,
    predictor,
    weights,
    direction
  ) {

    keep <- (
      is.finite(predictor) &
        is.finite(weights) &
        weights > 0
    )

    response <- response[keep]
    predictor <- predictor[keep]
    weights <- weights[keep]

    if (
      length(unique(response)) < 2
    ) {
      return(NA_real_)
    }

    order_index <- order(
      predictor
    )

    response <- response[
      order_index
    ]

    predictor <- predictor[
      order_index
    ]

    weights <- weights[
      order_index
    ]

    score_rle <- rle(
      predictor
    )

    score_group <- rep(
      seq_along(score_rle$lengths),
      score_rle$lengths
    )

    positive_weight <- rowsum(
      weights *
        as.integer(response == 1),
      group = score_group,
      reorder = FALSE
    )[, 1]

    negative_weight <- rowsum(
      weights *
        as.integer(response == 0),
      group = score_group,
      reorder = FALSE
    )[, 1]

    total_positive <- sum(
      positive_weight
    )

    total_negative <- sum(
      negative_weight
    )

    if (
      total_positive == 0 ||
      total_negative == 0
    ) {
      return(NA_real_)
    }

    cumulative_negative_before <- c(
      0,
      head(
        cumsum(negative_weight),
        -1
      )
    )

    auc_value <- sum(
      positive_weight *
        (
          cumulative_negative_before +
            0.5 * negative_weight
        )
    ) /
      (
        total_positive *
          total_negative
      )

    if (direction == ">") {
      auc_value <- 1 - auc_value
    }

    auc_value
  }


  set.seed(seed)

  auc_boot <- rep(
    NA_real_,
    nboot
  )


  patient_index <- match(
    patient_ids,
    patients
  )


  design_matrix <- cbind(
    intercept = 1,
    NAM_PC = estimatedNAM_CV$estimated_nam[
      complete_index,
      pc
    ]
  )


  for (b in seq_len(nboot)) {

    if (
      b == 1 ||
      b %% 100 == 0 ||
      b == nboot
    ) {
      message(
        "Bootstrap ",
        b,
        " of ",
        nboot
      )
    }


    sampled_patient_counts <- tabulate(
      sample.int(
        n = length(patients),
        size = length(patients),
        replace = TRUE
      ),
      nbins = length(patients)
    )


    bootstrap_weights <- sampled_patient_counts[
      patient_index
    ]


    if (
      !any(
        bootstrap_weights[
          cell_type_outcome == 0
        ] > 0
      ) ||
      !any(
        bootstrap_weights[
          cell_type_outcome == 1
        ] > 0
      )
    ) {
      next
    }


    mod_boot <- try(
      suppressWarnings(
        stats::glm.fit(
          x = design_matrix,
          y = cell_type_outcome,
          weights = bootstrap_weights,
          family = stats::binomial()
        )
      ),
      silent = TRUE
    )

    if (
      inherits(mod_boot, "try-error") ||
      any(!is.finite(mod_boot$coefficients))
    ) {
      next
    }


    pred_boot <- try(
      stats::plogis(
        drop(
          design_matrix %*%
            mod_boot$coefficients
        )
      ),
      silent = TRUE
    )

    if (
      inherits(pred_boot, "try-error") ||
      any(
        !is.finite(
          pred_boot[
            bootstrap_weights > 0
          ]
        )
      )
    ) {
      next
    }


    auc_boot[b] <- weighted_auc(
      response = cell_type_outcome,
      predictor = pred_boot,
      weights = bootstrap_weights,
      direction = roc_obj$direction
    )
  }


  auc_boot <- auc_boot[
    is.finite(auc_boot)
  ]

  if (
    length(auc_boot) <
    0.9 * nboot
  ) {
    warning(
      "Only ",
      length(auc_boot),
      " of ",
      nboot,
      " bootstrap iterations produced valid AUC estimates."
    )
  }

  if (length(auc_boot) == 0) {
    stop(
      "No valid bootstrap AUC estimates were produced."
    )
  }

  ci_auc <- stats::quantile(
    auc_boot,
    probs = c(
      0.025,
      0.975
    ),
    na.rm = TRUE,
    names = FALSE
  )


  return(
    list(
      roc_obj = roc_obj,

      auc = auc_obs,

      ci.auc = c(
        lower = ci_auc[1],
        estimate = auc_obs,
        upper = ci_auc[2]
      ),

      auc_boot = auc_boot,

      model = mod,

      n_patients = length(
        patients
      ),

      n_cells = length(
        complete_index
      ),

      n_positive_cells = sum(
        cell_type_outcome == 1
      ),

      n_negative_cells = sum(
        cell_type_outcome == 0
      ),

      n_valid_boot = length(
        auc_boot
      ),

      cell_type = cellType_want,

      cell_type_var = cell_type_var,

      patient_var = patient_var,

      pc = pc,

      requested_pc = pc_original
    )
  )
}