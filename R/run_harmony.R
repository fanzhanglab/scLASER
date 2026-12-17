#' Run Harmony batch correction on stored PCs
#'
#' @description
#' Integrates the principal components in `object@pcs` across the batches
#' given by a metadata column using [harmony::RunHarmony()], and stores the
#' corrected embedding in `object@harmony`. The corrected matrix keeps the row
#' and column names of `object@pcs`.
#'
#' @details
#' The `epsilon.*` and `max.iter.*` arguments keep the names used by earlier
#' versions of harmony and are translated to the current interface:
#' `max.iter.harmony` becomes `max_iter`, the remaining tuning values are passed
#' through [harmony::harmony_options()], and early stopping is switched off
#' when `epsilon.harmony = -Inf` (the default), so that exactly
#' `max.iter.harmony` rounds are run.
#'
#' @param object A [scLASER][scLASER-class] object with a numeric `pcs` matrix
#'   and a `metadata` data frame with the same number of rows.
#' @param batch_col Character. Column of `object@metadata` holding the batch
#'   labels to integrate over, such as sample or donor. It is converted to a
#'   factor.
#' @param theta Numeric. Diversity clustering penalty; larger values give
#'   stronger integration.
#' @param do_pca Logical. Must be `FALSE`. Kept for backward compatibility:
#'   harmony (>= 1.0.0) no longer runs PCA itself, so supply PCs in
#'   `object@pcs`.
#' @param epsilon.cluster Numeric. Convergence tolerance of the clustering
#'   step.
#' @param epsilon.harmony Numeric. Convergence tolerance of the correction
#'   step. `-Inf` turns off early stopping.
#' @param max.iter.cluster Integer. Maximum clustering iterations per round.
#' @param max.iter.harmony Integer. Maximum number of Harmony rounds.
#' @param plot_convergence Logical. If `TRUE`, Harmony plots the objective
#'   function across rounds.
#'
#' @return The input object with `object@harmony` set to a numeric matrix
#'   (cells x components) of batch-corrected embeddings.
#'
#' @references Korsunsky I, et al. (2019). Fast, sensitive and accurate
#'   integration of single-cell data with Harmony. *Nature Methods* 16,
#'   1289-1296. \doi{10.1038/s41592-019-0619-0}
#'
#' @seealso [harmony::RunHarmony()], [association_nam_scLASER()], which uses
#'   the corrected embedding.
#' @export
#'
#' @examples
#' \donttest{
#' meta <- generate_dummy_data(
#'   n_cells = 20, n_major_cell_types = 3, n_minor_cell_types = 1,
#'   n_individuals = 6, time_points = 2, seed = 1
#' )
#' set.seed(1)
#' pcs <- generate_pseudo_pcs_time(meta, n_pcs = 5, cluster_pcs = 1:5,
#'                                 cluster_ratio = 0.8)
#' obj <- scLASER(metadata = meta, pcs = pcs)
#' obj <- run_harmony(obj, batch_col = "sample_id", plot_convergence = FALSE)
#' dim(obj@harmony)
#' }
run_harmony <- function(object,
                        batch_col = "sample_id",
                        theta = 2,
                        do_pca = FALSE,
                        epsilon.cluster = -Inf,
                        epsilon.harmony = -Inf,
                        max.iter.cluster = 30,
                        max.iter.harmony = 10,
                        plot_convergence = TRUE) {
  stopifnot(methods::is(object, "scLASER"))
  if (is.null(object@pcs)) stop("@pcs is NULL in scLASER object.")
  if (!is.data.frame(object@metadata)) stop("@metadata must be a data.frame.")
  if (!batch_col %in% names(object@metadata))
    stop(sprintf("Column '%s' not found in @metadata.", batch_col))
  if (nrow(object@pcs) != nrow(object@metadata))
    stop("Row counts of @pcs and @metadata must match for Harmony.")
  if (isTRUE(do_pca))
    stop("`do_pca = TRUE` is not supported by harmony (>= 1.0.0); ",
         "store PCs in object@pcs and use `do_pca = FALSE`.")

  meta <- object@metadata
  meta[[batch_col]] <- as.factor(meta[[batch_col]])

  harmonized <- harmony::RunHarmony(
    data_mat         = object@pcs,
    meta_data        = meta,
    vars_use         = batch_col,
    theta            = theta,
    max_iter         = max.iter.harmony,
    early_stop       = is.finite(epsilon.harmony),
    plot_convergence = plot_convergence,
    verbose          = FALSE,
    .options         = harmony::harmony_options(
      epsilon.cluster  = epsilon.cluster,
      epsilon.harmony  = epsilon.harmony,
      max.iter.cluster = max.iter.cluster
    )
  )

  harmonized <- as.matrix(harmonized)
  rownames(harmonized) <- rownames(object@pcs)
  colnames(harmonized) <- colnames(object@pcs)

  object@harmony <- harmonized
  object
}
