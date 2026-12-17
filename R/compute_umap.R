#' Compute a UMAP embedding from stored PCs
#'
#' @description
#' Runs [uwot::umap()] on the principal components in `object@pcs` and stores
#' the two-dimensional embedding in `object@umap` as a `data.frame` with
#' columns `UMAP1` and `UMAP2`.
#'
#' @param object A [scLASER][scLASER-class] object whose `pcs` slot holds a
#'   numeric matrix.
#' @param n_neighbors Integer. Number of nearest neighbours. Larger values
#'   preserve more global structure. Passed to [uwot::umap()].
#' @param metric Character. Distance metric, for example `"cosine"` or
#'   `"euclidean"`. Passed to [uwot::umap()].
#' @param min_dist Numeric. Minimum distance between embedded points; smaller
#'   values give tighter clusters. Passed to [uwot::umap()].
#' @param ... Further arguments passed to [uwot::umap()], such as `seed`,
#'   `n_threads` or `spread`.
#'
#' @return The input object with `object@umap` set to a `data.frame` with
#'   columns `UMAP1` and `UMAP2` and one row per cell.
#'
#' @seealso [run_harmony()], which uses the same `pcs` slot.
#' @export
#'
#' @examples
#' meta <- generate_dummy_data(
#'   n_cells = 20, n_major_cell_types = 3, n_minor_cell_types = 1,
#'   n_individuals = 6, time_points = 2, seed = 1
#' )
#' set.seed(1)
#' pcs <- generate_pseudo_pcs_time(meta, n_pcs = 5, cluster_pcs = 1:5,
#'                                 cluster_ratio = 0.8)
#' obj <- scLASER(metadata = meta, pcs = pcs)
#' obj <- compute_umap(obj, n_neighbors = 15, seed = 1)
#' head(obj@umap)
compute_umap <- function(object,
                         n_neighbors = 30,
                         metric = "cosine",
                         min_dist = 0.01,
                         ...) {
  if (!inherits(object, "scLASER")) stop("object must be an 'scLASER'")
  if (is.null(object@pcs)) stop("object@pcs is NULL; provide a PCs matrix.")
  pcs_matrix <- object@pcs
  if (!is.matrix(pcs_matrix)) stop("object@pcs must be a matrix.")

  umap_res <- uwot::umap(
    pcs_matrix,
    n_neighbors = n_neighbors,
    metric = metric,
    min_dist = min_dist,
    ...
  )
  umap_res <- as.data.frame(umap_res)
  names(umap_res) <- c("UMAP1", "UMAP2")

  object@umap <- umap_res
  object
}
