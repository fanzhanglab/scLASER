setClassUnion("matrixOrNULL", c("matrix", "NULL"))
setClassUnion("dfOrNULL", c("data.frame", "NULL"))

#' The scLASER S4 class
#'
#' @description
#' A container that holds a longitudinal single-cell data set together with
#' every intermediate result of the scLASER pipeline. Each analysis step reads
#' from and writes to a dedicated slot, so steps can be re-run or inspected
#' independently. All cell-level slots are row-aligned with `metadata`
#' (one row per cell, in the same order).
#'
#' Create objects with the [scLASER()] constructor.
#'
#' @slot metadata `data.frame` with one row per cell (sample, subject, visit,
#'   outcome, covariates, cell type, ...).
#' @slot pcs Numeric `matrix` (cells x components) of principal components,
#'   or `NULL`. Input to [compute_umap()] and [run_harmony()].
#' @slot masc `data.frame` of MASC / mixed-model cluster association results,
#'   or `NULL`. Reserved for user-supplied results.
#' @slot umap `data.frame` with columns `UMAP1` and `UMAP2`, or `NULL`.
#'   Filled by [compute_umap()].
#' @slot harmony Numeric `matrix` (cells x components) of batch-corrected
#'   embeddings, or `NULL`. Filled by [run_harmony()].
#' @slot nam_pcs Numeric `matrix` (cells x NAM PCs) of association scores,
#'   or `NULL`. Filled by [association_nam_scLASER()].
#' @slot NAM_matrix Numeric `matrix` (cells x samples) holding the
#'   neighborhood abundance matrix, or `NULL`. Filled by
#'   [association_nam_scLASER()].
#' @slot plsda_LV Numeric `matrix` (cells x components) of PLS-DA latent
#'   variables, or `NULL`. Filled by [mixOmics_plsda()].
#' @slot pipeline_output `data.frame` of mixed-model results, or `NULL`.
#'   Filled by [scLASER_modeling()].
#'
#' @seealso [scLASER()] to create an object, [scLASER-package] for the
#'   overall workflow.
#'
#' @name scLASER-class
#' @rdname scLASER-class
#' @exportClass scLASER
#'
#' @examples
#' obj <- scLASER(metadata = data.frame(cell_type = c("A", "B")))
#' slotNames(obj)
#' obj@metadata
setClass(
  "scLASER",
  slots = list(
    metadata        = "data.frame",
    pcs             = "matrixOrNULL",
    masc            = "dfOrNULL",
    umap            = "dfOrNULL",
    harmony         = "matrixOrNULL",
    nam_pcs         = "matrixOrNULL",
    NAM_matrix      = "matrixOrNULL",
    plsda_LV        = "matrixOrNULL",
    pipeline_output = "dfOrNULL"
  ),
  prototype = list(
    metadata        = data.frame(),
    pcs             = NULL,
    masc            = NULL,
    umap            = NULL,
    harmony         = NULL,
    nam_pcs         = NULL,
    NAM_matrix      = NULL,
    plsda_LV        = NULL,
    pipeline_output = NULL
  )
)

#' Create a scLASER object
#'
#' @description
#' Builds a [scLASER][scLASER-class] object from per-cell metadata and,
#' optionally, any precomputed embeddings or results. Only `metadata` is
#' required; every other slot can be filled later by the pipeline functions.
#'
#' @param metadata A `data.frame` with one row per cell.
#' @param pcs A numeric matrix of principal components with one row per cell
#'   (row-aligned with `metadata`), or `NULL`.
#' @param masc A `data.frame` of MASC / cluster association results, or
#'   `NULL`.
#' @param umap A `data.frame` with columns `UMAP1` and `UMAP2`, or `NULL`.
#' @param harmony A numeric matrix of batch-corrected embeddings with one row
#'   per cell, or `NULL`. Supply this to skip [run_harmony()] when you already
#'   have integrated embeddings.
#' @param nam_pcs A numeric matrix of NAM PCs (association scores), or
#'   `NULL`.
#' @param NAM_matrix A numeric matrix holding the neighborhood abundance
#'   matrix, or `NULL`.
#' @param plsda_LV A numeric matrix of PLS-DA latent variables, or `NULL`.
#' @param pipeline_output A `data.frame` of pipeline results, or `NULL`.
#'
#' @return A [scLASER][scLASER-class] object.
#'
#' @seealso [generate_dummy_data()] and [generate_pseudo_pcs_time()] to
#'   simulate inputs.
#' @export
#'
#' @examples
#' meta <- generate_dummy_data(
#'   n_cells = 20, n_major_cell_types = 3, n_minor_cell_types = 1,
#'   n_individuals = 6, time_points = 2, seed = 1
#' )
#' obj <- scLASER(metadata = meta)
#' obj
scLASER <- function(metadata        = data.frame(),
                    pcs             = NULL,
                    masc            = NULL,
                    umap            = NULL,
                    harmony         = NULL,
                    nam_pcs         = NULL,
                    NAM_matrix      = NULL,
                    plsda_LV        = NULL,
                    pipeline_output = NULL) {
  methods::new(
    "scLASER",
    metadata        = metadata,
    pcs             = pcs,
    masc            = masc,
    umap            = umap,
    harmony         = harmony,
    nam_pcs         = nam_pcs,
    NAM_matrix      = NAM_matrix,
    plsda_LV        = plsda_LV,
    pipeline_output = pipeline_output
  )
}
