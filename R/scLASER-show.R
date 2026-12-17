#' Display a scLASER object
#'
#' @description
#' Prints a compact summary listing the dimensions of each populated slot of a
#' [scLASER][scLASER-class] object. Empty slots are shown without dimensions.
#'
#' @param object A [scLASER][scLASER-class] object.
#'
#' @return Invisibly returns `NULL`; called for its side effect of printing.
#'
#' @aliases show,scLASER-method
#' @include scLASER.R
#' @export
#'
#' @examples
#' obj <- scLASER(metadata = data.frame(cell_type = c("A", "B")))
#' obj
setMethod("show", "scLASER", function(object) {
  cat("scLASER object\n")
  cat("---------------\n")
  cat("Slots:", "\n")
  cat("\t metadata: ", dim(object@metadata), "\n")
  cat("\t pcs: ", dim(object@pcs), "\n")
  cat("\t umap: ", dim(object@umap), "\n")
  cat("\t harmony: ", dim(object@harmony), "\n")
  cat("\t nam_pcs: ", dim(object@nam_pcs), "\n")
  cat("\t NAM_matrix: ", dim(object@NAM_matrix), "\n")
  cat("\t plsda_LV: ", dim(object@plsda_LV), "\n")
  cat("\t pipeline_output: ", dim(object@pipeline_output), "\n")
  invisible(NULL)
})
