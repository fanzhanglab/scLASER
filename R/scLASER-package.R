#' scLASER: Single-Cell Longitudinal Analysis, Simulation, and Visualization
#'
#' @description
#' scLASER detects time-dependent cellular neighborhood dynamics in
#' longitudinal single-cell studies and simulates longitudinal single-cell
#' data for power estimation.
#'
#' A typical analysis stores every intermediate result in one
#' [scLASER][scLASER-class] object:
#'
#' 1. **Create** an object from per-cell metadata and a low-dimensional
#'    embedding with [scLASER()], or simulate one with
#'    [generate_dummy_data()] and [generate_pseudo_pcs_time()].
#' 2. **Embed and integrate** with [compute_umap()] and [run_harmony()].
#' 3. **Build association scores** (neighborhood abundance matrix PCs) with
#'    [association_nam_scLASER()].
#' 4. **Test** each score for a time-by-outcome interaction with
#'    [scLASER_modeling()].
#' 5. **Interpret** the scores with [plot_celltype_proportions()],
#'    [mixOmics_plsda()], [getEstimatedNAM_CV()] and
#'    [getROC_patientBootstrap()].
#'
#' See `vignette("scLASER")` for a walkthrough and
#' <https://sclaser.readthedocs.io/> for all tutorials.
#'
#' @section Package options:
#' \describe{
#'   \item{`sclaser.silent_startup`}{Logical. If `FALSE`, a banner with the
#'     version, authors and lab website is shown when the package is
#'     attached. Defaults to `TRUE`.}
#' }
#'
#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @import methods
#' @importFrom magrittr %>%
#' @importFrom nlme lme lmeControl
#' @importFrom rlang .data
#' @importFrom stats AIC BIC anova as.formula median model.matrix pf
#'   predict rnorm runif sd setNames logLik reshape
#' @importFrom utils head tail
## usethis namespace: end
NULL
