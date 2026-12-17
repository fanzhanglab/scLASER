# PLS-DA on the neighborhood abundance matrix

Fits a partial least squares discriminant analysis
([`mixOmics::plsda()`](https://rdrr.io/pkg/mixOmics/man/plsda.html))
that separates the classes in a metadata column (by default cell types)
using the neighborhood abundance matrix in `object@NAM_matrix`, and
stores the latent variables (component scores) in `object@plsda_LV`.

## Usage

``` r
mixOmics_plsda(
  object,
  response_var = "cell_type",
  multilevel_var = NULL,
  ncomp = 2,
  cv_longitudinal = FALSE,
  cv_subject_var = "subject_id",
  cv_K = 5,
  cv_max_ncomp = ncomp,
  cv_seed = NULL,
  ...
)
```

## Arguments

- object:

  A [scLASER](https://sclaser.readthedocs.io/reference/scLASER-class.md)
  object with `NAM_matrix` (from
  [`association_nam_scLASER()`](https://sclaser.readthedocs.io/reference/association_nam_scLASER.md))
  row-aligned with `metadata`.

- response_var:

  Character. Column of `object@metadata` with the class labels.

- multilevel_var:

  Optional character. Column of `object@metadata` identifying
  repeated-measures units, such as `"sample_id"`. `NULL` skips the
  multilevel step.

- ncomp:

  Integer. Number of components, and the upper limit for
  cross-validation.

- cv_longitudinal:

  Logical. Choose the number of components by subject-wise
  cross-validation (see Details).

- cv_subject_var:

  Character. Column of `object@metadata` identifying subjects for the
  cross-validation folds.

- cv_K:

  Integer. Number of cross-validation folds.

- cv_max_ncomp:

  Integer. Largest number of components evaluated in cross-validation;
  values above `ncomp` are reduced to `ncomp`.

- cv_seed:

  Optional integer seed for the fold assignment. `NULL` uses the current
  random number stream.

- ...:

  Further arguments passed to
  [`mixOmics::plsda()`](https://rdrr.io/pkg/mixOmics/man/plsda.html) for
  the final fit.

## Value

The input object with `object@plsda_LV` set to the PLS-DA component
scores, a numeric matrix with one row per cell and one column per
component.

## Details

If `multilevel_var` is given, the within-unit variation is extracted
with
[`mixOmics::withinVariation()`](https://rdrr.io/pkg/mixOmics/man/withinVariation.html)
before fitting, which removes differences between repeated-measures
units (for example samples).

If `cv_longitudinal = TRUE`, the number of components is chosen by
subject-wise cross-validation: subjects (with all their visits) are
split into `cv_K` folds, stratified by class; for 1 to `cv_max_ncomp`
components the balanced error rate (BER) of maximum-distance predictions
on the held-out folds is computed; the final model is fitted on all
cells with the number of components that minimises the BER. Otherwise
`ncomp` components are used.

## References

Rohart F, Gautier B, Singh A, Le Cao K-A (2017). mixOmics: an R package
for 'omics feature selection and multiple data integration. *PLoS
Computational Biology* 13(11), e1005752.
[doi:10.1371/journal.pcbi.1005752](https://doi.org/10.1371/journal.pcbi.1005752)

## See also

[`association_nam_scLASER()`](https://sclaser.readthedocs.io/reference/association_nam_scLASER.md),
[`getROC_patientBootstrap()`](https://sclaser.readthedocs.io/reference/getROC_patientBootstrap.md).

## Examples

``` r
# \donttest{
meta <- generate_dummy_data(
  n_cells = 20, n_major_cell_types = 3, n_minor_cell_types = 1,
  n_individuals = 10, time_points = 2, seed = 1
)
set.seed(1)
pcs <- generate_pseudo_pcs_time(meta, n_pcs = 10, cluster_pcs = 1:10,
                                cluster_ratio = 0.8)
obj <- scLASER(metadata = meta, pcs = pcs)
obj <- run_harmony(obj, batch_col = "sample_id", plot_convergence = FALSE)
obj@metadata$disease <- as.numeric(obj@metadata$disease)
obj <- association_nam_scLASER(
  obj, test_var = "disease", samplem_key = "sample_id",
  graph_use = "RNA_nn", n_pcs = 5, Nnull = 50, verbose = FALSE
)

obj <- mixOmics_plsda(obj, response_var = "cell_type", ncomp = 2)
head(obj@plsda_LV)
#>        comp1      comp2
#> 1 -2.6262070 -0.2803199
#> 2  8.6503136  2.6193403
#> 3 -4.4493861  0.2586114
#> 4 -4.4032124  0.1155776
#> 5 -0.3118173  0.7529853
#> 6  7.0923451  1.5492947
# }
```
