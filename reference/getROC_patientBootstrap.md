# ROC analysis of a cell type with patient-level bootstrap confidence intervals

Evaluates the ability of an estimated NAM principal component to
distinguish a specified cell type from all other cell types using
logistic regression and patient-level cluster bootstrap resampling.

## Usage

``` r
getROC_patientBootstrap(
  object,
  estimatedNAM_CV,
  cellType_want,
  cell_type_var = "cell_type",
  patient_var = "Patient",
  pc = "PC1",
  nboot = 2000,
  seed = 2020
)
```

## Arguments

- object:

  A
  [`scLASER`](https://sclaser.readthedocs.io/reference/scLASER-class.md)
  object containing a populated `metadata` slot. Rows of
  `object@metadata` must correspond to the rows of
  `estimatedNAM_CV$estimated_nam`.

- estimatedNAM_CV:

  A named list returned by
  [`getEstimatedNAM_CV()`](https://sclaser.readthedocs.io/reference/getEstimatedNAM_CV.md).
  The list must contain an `estimated_nam` element consisting of a
  numeric matrix of out-of-fold estimated NAM PCs.

- cellType_want:

  Character string specifying the cell type to treat as the positive
  class. Cells matching this value are coded as 1 and all remaining cell
  types are coded as 0.

- cell_type_var:

  Character string specifying the column in `object@metadata` containing
  cell-type annotations. Default is `"cell_type"`.

- patient_var:

  Character string specifying the column in `object@metadata` containing
  patient or subject identifiers. Bootstrap resampling is performed at
  this level. Default is `"Patient"`.

- pc:

  Character string specifying the estimated NAM PC to use as the
  predictor. The value must correspond to a column of
  `estimatedNAM_CV$estimated_nam`. Names such as `"PC1"` and `"NAM_PC1"`
  are automatically reconciled when possible. Default is `"PC1"`.

- nboot:

  Integer specifying the number of patient-level bootstrap iterations
  used to estimate the confidence interval for the AUC. Default is
  `2000`.

- seed:

  Integer random seed used for patient-level bootstrap resampling.
  Default is `2020`.

## Value

A named list containing:

- `roc_obj`:

  A `roc` object returned by
  [`pROC::roc()`](https://rdrr.io/pkg/pROC/man/roc.html) for the
  observed data.

- `auc`:

  Numeric value giving the observed area under the ROC curve.

- `ci.auc`:

  Named numeric vector containing the lower 95 percent bootstrap
  confidence limit, observed AUC estimate, and upper 95 percent
  bootstrap confidence limit.

- `auc_boot`:

  Numeric vector containing valid AUC estimates from the patient-level
  bootstrap iterations.

- `model`:

  The fitted logistic regression model for the observed data.

- `n_patients`:

  Number of unique patients included in the analysis.

- `n_cells`:

  Number of cells included after removing incomplete observations.

- `n_positive_cells`:

  Number of cells belonging to the requested cell type.

- `n_negative_cells`:

  Number of cells not belonging to the requested cell type.

- `n_valid_boot`:

  Number of bootstrap iterations that produced valid AUC estimates.

- `cell_type`:

  The cell type used as the positive class.

- `cell_type_var`:

  Metadata column used for cell-type annotations.

- `patient_var`:

  Metadata column used for patient identifiers.

- `pc`:

  The resolved estimated NAM PC column used in the analysis.

- `requested_pc`:

  The NAM PC name originally supplied to the `pc` argument.

## Details

The function operates directly on a
[`scLASER`](https://sclaser.readthedocs.io/reference/scLASER-class.md)
object and the output returned by
[`getEstimatedNAM_CV()`](https://sclaser.readthedocs.io/reference/getEstimatedNAM_CV.md).
Cell type and patient information are obtained from `object@metadata`,
while the predictor is taken from `estimatedNAM_CV$estimated_nam`.

Bootstrap resampling is performed at the patient level so that all cells
from a patient are resampled together. Patients sampled multiple times
are represented using integer frequency weights rather than by
physically duplicating their cells, reducing memory usage for large
single-cell datasets.

## See also

[`getEstimatedNAM_CV()`](https://sclaser.readthedocs.io/reference/getEstimatedNAM_CV.md),
[`pROC::roc()`](https://rdrr.io/pkg/pROC/man/roc.html).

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
rownames(pcs) <- rownames(meta)
obj <- scLASER(metadata = meta, pcs = pcs)
obj <- run_harmony(obj, batch_col = "sample_id", plot_convergence = FALSE)
obj@metadata$disease <- as.numeric(obj@metadata$disease)
obj <- association_nam_scLASER(
  obj, test_var = "disease", samplem_key = "sample_id",
  graph_use = "RNA_nn", n_pcs = 5, Nnull = 50, verbose = FALSE
)

cv <- getEstimatedNAM_CV(obj, patient_var = "subject_id", nfolds = 5)
#> Processing fold 1 of 5
#> Processing fold 2 of 5
#> Processing fold 3 of 5
#> Processing fold 4 of 5
#> Processing fold 5 of 5
roc_res <- getROC_patientBootstrap(
  obj,
  estimatedNAM_CV = cv,
  cellType_want = "A",
  cell_type_var = "cell_type",
  patient_var = "subject_id",
  pc = "PC1",
  nboot = 100
)
#> Bootstrap 1 of 100
#> Bootstrap 100 of 100
roc_res$ci.auc
#>     lower  estimate     upper 
#> 0.6260872 0.6360229 0.6479378 
# }
```
