# Estimate NAM PCs for held-out patients by cross-validation

Estimates NAM principal components (NAM PCs) from Harmony-corrected
embeddings using patient-level cross-validation. The function operates
directly on a
[`scLASER`](https://sclaser.readthedocs.io/reference/scLASER-class.md)
object and uses the `harmony`, `nam_pcs`, and `metadata` slots.

## Usage

``` r
getEstimatedNAM_CV(
  object,
  patient_var = "Patient",
  nfolds = 5,
  seed = 2020,
  add_intercept = TRUE
)
```

## Arguments

- object:

  A
  [`scLASER`](https://sclaser.readthedocs.io/reference/scLASER-class.md)
  object containing non-NULL `harmony` and `nam_pcs` slots and a
  populated `metadata` slot. Rows of `object@harmony`, `object@nam_pcs`,
  and `object@metadata` must correspond to the same cells in the same
  order and must have identical row names.

- patient_var:

  Character string specifying the column in `object@metadata` containing
  patient or subject identifiers. All cells belonging to the same
  patient are assigned to the same cross-validation fold. Default is
  `"Patient"`.

- nfolds:

  Integer specifying the number of patient-level cross-validation folds.
  The number of unique patients must be at least `nfolds`. Default is
  `5`.

- seed:

  Integer random seed used when shuffling patients before assigning them
  to cross-validation folds. Default is `2020`.

- add_intercept:

  Logical indicating whether an intercept should be included in the
  linear mapping from Harmony embeddings to NAM PCs. Default is `TRUE`.

## Value

A named list containing:

- `estimated_nam`:

  A numeric matrix containing out-of-fold estimated NAM PCs for every
  cell. The dimensions and dimnames match `object@nam_pcs`.

- `patient_folds`:

  A data.frame containing each patient identifier and its assigned
  cross-validation fold.

- `cell_fold`:

  A named integer vector giving the cross-validation fold assigned to
  each cell. Names correspond to cell IDs.

- `fold_metrics`:

  A data.frame containing fold-specific prediction metrics for each NAM
  PC, including Pearson correlation, RMSE, MAE, and the numbers of
  training/test patients and cells.

- `projection_matrices`:

  A list containing the fitted Harmony-to-NAM projection matrix from
  each cross-validation fold.

## Details

Patients are randomly assigned to cross-validation folds so that all
cells from the same patient remain in the same fold. For each fold, a
linear mapping from Harmony embeddings to NAM PCs is estimated using the
training patients and then applied to cells from the held-out patients.
This produces an out-of-fold estimated NAM PC value for every cell.

The function also calculates fold-specific prediction performance
metrics, including Pearson correlation, root mean squared error (RMSE),
and mean absolute error (MAE) for each NAM PC.

Cross-validation is performed at the patient level rather than the cell
level to prevent cells from the same patient from appearing in both the
training and test sets. This helps avoid information leakage when
evaluating how well NAM PCs can be estimated for unseen patients.

For each fold, the function estimates a multivariate linear mapping of
the form:

\$\$NAM = Harmony \times B\$\$

or, when `add_intercept = TRUE`,

\$\$NAM = \beta_0 + Harmony \times B\$\$

where \\B\\ is estimated using cells from patients in the training set.
The fitted mapping is then applied to Harmony embeddings from held-out
patients to obtain out-of-fold NAM PC estimates.

## See also

[`association_nam_scLASER()`](https://sclaser.readthedocs.io/reference/association_nam_scLASER.md)
for the NAM PCs,
[`getROC_patientBootstrap()`](https://sclaser.readthedocs.io/reference/getROC_patientBootstrap.md),
which uses the estimates.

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
head(cv$fold_metrics)
#>   fold NAM_PC correlation       RMSE        MAE n_train_patients
#> 1    1    PC1   0.7003058 0.01977393 0.01710060                8
#> 2    1    PC2   0.4792098 0.02491407 0.02027240                8
#> 3    1    PC3   0.2889748 0.02756115 0.02226504                8
#> 4    1    PC4   0.4547222 0.02470708 0.02089308                8
#> 5    1    PC5   0.3824697 0.02512175 0.02044296                8
#> 6    2    PC1   0.6935295 0.02019467 0.01711067                8
#>   n_test_patients n_train_cells n_test_cells
#> 1               2          1010          247
#> 2               2          1010          247
#> 3               2          1010          247
#> 4               2          1010          247
#> 5               2          1010          247
#> 6               2          1007          250
cv$patient_folds
#>    Patient fold
#> 1   SUB_10    1
#> 2    SUB_8    2
#> 3    SUB_5    3
#> 4    SUB_9    4
#> 5    SUB_4    5
#> 6    SUB_2    1
#> 7    SUB_3    2
#> 8    SUB_7    3
#> 9    SUB_1    4
#> 10   SUB_6    5
# }
```
