# The scLASER S4 class

A container that holds a longitudinal single-cell data set together with
every intermediate result of the scLASER pipeline. Each analysis step
reads from and writes to a dedicated slot, so steps can be re-run or
inspected independently. All cell-level slots are row-aligned with
`metadata` (one row per cell, in the same order).

Create objects with the
[`scLASER()`](https://sclaser.readthedocs.io/reference/scLASER.md)
constructor.

## Slots

- `metadata`:

  `data.frame` with one row per cell (sample, subject, visit, outcome,
  covariates, cell type, ...).

- `pcs`:

  Numeric `matrix` (cells x components) of principal components, or
  `NULL`. Input to
  [`compute_umap()`](https://sclaser.readthedocs.io/reference/compute_umap.md)
  and
  [`run_harmony()`](https://sclaser.readthedocs.io/reference/run_harmony.md).

- `masc`:

  `data.frame` of MASC / mixed-model cluster association results, or
  `NULL`. Reserved for user-supplied results.

- `umap`:

  `data.frame` with columns `UMAP1` and `UMAP2`, or `NULL`. Filled by
  [`compute_umap()`](https://sclaser.readthedocs.io/reference/compute_umap.md).

- `harmony`:

  Numeric `matrix` (cells x components) of batch-corrected embeddings,
  or `NULL`. Filled by
  [`run_harmony()`](https://sclaser.readthedocs.io/reference/run_harmony.md).

- `nam_pcs`:

  Numeric `matrix` (cells x NAM PCs) of association scores, or `NULL`.
  Filled by
  [`association_nam_scLASER()`](https://sclaser.readthedocs.io/reference/association_nam_scLASER.md).

- `NAM_matrix`:

  Numeric `matrix` (cells x samples) holding the neighborhood abundance
  matrix, or `NULL`. Filled by
  [`association_nam_scLASER()`](https://sclaser.readthedocs.io/reference/association_nam_scLASER.md).

- `plsda_LV`:

  Numeric `matrix` (cells x components) of PLS-DA latent variables, or
  `NULL`. Filled by
  [`mixOmics_plsda()`](https://sclaser.readthedocs.io/reference/mixOmics_plsda.md).

- `pipeline_output`:

  `data.frame` of mixed-model results, or `NULL`. Filled by
  [`scLASER_modeling()`](https://sclaser.readthedocs.io/reference/scLASER_modeling.md).

## See also

[`scLASER()`](https://sclaser.readthedocs.io/reference/scLASER.md) to
create an object,
[scLASER-package](https://sclaser.readthedocs.io/reference/scLASER-package.md)
for the overall workflow.

## Examples

``` r
obj <- scLASER(metadata = data.frame(cell_type = c("A", "B")))
slotNames(obj)
#> [1] "metadata"        "pcs"             "masc"            "umap"           
#> [5] "harmony"         "nam_pcs"         "NAM_matrix"      "plsda_LV"       
#> [9] "pipeline_output"
obj@metadata
#>   cell_type
#> 1         A
#> 2         B
```
