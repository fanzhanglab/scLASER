# Create a scLASER object

Builds a
[scLASER](https://sclaser.readthedocs.io/reference/scLASER-class.md)
object from per-cell metadata and, optionally, any precomputed
embeddings or results. Only `metadata` is required; every other slot can
be filled later by the pipeline functions.

## Usage

``` r
scLASER(
  metadata = data.frame(),
  pcs = NULL,
  masc = NULL,
  umap = NULL,
  harmony = NULL,
  nam_pcs = NULL,
  NAM_matrix = NULL,
  plsda_LV = NULL,
  pipeline_output = NULL
)
```

## Arguments

- metadata:

  A `data.frame` with one row per cell.

- pcs:

  A numeric matrix of principal components with one row per cell
  (row-aligned with `metadata`), or `NULL`.

- masc:

  A `data.frame` of MASC / cluster association results, or `NULL`.

- umap:

  A `data.frame` with columns `UMAP1` and `UMAP2`, or `NULL`.

- harmony:

  A numeric matrix of batch-corrected embeddings with one row per cell,
  or `NULL`. Supply this to skip
  [`run_harmony()`](https://sclaser.readthedocs.io/reference/run_harmony.md)
  when you already have integrated embeddings.

- nam_pcs:

  A numeric matrix of NAM PCs (association scores), or `NULL`.

- NAM_matrix:

  A numeric matrix holding the neighborhood abundance matrix, or `NULL`.

- plsda_LV:

  A numeric matrix of PLS-DA latent variables, or `NULL`.

- pipeline_output:

  A `data.frame` of pipeline results, or `NULL`.

## Value

A [scLASER](https://sclaser.readthedocs.io/reference/scLASER-class.md)
object.

## See also

[`generate_dummy_data()`](https://sclaser.readthedocs.io/reference/generate_dummy_data.md)
and
[`generate_pseudo_pcs_time()`](https://sclaser.readthedocs.io/reference/generate_pseudo_pcs_time.md)
to simulate inputs.

## Examples

``` r
meta <- generate_dummy_data(
  n_cells = 20, n_major_cell_types = 3, n_minor_cell_types = 1,
  n_individuals = 6, time_points = 2, seed = 1
)
obj <- scLASER(metadata = meta)
obj
#> scLASER object
#> ---------------
#> Slots: 
#>   metadata:  751 11 
#>   pcs:  
#>   umap:  
#>   harmony:  
#>   nam_pcs:  
#>   NAM_matrix:  
#>   plsda_LV:  
#>   pipeline_output:  
```
