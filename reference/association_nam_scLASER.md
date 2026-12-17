# Build association scores from a neighborhood abundance matrix

Computes the neighborhood abundance matrix (NAM) from a cell-cell
nearest neighbor graph, decomposes it into NAM principal components (NAM
PCs) and stores them as per-cell **association scores** in
`obj@nam_pcs`. These scores are the outcomes tested for time-by-outcome
interactions by
[`scLASER_modeling()`](https://sclaser.readthedocs.io/reference/scLASER_modeling.md).
The approach follows co-varying neighborhood analysis (CNA; Reshef et
al., 2022).

## Usage

``` r
association_nam_scLASER(
  obj,
  seurat_object = NULL,
  test_var = NULL,
  samplem_key = NULL,
  graph_use = "RNA_snn",
  batches = NULL,
  covs = NULL,
  nsteps = NULL,
  verbose = TRUE,
  assay = NULL,
  key = "NAMPC_",
  maxnsteps = 15L,
  max_frac_pcs = 0.15,
  n_pcs = NULL,
  ks = NULL,
  Nnull = 1000,
  force_permute_all = FALSE,
  seed = 1234,
  return_nam = TRUE
)
```

## Arguments

- obj:

  A [scLASER](https://sclaser.readthedocs.io/reference/scLASER-class.md)
  object. When `seurat_object` is `NULL`, its `metadata` and `harmony`
  slots must be filled.

- seurat_object:

  Optional `Seurat` object with a precomputed neighbor graph (for
  example from
  [`Seurat::FindNeighbors()`](https://satijalab.org/seurat/reference/FindNeighbors.html)),
  with cells in the same order as `obj@metadata`. If `NULL`, a graph is
  built from `obj`.

- test_var:

  Character. Sample-level, numeric (double) column used for the global
  association test, such as an outcome coded `0`/`1` with
  [`as.numeric()`](https://rdrr.io/r/base/numeric.html). Integer,
  character and factor columns are rejected.

- samplem_key:

  Character. Column identifying samples.

- graph_use:

  Character. Name of the graph in `seurat_object@graphs`. Use `"RNA_nn"`
  or `"RNA_snn"` when the graph is built internally.

- batches:

  Optional character vector of sample-level columns defining blocks
  within which permutations are done. `NULL` permutes all samples
  together.

- covs:

  Optional character vector of sample-level numeric covariates to
  regress out of the NAM, such as `c("age", "sex")`.

- nsteps:

  Integer or `NULL`. Number of diffusion steps. `NULL` uses the adaptive
  stopping rule.

- verbose:

  Logical. Print progress messages.

- assay:

  Character or `NULL`. Assay name recorded in the internal dimensional
  reduction.

- key:

  Character. Key prefix for the internal NAM dimensional reduction.

- maxnsteps:

  Integer. Maximum number of diffusion steps.

- max_frac_pcs:

  Numeric between 0 and 1. When `n_pcs` is `NULL`, the number of NAM PCs
  is `max(10, round(max_frac_pcs * N))` for `N` samples.

- n_pcs:

  Integer or `NULL`. Number of NAM PCs to keep; also the number of
  Harmony dimensions used to build the internal graph.

- ks:

  Optional integer vector of numbers of NAM PCs to scan in the global
  test. `NULL` uses a grid based on the number of samples.

- Nnull:

  Integer. Number of permutations for the global test.

- force_permute_all:

  Logical. If `TRUE`, ignore `batches` and permute all samples together.

- seed:

  Integer or `NULL`. Seed for the permutations; `NULL` draws a random
  seed.

- return_nam:

  Logical. Keep the NAM embeddings in the internal results.

## Value

The input object with:

- `nam_pcs`:

  Numeric matrix (cells x NAM PCs) of association scores, with columns
  `PC1`, `PC2`, ... and row names taken from the cell names.

- `NAM_matrix`:

  Numeric matrix (cells x samples), the transposed neighborhood
  abundance matrix.

The global test statistics are computed but not returned.

## Details

The function works in five steps:

1.  **Graph.** Uses `graph_use` from `seurat_object`. If `seurat_object`
    is `NULL`, a minimal Seurat object is built from `obj@metadata` and
    `obj@harmony`, and a 30-nearest-neighbor graph is computed on the
    first `n_pcs` (default 20) Harmony dimensions with
    [`Seurat::FindNeighbors()`](https://satijalab.org/seurat/reference/FindNeighbors.html);
    use `graph_use = "RNA_nn"` or `"RNA_snn"` in that case.

2.  **NAM.** Each sample's cell indicator vector is diffused over the
    graph for `nsteps` steps (or until an adaptive stopping rule is met,
    at most `maxnsteps`) and normalised, giving a samples x cells
    matrix.

3.  **Residualise.** The NAM is centred and, if `covs` is given, the
    sample-level covariates are regressed out.

4.  **Decompose.** The residualised NAM is decomposed by singular value
    decomposition into `n_pcs` components (or
    `max(10, max_frac_pcs * N)` for `N` samples).

5.  **Global test.** `test_var` is regressed on the first `k` sample
    loadings for each `k` in `ks`; the smallest F-test p-value is
    compared with `Nnull` permutations of `test_var` within `batches`.

Sample-level variables (`test_var`, `batches`, `covs`) must be constant
within each sample.

## References

Reshef YA, et al. (2022). Co-varying neighborhood analysis identifies
cell populations associated with phenotypes of interest from single-cell
transcriptomics. *Nature Biotechnology* 40, 355-363.
[doi:10.1038/s41587-021-01066-4](https://doi.org/10.1038/s41587-021-01066-4)

## See also

[`run_harmony()`](https://sclaser.readthedocs.io/reference/run_harmony.md)
for the input embedding,
[`scLASER_modeling()`](https://sclaser.readthedocs.io/reference/scLASER_modeling.md)
to test the association scores.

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
  obj,
  test_var = "disease",
  samplem_key = "sample_id",
  graph_use = "RNA_nn",
  batches = "batch",
  covs = c("age", "sex"),
  n_pcs = 10,
  Nnull = 50,
  verbose = FALSE
)
dim(obj@nam_pcs)
#> [1] 1257   10
# }
```
