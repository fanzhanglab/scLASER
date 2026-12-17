# Compute a UMAP embedding from stored PCs

Runs
[`uwot::umap()`](https://jlmelville.github.io/uwot/reference/umap.html)
on the principal components in `object@pcs` and stores the
two-dimensional embedding in `object@umap` as a `data.frame` with
columns `UMAP1` and `UMAP2`.

## Usage

``` r
compute_umap(object, n_neighbors = 30, metric = "cosine", min_dist = 0.01, ...)
```

## Arguments

- object:

  A [scLASER](https://sclaser.readthedocs.io/reference/scLASER-class.md)
  object whose `pcs` slot holds a numeric matrix.

- n_neighbors:

  Integer. Number of nearest neighbours. Larger values preserve more
  global structure. Passed to
  [`uwot::umap()`](https://jlmelville.github.io/uwot/reference/umap.html).

- metric:

  Character. Distance metric, for example `"cosine"` or `"euclidean"`.
  Passed to
  [`uwot::umap()`](https://jlmelville.github.io/uwot/reference/umap.html).

- min_dist:

  Numeric. Minimum distance between embedded points; smaller values give
  tighter clusters. Passed to
  [`uwot::umap()`](https://jlmelville.github.io/uwot/reference/umap.html).

- ...:

  Further arguments passed to
  [`uwot::umap()`](https://jlmelville.github.io/uwot/reference/umap.html),
  such as `seed`, `n_threads` or `spread`.

## Value

The input object with `object@umap` set to a `data.frame` with columns
`UMAP1` and `UMAP2` and one row per cell.

## See also

[`run_harmony()`](https://sclaser.readthedocs.io/reference/run_harmony.md),
which uses the same `pcs` slot.

## Examples

``` r
meta <- generate_dummy_data(
  n_cells = 20, n_major_cell_types = 3, n_minor_cell_types = 1,
  n_individuals = 6, time_points = 2, seed = 1
)
set.seed(1)
pcs <- generate_pseudo_pcs_time(meta, n_pcs = 5, cluster_pcs = 1:5,
                                cluster_ratio = 0.8)
obj <- scLASER(metadata = meta, pcs = pcs)
obj <- compute_umap(obj, n_neighbors = 15, seed = 1)
head(obj@umap)
#>       UMAP1      UMAP2
#> 1 -2.138787 -0.2633033
#> 2  5.916852 -1.2055036
#> 3 -4.221745 -2.5229440
#> 4 -4.722633 -1.4865423
#> 5 -3.687786 -2.7321175
#> 6 -2.938443 -0.3406178
```
