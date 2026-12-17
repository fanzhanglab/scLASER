# Test association scores for time-by-outcome interactions

Fits a linear mixed-effects model
([`nlme::lme()`](https://rdrr.io/pkg/nlme/man/lme.html)) for every NAM
PC in `object@nam_pcs`, with the association score as the response, and
tests whether its trajectory over time differs between outcome groups.
Results are stored in `object@pipeline_output`.

## Usage

``` r
scLASER_modeling(
  object,
  disease_var = "disease",
  time_var = "visit",
  covariates = c("age", "sex"),
  subject_var = "subject_id",
  sample_var = "sample_id"
)
```

## Arguments

- object:

  A [scLASER](https://sclaser.readthedocs.io/reference/scLASER-class.md)
  object with `metadata` and `nam_pcs` (from
  [`association_nam_scLASER()`](https://sclaser.readthedocs.io/reference/association_nam_scLASER.md))
  row-aligned, one row per cell. Column names of `nam_pcs` must not
  clash with metadata columns.

- disease_var:

  Character. Column of `object@metadata` with the outcome group.

- time_var:

  Character. Column of `object@metadata` with time or visit, numeric.

- covariates:

  Optional character vector of further fixed-effect columns, such as
  `c("age", "sex")`. `NULL` or `character(0)` for none.

- subject_var:

  Character. Column identifying subjects (outer random intercept).

- sample_var:

  Character. Column identifying samples within subjects (inner random
  intercept).

## Value

The input object with `object@pipeline_output` set to a `data.frame`
with one row per fixed-effect coefficient per NAM PC and columns:

- `NAMscore`:

  NAM PC name.

- `best_model`:

  Selected time model (three or more time points only).

- `coefficient`:

  Fixed-effect term. Interaction terms contain `":"`.

- `Value`, `Std.Error`, `DF`, `t.value`, `p.value`:

  Fixed-effect estimates and Wald tests from
  [`nlme::summary.lme()`](https://rdrr.io/pkg/nlme/man/summary.lme.html).

- `lrt_pval`:

  Likelihood ratio test p-value for the interaction, repeated on every
  row of the PC.

- `AIC`:

  AIC of the selected model (three or more time points only).

## Details

All models include `disease_var`, `time_var`, any `covariates` as fixed
effects and random intercepts for samples nested within subjects
(`~ 1 | subject_var/sample_var`), and are fitted by maximum likelihood.

**Two time points.** A full model with `disease_var * time_var` is
compared with the null model `disease_var + time_var` by a likelihood
ratio test. `disease_var` is used as stored (numeric or factor).

**Three or more time points.** `disease_var` is converted to a factor
and three full models are fitted:

- time as continuous: `disease * time`;

- time as categorical: `disease * factor(time)`;

- quadratic time: `disease * time + disease * time^2`.

The model with the lowest AIC is kept and compared by a likelihood ratio
test with the matching model without the interaction terms.

## See also

[`association_nam_scLASER()`](https://sclaser.readthedocs.io/reference/association_nam_scLASER.md)
to compute the association scores.

## Examples

``` r
# \donttest{
meta <- generate_dummy_data(
  n_cells = 20, n_major_cell_types = 3, n_minor_cell_types = 1,
  n_individuals = 16, time_points = 3, seed = 2
)
set.seed(2)
pcs <- generate_pseudo_pcs_time(meta, n_pcs = 10, cluster_pcs = 1:10,
                                cluster_ratio = 0.8)
obj <- scLASER(metadata = meta, pcs = pcs)
obj <- run_harmony(obj, batch_col = "sample_id", plot_convergence = FALSE)
obj@metadata$disease <- as.numeric(obj@metadata$disease)
obj <- association_nam_scLASER(
  obj, test_var = "disease", samplem_key = "sample_id",
  graph_use = "RNA_nn", batches = "batch", n_pcs = 5, Nnull = 50,
  verbose = FALSE
)

obj <- scLASER_modeling(
  obj,
  disease_var = "disease",
  time_var    = "visit",
  covariates  = c("age", "sex"),
  subject_var = "subject_id",
  sample_var  = "sample_id"
)
# Interaction terms with their likelihood ratio test p-values
res <- obj@pipeline_output
res[grepl(":", res$coefficient), c("NAMscore", "best_model", "lrt_pval")]
#>    NAMscore         best_model  lrt_pval
#> 6       PC1 time as continuous 0.6253869
#> 12      PC2 time as continuous 0.3284967
#> 18      PC3 time as continuous 0.1791602
#> 24      PC4 time as continuous 0.9626744
#> 30      PC5 time as continuous 0.1330657
# }
```
