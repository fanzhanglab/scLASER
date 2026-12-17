# Simulate principal components with longitudinal structure

Simulates a matrix of pseudo principal components (PCs) for the cells in
`data`, typically the output of
[`generate_dummy_data()`](https://sclaser.readthedocs.io/reference/generate_dummy_data.md).
Each PC is Gaussian noise mixed with structured signal from chosen
metadata variables (cell type, outcome, visit, their interaction, batch
and subject covariates), so that downstream steps see realistic
cell-type clusters and, optionally, longitudinal effects.

## Usage

``` r
generate_pseudo_pcs_time(
  data,
  n_pcs = 20,
  cluster_pcs = 1:20,
  disease_pcs = 0,
  sex_pcs = 0,
  age_pcs = 0,
  bmi_pcs = 0,
  batch_pcs = 0,
  interaction_pcs = 0,
  visit_pcs = 0,
  subject_pcs = 0,
  scale_factor = 2,
  cluster_ratio = 0.25,
  disease_ratio = 0,
  sex_ratio = 0,
  age_ratio = 0,
  bmi_ratio = 0,
  batch_ratio = 0,
  visit_ratio = 0,
  interaction_ratio = 0,
  subject_ratio = 0,
  cluster_col = "cell_type",
  disease_col = "disease",
  sex_col = "sex",
  age_col = "age",
  bmi_col = "bmi",
  batch_col = "batch",
  visit_col = "visit",
  interact_term_col = "interact_term",
  seed = 1234
)
```

## Arguments

- data:

  A `data.frame` with one row per cell containing the columns named by
  the `*_col` arguments.

- n_pcs:

  Integer. Number of PCs to simulate.

- cluster_pcs, disease_pcs, sex_pcs, age_pcs, bmi_pcs, batch_pcs:

  Integer vectors of PC indices influenced by cell type, outcome, sex,
  age, BMI and batch respectively. Use `0` to switch an effect off.
  Except for `cluster_pcs`, the order of these vectors is shuffled
  before use.

- interaction_pcs:

  Integer vector of PC indices influenced by the visit-by-outcome
  interaction term (`interact_term_col`). Use `0` to switch off.

- visit_pcs:

  Integer vector of PC indices influenced by visit (`visit_col`). Use
  `0` to switch off.

- subject_pcs:

  Integer vector reserved for subject-level effects; currently not used.

- scale_factor:

  Positive numeric. Controls how fast variance decays across PCs; larger
  values give smaller variance.

- cluster_ratio, disease_ratio, sex_ratio, age_ratio, bmi_ratio,
  batch_ratio:

  Numeric between 0 and 1. Weight of cell type, outcome, sex, age, BMI
  and batch signal in the PCs listed in the matching `*_pcs` argument.

- visit_ratio, interaction_ratio:

  Numeric between 0 and 1. Weight of the visit and interaction signal in
  `visit_pcs` and `interaction_pcs`.

- subject_ratio:

  Numeric. Reserved for subject-level effects; currently not used.

- cluster_col, disease_col, sex_col, age_col, bmi_col, batch_col:

  Character. Column names in `data` for cell type, outcome, sex, age,
  BMI and batch.

- visit_col:

  Character. Column name in `data` for visit or time (numeric).

- interact_term_col:

  Character. Column name in `data` for the visit-by-outcome interaction
  term.

- seed:

  Integer. Currently not used; see Details.

## Value

A numeric matrix with `nrow(data)` rows and `n_pcs` columns named `PC1`,
`PC2`, ...

## Details

PC `x` has variance `1 / (x * scale_factor)`, so later PCs carry less
variance. For each variable, the `*_pcs` argument lists the PCs it
influences and the `*_ratio` argument sets its weight: PC `x` becomes
`(1 - sum of weights) * noise + sum(weight * signal)`, where each signal
is Gaussian noise centred on the scaled variable. The weight is divided
by the position of `x` in the `*_pcs` vector, so the first listed PC
gets the full ratio and later ones progressively less.

Random draws use the current random number stream; `seed` is not used
internally. Call [`set.seed()`](https://rdrr.io/r/base/Random.html)
first for reproducible output.

## See also

[`generate_dummy_data()`](https://sclaser.readthedocs.io/reference/generate_dummy_data.md),
[`scLASER()`](https://sclaser.readthedocs.io/reference/scLASER.md).

## Examples

``` r
meta <- generate_dummy_data(
  n_cells = 20, n_major_cell_types = 3, n_minor_cell_types = 1,
  n_individuals = 6, time_points = 2, seed = 1
)
set.seed(1)
pcs <- generate_pseudo_pcs_time(
  meta,
  n_pcs = 10,
  cluster_pcs = 1:10, cluster_ratio = 0.8,
  scale_factor = 5
)
dim(pcs)
#> [1] 751  10

# Cell types separate along the first PC
boxplot(pcs[, "PC1"] ~ meta$cell_type, xlab = "cell type", ylab = "PC1")
```
