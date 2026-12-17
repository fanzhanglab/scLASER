# Simulate longitudinal single-cell metadata

Simulates per-cell metadata for a longitudinal single-cell study in
which subjects are sampled at several visits and split into two outcome
groups (for example responders and non-responders). Selected cell types
change in abundance over visits, differently in each group, so the data
contain a known time-by-outcome interaction for benchmarking and power
analysis.

## Usage

``` r
generate_dummy_data(
  n_cells = 3000,
  sd_celltypes = 0.1,
  n_major_cell_types = 7,
  n_minor_cell_types = 3,
  relative_abundance = 0.1,
  n_major_interact_celltypes = 1,
  n_minor_interact_celltypes = 1,
  n_individuals = 30,
  n_batchs = 4,
  interaction_feature = "visit",
  time_points = 4,
  test_var = "disease",
  prop_disease = 0.5,
  fc_interact = 0.1,
  interaction_type = c("specific", "differential", "opposite"),
  seed = 1234,
  visit_effects_progressor = NULL,
  visit_effects_control = NULL,
  direction_by_cluster = NULL,
  effect_mat_progressor = NULL,
  effect_mat_control = NULL
)
```

## Arguments

- n_cells:

  Integer. Target number of cells per major cell type per sample.

- sd_celltypes:

  Numeric between 0 and 1. Relative half-width of the uniform range
  around each target count.

- n_major_cell_types:

  Integer. Number of major (abundant) cell types.

- n_minor_cell_types:

  Integer. Number of minor (rare) cell types.

- relative_abundance:

  Numeric. Size of a minor cell type relative to a major one.

- n_major_interact_celltypes:

  Integer. Number of major cell types with a built-in effect (ignored
  when design matrices are given).

- n_minor_interact_celltypes:

  Integer. Number of minor cell types with a built-in effect (ignored
  when design matrices are given).

- n_individuals:

  Integer. Number of subjects.

- n_batchs:

  Integer. Number of batches; subjects are assigned to batches in turn.

- interaction_feature:

  Character. Name of the time variable, used only to label the
  `interaction` column.

- time_points:

  Integer, at least 2. Number of visits (coded
  `0, 1, ..., time_points - 1`).

- test_var:

  Character. Name of the outcome variable. Outcome values are always
  stored in `disease`; if `test_var` differs, a copy is added under that
  name.

- prop_disease:

  Numeric between 0 and 1. Proportion of subjects in the outcome group
  (`disease = 1`).

- fc_interact:

  Numeric. Effect size used by the built-in patterns.

- interaction_type:

  One of `"specific"`, `"differential"` or `"opposite"`; the built-in
  pattern (see Details).

- seed:

  Integer. Random seed.

- visit_effects_progressor:

  Optional numeric vector of length `time_points` with outcome-group
  effects per visit, replacing the built-in pattern.

- visit_effects_control:

  Optional numeric vector of length `time_points` with control-group
  effects per visit. Defaults to zeros.

- direction_by_cluster:

  Optional vector of `1` and `-1`, one per interacting cell type
  (recycled), giving the sign of each cell type's effect.

- effect_mat_progressor:

  Optional numeric matrix (cell types x `time_points`) of effects in the
  outcome group. Must be given together with `effect_mat_control`.

- effect_mat_control:

  Optional numeric matrix of the same shape with effects in the control
  group.

## Value

A `data.frame` with one row per simulated cell (rows shuffled) and
columns:

- `sample_id`:

  Sample identifier, `"<subject>_V<visit>"`.

- `cell_type`:

  Cell type label (`"A"`, `"B"`, ...).

- `subject_id`:

  Subject identifier.

- `visit`:

  Visit number, starting at 0.

- `sex`:

  Simulated sex, 0 or 1.

- `disease`:

  Outcome group, 0 (control) or 1.

- `age`, `bmi`:

  Simulated subject covariates.

- `batch`:

  Batch, a factor.

- `interaction`:

  Label `"<interaction_feature>:<test_var>"`.

- `interact_term`:

  Product of visit and outcome.

## Details

For every sample (subject x visit), each major cell type receives about
`n_cells` cells and each minor cell type about
`n_cells * relative_abundance` cells, drawn uniformly within
`+/- sd_celltypes` of that target. Cell types are named `"A"`, `"B"`,
... (majors first, then minors).

Abundance changes are multiplicative: a count `n` becomes
`round(n * (1 + effect))`. They can be specified in two ways:

- **Effect design matrices** (recommended). Supply both
  `effect_mat_progressor` and `effect_mat_control`, numeric matrices
  with one row per cell type and one column per visit. Entry `[k, t]` is
  the proportional change of cell type `k` at visit `t`, for example
  `0.3` for a 30% increase. Row names, if present, must be the cell type
  letters. This overrides `interaction_type`, `fc_interact`,
  `visit_effects_*` and `direction_by_cluster`.

- **Built-in patterns.** The first `n_major_interact_celltypes` major
  and last `n_minor_interact_celltypes` minor cell types are
  "interacting". Their effect in the outcome group (`disease = 1`)
  follows `interaction_type`: `"specific"` changes visit 1 only by
  `fc_interact`; `"differential"` changes every visit by `fc_interact`;
  `"opposite"` alternates `+fc_interact` and `-fc_interact` across
  visits. The control group is unchanged unless `visit_effects_control`
  is given.

The function calls [`set.seed()`](https://rdrr.io/r/base/Random.html)
with `seed`, so it changes the global random number stream.

## See also

[`generate_pseudo_pcs_time()`](https://sclaser.readthedocs.io/reference/generate_pseudo_pcs_time.md)
to simulate a matching embedding,
[`plot_celltype_proportions()`](https://sclaser.readthedocs.io/reference/plot_celltype_proportions.md)
to visualise the simulated trajectories, and
[`vignette("data-simulation", package = "scLASER")`](https://sclaser.readthedocs.io/articles/data-simulation.md).

## Examples

``` r
# Built-in pattern: cell types A and F rise at visit 1 in the outcome group
sim <- generate_dummy_data(
  n_cells = 30, n_major_cell_types = 4, n_minor_cell_types = 2,
  n_individuals = 8, time_points = 2, fc_interact = 0.5,
  interaction_type = "specific", seed = 1
)
head(sim)
#>   sample_id cell_type subject_id visit sex disease age bmi batch   interaction
#> 1  SUB_5_V0         D      SUB_5     0   0       0  38  24     1 visit:disease
#> 2  SUB_7_V0         A      SUB_7     0   1       0  58  29     3 visit:disease
#> 3  SUB_2_V1         A      SUB_2     1   0       1  24  19     2 visit:disease
#> 4  SUB_2_V1         A      SUB_2     1   0       1  24  19     2 visit:disease
#> 5  SUB_4_V1         A      SUB_4     1   0       1  32  16     4 visit:disease
#> 6  SUB_5_V0         B      SUB_5     0   0       0  38  24     1 visit:disease
#>   interact_term
#> 1             0
#> 2             0
#> 3             1
#> 4             1
#> 5             1
#> 6             0
table(sim$cell_type, sim$visit)
#>    
#>       0   1
#>   A 252 296
#>   B 235 238
#>   C 247 238
#>   D 240 244
#>   E  24  24
#>   F  24  28

# Design matrices: cell type A grows steadily in the outcome group
cell_types <- LETTERS[1:6]
E_prog <- matrix(0, 6, 3, dimnames = list(cell_types, paste0("V", 0:2)))
E_ctrl <- E_prog
E_prog["A", ] <- c(0, 0.3, 0.6)
sim3 <- generate_dummy_data(
  n_cells = 30, n_major_cell_types = 4, n_minor_cell_types = 2,
  n_individuals = 8, time_points = 3, seed = 1,
  effect_mat_progressor = E_prog, effect_mat_control = E_ctrl
)
nrow(sim3)
#> [1] 3155
```
