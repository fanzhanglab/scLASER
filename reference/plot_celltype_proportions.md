# Plot cell-type proportions across visits

Draws one panel per cell type showing, for every subject, the percentage
of that subject's cells belonging to the cell type at each visit. Lines
connect a subject's visits and are coloured by outcome group, so
time-by-outcome changes in abundance are easy to see.

## Usage

``` r
plot_celltype_proportions(
  object,
  highlight_cell_types = NULL,
  disease_var = "disease",
  disease_labels,
  disease_colors
)
```

## Arguments

- object:

  A [scLASER](https://sclaser.readthedocs.io/reference/scLASER-class.md)
  object whose `metadata` contains the columns `subject_id`, `visit`,
  `cell_type` and `disease_var`.

- highlight_cell_types:

  Optional character vector of cell types to mark with an asterisk in
  the panel titles, for example the cell types simulated to change.
  `NULL` marks none.

- disease_var:

  Character. Column of `object@metadata` holding the outcome group.

- disease_labels:

  Named character vector mapping outcome values to display labels, for
  example `c("0" = "Non-responder", "1" = "Responder")`.

- disease_colors:

  Named character vector mapping the display labels (the values of
  `disease_labels`) to colours.

## Value

Invisibly, the `ggplot` object. The plot is also printed.

## See also

[`generate_dummy_data()`](https://sclaser.readthedocs.io/reference/generate_dummy_data.md).

## Examples

``` r
sim <- generate_dummy_data(
  n_cells = 30, n_major_cell_types = 4, n_minor_cell_types = 2,
  n_individuals = 8, time_points = 3, fc_interact = 0.5,
  interaction_type = "differential", seed = 1
)
obj <- scLASER(metadata = sim)
plot_celltype_proportions(
  obj,
  highlight_cell_types = c("A", "F"),
  disease_labels = c("0" = "Non-responder", "1" = "Responder"),
  disease_colors = c("Non-responder" = "#4DAF4A", "Responder" = "#984EA3")
)
```
