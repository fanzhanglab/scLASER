# scLASER <img src="man/figures/logo.png" align="right" width="140" alt="scLASER logo" />

<!-- badges: start -->
[![R-CMD-check](https://github.com/fanzhanglab/scLASER/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/fanzhanglab/scLASER/actions/workflows/R-CMD-check.yaml)
[![Documentation](https://img.shields.io/badge/docs-sclaser.readthedocs.io-7B3F8C)](https://sclaser.readthedocs.io/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25096805.svg)](https://doi.org/10.5281/zenodo.25096805)
<!-- badges: end -->

**Single-cell Longitudinal Analysis, Simulation, and Visualization**

Longitudinal single-cell clinical studies follow the same people over time,
which makes it possible to track how their cells change, for example over a
course of treatment. Methods for modelling these within-person changes, and
for estimating how large a study needs to be, are still limited.

scLASER **detects time-dependent cellular neighborhood dynamics** and
**simulates longitudinal single-cell data sets for power estimation**. In
benchmarks it is especially sensitive to **non-linear** temporal patterns. In
inflammatory bowel disease it reveals treatment-responsive NOTCH3<sup>+</sup>
stromal trajectories, and in COVID-19 it identifies distinct axes of T cell
activity over disease progression.

<img src="man/figures/scLASER-overview.png" width="100%" alt="scLASER overview: the simulator, simulated cell-type trajectories, power across effect sizes and cohort sizes, association scores on a UMAP, and ROC curves for cell types." />

## What scLASER does

- **Simulate** multi-visit single-cell cohorts in which chosen cell types
  change over time differently between outcome groups (for example treatment
  responders and non-responders).
- **Detect** linear and non-linear time-dependent cellular dynamics associated
  with the outcome, using mixed models on neighborhood abundance matrix PCs.
- **Score** every cell with an association score that measures its
  contribution to the time-by-outcome effect.
- **Validate** how well association scores identify cell types in held-out
  patients, with patient-level cross-validation and bootstrap.

## Installation

scLASER depends on [mixOmics](https://bioconductor.org/packages/mixOmics/)
from Bioconductor. `remotes` installs it automatically:

```r
# install.packages("remotes")
remotes::install_github("fanzhanglab/scLASER")
```

## Quick start

```r
library(scLASER)

# 1. Simulate a three-visit study
meta <- generate_dummy_data(n_cells = 100, n_individuals = 30, time_points = 3,
                            seed = 1)
pcs  <- generate_pseudo_pcs_time(meta, n_pcs = 20, cluster_ratio = 0.8)

# 2. Build the object, embed and integrate
obj <- scLASER(metadata = meta, pcs = pcs)
obj <- compute_umap(obj)
obj <- run_harmony(obj, batch_col = "sample_id", plot_convergence = FALSE)

# 3. Association scores
obj@metadata$disease <- as.numeric(obj@metadata$disease)
obj <- association_nam_scLASER(obj, test_var = "disease",
                               samplem_key = "sample_id", graph_use = "RNA_nn",
                               batches = "batch", covs = c("age", "sex"))

# 4. Test for time-by-outcome interactions
obj <- scLASER_modeling(obj, disease_var = "disease", time_var = "visit")
head(obj@pipeline_output)
```

## Documentation

Tutorials and the full function reference are at
**<https://sclaser.readthedocs.io/>**:

| | |
|:--|:--|
| [Get started](https://sclaser.readthedocs.io/articles/scLASER.html) | The whole workflow on one page |
| [Simulating longitudinal data](https://sclaser.readthedocs.io/articles/data-simulation.html) | Effect matrices, built-in patterns and pseudo-PCs |
| [Longitudinal analysis pipeline](https://sclaser.readthedocs.io/articles/longitudinal-pipeline.html) | Every step on a 110,000-cell simulated study |
| [Case study: IBD](https://sclaser.readthedocs.io/articles/ibd-case-study.html) | Anti-TNF response in a published cohort |
| [Reference](https://sclaser.readthedocs.io/reference/index.html) | All functions, grouped by workflow step |

## Citation

Run `citation("scLASER")` in R, or cite the software archive
<https://doi.org/10.5281/zenodo.25096805>.

## Contact

scLASER is developed in the [Fan Zhang Lab](https://fanzhanglab.org) at the
University of Colorado Anschutz Medical Campus. Please report bugs and
questions as [GitHub issues](https://github.com/fanzhanglab/scLASER/issues).
