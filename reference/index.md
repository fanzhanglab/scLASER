# Package index

## The scLASER object

Every analysis step reads from and writes to one S4 object.

- [`scLASER()`](https://sclaser.readthedocs.io/reference/scLASER.md) :
  Create a scLASER object
- [`scLASER-class`](https://sclaser.readthedocs.io/reference/scLASER-class.md)
  : The scLASER S4 class
- [`show(`*`<scLASER>`*`)`](https://sclaser.readthedocs.io/reference/show-scLASER-method.md)
  : Display a scLASER object

## Simulate a longitudinal study

Generate cohorts with known time-by-outcome effects for benchmarking and
power analysis.

- [`generate_dummy_data()`](https://sclaser.readthedocs.io/reference/generate_dummy_data.md)
  : Simulate longitudinal single-cell metadata
- [`generate_pseudo_pcs_time()`](https://sclaser.readthedocs.io/reference/generate_pseudo_pcs_time.md)
  : Simulate principal components with longitudinal structure
- [`plot_celltype_proportions()`](https://sclaser.readthedocs.io/reference/plot_celltype_proportions.md)
  : Plot cell-type proportions across visits

## Embed and integrate

Visualise cells and remove batch effects before building association
scores.

- [`compute_umap()`](https://sclaser.readthedocs.io/reference/compute_umap.md)
  : Compute a UMAP embedding from stored PCs
- [`run_harmony()`](https://sclaser.readthedocs.io/reference/run_harmony.md)
  : Run Harmony batch correction on stored PCs

## Association scores and longitudinal testing

Build neighborhood abundance matrix PCs and test them for
time-by-outcome interactions with mixed models.

- [`association_nam_scLASER()`](https://sclaser.readthedocs.io/reference/association_nam_scLASER.md)
  : Build association scores from a neighborhood abundance matrix
- [`scLASER_modeling()`](https://sclaser.readthedocs.io/reference/scLASER_modeling.md)
  : Test association scores for time-by-outcome interactions

## Interpret association scores

Relate association scores to cell types and check that they generalise
to new patients.

- [`mixOmics_plsda()`](https://sclaser.readthedocs.io/reference/mixOmics_plsda.md)
  : PLS-DA on the neighborhood abundance matrix
- [`getEstimatedNAM_CV()`](https://sclaser.readthedocs.io/reference/getEstimatedNAM_CV.md)
  : Estimate NAM PCs for held-out patients by cross-validation
- [`getROC_patientBootstrap()`](https://sclaser.readthedocs.io/reference/getROC_patientBootstrap.md)
  : ROC analysis of a cell type with patient-level bootstrap confidence
  intervals

## Package

- [`scLASER-package`](https://sclaser.readthedocs.io/reference/scLASER-package.md)
  : scLASER: Single-Cell Longitudinal Analysis, Simulation, and
  Visualization
