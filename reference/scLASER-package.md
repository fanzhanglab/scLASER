# scLASER: Single-Cell Longitudinal Analysis, Simulation, and Visualization

scLASER detects time-dependent cellular neighborhood dynamics in
longitudinal single-cell studies and simulates longitudinal single-cell
data for power estimation.

A typical analysis stores every intermediate result in one
[scLASER](https://sclaser.readthedocs.io/reference/scLASER-class.md)
object:

1.  **Create** an object from per-cell metadata and a low-dimensional
    embedding with
    [`scLASER()`](https://sclaser.readthedocs.io/reference/scLASER.md),
    or simulate one with
    [`generate_dummy_data()`](https://sclaser.readthedocs.io/reference/generate_dummy_data.md)
    and
    [`generate_pseudo_pcs_time()`](https://sclaser.readthedocs.io/reference/generate_pseudo_pcs_time.md).

2.  **Embed and integrate** with
    [`compute_umap()`](https://sclaser.readthedocs.io/reference/compute_umap.md)
    and
    [`run_harmony()`](https://sclaser.readthedocs.io/reference/run_harmony.md).

3.  **Build association scores** (neighborhood abundance matrix PCs)
    with
    [`association_nam_scLASER()`](https://sclaser.readthedocs.io/reference/association_nam_scLASER.md).

4.  **Test** each score for a time-by-outcome interaction with
    [`scLASER_modeling()`](https://sclaser.readthedocs.io/reference/scLASER_modeling.md).

5.  **Interpret** the scores with
    [`plot_celltype_proportions()`](https://sclaser.readthedocs.io/reference/plot_celltype_proportions.md),
    [`mixOmics_plsda()`](https://sclaser.readthedocs.io/reference/mixOmics_plsda.md),
    [`getEstimatedNAM_CV()`](https://sclaser.readthedocs.io/reference/getEstimatedNAM_CV.md)
    and
    [`getROC_patientBootstrap()`](https://sclaser.readthedocs.io/reference/getROC_patientBootstrap.md).

See
[`vignette("scLASER")`](https://sclaser.readthedocs.io/articles/scLASER.md)
for a walkthrough and <https://sclaser.readthedocs.io/> for all
tutorials.

## Package options

- `sclaser.silent_startup`:

  Logical. If `FALSE`, a banner with the version, authors and lab
  website is shown when the package is attached. Defaults to `TRUE`.

## See also

Useful links:

- <https://sclaser.readthedocs.io/>

- <https://github.com/fanzhanglab/scLASER>

- Report bugs at <https://github.com/fanzhanglab/scLASER/issues>

## Author

**Maintainer**: Juan Vargas <juan.vargas@cuanschutz.edu>

Authors:

- Lauren Vanderlinden <lauren.vanderlinden@cuanschutz.edu>

- Fan Zhang <fanzhanglab@gmail.com>
