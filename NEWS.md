# scLASER 0.0.0.9000

## Documentation

* New documentation website at <https://sclaser.readthedocs.io/> with a
  step-by-step walkthrough, tutorials, an IBD case study and a function
  reference grouped by workflow step.
* All exported functions now have complete documentation, including return
  values and runnable examples based on simulated data.
* New "Get started" vignette that runs the whole workflow on a small simulated
  study. The simulation and pipeline tutorials are now package vignettes that
  build without external data.

## Bug fixes

* `run_harmony()` now uses `harmony::RunHarmony()`. It previously called
  `harmony::HarmonyMatrix()`, which was removed in harmony 2.0, so it failed
  with current harmony. scLASER now requires harmony (>= 1.0.0). The
  `epsilon.*` and `max.iter.*` arguments still work as before;
  `do_pca = TRUE` is no longer supported.
* `association_nam_scLASER()` no longer fails when `covs = NULL` (the
  default).
* `association_nam_scLASER()` now respects `verbose = FALSE` for all progress
  messages and no longer uses the deprecated `dgTMatrix` coercion from
  Matrix.
* `mixOmics_plsda()` documentation now describes the cross-validation result
  correctly: the chosen number of components is used for the final fit, and no
  `plsda_cv` attribute is attached.

## Packaging

* The CITATION file uses `bibentry()`.
* `DESCRIPTION` declares all used packages and a `biocViews` field, so that
  `remotes::install_github()` installs the Bioconductor dependency mixOmics.
