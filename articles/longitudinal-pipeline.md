# Longitudinal analysis pipeline

**Precomputed tutorial.** This analysis takes several minutes on 110,431
cells, so the code below is not run when the documentation is built. The
printed output and figures were saved from a full run of the same code.
To reproduce the analysis, simulate a cohort as in [Simulating
longitudinal single-cell
data](https://sclaser.readthedocs.io/articles/data-simulation.html).

This tutorial applies the full scLASER pipeline to a simulated study: 30
subjects, split into responders and non-responders, sampled at three
visits (`V0`, `V1`, `V2`), with ten cell types `A` to `J`. In
responders, cell types `A` and `I` peak at `V1` and partly return by
`V2`, while `B` and `J` dip and partly recover. The other cell types do
not change. We want scLASER to find that signal without being told where
it is.

``` r

library(scLASER)
library(dplyr)
library(ggplot2)
```

## 1. Create the object

The cohort’s per-cell metadata (from
[`generate_dummy_data()`](https://sclaser.readthedocs.io/reference/generate_dummy_data.md))
and 20 pseudo-PCs (from
[`generate_pseudo_pcs_time()`](https://sclaser.readthedocs.io/reference/generate_pseudo_pcs_time.md))
were saved as `metadata.rds` and `pcs.rds`.

``` r

obj <- scLASER(
  metadata = readRDS("metadata.rds"),
  pcs      = readRDS("pcs.rds")
)
obj
#> scLASER object
#> ---------------
#> Slots:
#>   metadata:  110431 11
#>   pcs:  110431 20
#>   umap:
#>   harmony:
#>   nam_pcs:
#>   NAM_matrix:
#>   plsda_LV:
#>   pipeline_output:
```

``` r

plot_celltype_proportions(
  obj,
  disease_var    = "disease",
  disease_labels = c("0" = "Non-responder", "1" = "Responder"),
  disease_colors = c("Non-responder" = "#4DAF4A", "Responder" = "#984EA3")
)
```

![Per-subject cell-type percentages over three visits. Responders
(purple) show a peak in A and I and a dip in B and J at
V1.](figures/pipeline-proportions.png)

Per-subject cell-type percentages over three visits. Responders (purple)
show a peak in A and I and a dip in B and J at V1.

### What lives in a scLASER object

A `scLASER` object is an S4 container with one slot per pipeline output,
so later steps reuse earlier results without recomputing them. This
tutorial fills the slots in this order:

| Slot | Contents | Filled by |
|:---|:---|:---|
| `@metadata` | per-cell metadata: sample, subject, visit, outcome, covariates | [`scLASER()`](https://sclaser.readthedocs.io/reference/scLASER.md) |
| `@pcs` | low-dimensional embedding (here, pseudo-PCs) | [`scLASER()`](https://sclaser.readthedocs.io/reference/scLASER.md) |
| `@umap` | two-dimensional UMAP for plotting | [`compute_umap()`](https://sclaser.readthedocs.io/reference/compute_umap.md) |
| `@harmony` | batch-corrected embedding | [`run_harmony()`](https://sclaser.readthedocs.io/reference/run_harmony.md) |
| `@nam_pcs` | association scores (NAM PCs), one column per score | [`association_nam_scLASER()`](https://sclaser.readthedocs.io/reference/association_nam_scLASER.md) |
| `@NAM_matrix` | neighborhood abundance matrix | [`association_nam_scLASER()`](https://sclaser.readthedocs.io/reference/association_nam_scLASER.md) |
| `@pipeline_output` | mixed-model results with likelihood ratio test p-values | [`scLASER_modeling()`](https://sclaser.readthedocs.io/reference/scLASER_modeling.md) |

## 2. Embed and integrate

[`compute_umap()`](https://sclaser.readthedocs.io/reference/compute_umap.md)
adds a UMAP for plotting.
[`run_harmony()`](https://sclaser.readthedocs.io/reference/run_harmony.md)
removes sample-level batch effects from the PCs; the association scores
are built on this corrected embedding.

``` r

obj <- compute_umap(obj, n_neighbors = 30, metric = "cosine", min_dist = 0.01)

obj <- run_harmony(
  obj,
  batch_col        = "sample_id",
  theta            = 2,
  epsilon.cluster  = -Inf,
  epsilon.harmony  = -Inf,
  max.iter.cluster = 30,
  max.iter.harmony = 10,
  plot_convergence = FALSE
)
```

## 3. Build association scores

[`association_nam_scLASER()`](https://sclaser.readthedocs.io/reference/association_nam_scLASER.md)
builds a nearest-neighbor graph on the Harmony embedding, computes the
neighborhood abundance matrix (NAM; how each sample’s cells are
distributed over every cell’s neighborhood), regresses out the sample
covariates and decomposes it into NAM PCs. Each NAM PC assigns every
cell an **association score**. The outcome must be numeric.

``` r

obj@metadata$disease <- as.numeric(obj@metadata$disease)

obj <- association_nam_scLASER(
  obj         = obj,
  test_var    = "disease",
  samplem_key = "sample_id",
  graph_use   = "RNA_nn",
  batches     = "batch",
  covs        = c("age", "sex"),
  Nnull       = 1000,
  n_pcs       = 20,
  seed        = 1234,
  return_nam  = TRUE,
  key         = "NAM_"
)
```

## 4. Test for time-by-outcome effects

[`scLASER_modeling()`](https://sclaser.readthedocs.io/reference/scLASER_modeling.md)
fits a linear mixed model to each of the 20 scores, with random
intercepts for samples nested in subjects. Because there are three
visits, it fits time as continuous, categorical and quadratic, keeps the
model with the lowest AIC, and tests the outcome-by-time interaction
with a likelihood ratio test (LRT).

``` r

obj <- scLASER_modeling(
  obj,
  disease_var = "disease",
  time_var    = "visit",
  covariates  = c("age", "sex"),
  subject_var = "subject_id",
  sample_var  = "sample_id"
)
```

`obj@pipeline_output` has one row per model term per score. One row per
score, with a Benjamini-Hochberg FDR added, gives the overview:

``` r

lrt <- obj@pipeline_output |>
  distinct(NAMscore, best_model, lrt_pval) |>
  mutate(FDR = p.adjust(lrt_pval, method = "BH")) |>
  arrange(lrt_pval)
```

| NAM PC | Selected time model | LRT p-value |   BH FDR |
|:-------|:--------------------|------------:|---------:|
| PC1    | quadratic time      |    7.89e-46 | 1.58e-44 |
| PC8    | time as continuous  |     0.00185 |   0.0185 |
| PC7    | time as categorical |      0.0269 |    0.154 |
| PC17   | time as continuous  |      0.0308 |    0.154 |
| PC3    | time as continuous  |       0.042 |    0.168 |
| PC2    | time as continuous  |       0.097 |    0.323 |
| PC12   | time as continuous  |       0.262 |    0.557 |
| PC14   | time as continuous  |       0.275 |    0.557 |
| PC4    | time as continuous  |       0.291 |    0.557 |
| PC20   | time as continuous  |       0.293 |    0.557 |
| PC9    | time as continuous  |       0.306 |    0.557 |
| PC19   | time as categorical |       0.348 |    0.581 |
| PC15   | time as continuous  |       0.448 |    0.689 |
| PC13   | time as continuous  |       0.525 |    0.749 |
| PC6    | time as continuous  |       0.656 |    0.848 |
| PC16   | time as continuous  |       0.679 |    0.848 |
| PC10   | time as continuous  |       0.725 |    0.853 |
| PC11   | time as continuous  |       0.843 |    0.927 |
| PC18   | time as continuous  |       0.881 |    0.927 |
| PC5    | time as continuous  |       0.931 |    0.931 |

**PC1 stands out** (LRT p = 7.9 × 10⁻⁴⁶), and its trajectory is best
described by quadratic time, matching the simulated peak-and-return
pattern. Its fixed effects show where the signal comes from: large
`disease1:visit` and opposite-signed `disease1:I(visit^2)` interaction
terms.

| Term                  |  Estimate | Std. error |     DF |      t |  p-value |
|:----------------------|----------:|-----------:|-------:|-------:|---------:|
| `(Intercept)`         | -0.000257 |   4.36e-05 | 110341 |  -5.90 | 3.75e-09 |
| `disease1`            |  3.68e-05 |   3.84e-05 |     26 |   0.96 |    0.347 |
| `visit`               |  0.000103 |   6.66e-05 |     56 |   1.55 |    0.126 |
| `I(visit^2)`          | -4.66e-05 |    3.2e-05 |     56 |  -1.46 |    0.151 |
| `age`                 | -1.69e-06 |   8.88e-07 |     26 |  -1.91 |   0.0678 |
| `sex`                 |  5.42e-05 |   2.42e-05 |     26 |   2.24 |   0.0341 |
| `disease1:visit`      |   0.00269 |   9.41e-05 |     56 |  28.58 | 4.39e-35 |
| `disease1:I(visit^2)` |  -0.00116 |   4.52e-05 |     56 | -25.61 | 1.34e-32 |

Full [`obj@pipeline`](mailto:obj@pipeline)`_output` as printed

    #>     NAMscore          best_model              coefficient         Value
    #> 1        PC1      quadratic time              (Intercept) -2.569895e-04
    #> 2        PC1      quadratic time                 disease1  3.683098e-05
    #> 3        PC1      quadratic time                    visit  1.034027e-04
    #> 4        PC1      quadratic time               I(visit^2) -4.660129e-05
    #> 5        PC1      quadratic time                      age -1.692345e-06
    #> 6        PC1      quadratic time                      sex  5.422767e-05
    #> 7        PC1      quadratic time           disease1:visit  2.690323e-03
    #> 8        PC1      quadratic time      disease1:I(visit^2) -1.158410e-03
    #> 9        PC2  time as continuous              (Intercept) -1.503409e-04
    #> 10       PC2  time as continuous                 disease1  3.072001e-04
    #> 11       PC2  time as continuous                    visit  1.375216e-04
    #> 12       PC2  time as continuous                      age  3.074633e-07
    #> 13       PC2  time as continuous                      sex -1.707548e-05
    #> 14       PC2  time as continuous           disease1:visit -2.634182e-04
    #> 15       PC3  time as continuous              (Intercept)  4.244295e-04
    #> 16       PC3  time as continuous                 disease1 -4.836278e-04
    #> 17       PC3  time as continuous                    visit -2.700006e-04
    #> 18       PC3  time as continuous                      age -3.012003e-07
    #> 19       PC3  time as continuous                      sex -5.149478e-05
    #> 20       PC3  time as continuous           disease1:visit  3.327619e-04
    #> 21       PC4  time as continuous              (Intercept)  7.722892e-05
    #> 22       PC4  time as continuous                 disease1  2.201906e-04
    #> 23       PC4  time as continuous                    visit  4.906365e-05
    #> 24       PC4  time as continuous                      age -4.710613e-07
    #> 25       PC4  time as continuous                      sex  1.793793e-05
    #> 26       PC4  time as continuous           disease1:visit -1.650416e-04
    #> 27       PC5  time as continuous              (Intercept) -1.482104e-04
    #> 28       PC5  time as continuous                 disease1  1.082420e-05
    #> 29       PC5  time as continuous                    visit  7.341283e-05
    #> 30       PC5  time as continuous                      age -9.305776e-07
    #> 31       PC5  time as continuous                      sex -1.753727e-05
    #> 32       PC5  time as continuous           disease1:visit -1.489827e-05
    #> 33       PC6  time as continuous              (Intercept)  4.903497e-05
    #> 34       PC6  time as continuous                 disease1  2.270369e-04
    #> 35       PC6  time as continuous                    visit -2.344475e-05
    #> 36       PC6  time as continuous                      age -1.454597e-06
    #> 37       PC6  time as continuous                      sex  3.401131e-05
    #> 38       PC6  time as continuous           disease1:visit -7.744268e-05
    #> 39       PC7 time as categorical              (Intercept) -1.363165e-04
    #> 40       PC7 time as categorical                 disease1  2.748542e-04
    #> 41       PC7 time as categorical          visit_fac__tmp1  2.171562e-04
    #> 42       PC7 time as categorical          visit_fac__tmp2  1.391357e-04
    #> 43       PC7 time as categorical                      age -8.056329e-08
    #> 44       PC7 time as categorical                      sex  7.001036e-07
    #> 45       PC7 time as categorical disease1:visit_fac__tmp1 -1.038412e-04
    #> 46       PC7 time as categorical disease1:visit_fac__tmp2 -8.511999e-04
    #> 47       PC8  time as continuous              (Intercept) -8.712439e-05
    #> 48       PC8  time as continuous                 disease1  6.619131e-04
    #> 49       PC8  time as continuous                    visit  2.538722e-04
    #> 50       PC8  time as continuous                      age  3.277422e-08
    #> 51       PC8  time as continuous                      sex  1.484351e-05
    #> 52       PC8  time as continuous           disease1:visit -5.502401e-04
    #> 53       PC9  time as continuous              (Intercept)  2.340799e-04
    #> 54       PC9  time as continuous                 disease1 -3.494508e-04
    #> 55       PC9  time as continuous                    visit -1.177764e-04
    #> 56       PC9  time as continuous                      age  6.647890e-07
    #> 57       PC9  time as continuous                      sex -8.425743e-06
    #> 58       PC9  time as continuous           disease1:visit  1.901468e-04
    #> 59      PC10  time as continuous              (Intercept) -3.459639e-04
    #> 60      PC10  time as continuous                 disease1  9.839173e-05
    #> 61      PC10  time as continuous                    visit  1.083174e-04
    #> 62      PC10  time as continuous                      age -1.017629e-06
    #> 63      PC10  time as continuous                      sex  1.208800e-05
    #> 64      PC10  time as continuous           disease1:visit -6.513790e-05
    #> 65      PC11  time as continuous              (Intercept) -1.094549e-04
    #> 66      PC11  time as continuous                 disease1 -1.565353e-04
    #> 67      PC11  time as continuous                    visit  1.664653e-04
    #> 68      PC11  time as continuous                      age  8.911248e-08
    #> 69      PC11  time as continuous                      sex -2.956169e-05
    #> 70      PC11  time as continuous           disease1:visit  3.609046e-05
    #> 71      PC12  time as continuous              (Intercept)  7.673721e-05
    #> 72      PC12  time as continuous                 disease1  2.385954e-04
    #> 73      PC12  time as continuous                    visit -3.528145e-05
    #> 74      PC12  time as continuous                      age -2.020677e-07
    #> 75      PC12  time as continuous                      sex  6.138782e-07
    #> 76      PC12  time as continuous           disease1:visit -2.105273e-04
    #> 77      PC13  time as continuous              (Intercept)  7.752198e-05
    #> 78      PC13  time as continuous                 disease1 -2.117631e-04
    #> 79      PC13  time as continuous                    visit  8.376445e-05
    #> 80      PC13  time as continuous                      age  3.064272e-07
    #> 81      PC13  time as continuous                      sex -1.777911e-05
    #> 82      PC13  time as continuous           disease1:visit  1.187226e-04
    #> 83      PC14  time as continuous              (Intercept)  6.810127e-05
    #> 84      PC14  time as continuous                 disease1  1.344065e-04
    #> 85      PC14  time as continuous                    visit  1.887932e-05
    #> 86      PC14  time as continuous                      age -2.385942e-07
    #> 87      PC14  time as continuous                      sex -1.547108e-06
    #> 88      PC14  time as continuous           disease1:visit -2.053311e-04
    #> 89      PC15  time as continuous              (Intercept)  1.489858e-04
    #> 90      PC15  time as continuous                 disease1 -2.707458e-04
    #> 91      PC15  time as continuous                    visit -7.523376e-05
    #> 92      PC15  time as continuous                      age  2.764565e-07
    #> 93      PC15  time as continuous                      sex -4.593288e-05
    #> 94      PC15  time as continuous           disease1:visit  1.465799e-04
    #> 95      PC16  time as continuous              (Intercept) -7.911792e-05
    #> 96      PC16  time as continuous                 disease1 -1.575008e-04
    #> 97      PC16  time as continuous                    visit  5.887338e-05
    #> 98      PC16  time as continuous                      age -4.844636e-07
    #> 99      PC16  time as continuous                      sex -3.618443e-05
    #> 100     PC16  time as continuous           disease1:visit  7.923476e-05
    #> 101     PC17  time as continuous              (Intercept)  2.444860e-04
    #> 102     PC17  time as continuous                 disease1 -5.013617e-04
    #> 103     PC17  time as continuous                    visit -2.806706e-04
    #> 104     PC17  time as continuous                      age  1.409397e-06
    #> 105     PC17  time as continuous                      sex -5.733174e-05
    #> 106     PC17  time as continuous           disease1:visit  4.041041e-04
    #> 107     PC18  time as continuous              (Intercept)  3.469988e-05
    #> 108     PC18  time as continuous                 disease1  2.115328e-04
    #> 109     PC18  time as continuous                    visit -8.409301e-05
    #> 110     PC18  time as continuous                      age -1.098380e-06
    #> 111     PC18  time as continuous                      sex  6.437519e-05
    #> 112     PC18  time as continuous           disease1:visit  2.814403e-05
    #> 113     PC19 time as categorical              (Intercept) -4.341786e-04
    #> 114     PC19 time as categorical                 disease1  4.850465e-05
    #> 115     PC19 time as categorical          visit_fac__tmp1  7.201892e-04
    #> 116     PC19 time as categorical          visit_fac__tmp2  4.859524e-04
    #> 117     PC19 time as categorical                      age  6.620503e-07
    #> 118     PC19 time as categorical                      sex -3.777513e-05
    #> 119     PC19 time as categorical disease1:visit_fac__tmp1 -5.264481e-04
    #> 120     PC19 time as categorical disease1:visit_fac__tmp2 -1.943368e-04
    #> 121     PC20  time as continuous              (Intercept) -1.140327e-04
    #> 122     PC20  time as continuous                 disease1  5.706282e-04
    #> 123     PC20  time as continuous                    visit -1.007560e-04
    #> 124     PC20  time as continuous                      age -2.722724e-06
    #> 125     PC20  time as continuous                      sex  1.084272e-04
    #> 126     PC20  time as continuous           disease1:visit -1.905545e-04
    #>        Std.Error     DF       t.value      p.value     lrt_pval       AIC
    #> 1   4.359116e-05 110341  -5.895449457 3.747451e-09 7.891040e-46 -973702.6
    #> 2   3.843450e-05     26   0.958279053 3.467489e-01 7.891040e-46 -973702.6
    #> 3   6.655005e-05     56   1.553758462 1.258759e-01 7.891040e-46 -973702.6
    #> 4   3.198597e-05     56  -1.456929209 1.507206e-01 7.891040e-46 -973702.6
    #> 5   8.879190e-07     26  -1.905968307 6.776663e-02 7.891040e-46 -973702.6
    #> 6   2.424686e-05     26   2.236482251 3.411590e-02 7.891040e-46 -973702.6
    #> 7   9.412952e-05     56  28.581078498 4.388927e-35 7.891040e-46 -973702.6
    #> 8   4.523572e-05     56 -25.608306429 1.338305e-32 7.891040e-46 -973702.6
    #> 9   2.552530e-04 110341  -0.588987746 5.558707e-01 9.704569e-02 -973552.2
    #> 10  2.133321e-04     26   1.440008471 1.617984e-01 9.704569e-02 -973552.2
    #> 11  1.109637e-04     58   1.239338723 2.202117e-01 9.704569e-02 -973552.2
    #> 12  5.365559e-06     26   0.057303125 9.547419e-01 9.704569e-02 -973552.2
    #> 13  1.466406e-04     26  -0.116444416 9.081951e-01 9.704569e-02 -973552.2
    #> 14  1.569260e-04     58  -1.678614647 9.860775e-02 9.704569e-02 -973552.2
    #> 15  2.446281e-04 110341   1.734998632 8.274384e-02 4.203852e-02 -973789.9
    #> 16  2.112887e-04     26  -2.288943613 3.045239e-02 4.203852e-02 -973789.9
    #> 17  1.143703e-04     58  -2.360757541 2.162018e-02 4.203852e-02 -973789.9
    #> 18  5.047513e-06     26  -0.059672997 9.528724e-01 4.203852e-02 -973789.9
    #> 19  1.379480e-04     26  -0.373291208 7.119581e-01 4.203852e-02 -973789.9
    #> 20  1.617437e-04     58   2.057340658 4.415893e-02 4.203852e-02 -973789.9
    #> 21  2.843812e-04 110341   0.271568297 7.859545e-01 2.910545e-01 -974256.2
    #> 22  2.267072e-04     26   0.971255551 3.403706e-01 2.910545e-01 -974256.2
    #> 23  1.100387e-04     58   0.445876240 6.573467e-01 2.910545e-01 -974256.2
    #> 24  6.120808e-06     26  -0.076960647 9.392440e-01 2.910545e-01 -974256.2
    #> 25  1.672824e-04     26   0.107231425 9.154286e-01 2.910545e-01 -974256.2
    #> 26  1.556179e-04     58  -1.060556536 2.932880e-01 2.910545e-01 -974256.2
    #> 27  2.612803e-04 110341  -0.567246766 5.705477e-01 9.313224e-01 -974294.6
    #> 28  2.256903e-04     26   0.047960420 9.621143e-01 9.313224e-01 -974294.6
    #> 29  1.221762e-04     58   0.600876844 5.502631e-01 9.313224e-01 -974294.6
    #> 30  5.390844e-06     26  -0.172621867 8.642854e-01 9.313224e-01 -974294.6
    #> 31  1.473317e-04     26  -0.119032545 9.061645e-01 9.313224e-01 -974294.6
    #> 32  1.727829e-04     58  -0.086225364 9.315842e-01 9.313224e-01 -974294.6
    #> 33  2.624881e-04 110341   0.186808379 8.518112e-01 6.557032e-01 -974289.0
    #> 34  2.267190e-04     26   1.001402084 3.258618e-01 6.557032e-01 -974289.0
    #> 35  1.227241e-04     58  -0.191036306 8.491643e-01 6.557032e-01 -974289.0
    #> 36  5.415971e-06     26  -0.268575512 7.903760e-01 6.557032e-01 -974289.0
    #> 37  1.480184e-04     26   0.229777501 8.200628e-01 6.557032e-01 -974289.0
    #> 38  1.735577e-04     58  -0.446207127 6.571091e-01 6.557032e-01 -974289.0
    #> 39  2.651134e-04 110341  -0.514181800 6.071259e-01 2.690447e-02 -974754.1
    #> 40  2.416821e-04     26   1.137255079 2.658044e-01 2.690447e-02 -974754.1
    #> 41  2.392926e-04     56   0.907492033 3.680354e-01 2.690447e-02 -974754.1
    #> 42  2.392989e-04     56   0.581430471 5.632835e-01 2.690447e-02 -974754.1
    #> 43  5.281477e-06     26  -0.015253932 9.879460e-01 2.690447e-02 -974754.1
    #> 44  1.443426e-04     26   0.004850292 9.961671e-01 2.690447e-02 -974754.1
    #> 45  3.384127e-04     56  -0.306847877 7.600973e-01 2.690447e-02 -974754.1
    #> 46  3.384191e-04     56  -2.515224076 1.479238e-02 2.690447e-02 -974754.1
    #> 47  2.617557e-04 110341  -0.332846215 7.392510e-01 1.850291e-03 -975378.1
    #> 48  2.248284e-04     26   2.944080948 6.738284e-03 1.850291e-03 -975378.1
    #> 49  1.209288e-04     58   2.099353330 4.014786e-02 1.850291e-03 -975378.1
    #> 50  5.418659e-06     26   0.006048399 9.952203e-01 1.850291e-03 -975378.1
    #> 51  1.480919e-04     26   0.100231690 9.209293e-01 1.850291e-03 -975378.1
    #> 52  1.710188e-04     58  -3.217424402 2.117916e-03 1.850291e-03 -975378.1
    #> 53  2.807980e-04 110341   0.833623738 4.044948e-01 3.064610e-01 -975115.1
    #> 54  2.422978e-04     26  -1.442236730 1.611744e-01 3.064610e-01 -975115.1
    #> 55  1.310116e-04     58  -0.898976233 3.723824e-01 3.064610e-01 -975115.1
    #> 56  5.797123e-06     26   0.114675686 9.095832e-01 3.064610e-01 -975115.1
    #> 57  1.584358e-04     26  -0.053180804 9.579944e-01 3.064610e-01 -975115.1
    #> 58  1.852781e-04     58   1.026277728 3.090219e-01 3.064610e-01 -975115.1
    #> 59  2.931240e-04 110341  -1.180264654 2.378975e-01 7.249861e-01 -976045.4
    #> 60  2.478602e-04     26   0.396964532 6.946334e-01 7.249861e-01 -976045.4
    #> 61  1.308451e-04     58   0.827828846 4.111608e-01 7.249861e-01 -976045.4
    #> 62  6.122456e-06     26  -0.166212581 8.692755e-01 7.249861e-01 -976045.4
    #> 63  1.673276e-04     26   0.072241511 9.429626e-01 7.249861e-01 -976045.4
    #> 64  1.850426e-04     58  -0.352015657 7.261023e-01 7.249861e-01 -976045.4
    #> 65  2.747305e-04 110341  -0.398408349 6.903300e-01 8.425317e-01 -975006.6
    #> 66  2.372744e-04     26  -0.659722882 5.152336e-01 8.425317e-01 -975006.6
    #> 67  1.284255e-04     58   1.296201481 2.000402e-01 8.425317e-01 -975006.6
    #> 68  5.668844e-06     26   0.015719691 9.875780e-01 8.425317e-01 -975006.6
    #> 69  1.549298e-04     26  -0.190806994 8.501589e-01 8.425317e-01 -975006.6
    #> 70  1.816207e-04     58   0.198713355 8.431819e-01 8.425317e-01 -975006.6
    #> 71  2.829691e-04 110341   0.271185857 7.862486e-01 2.618253e-01 -975343.7
    #> 72  2.443339e-04     26   0.976513629 3.378089e-01 2.618253e-01 -975343.7
    #> 73  1.322119e-04     58  -0.266855259 7.905271e-01 2.618253e-01 -975343.7
    #> 74  5.839634e-06     26  -0.034602793 9.726608e-01 2.618253e-01 -975343.7
    #> 75  1.595977e-04     26   0.003846410 9.969604e-01 2.618253e-01 -975343.7
    #> 76  1.869756e-04     58  -1.125961221 2.648194e-01 2.618253e-01 -975343.7
    #> 77  2.904493e-04 110341   0.266903627 7.895439e-01 5.245666e-01 -975523.0
    #> 78  2.472765e-04     26  -0.856381656 3.996110e-01 5.245666e-01 -975523.0
    #> 79  1.316238e-04     58   0.636392692 5.270241e-01 5.245666e-01 -975523.0
    #> 80  6.043405e-06     26   0.050704395 9.599486e-01 5.245666e-01 -975523.0
    #> 81  1.651670e-04     26  -0.107643237 9.151051e-01 5.245666e-01 -975523.0
    #> 82  1.861439e-04     58   0.637799954 5.261140e-01 5.245666e-01 -975523.0
    #> 83  2.838584e-04 110341   0.239912854 8.103983e-01 2.748582e-01 -975268.8
    #> 84  2.450091e-04     26   0.548577479 5.879756e-01 2.748582e-01 -975268.8
    #> 85  1.325206e-04     58   0.142463266 8.872078e-01 2.748582e-01 -975268.8
    #> 86  5.859304e-06     26  -0.040720575 9.678297e-01 2.748582e-01 -975268.8
    #> 87  1.601353e-04     26  -0.009661256 9.923653e-01 2.748582e-01 -975268.8
    #> 88  1.874122e-04     58  -1.095612533 2.777770e-01 2.748582e-01 -975268.8
    #> 89  2.917735e-04 110341   0.510621473 6.096172e-01 4.481046e-01 -975590.0
    #> 90  2.519936e-04     26  -1.074415381 2.925069e-01 4.481046e-01 -975590.0
    #> 91  1.363911e-04     58  -0.551603126 5.833393e-01 4.481046e-01 -975590.0
    #> 92  6.020522e-06     26   0.045919021 9.637257e-01 4.481046e-01 -975590.0
    #> 93  1.645416e-04     26  -0.279156733 7.823331e-01 4.481046e-01 -975590.0
    #> 94  1.928859e-04     58   0.759930943 4.503739e-01 4.481046e-01 -975590.0
    #> 95  2.891817e-04 110341  -0.273592406 7.843984e-01 6.787938e-01 -975626.9
    #> 96  2.497821e-04     26  -0.630553021 5.338365e-01 6.787938e-01 -975626.9
    #> 97  1.352107e-04     58   0.435419574 6.648740e-01 6.787938e-01 -975626.9
    #> 98  5.966658e-06     26  -0.081195139 9.359086e-01 6.787938e-01 -975626.9
    #> 99  1.630694e-04     26  -0.221895874 8.261286e-01 6.787938e-01 -975626.9
    #> 100 1.912165e-04     58   0.414371982 6.801302e-01 6.787938e-01 -975626.9
    #> 101 2.948292e-04 110341   0.829246171 4.069669e-01 3.080417e-02 -975650.5
    #> 102 2.477257e-04     26  -2.023858446 5.337462e-02 3.080417e-02 -975650.5
    #> 103 1.297378e-04     58  -2.163367239 3.464614e-02 3.080417e-02 -975650.5
    #> 104 6.179636e-06     26   0.228071161 8.213751e-01 3.080417e-02 -975650.5
    #> 105 1.688903e-04     26  -0.339461357 7.369890e-01 3.080417e-02 -975650.5
    #> 106 1.834767e-04     58   2.202482050 3.161972e-02 3.080417e-02 -975650.5
    #> 107 2.846131e-04 110341   0.121919466 9.029630e-01 8.809868e-01 -975390.5
    #> 108 2.456364e-04     26   0.861162218 3.970212e-01 8.809868e-01 -975390.5
    #> 109 1.328450e-04     58  -0.633015951 5.292113e-01 8.809868e-01 -975390.5
    #> 110 5.875227e-06     26  -0.186951028 8.531502e-01 8.809868e-01 -975390.5
    #> 111 1.605705e-04     26   0.400915500 6.917581e-01 8.809868e-01 -975390.5
    #> 112 1.878709e-04     58   0.149805141 8.814381e-01 8.809868e-01 -975390.5
    #> 113 2.858907e-04 110341  -1.518687463 1.288440e-01 3.484838e-01 -975675.0
    #> 114 2.603958e-04     26   0.186272773 8.536766e-01 3.484838e-01 -975675.0
    #> 115 2.576155e-04     56   2.795597162 7.083584e-03 3.484838e-01 -975675.0
    #> 116 2.576213e-04     56   1.886305111 6.444322e-02 3.484838e-01 -975675.0
    #> 117 5.698926e-06     26   0.116171062 9.084096e-01 3.484838e-01 -975675.0
    #> 118 1.557520e-04     26  -0.242533891 8.102695e-01 3.484838e-01 -975675.0
    #> 119 3.643250e-04     56  -1.444995649 1.540318e-01 3.484838e-01 -975675.0
    #> 120 3.643309e-04     56  -0.533407307 5.958625e-01 3.484838e-01 -975675.0
    #> 121 2.733109e-04 110341  -0.417226974 6.765132e-01 2.926283e-01 -975515.7
    #> 122 2.358856e-04     26   2.419089003 2.285760e-02 2.926283e-01 -975515.7
    #> 123 1.275745e-04     58  -0.789781392 4.328725e-01 2.926283e-01 -975515.7
    #> 124 5.641860e-06     26  -0.482593351 6.334229e-01 2.926283e-01 -975515.7
    #> 125 1.541923e-04     26   0.703194632 4.881840e-01 2.926283e-01 -975515.7
    #> 126 1.804173e-04     58  -1.056187697 2.952621e-01 2.926283e-01 -975515.7

## 5. Map the top score back to cells

The helper below picks the score with the smallest LRT p-value and
colours the UMAP by it, with one label per cell type.

`plot_top_nam_pc_umap()` helper

``` r

plot_top_nam_pc_umap <- function(object, zscore = TRUE, facet_by = NULL,
                                 cell_type_col = "cell_type",
                                 label_size = 3) {
  po <- object@pipeline_output
  po <- po[is.finite(po$lrt_pval), , drop = FALSE]
  top_row <- po[which.min(po$lrt_pval), , drop = FALSE]
  top_pc  <- as.character(top_row$NAMscore)

  plot_df <- cbind(object@metadata, object@umap)
  plot_df$nam_score <- as.numeric(object@nam_pcs[, top_pc])
  if (zscore) plot_df$nam_score <- as.numeric(scale(plot_df$nam_score))

  label_df <- plot_df |>
    group_by(.data[[cell_type_col]]) |>
    summarise(.x = median(UMAP1), .y = median(UMAP2), .groups = "drop") |>
    rename(label = !!cell_type_col)

  p <- ggplot(plot_df, aes(UMAP1, UMAP2, color = nam_score)) +
    geom_point(size = 0.6, alpha = 0.85) +
    scale_color_gradient2(low = "#2C7BB6", mid = "white", high = "#D7191C",
                          midpoint = 0) +
    geom_text(data = label_df, aes(.x, .y, label = label),
              inherit.aes = FALSE, size = label_size) +
    labs(
      title    = paste0("Association Score (significant latent embedding, ",
                        top_pc, ")"),
      subtitle = paste0("min LRT p = ", signif(top_row$lrt_pval, 3)),
      color    = if (zscore) paste0(top_pc, " (z)") else top_pc
    ) +
    theme_classic()

  if (!is.null(facet_by)) {
    p <- p + facet_wrap(stats::as.formula(paste("~", facet_by)), nrow = 1)
  }
  p
}
```

``` r

plot_top_nam_pc_umap(obj, zscore = FALSE)
```

![UMAP coloured by association score PC1. Cell types A and I score high,
B and J score low, and the unchanged cell types sit near
zero.](figures/pipeline-top-score-umap.png)

UMAP coloured by association score PC1. Cell types A and I score high, B
and J score low, and the unchanged cell types sit near zero.

The positive end of PC1 sits on `A` and `I`, the cell types that expand
in responders, and the negative end on `B` and `J`, the ones that
shrink. The unchanged cell types sit near zero. scLASER has recovered
the simulated time-by-outcome effect from the cells alone.

## Next steps

- Check how well a score identifies a cell type in held-out patients
  with
  [`getEstimatedNAM_CV()`](https://sclaser.readthedocs.io/reference/getEstimatedNAM_CV.md)
  and
  [`getROC_patientBootstrap()`](https://sclaser.readthedocs.io/reference/getROC_patientBootstrap.md);
  see the [Get
  started](https://sclaser.readthedocs.io/articles/scLASER.html) page.
- See scLASER on real data in the [IBD case
  study](https://sclaser.readthedocs.io/articles/ibd-case-study.html).
