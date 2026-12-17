# Get started with scLASER

Longitudinal single-cell studies follow the same people over time, for
example before and after treatment. The question is usually not *which
cells differ between groups*, but *which cells change differently over
time in one group than in the other*. scLASER answers that question and
can also simulate such studies so you can plan them.

![The scLASER workflow. Each step fills one or more slots of a single
scLASER object.](figures/workflow.svg)

The scLASER workflow. Each step fills one or more slots of a single
scLASER object.

This page runs the whole workflow on a small simulated study. Each step
links to a longer tutorial.

## Installation

scLASER depends on
[mixOmics](https://bioconductor.org/packages/mixOmics/) from
Bioconductor, so install it with a tool that resolves Bioconductor
dependencies:

``` r

# install.packages("remotes")
remotes::install_github("fanzhanglab/scLASER")
```

``` r

library(scLASER)
library(ggplot2)
```

## 1. Simulate a study

Thirty subjects, half of them responders, are sampled at three visits
(`V0`, `V1`, `V2`). In responders, cell type `A` expands and cell type
`H` shrinks over time; non-responders stay flat. The [simulation
tutorial](https://sclaser.readthedocs.io/articles/data-simulation.html)
explains effect matrices in detail.

``` r

cell_types <- LETTERS[1:8]
E_prog <- matrix(0, nrow = 8, ncol = 3,
                 dimnames = list(cell_types, paste0("V", 0:2)))
E_ctrl <- E_prog
E_prog["A", ] <- c(0,  0.40,  0.80)
E_prog["H", ] <- c(0, -0.40, -0.80)

meta <- generate_dummy_data(
  n_cells = 60,
  n_major_cell_types = 6,
  n_minor_cell_types = 2,
  relative_abundance = 0.4,
  n_individuals = 30,
  n_batchs = 3,
  time_points = 3,
  prop_disease = 0.5,
  seed = 42,
  effect_mat_progressor = E_prog,
  effect_mat_control    = E_ctrl
)
dim(meta)
#> [1] 37246    11
head(meta, 3)
#>   sample_id cell_type subject_id visit sex disease age bmi batch   interaction
#> 1  SUB_9_V2         A      SUB_9     2   1       1  59  30     3 visit:disease
#> 2  SUB_6_V0         A      SUB_6     0   1       1  50  27     3 visit:disease
#> 3 SUB_24_V1         H     SUB_24     1   1       0  35  25     3 visit:disease
#>   interact_term
#> 1             2
#> 2             0
#> 3             0
```

``` r

labels <- c("0" = "Non-responder", "1" = "Responder")
colors <- c("Non-responder" = "#4DAF4A", "Responder" = "#984EA3")

plot_celltype_proportions(
  scLASER(metadata = meta),
  highlight_cell_types = c("A", "H"),
  disease_labels = labels,
  disease_colors = colors
)
```

![Per-subject cell-type percentages across three visits; responders gain
type A and lose type H.](figures/get-started-proportions-1.png)

plot of chunk proportions

In real data, `meta` is your cell metadata and the PCs come from your
expression data. Here we simulate PCs in which cell types form clusters:

``` r

set.seed(42)
pcs <- generate_pseudo_pcs_time(meta, n_pcs = 20, cluster_pcs = 1:20,
                                cluster_ratio = 0.8, scale_factor = 5)
```

## 2. Create the object, embed and integrate

``` r

obj <- scLASER(metadata = meta, pcs = pcs)

obj <- compute_umap(obj, n_neighbors = 30, metric = "cosine",
                    min_dist = 0.01, seed = 42)
obj <- run_harmony(obj, batch_col = "sample_id", theta = 2,
                   plot_convergence = FALSE)
obj
#> scLASER object
#> ---------------
#> Slots: 
#>   metadata:  37246 11 
#>   pcs:  37246 20 
#>   umap:  37246 2 
#>   harmony:  37246 20 
#>   nam_pcs:  
#>   NAM_matrix:  
#>   plsda_LV:  
#>   pipeline_output:
```

``` r

ggplot(cbind(obj@metadata, obj@umap), aes(UMAP1, UMAP2, colour = cell_type)) +
  geom_point(size = 0.3, alpha = 0.6) +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  theme_classic()
```

![UMAP of simulated cells coloured by cell type; eight
clusters.](figures/get-started-umap-1.png)

plot of chunk umap

## 3. Build association scores

[`association_nam_scLASER()`](https://sclaser.readthedocs.io/reference/association_nam_scLASER.md)
builds a nearest-neighbor graph on the Harmony embedding, summarises how
each sample’s cells are spread over every cell’s neighborhood (the
neighborhood abundance matrix, NAM), and decomposes it into NAM PCs.
Each NAM PC gives every cell an **association score**. Sample-level
variables must be numeric, so the outcome is converted first.

``` r

obj@metadata$disease <- as.numeric(obj@metadata$disease)

obj <- association_nam_scLASER(
  obj,
  test_var    = "disease",
  samplem_key = "sample_id",
  graph_use   = "RNA_nn",
  batches     = "batch",
  covs        = c("age", "sex"),
  n_pcs       = 10,
  Nnull       = 500,
  seed        = 42,
  verbose     = FALSE
)
dim(obj@nam_pcs)
#> [1] 37246    10
```

## 4. Test for time-by-outcome effects

[`scLASER_modeling()`](https://sclaser.readthedocs.io/reference/scLASER_modeling.md)
fits a mixed model to each association score, with random intercepts for
samples within subjects. With three or more visits it compares
continuous, categorical and quadratic time by AIC and tests the
interaction with the outcome by a likelihood ratio test.

``` r

obj <- scLASER_modeling(
  obj,
  disease_var = "disease",
  time_var    = "visit",
  covariates  = c("age", "sex"),
  subject_var = "subject_id",
  sample_var  = "sample_id"
)

res <- obj@pipeline_output
lrt <- unique(res[, c("NAMscore", "best_model", "lrt_pval")])
lrt$FDR <- p.adjust(lrt$lrt_pval, method = "BH")
lrt[order(lrt$lrt_pval), ]
#>    NAMscore          best_model     lrt_pval          FDR
#> 1       PC1  time as continuous 2.366500e-37 2.366500e-36
#> 41      PC7 time as categorical 5.583501e-02 2.450050e-01
#> 15      PC3  time as continuous 7.350149e-02 2.450050e-01
#> 7       PC2 time as categorical 1.064059e-01 2.660147e-01
#> 21      PC4 time as categorical 1.392448e-01 2.784896e-01
#> 29      PC5  time as continuous 2.461936e-01 4.103226e-01
#> 55      PC9  time as continuous 4.242287e-01 6.007000e-01
#> 61     PC10  time as continuous 4.805600e-01 6.007000e-01
#> 49      PC8  time as continuous 6.979881e-01 7.755424e-01
#> 35      PC6  time as continuous 7.775494e-01 7.775494e-01
```

Only the first association score, PC1, has a significant time-by-outcome
interaction. Every other score is consistent with noise.

## 5. Interpret the top score

Mapping the most significant association score back onto the cells shows
where in the embedding the time-by-outcome signal sits. The positive end
of the score falls on cell type `A` and the negative end on `H`: the two
cell types we simulated to expand and shrink in responders.

``` r

top <- lrt$NAMscore[which.min(lrt$lrt_pval)]

plot_df <- cbind(obj@metadata, obj@umap, score = obj@nam_pcs[, top])
centres <- aggregate(cbind(UMAP1, UMAP2) ~ cell_type, data = plot_df, FUN = median)

ggplot(plot_df, aes(UMAP1, UMAP2, colour = score)) +
  geom_point(size = 0.3) +
  scale_colour_gradient2(low = "#2C7BB6", mid = "grey92", high = "#D7191C") +
  geom_text(data = centres, aes(label = cell_type), colour = "black",
            fontface = "bold") +
  labs(colour = paste("Association\nscore", top)) +
  theme_classic()
```

![UMAP coloured by the top association score; the expanding and
shrinking cell types have opposite
scores.](figures/get-started-top-score-1.png)

plot of chunk top-score

``` r

ggplot(plot_df, aes(cell_type, score, fill = cell_type)) +
  geom_boxplot(outlier.size = 0.2, show.legend = FALSE) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(x = "Cell type", y = paste("Association score", top)) +
  theme_classic()
```

![Boxplots of the top association score by cell
type.](figures/get-started-score-by-type-1.png)

plot of chunk score-by-type

How well does the score single out a cell type in patients it has not
seen?
[`getEstimatedNAM_CV()`](https://sclaser.readthedocs.io/reference/getEstimatedNAM_CV.md)
re-estimates the scores by patient-level cross-validation and
[`getROC_patientBootstrap()`](https://sclaser.readthedocs.io/reference/getROC_patientBootstrap.md)
turns them into an ROC curve with a patient-level bootstrap confidence
interval.

``` r

rownames(obj@harmony) <- rownames(obj@metadata)
cv <- getEstimatedNAM_CV(obj, patient_var = "subject_id", nfolds = 5)

roc_A <- getROC_patientBootstrap(
  obj, estimatedNAM_CV = cv,
  cellType_want = "A", patient_var = "subject_id",
  pc = top, nboot = 200
)
round(roc_A$ci.auc, 3)
#>    lower estimate    upper 
#>    0.991    0.991    0.992
```

## Where next

- [Simulating longitudinal single-cell
  data](https://sclaser.readthedocs.io/articles/data-simulation.html):
  effect matrices, built-in patterns and pseudo-PCs.
- [Longitudinal analysis
  pipeline](https://sclaser.readthedocs.io/articles/longitudinal-pipeline.html):
  the full pipeline on a 110,000-cell simulated study.
- [Case study: anti-TNF response in
  IBD](https://sclaser.readthedocs.io/articles/ibd-case-study.html):
  scLASER on a real longitudinal cohort.
- [Function
  reference](https://sclaser.readthedocs.io/reference/index.html).
