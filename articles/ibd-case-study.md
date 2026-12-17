# Case study: anti-TNF response in inflammatory bowel disease

**Precomputed case study.** This analysis uses a public data set that is
not shipped with scLASER and takes several hours on a cluster, so the
code below is not run when the documentation is built. Results and
figures are from the original analysis by Lauren Vanderlinden (January
2026). The code has been updated to the current scLASER function names.

## Overview

Thomas et al. (2024) followed 41 people with Crohn’s disease (CD) or
ulcerative colitis (UC) through treatment with adalimumab, an anti-TNF
antibody, and profiled gut biopsies before and after treatment by
single-cell RNA-seq. Here we ask whether stromal cells (fibroblasts and
pericytes) change differently over treatment in patients who go into
remission than in those who do not.

The design has two time points (pre- and post-treatment) and a binary
outcome (remission vs non-remission), so
[`scLASER_modeling()`](https://sclaser.readthedocs.io/reference/scLASER_modeling.md)
fits one mixed model per association score with a `remission x time`
interaction.

## 1. Read the data

The fibroblast and pericyte object was downloaded from [Zenodo record
14007626](https://zenodo.org/records/14007626). It already contains
Harmony-corrected PCs and a UMAP computed by the authors, so we reuse
them rather than running
[`run_harmony()`](https://sclaser.readthedocs.io/reference/run_harmony.md)
and
[`compute_umap()`](https://sclaser.readthedocs.io/reference/compute_umap.md).

``` r

library(scLASER)
library(zellkonverter)   # Bioconductor: reads .h5ad files
library(SingleCellExperiment)

data_dir <- "IBD_Thomas2024"   # folder holding the Zenodo download

sce  <- readH5AD(list.files(data_dir, pattern = "fib", full.names = TRUE))
meta <- as.data.frame(colData(sce))

harmony_pcs <- reducedDim(sce, "X_harmony")
umap        <- reducedDim(sce, "X_umap")
colnames(umap) <- c("UMAP1", "UMAP2")
```

## 2. Create the object and build association scores

The association scores are built on all stromal cells. Healthy controls
are included at this stage, so the neighborhood graph sees the full
range of cell states, and a healthy vs IBD indicator is used as the
sample-level test variable. The 30 NAM PCs become the outcomes of the
longitudinal models.

``` r

meta$disease_healthy0_other1 <- ifelse(meta$Disease == "Healthy", 0, 1)

obj <- scLASER(
  metadata = meta,
  umap     = as.data.frame(umap),
  harmony  = as.matrix(harmony_pcs)
)

obj <- association_nam_scLASER(
  obj,
  test_var    = "disease_healthy0_other1",
  samplem_key = "sample_id",
  graph_use   = "RNA_nn",
  batches     = "Batch",
  covs        = c("Age", "Gender"),
  maxnsteps   = 15L,
  n_pcs       = 30,
  Nnull       = 1000,
  seed        = 1234,
  key         = "NAMPC_"
)

# This step is slow on large data sets; save the result.
saveRDS(obj, "fibroblast_scLASER.rds")
```

## 3. Check the design

Before modelling, check which samples have both a treatment time point
and a known remission status.

``` r

table(obj@metadata$Remission_status, obj@metadata$Treatment, useNA = "ifany")
#>
#>                  Post   Pre  <NA>
#>   Non_Remission 15388 23034     0
#>   None              0     0  6174
#>   Remission     32790 24601     0
#>   Not_avail         0  1066     0
```

The 6,174 cells with no status come from healthy controls and the 1,066
`Not_avail` cells have no outcome; both are dropped. Every slot must be
subset with the same rows:

``` r

keep <- !is.na(obj@metadata$Treatment) &
  obj@metadata$Remission_status %in% c("Remission", "Non_Remission")

obj2 <- obj
obj2@metadata <- droplevels(obj@metadata[keep, , drop = FALSE])
obj2@umap     <- obj@umap[keep, , drop = FALSE]
obj2@harmony  <- obj@harmony[keep, , drop = FALSE]
obj2@nam_pcs  <- obj@nam_pcs[keep, , drop = FALSE]

table(obj2@metadata$Treatment)
#>
#>  Post   Pre
#> 48178 47635
```

That leaves 95,813 cells from 200 samples. A sample-level summary (made
with the **table1** package) shows that more CD than UC patients reached
remission, so disease type is adjusted for. Biopsy sites are balanced
between groups but differ between samples, so site is adjusted for as
well.

Samples by remission status

[TABLE]

Patients by remission status

[TABLE]

Cell types by remission status

[TABLE]

## 4. Test for remission-by-time effects

Outcome and time are coded 0/1 and every association score is modelled
with age, sex, disease type and biopsy site as covariates, and random
intercepts for samples within patients.

``` r

obj2@metadata$remission0_nonRemission1 <-
  ifelse(obj2@metadata$Remission_status == "Remission", 0, 1)
obj2@metadata$time_pre0_post1 <-
  ifelse(obj2@metadata$Treatment == "Pre", 0, 1)

obj2 <- scLASER_modeling(
  obj2,
  disease_var = "remission0_nonRemission1",
  time_var    = "time_pre0_post1",
  covariates  = c("Age", "Gender", "Disease", "Site"),
  subject_var = "Patient",
  sample_var  = "sample_id"
)

results <- obj2@pipeline_output
results_int <- results[grepl(":", results$coefficient), ]
results_int$FDR <- p.adjust(results_int$p.value, method = "BH")
```

Interaction p-values for the five strongest of the 30 association
scores:

| Association score | Interaction p-value | BH FDR |
|:------------------|--------------------:|-------:|
| NAM PC1           |            0.000267 | 0.0080 |
| NAM PC23          |              0.0105 |  0.146 |
| NAM PC15          |              0.0146 |  0.146 |
| NAM PC9           |              0.0262 |  0.196 |
| NAM PC20          |              0.0775 |  0.377 |

Only **NAM PC1** passes a 5% false discovery rate. Its fixed effects:

| Term | Estimate | Std. error | DF | t | p-value |
|:---|---:|---:|---:|---:|---:|
| `(Intercept)` | 2.38e-04 | 7.32e-04 | 95613 | 0.33 | 7.45e-01 |
| `remission0_nonRemission1` | 4.37e-05 | 3.71e-04 | 31 | 0.12 | 9.07e-01 |
| `time_pre0_post1` | 1.00e-03 | 2.53e-04 | 158 | 3.95 | 1.15e-04 |
| `DiseaseUC` | -5.75e-04 | 3.59e-04 | 31 | -1.6 | 1.19e-01 |
| `SiteDescending_Colon` | 1.55e-04 | 2.90e-04 | 158 | 0.54 | 5.93e-01 |
| `SiteRectum` | -5.48e-05 | 2.99e-04 | 158 | -0.18 | 8.55e-01 |
| `SiteSigmoid` | 4.38e-04 | 3.89e-04 | 158 | 1.13 | 2.61e-01 |
| `SiteTerminal_Ileum` | -1.61e-03 | 3.18e-04 | 158 | -5.07 | 1.10e-06 |
| `Age` | 1.95e-05 | 1.59e-05 | 31 | 1.22 | 2.30e-01 |
| `GenderM` | 3.42e-04 | 3.20e-04 | 31 | 1.07 | 2.93e-01 |
| `remission0_nonRemission1:time_pre0_post1` | -1.35e-03 | 3.63e-04 | 158 | -3.73 | 2.67e-04 |

The negative interaction means that PC1 rises after treatment in
patients who reach remission but not in those who do not.

## 5. What the association score shows

Summarising PC1 by the median over each patient’s cells at each time
point makes the interaction visible: remission patients converge on high
scores after treatment, while non-remission patients do not move
consistently.

![Median NAM PC1 per patient before and after treatment, split by
outcome. Grey lines join each patient’s two time
points.](figures/ibd-paired-boxplot.png)

Median NAM PC1 per patient before and after treatment, split by outcome.
Grey lines join each patient’s two time points.

Plot code

``` r

library(dplyr)
library(tidyr)
library(ggplot2)

for_analysis <- data.frame(obj2@metadata, obj2@nam_pcs, obj2@umap)

paired <- for_analysis |>
  group_by(Patient, Treatment, Remission_status) |>
  summarise(NAM_PC1 = median(PC1), .groups = "drop") |>
  pivot_wider(names_from = Treatment, values_from = NAM_PC1) |>
  drop_na(Pre, Post) |>
  pivot_longer(c(Pre, Post), names_to = "Treatment", values_to = "NAM_PC1") |>
  mutate(
    Treatment = factor(Treatment, c("Pre", "Post"), c("Pre-Tx", "Post-Tx")),
    Remission_status = sub("Non_Remission", "Non-remission", Remission_status)
  )

ggplot(paired, aes(Treatment, NAM_PC1)) +
  geom_boxplot(aes(fill = Remission_status), width = 0.55,
               outlier.shape = NA, colour = "grey50", alpha = 0.45) +
  geom_line(aes(group = Patient), colour = "grey70", linewidth = 0.6) +
  geom_point(size = 2.6) +
  facet_wrap(~ Remission_status) +
  scale_fill_manual(values = c("Non-remission" = "#4DAF4A",
                               "Remission" = "#984EA3")) +
  labs(x = "Time", y = "Association score") +
  theme_classic(base_size = 16) +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1))
```

On the UMAP, PC1 separates the stromal compartment into a strongly
positive and a negative region:

![UMAP of stromal cells coloured by association score NAM
PC1.](figures/ibd-umap-score.png)

UMAP of stromal cells coloured by association score NAM PC1.

## 6. Which cell types carry the signal

Using the cell-type annotation from the original study:

![UMAP of stromal cells coloured by the published cell-type
annotation.](figures/ibd-umap-celltype.png)

UMAP of stromal cells coloured by the published cell-type annotation.

![Association score NAM PC1 by cell type, ordered by
median.](figures/ibd-score-by-celltype.png)

Association score NAM PC1 by cell type, ordered by median.

The NOTCH3^(hi) pericyte populations have the highest scores. To
quantify how well PC1 picks out each cell type, it is used as the single
predictor in a logistic regression for “this cell type vs all others”:

![ROC curves for NAM PC1 predicting four stromal cell types, with AUC
and 95% confidence intervals.](figures/ibd-roc.png)

ROC curves for NAM PC1 predicting four stromal cell types, with AUC and
95% confidence intervals.

PC1 identifies the three NOTCH3^(hi) pericyte populations with AUCs of
0.93 to 0.95, compared with 0.61 for C3^(hi) CCL19⁺ fibroblasts. The
treatment-responsive signal in remission therefore sits mainly in
NOTCH3^(hi) pericytes.

The curves above were computed on all cells with DeLong confidence
intervals. Because cells from the same patient are correlated, scLASER
now provides a patient-aware version: scores are re-estimated for
held-out patients by cross-validation and the AUC interval comes from a
patient-level bootstrap.

``` r

# getEstimatedNAM_CV() matches cells by row name across slots
rownames(obj2@nam_pcs) <- rownames(obj2@metadata)
rownames(obj2@harmony) <- rownames(obj2@metadata)

cv <- getEstimatedNAM_CV(obj2, patient_var = "Patient", nfolds = 5)

roc_notch3 <- getROC_patientBootstrap(
  obj2,
  estimatedNAM_CV = cv,
  cellType_want   = "NOTCH3hi TNChi LOXL2pos pericyte",
  cell_type_var   = "final_analysis",
  patient_var     = "Patient",
  pc              = "PC1",
  nboot           = 2000
)
roc_notch3$ci.auc
```

## Reference

Thomas T, Friedrich M, Rich-Griffin C, et al. (2024). A longitudinal
single-cell atlas of anti-tumour necrosis factor treatment in
inflammatory bowel disease. *Nature Immunology* 25, 2152-2165.
<https://doi.org/10.1038/s41590-024-01994-8>
