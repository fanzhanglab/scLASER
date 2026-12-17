# Simulating longitudinal single-cell data

Before collecting a longitudinal single-cell cohort, it helps to know
how many people and visits you need to detect a change of a given size.
scLASER answers this by simulation: you describe how each cell type
should change over time in each outcome group, simulate a cohort, and
run the analysis pipeline on it. This tutorial covers the simulation
half.

``` r

library(scLASER)
```

## How effects are specified

Changes in cell-type abundance are written as **effect design
matrices**:

- **rows** are cell types (`A`, `B`, …; major types first, then minor
  ones),
- **columns** are visits (`V0`, `V1`, …),
- **entries** are proportional changes relative to baseline: `0.30`
  means 30% more cells, `-0.30` means 30% fewer, `0` means no change.

You supply two matrices: `effect_mat_progressor` for the outcome group
(`disease = 1`, for example treatment responders) and
`effect_mat_control` for everyone else (`disease = 0`). A difference
between the two matrices that changes over visits is a **time-by-outcome
interaction**, the signal scLASER is designed to detect.

All examples below use seven major and three minor cell types (`A` to
`J`), 30 subjects split evenly between groups, and four batches.

``` r

cell_types <- LETTERS[1:(7 + 3)]
cell_types
#>  [1] "A" "B" "C" "D" "E" "F" "G" "H" "I" "J"
```

A small helper builds an all-zero effect matrix for a given number of
visits:

``` r

empty_effects <- function(time_points) {
  matrix(
    0,
    nrow = length(cell_types), ncol = time_points,
    dimnames = list(cell_types, paste0("V", 0:(time_points - 1)))
  )
}
```

## Two visits: baseline and follow-up

In the outcome group, major types `A` and `B` and minor types `I` and
`J` rise or fall by 30% at follow-up. The control group does not change.

``` r

E_prog <- empty_effects(2)
E_ctrl <- empty_effects(2)

E_prog["A", ] <- c(0, +0.30)
E_prog["B", ] <- c(0, -0.30)
E_prog["I", ] <- c(0, +0.30)
E_prog["J", ] <- c(0, -0.30)
E_prog
#>   V0   V1
#> A  0  0.3
#> B  0 -0.3
#> C  0  0.0
#> D  0  0.0
#> E  0  0.0
#> F  0  0.0
#> G  0  0.0
#> H  0  0.0
#> I  0  0.3
#> J  0 -0.3

d2 <- generate_dummy_data(
  n_cells = 150,
  sd_celltypes = 0.1,
  n_major_cell_types = 7,
  n_minor_cell_types = 3,
  relative_abundance = 0.4,
  n_individuals = 30,
  n_batchs = 4,
  time_points = 2,
  prop_disease = 0.5,
  seed = 2020,
  effect_mat_progressor = E_prog,
  effect_mat_control    = E_ctrl
)
dim(d2)
#> [1] 73771    11
head(d2)
#>   sample_id cell_type subject_id visit sex disease age bmi batch   interaction
#> 1  SUB_4_V1         C      SUB_4     1   0       0  22  31     4 visit:disease
#> 2 SUB_12_V1         B     SUB_12     1   0       1  24  34     4 visit:disease
#> 3 SUB_24_V0         B     SUB_24     0   0       1  18  17     4 visit:disease
#> 4 SUB_29_V0         F     SUB_29     0   0       1  23  21     1 visit:disease
#> 5  SUB_3_V1         E      SUB_3     1   1       0  42  15     3 visit:disease
#> 6 SUB_24_V1         G     SUB_24     1   0       1  18  17     4 visit:disease
#>   interact_term
#> 1             0
#> 2             1
#> 3             0
#> 4             0
#> 5             0
#> 6             1
```

Each row is one cell.
[`plot_celltype_proportions()`](https://sclaser.readthedocs.io/reference/plot_celltype_proportions.md)
shows every subject’s cell-type percentages across visits, coloured by
group:

``` r

obj2 <- scLASER(metadata = d2)

group_labels <- c("0" = "Non-responder", "1" = "Responder")
group_colors <- c("Non-responder" = "#4DAF4A", "Responder" = "#984EA3")

plot_celltype_proportions(
  obj2,
  highlight_cell_types = c("A", "B", "I", "J"),
  disease_labels = group_labels,
  disease_colors = group_colors
)
```

![Cell-type proportions at V0 and V1 for each subject; responders change
in types A, B, I and J.](figures/data-simulation-two-visits-plot-1.png)

plot of chunk two-visits-plot

Cell types marked with an asterisk are the ones given an effect.

## Three visits: a steady trend

With three visits the same cell types keep moving in the same direction,
reaching a 60% change by `V2`.

``` r

E_prog <- empty_effects(3)
E_ctrl <- empty_effects(3)

E_prog["A", ] <- c(0,  0.30,  0.60)
E_prog["B", ] <- c(0, -0.30, -0.60)
E_prog["I", ] <- c(0,  0.30,  0.60)
E_prog["J", ] <- c(0, -0.30, -0.60)

d3 <- generate_dummy_data(
  n_cells = 150,
  sd_celltypes = 0.1,
  n_major_cell_types = 7,
  n_minor_cell_types = 3,
  relative_abundance = 0.4,
  n_individuals = 30,
  n_batchs = 4,
  time_points = 3,
  prop_disease = 0.5,
  seed = 2020,
  effect_mat_progressor = E_prog,
  effect_mat_control    = E_ctrl
)

plot_celltype_proportions(
  scLASER(metadata = d3),
  highlight_cell_types = c("A", "B", "I", "J"),
  disease_labels = group_labels,
  disease_colors = group_colors
)
```

![Cell-type proportions over three visits; responders show steady
increases in A and I and decreases in B and
J.](figures/data-simulation-three-visits-1.png)

plot of chunk three-visits

## Five visits: a non-linear trajectory

Effects do not have to be monotone. Here the outcome group follows an
up-down-up trajectory, mirrored for the decreasing cell types. Patterns
like this are where scLASER’s model selection (continuous, categorical
or quadratic time) matters.

``` r

traj <- c(0.00, 0.30, 0.60, 0.20, 0.40)

E_prog <- empty_effects(5)
E_ctrl <- empty_effects(5)
E_prog[c("A", "I"), ] <- matrix( traj, nrow = 2, ncol = 5, byrow = TRUE)
E_prog[c("B", "J"), ] <- matrix(-traj, nrow = 2, ncol = 5, byrow = TRUE)
E_prog
#>   V0   V1   V2   V3   V4
#> A  0  0.3  0.6  0.2  0.4
#> B  0 -0.3 -0.6 -0.2 -0.4
#> C  0  0.0  0.0  0.0  0.0
#> D  0  0.0  0.0  0.0  0.0
#> E  0  0.0  0.0  0.0  0.0
#> F  0  0.0  0.0  0.0  0.0
#> G  0  0.0  0.0  0.0  0.0
#> H  0  0.0  0.0  0.0  0.0
#> I  0  0.3  0.6  0.2  0.4
#> J  0 -0.3 -0.6 -0.2 -0.4

d5 <- generate_dummy_data(
  n_cells = 150,
  sd_celltypes = 0.1,
  n_major_cell_types = 7,
  n_minor_cell_types = 3,
  relative_abundance = 0.4,
  n_individuals = 30,
  n_batchs = 4,
  time_points = 5,
  prop_disease = 0.5,
  seed = 2020,
  effect_mat_progressor = E_prog,
  effect_mat_control    = E_ctrl
)

plot_celltype_proportions(
  scLASER(metadata = d5),
  highlight_cell_types = c("A", "B", "I", "J"),
  disease_labels = group_labels,
  disease_colors = group_colors
)
```

![Cell-type proportions over five visits; responders follow a non-linear
up-down-up trajectory in A and I, mirrored in B and
J.](figures/data-simulation-five-visits-1.png)

plot of chunk five-visits

## Built-in patterns

If you do not need full control, skip the matrices and pick one of three
built-in patterns with `interaction_type`. The first
`n_major_interact_celltypes` major types and the last
`n_minor_interact_celltypes` minor types change by `fc_interact` in the
outcome group:

| `interaction_type` | Change in the outcome group |
|----|----|
| `"specific"` | visit 1 only |
| `"differential"` | every visit, including baseline |
| `"opposite"` | alternates `+fc_interact` and `-fc_interact` across visits |

``` r

d_builtin <- generate_dummy_data(
  n_cells = 150,
  n_individuals = 30,
  time_points = 3,
  fc_interact = 0.4,
  interaction_type = "specific",
  n_major_interact_celltypes = 1,
  n_minor_interact_celltypes = 1,
  seed = 2020
)
table(d_builtin$cell_type, d_builtin$visit)
#>    
#>        0    1    2
#>   A 4482 5463 4418
#>   B 4434 4477 4564
#>   C 4514 4501 4459
#>   D 4490 4427 4453
#>   E 4509 4485 4447
#>   F 4535 4459 4463
#>   G 4536 4538 4478
#>   H  452  436  454
#>   I  448  458  452
#>   J  453  538  446
```

## Simulating an embedding

scLASER works on a low-dimensional embedding of the cells, normally PCs
from your expression data. For simulated cohorts,
[`generate_pseudo_pcs_time()`](https://sclaser.readthedocs.io/reference/generate_pseudo_pcs_time.md)
creates pseudo-PCs in which cell types form clusters. `cluster_ratio`
sets how much of each PC’s variance comes from cell identity, and
`scale_factor` how quickly variance decays across PCs. Other `*_pcs` /
`*_ratio` pairs can add outcome, visit, batch or covariate structure.

``` r

set.seed(1234)
pcs <- generate_pseudo_pcs_time(
  d3,
  n_pcs = 20,
  cluster_pcs = 1:20,
  cluster_ratio = 0.8,
  scale_factor = 5
)
dim(pcs)
#> [1] 110389     20
pcs[1:3, 1:5]
#>             PC1        PC2        PC3        PC4        PC5
#> [1,] -0.5794336 -0.1424629 -0.2667187 -0.1993768 -0.2119553
#> [2,]  0.5019031 -0.3766307 -0.3951380  0.1622481 -0.1545686
#> [3,]  1.2254896 -0.5792061  0.1316932  0.2563962 -0.2578158
```

Metadata and PCs together make a complete scLASER object, ready for the
[analysis
pipeline](https://sclaser.readthedocs.io/articles/longitudinal-pipeline.html):

``` r

obj3 <- scLASER(metadata = d3, pcs = pcs)
obj3
#> scLASER object
#> ---------------
#> Slots: 
#>   metadata:  110389 11 
#>   pcs:  110389 20 
#>   umap:  
#>   harmony:  
#>   nam_pcs:  
#>   NAM_matrix:  
#>   plsda_LV:  
#>   pipeline_output:
```

## Session info

``` r

sessionInfo()
#> R version 4.3.3 (2024-02-29)
#> Platform: x86_64-pc-linux-gnu (64-bit)
#> Running under: Ubuntu 24.04.5 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/blas/libblas.so.3.12.0 
#> LAPACK: /usr/lib/x86_64-linux-gnu/lapack/liblapack.so.3.12.0
#> 
#> locale:
#> [1] C
#> 
#> time zone: America/Denver
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] scLASER_1.0.0
#> 
#> loaded via a namespace (and not attached):
#>   [1] deldir_2.0-4           pbapply_1.7-2          pROC_1.18.5           
#>   [4] gridExtra_2.3          rlang_1.1.3            magrittr_2.0.3        
#>   [7] RcppAnnoy_0.0.22       spatstat.geom_3.2-8    matrixStats_1.2.0     
#>  [10] ggridges_0.5.6         compiler_4.3.3         png_0.1-8             
#>  [13] vctrs_0.6.5            reshape2_1.4.4         stringr_1.5.1         
#>  [16] pkgconfig_2.0.3        fastmap_1.1.1          ellipsis_0.3.2        
#>  [19] labeling_0.4.3         utf8_1.2.4             promises_1.2.1        
#>  [22] purrr_1.0.2            xfun_0.41              jsonlite_1.8.8        
#>  [25] goftest_1.2-3          highr_0.10             later_1.3.2           
#>  [28] spatstat.utils_3.0-4   BiocParallel_1.36.0    irlba_2.3.5.1         
#>  [31] parallel_4.3.3         cluster_2.1.6          R6_2.5.1              
#>  [34] ica_1.0-3              spatstat.data_3.0-4    stringi_1.8.3         
#>  [37] RColorBrewer_1.1-3     reticulate_1.35.0      parallelly_1.37.1     
#>  [40] pkgload_1.3.4          lmtest_0.9-40          scattermore_1.2       
#>  [43] knitr_1.45             Rcpp_1.0.12            tensor_1.5            
#>  [46] future.apply_1.11.1    zoo_1.8-12             sctransform_0.4.1     
#>  [49] httpuv_1.6.14          Matrix_1.6-5           splines_4.3.3         
#>  [52] igraph_1.6.0           tidyselect_1.2.0       abind_1.4-5           
#>  [55] spatstat.random_3.2-2  spatstat.explore_3.2-5 codetools_0.2-19      
#>  [58] miniUI_0.1.1.1         listenv_0.9.1          pkgbuild_1.4.3        
#>  [61] lattice_0.22-5         tibble_3.2.1           plyr_1.8.9            
#>  [64] shiny_1.8.0            withr_2.5.0            rARPACK_0.11-0        
#>  [67] ROCR_1.0-11            evaluate_0.23          Rtsne_0.17            
#>  [70] moments_0.14.1         future_1.33.1          fastDummies_1.7.3     
#>  [73] desc_1.4.3             survival_3.5-8         polyclip_1.10-6       
#>  [76] fitdistrplus_1.1-11    pillar_1.9.0           Seurat_5.0.1          
#>  [79] KernSmooth_2.23-22     ellipse_0.5.0          plotly_4.10.4         
#>  [82] generics_0.1.3         rprojroot_2.0.4        RcppHNSW_0.5.0        
#>  [85] sp_2.1-2               ggplot2_3.4.4          munsell_0.5.0         
#>  [88] scales_1.3.0           globals_0.16.2         xtable_1.8-4          
#>  [91] glue_1.7.0             lazyeval_0.2.2         tools_4.3.3           
#>  [94] data.table_1.14.10     RSpectra_0.16-1        RANN_2.6.1            
#>  [97] leiden_0.4.3.1         dotCall64_1.1-1        cowplot_1.1.3         
#> [100] grid_4.3.3             tidyr_1.3.1            colorspace_2.1-0      
#> [103] nlme_3.1-164           patchwork_1.2.0        cli_3.6.2             
#> [106] spatstat.sparse_3.0-3  spam_2.10-0            fansi_1.0.5           
#> [109] mixOmics_6.39.0        viridisLite_0.4.2      dplyr_1.1.4           
#> [112] uwot_0.1.16            corpcor_1.6.10         gtable_0.3.4          
#> [115] digest_0.6.34          progressr_0.14.0       ggrepel_0.9.5         
#> [118] farver_2.1.1           htmlwidgets_1.6.4      SeuratObject_5.0.1    
#> [121] htmltools_0.5.7        lifecycle_1.0.4        httr_1.4.7            
#> [124] mime_0.12              harmony_2.0.5          MASS_7.3-60.0.1
```
