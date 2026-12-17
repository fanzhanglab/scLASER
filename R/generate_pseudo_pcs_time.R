#' Simulate principal components with longitudinal structure
#'
#' @description
#' Simulates a matrix of pseudo principal components (PCs) for the cells in
#' `data`, typically the output of [generate_dummy_data()]. Each PC is Gaussian
#' noise mixed with structured signal from chosen metadata variables (cell
#' type, outcome, visit, their interaction, batch and subject covariates), so
#' that downstream steps see realistic cell-type clusters and, optionally,
#' longitudinal effects.
#'
#' @details
#' PC `x` has variance `1 / (x * scale_factor)`, so later PCs carry less
#' variance. For each variable, the `*_pcs` argument lists the PCs it
#' influences and the `*_ratio` argument sets its weight: PC `x` becomes
#' `(1 - sum of weights) * noise + sum(weight * signal)`, where each signal is
#' Gaussian noise centred on the scaled variable. The weight is divided by the
#' position of `x` in the `*_pcs` vector, so the first listed PC gets the full
#' ratio and later ones progressively less.
#'
#' Random draws use the current random number stream; `seed` is not used
#' internally. Call [set.seed()] first for reproducible output.
#'
#' @param data A `data.frame` with one row per cell containing the columns
#'   named by the `*_col` arguments.
#' @param n_pcs Integer. Number of PCs to simulate.
#' @param cluster_pcs,disease_pcs,sex_pcs,age_pcs,bmi_pcs,batch_pcs Integer
#'   vectors of PC indices influenced by cell type, outcome, sex, age, BMI and
#'   batch respectively. Use `0` to switch an effect off. Except for
#'   `cluster_pcs`, the order of these vectors is shuffled before use.
#' @param interaction_pcs Integer vector of PC indices influenced by the
#'   visit-by-outcome interaction term (`interact_term_col`). Use `0` to switch
#'   off.
#' @param visit_pcs Integer vector of PC indices influenced by visit
#'   (`visit_col`). Use `0` to switch off.
#' @param subject_pcs Integer vector reserved for subject-level effects;
#'   currently not used.
#' @param scale_factor Positive numeric. Controls how fast variance decays
#'   across PCs; larger values give smaller variance.
#' @param cluster_ratio,disease_ratio,sex_ratio,age_ratio,bmi_ratio,batch_ratio
#'   Numeric between 0 and 1. Weight of cell type, outcome, sex, age, BMI and
#'   batch signal in the PCs listed in the matching `*_pcs` argument.
#' @param visit_ratio,interaction_ratio Numeric between 0 and 1. Weight of the
#'   visit and interaction signal in `visit_pcs` and `interaction_pcs`.
#' @param subject_ratio Numeric. Reserved for subject-level effects; currently
#'   not used.
#' @param cluster_col,disease_col,sex_col,age_col,bmi_col,batch_col Character.
#'   Column names in `data` for cell type, outcome, sex, age, BMI and batch.
#' @param visit_col Character. Column name in `data` for visit or time
#'   (numeric).
#' @param interact_term_col Character. Column name in `data` for the
#'   visit-by-outcome interaction term.
#' @param seed Integer. Currently not used; see Details.
#'
#' @return A numeric matrix with `nrow(data)` rows and `n_pcs` columns named
#'   `PC1`, `PC2`, ...
#'
#' @seealso [generate_dummy_data()], [scLASER()].
#' @export
#'
#' @examples
#' meta <- generate_dummy_data(
#'   n_cells = 20, n_major_cell_types = 3, n_minor_cell_types = 1,
#'   n_individuals = 6, time_points = 2, seed = 1
#' )
#' set.seed(1)
#' pcs <- generate_pseudo_pcs_time(
#'   meta,
#'   n_pcs = 10,
#'   cluster_pcs = 1:10, cluster_ratio = 0.8,
#'   scale_factor = 5
#' )
#' dim(pcs)
#'
#' # Cell types separate along the first PC
#' boxplot(pcs[, "PC1"] ~ meta$cell_type, xlab = "cell type", ylab = "PC1")
generate_pseudo_pcs_time <- function(data,

                                     n_pcs = 20,

                                     cluster_pcs = 1:20,
                                     disease_pcs = 0,
                                     sex_pcs = 0,
                                     age_pcs = 0,
                                     bmi_pcs = 0,
                                     batch_pcs = 0,
                                     interaction_pcs = 0,
                                     visit_pcs = 0,
                                     subject_pcs = 0,

                                     scale_factor = 2,

                                     cluster_ratio = 0.25,
                                     disease_ratio = 0,
                                     sex_ratio = 0,
                                     age_ratio = 0,
                                     bmi_ratio = 0,
                                     batch_ratio = 0,
                                     visit_ratio = 0,
                                     interaction_ratio = 0,
                                     subject_ratio = 0,

                                     cluster_col = "cell_type",
                                     disease_col = "disease",
                                     sex_col = "sex",
                                     age_col = "age",
                                     bmi_col = "bmi",
                                     batch_col = "batch",
                                     visit_col = "visit",
                                     interact_term_col = "interact_term",
                                     seed = 1234
) {
  # set.seed(seed)
  disease_pcs = sample(disease_pcs)
  # set.seed(seed*2)
  sex_pcs = sample(sex_pcs)
  # set.seed(seed*3)
  age_pcs = sample(age_pcs)
  # set.seed(seed*4)
  bmi_pcs = sample(bmi_pcs)
  # set.seed(seed*5)
  batch_pcs = sample(batch_pcs)

  pcs_matrix <- sapply(1:n_pcs, function(x){

    n_cells <- nrow(data)
    n_clusters <- length(unique(data[,cluster_col]))
    n_pcs <- n_pcs

    cell_clusters <- as.integer(factor(data[, cluster_col]))

    cell_clusters_list <- vector("list", 3)
    for (j in 1:3) {
      cell_clusters_tmp <- cell_clusters
      shufle <- sample(unique(cell_clusters_tmp)) * 10L
      for (i in seq_along(unique(cell_clusters))) {
        cell_clusters_tmp <- dplyr::case_when(
          cell_clusters_tmp == i ~ as.integer(shufle[i]),
          TRUE ~ cell_clusters_tmp
        )
      }
      cell_clusters_list[[j]] <- cell_clusters_tmp
    }

    cell_clusters1 <- cell_clusters_list[[1]]
    # (optional: you can also use [[2]] / [[3]] if you want later)

    cell_sex <- as.integer(factor(data[,sex_col]))
    cell_age <- as.integer(factor(data[,age_col]))
    cell_bmi <- as.integer(factor(data[,bmi_col]))
    cell_batch <- as.integer(factor(data[,batch_col]))
    cell_diseases <- as.integer(factor(data[,disease_col]))
    cell_interaction <- as.integer(factor(data[,interact_term_col]))

    variance <- 1 / (x * scale_factor)
    # set.seed(seed*x)
    pc = rnorm(n_cells, mean = 0, sd = sqrt(variance))
    # set.seed(seed*x)
    pc_cluster = rnorm(n_cells, mean = scale(cell_clusters1), sd = sqrt(variance))
    # set.seed(seed*x)
    pc_disease = rnorm(n_cells, mean = scale(cell_diseases), sd = sqrt(variance))
    # set.seed(seed*x*2)
    pc_sex = rnorm(n_cells, mean = scale(cell_sex), sd = sqrt(variance))
    # set.seed(seed*x*3)
    pc_age = rnorm(n_cells, mean = scale(cell_age), sd = sqrt(variance))
    # set.seed(seed*x*4)
    pc_bmi = rnorm(n_cells, mean = scale(cell_bmi), sd = sqrt(variance))
    # set.seed(seed*x*5)
    pc_batch = rnorm(n_cells, mean = scale(cell_batch), sd = sqrt(variance))
    # set.seed(seed*x*6)
    pc_interact = rnorm(n_cells, mean = scale(cell_interaction), sd = sqrt(variance))
    # set.seed(seed*x*7)
    pc_visit = rnorm(n_cells, mean = scale(data[,visit_col]), sd = sqrt(variance))

    cluster_ratio_tmp     = cluster_ratio     / charmatch(x, cluster_pcs)
    disease_ratio_tmp     = disease_ratio     / charmatch(x, disease_pcs)
    sex_ratio_tmp         = sex_ratio         / charmatch(x, sex_pcs)
    age_ratio_tmp         = age_ratio         / charmatch(x, age_pcs)
    bmi_ratio_tmp         = bmi_ratio         / charmatch(x, bmi_pcs)
    batch_ratio_tmp       = batch_ratio       / charmatch(x, batch_pcs)
    interaction_ratio_tmp = interaction_ratio / charmatch(x, interaction_pcs)
    visit_ratio_tmp       = visit_ratio       / charmatch(x, visit_pcs)

    if (!(x %in% cluster_pcs))     cluster_ratio_tmp <- 0
    if (!(x %in% disease_pcs))     disease_ratio_tmp <- 0
    if (!(x %in% sex_pcs))         sex_ratio_tmp     <- 0
    if (!(x %in% age_pcs))         age_ratio_tmp     <- 0
    if (!(x %in% bmi_pcs))         bmi_ratio_tmp     <- 0
    if (!(x %in% batch_pcs))       batch_ratio_tmp   <- 0
    if (!(x %in% interaction_pcs)) interaction_ratio_tmp <- 0
    if (!(x %in% visit_pcs))       visit_ratio_tmp   <- 0

    pc * (1
          - cluster_ratio_tmp
          - disease_ratio_tmp
          - sex_ratio_tmp
          - age_ratio_tmp
          - bmi_ratio_tmp
          - batch_ratio_tmp
          - interaction_ratio_tmp
          - visit_ratio_tmp) +
      pc_cluster  * cluster_ratio_tmp +
      pc_disease  * disease_ratio_tmp +
      pc_sex      * sex_ratio_tmp +
      pc_age      * sex_ratio_tmp +
      pc_bmi      * sex_ratio_tmp +
      pc_batch    * sex_ratio_tmp +
      pc_interact * interaction_ratio_tmp +
      pc_visit    * visit_ratio_tmp
  })

  colnames(pcs_matrix) <- paste0("PC", seq_len(ncol(pcs_matrix)))
  return(pcs_matrix)
}
