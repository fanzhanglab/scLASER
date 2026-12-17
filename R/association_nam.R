#' Build association scores from a neighborhood abundance matrix
#'
#' @description
#' Computes the neighborhood abundance matrix (NAM) from a cell-cell nearest
#' neighbor graph, decomposes it into NAM principal components (NAM PCs) and
#' stores them as per-cell **association scores** in `obj@nam_pcs`. These
#' scores are the outcomes tested for time-by-outcome interactions by
#' [scLASER_modeling()]. The approach follows co-varying neighborhood analysis
#' (CNA; Reshef et al., 2022).
#'
#' @details
#' The function works in five steps:
#'
#' 1. **Graph.** Uses `graph_use` from `seurat_object`. If `seurat_object` is
#'    `NULL`, a minimal Seurat object is built from `obj@metadata` and
#'    `obj@harmony`, and a 30-nearest-neighbor graph is computed on the first
#'    `n_pcs` (default 20) Harmony dimensions with [Seurat::FindNeighbors()];
#'    use `graph_use = "RNA_nn"` or `"RNA_snn"` in that case.
#' 2. **NAM.** Each sample's cell indicator vector is diffused over the graph
#'    for `nsteps` steps (or until an adaptive stopping rule is met, at most
#'    `maxnsteps`) and normalised, giving a samples x cells matrix.
#' 3. **Residualise.** The NAM is centred and, if `covs` is given, the
#'    sample-level covariates are regressed out.
#' 4. **Decompose.** The residualised NAM is decomposed by singular value
#'    decomposition into `n_pcs` components (or `max(10, max_frac_pcs * N)`
#'    for `N` samples).
#' 5. **Global test.** `test_var` is regressed on the first `k` sample
#'    loadings for each `k` in `ks`; the smallest F-test p-value is compared
#'    with `Nnull` permutations of `test_var` within `batches`.
#'
#' Sample-level variables (`test_var`, `batches`, `covs`) must be constant
#' within each sample.
#'
#' @param obj A [scLASER][scLASER-class] object. When `seurat_object` is
#'   `NULL`, its `metadata` and `harmony` slots must be filled.
#' @param seurat_object Optional `Seurat` object with a precomputed neighbor
#'   graph (for example from [Seurat::FindNeighbors()]), with cells in the same
#'   order as `obj@metadata`. If `NULL`, a graph is built from `obj`.
#' @param test_var Character. Sample-level, numeric (double) column used for
#'   the global association test, such as an outcome coded `0`/`1` with
#'   [as.numeric()]. Integer, character and factor columns are rejected.
#' @param samplem_key Character. Column identifying samples.
#' @param graph_use Character. Name of the graph in `seurat_object@graphs`.
#'   Use `"RNA_nn"` or `"RNA_snn"` when the graph is built internally.
#' @param batches Optional character vector of sample-level columns defining
#'   blocks within which permutations are done. `NULL` permutes all samples
#'   together.
#' @param covs Optional character vector of sample-level numeric covariates to
#'   regress out of the NAM, such as `c("age", "sex")`.
#' @param nsteps Integer or `NULL`. Number of diffusion steps. `NULL` uses the
#'   adaptive stopping rule.
#' @param verbose Logical. Print progress messages.
#' @param assay Character or `NULL`. Assay name recorded in the internal
#'   dimensional reduction.
#' @param key Character. Key prefix for the internal NAM dimensional
#'   reduction.
#' @param maxnsteps Integer. Maximum number of diffusion steps.
#' @param max_frac_pcs Numeric between 0 and 1. When `n_pcs` is `NULL`, the
#'   number of NAM PCs is `max(10, round(max_frac_pcs * N))` for `N` samples.
#' @param n_pcs Integer or `NULL`. Number of NAM PCs to keep; also the number
#'   of Harmony dimensions used to build the internal graph.
#' @param ks Optional integer vector of numbers of NAM PCs to scan in the
#'   global test. `NULL` uses a grid based on the number of samples.
#' @param Nnull Integer. Number of permutations for the global test.
#' @param force_permute_all Logical. If `TRUE`, ignore `batches` and permute
#'   all samples together.
#' @param seed Integer or `NULL`. Seed for the permutations; `NULL` draws a
#'   random seed.
#' @param return_nam Logical. Keep the NAM embeddings in the internal results.
#'
#' @return The input object with:
#'   \describe{
#'     \item{`nam_pcs`}{Numeric matrix (cells x NAM PCs) of association
#'       scores, with columns `PC1`, `PC2`, ... and row names taken from the
#'       cell names.}
#'     \item{`NAM_matrix`}{Numeric matrix (cells x samples), the transposed
#'       neighborhood abundance matrix.}
#'   }
#'   The global test statistics are computed but not returned.
#'
#' @references Reshef YA, et al. (2022). Co-varying neighborhood analysis
#'   identifies cell populations associated with phenotypes of interest from
#'   single-cell transcriptomics. *Nature Biotechnology* 40, 355-363.
#'   \doi{10.1038/s41587-021-01066-4}
#'
#' @seealso [run_harmony()] for the input embedding, [scLASER_modeling()] to
#'   test the association scores.
#' @export
#'
#' @examples
#' \donttest{
#' meta <- generate_dummy_data(
#'   n_cells = 20, n_major_cell_types = 3, n_minor_cell_types = 1,
#'   n_individuals = 10, time_points = 2, seed = 1
#' )
#' set.seed(1)
#' pcs <- generate_pseudo_pcs_time(meta, n_pcs = 10, cluster_pcs = 1:10,
#'                                 cluster_ratio = 0.8)
#' obj <- scLASER(metadata = meta, pcs = pcs)
#' obj <- run_harmony(obj, batch_col = "sample_id", plot_convergence = FALSE)
#'
#' obj@metadata$disease <- as.numeric(obj@metadata$disease)
#' obj <- association_nam_scLASER(
#'   obj,
#'   test_var = "disease",
#'   samplem_key = "sample_id",
#'   graph_use = "RNA_nn",
#'   batches = "batch",
#'   covs = c("age", "sex"),
#'   n_pcs = 10,
#'   Nnull = 50,
#'   verbose = FALSE
#' )
#' dim(obj@nam_pcs)
#' }
association_nam_scLASER <- function(obj,
                                    seurat_object = NULL,
                                    test_var = NULL,
                                    samplem_key = NULL,
                                    graph_use = 'RNA_snn',
                                    batches = NULL,
                                    covs = NULL,
                                    nsteps = NULL,
                                    verbose = TRUE,
                                    assay = NULL,
                                    key = 'NAMPC_',
                                    maxnsteps = 15L,
                                    max_frac_pcs = 0.15,
                                    n_pcs = NULL,
                                    ks = NULL,
                                    Nnull = 1000,
                                    force_permute_all = FALSE,
                                    seed = 1234,
                                    return_nam = TRUE) {

  if (!is.null(seurat_object)) {
    if (verbose) message("Using provided Seurat object for analysis...")

  } else if (!is.null(obj@metadata) && !is.null(obj@harmony)) {
    # Build a minimal Seurat object from metadata + precomputed Harmony embeddings
    meta <- obj@metadata
    rownames(meta) <- seq_len(nrow(meta))

    m <- Matrix::Matrix(t(obj@harmony), sparse = TRUE)
    colnames(m) <- seq_len(ncol(m))

    obj1 <- Seurat::CreateSeuratObject(
      counts = m,
      meta.data = meta,
      assay = "RNA",
      names.field = 1
    )

    harmony_embeddings_all <- obj@harmony
    rownames(harmony_embeddings_all) <- seq_len(nrow(harmony_embeddings_all))

    obj1@reductions$harmony <- Seurat::CreateDimReducObject(
      embeddings = harmony_embeddings_all,
      stdev = as.numeric(apply(harmony_embeddings_all, 2, stats::sd)),
      assay = "RNA",
      key = Seurat::Key("HARMONY", quiet = TRUE)
    )

    # Use requested number of PCs for neighbor graph if provided
    dims_use <- 1:min(
      ifelse(is.null(n_pcs), 20L, as.integer(n_pcs)),
      ncol(harmony_embeddings_all)
    )

    obj1 <- Seurat::FindNeighbors(
      object = obj1,
      verbose = verbose,
      reduction = "harmony",
      dims = dims_use,
      k.param = 30,
      nn.eps = 0
    )

    seurat_object <- obj1

  } else {
    stop(
      "Must provide either:\n",
      "  (1) a non-NULL `seurat_object`, or\n",
      "  (2) an scLASER object with both `@metadata` and `@harmony` populated."
    )
  }

  ## (1) format data
  covs_keep <- test_var
  if (!is.null(batches)) covs_keep <- c(covs_keep, batches)
  if (!is.null(covs)) covs_keep <- c(covs_keep, covs)

  if (length(names(seurat_object@graphs)) == 0) {
    stop('Must precompute graph in Seurat with FindNeighbors()')
  }
  if (is.null(graph_use)) {
    graph_use <- names(seurat_object@graphs)[[1]]
    if (verbose) message(glue::glue('Graph not specified. Using graph {graph_use}'))
  } else {
    if (!graph_use %in% names(seurat_object@graphs)) {
      stop(glue::glue('Graph {graph_use} not in seurat object'))
    }
  }
  covs_keep <- c(covs_keep, samplem_key)
  samplem_df <- tibble::remove_rownames(unique(dplyr::select(seurat_object@meta.data, dplyr::one_of(covs_keep))))
  obs_df <- tibble::rownames_to_column(seurat_object@meta.data, 'CellID')
  if (nrow(samplem_df) == nrow(obs_df)) {
    stop(
      'Sample-level metadata is same length as cell-level metadata.
       Please check that samplem_vars are sample-level covariates.'
    )
  }

  rcna_data <- list(
    samplem = samplem_df,
    obs = obs_df,
    connectivities = seurat_object@graphs[[graph_use]],
    samplem_key = samplem_key,
    obs_key = 'CellID',
    N = nrow(samplem_df)
  )
  data <- rcna_data
  suffix <- ''

  # batches numeric vector
  if (is.null(batches)) {
    batches_vec <- rep(1, data$N)
  } else {
    batches_vec <- as.integer(data.matrix(dplyr::select(data$samplem, dplyr::one_of(batches))))
  }

  res <- list()
  covs_mat <- if (length(covs)) {
    data.matrix(dplyr::select(data$samplem, dplyr::one_of(covs)))
  } else {
    NULL
  }

  f <- as.formula(as.character(glue::glue('~0+{data$samplem_key}')))
  s <- model.matrix(f, data$obs)
  colnames(s) <- gsub(as.character(glue::glue('^{data$samplem_key}(.*)')), '\\1', colnames(s))
  rownames(s) <- data$obs[[data$obs_key]]
  s <- s[, data$samplem[[data$samplem_key]]]  # cells x samples indicator

  prevmedkurt <- Inf

  diffuse_step <- function(data, s) {
    a <- data$connectivities
    degrees <- Matrix::colSums(a) + 1
    s_norm <- s / degrees
    res <- (a %*% s_norm) + s_norm
    return(as.matrix(res))
  }

  for (i in seq_len(maxnsteps)) {
    s <- diffuse_step(data, s)
    medkurt <- median(apply(prop.table(s, 2), 1, moments::kurtosis))
    if (is.null(nsteps)) {
      prevmedkurt <- medkurt
      if (prevmedkurt - medkurt < 3 && i > 3) {
        if (verbose) message(glue::glue('stopping after {i} steps'))
        break
      }
    } else if (i == nsteps) {
      break
    }
  }

  snorm <- t(prop.table(s, 2))  # samples x cells
  rownames(snorm) <- data$samplem[[data$samplem_key]]
  colnames(snorm) <- data$obs[[data$obs_key]]
  NAM <- snorm

  N <- nrow(NAM)
  if (is.null(batches_vec) || length(unique(batches_vec)) == 1) {
    if (verbose) message('only one unique batch supplied to qc')
    keep <- rep(TRUE, ncol(NAM))
  } else {
    if (verbose) message('filtering based on batches kurtosis')
  }

  .batch_kurtosis <- function(NAM, batches_vec) {
    purrr::imap(split(seq_len(length(batches_vec)), batches_vec), function(i, b) {
      if (length(i) > 1) {
        Matrix::colMeans(NAM[i, ])
      } else if (length(i) == 1) {
        Matrix::colMeans(t(NAM[i, ]))
      }
    }) |>
      dplyr::bind_cols() |>
      apply(1, moments::kurtosis)
  }

  kurtoses <- .batch_kurtosis(NAM, batches_vec)
  threshold <- max(6, 2 * median(kurtoses))
  if (verbose) message(glue::glue('throwing out neighborhoods with batch kurtosis >= {threshold}'))
  keep <- which(kurtoses < threshold)

  .res_qc_nam <- list(NAM = NAM, keep = keep)

  res <- list()
  res[[paste0('NAM.T', suffix)]] <- t(.res_qc_nam[[1]])
  res[[paste0('keptcells', suffix)]] <- .res_qc_nam[[2]]
  res[[paste0('_batches', suffix)]] <- batches_vec

  if (verbose) message('Residualize NAM')
  N <- nrow(NAM)
  NAM_ <- scale(NAM, center = TRUE, scale = FALSE)
  ncols_C <- 0
  if (!is.null(covs_mat)) {
    covs_mat <- scale(covs_mat)
    ncols_C <- ncols_C + ncol(covs_mat)
  }
  if (is.null(covs_mat)) {
    M <- Matrix::Diagonal(n = N)
  } else {
    M <- Matrix::Diagonal(n = N) - covs_mat %*% solve(t(covs_mat) %*% covs_mat, t(covs_mat))
  }
  NAM_ <- M %*% NAM_

  .res_resid_nam <- list(
    NAM_ = scale(NAM_, center = FALSE, scale = TRUE),
    M = M,
    r = ncols_C
  )
  res[[paste0('_M', suffix)]] <- .res_resid_nam$M
  res[[paste0('_r', suffix)]] <- .res_resid_nam$r

  if (verbose) message('Decompose NAM')

  # Decide number of PCs
  n_samples <- nrow(data$samplem)
  max_rank <- min(nrow(NAM_), ncol(NAM_)) - 1L
  if (!is.null(n_pcs)) {
    npcs <- as.integer(n_pcs)
  } else {
    npcs <- max(10L, round(max_frac_pcs * n_samples))
  }
  npcs <- max(1L, min(npcs, max_rank))

  # Full vs truncated SVD
  scaled_NAM_ <- scale(NAM_, center = FALSE, scale = TRUE)
  if (npcs > 0.5 * min(dim(NAM_))) {
    svd_full <- svd(scaled_NAM_)
    svd_res <- list(
      u = svd_full$u[, seq_len(npcs), drop = FALSE],
      v = svd_full$v[, seq_len(npcs), drop = FALSE],
      d = svd_full$d[seq_len(npcs)]
    )
  } else {
    svd_res <- RSpectra::svds(scaled_NAM_, k = npcs)
  }

  # A = U D V^T
  U_df <- svd_res$u[, seq_len(npcs), drop = FALSE]
  colnames(U_df) <- paste0('PC', seq_len(npcs))
  rownames(U_df) <- rownames(NAM_)
  V_df <- svd_res$v[, seq_len(npcs), drop = FALSE]
  colnames(V_df) <- paste0('PC', seq_len(npcs))
  rownames(V_df) <- colnames(NAM_)
  .res_svd_nam <- list(U = U_df, svs = svd_res$d^2, V = V_df)

  res[[paste0('NAM_sampleXpc', suffix)]] <- .res_svd_nam$U
  res[[paste0('NAM_svs', suffix)]] <- .res_svd_nam$svs
  res[[paste0('NAM_varexp', suffix)]] <- .res_svd_nam$svs / nrow(.res_svd_nam$U) / nrow(.res_svd_nam$V)
  res[[paste0('NAM_nbhdXpc', suffix)]] <- .res_svd_nam$V

  nam_res <- res

  NAMsvd <- list(
    nam_res$NAM_sampleXpc,
    nam_res$NAM_svs,
    nam_res$NAM_nbhdXpc,
    nam_res$NAM_varexp
  )
  names(NAMsvd) <- c("sampleXpc", "svs", "nbhdXpc", "varexp")

  M <- res[[paste0('_M', suffix)]]
  r <- res[[paste0('_r', suffix)]]

  yvals <- rcna_data$samplem[[test_var]]
  if (methods::is(yvals, 'character') || methods::is(yvals, 'factor') || methods::is(yvals, 'integer')) {
    stop(glue::glue('test_var is of class {class(yvals)}. It must be numeric variable for association testing.'))
  }
  y <- yvals

  if (is.null(seed)) {
    set.seed(sample(1e6, 1))
  }
  if (force_permute_all) {
    batches_vec <- rep(1L, length(y))
  }

  # prep data
  U <- NAMsvd[[1]]
  sv <- NAMsvd[[2]]
  V <- NAMsvd[[3]]
  y <- scale(y)
  n <- length(y)

  if (is.null(ks)) {
    incr <- max(round(0.02 * n), 1)
    maxnpcs_default <- min(4 * incr, round(n / 5))
    ks <- seq(incr, min(maxnpcs_default, ncol(U)), incr)
    ks <- unique(sort(pmax(1L, ks)))
  }

  .reg <- function(q, k) {
    Xpc <- U[, 1:k, drop = FALSE]
    beta <- t(Xpc) %*% q
    qhat <- Xpc %*% beta
    return(list(qhat = qhat, beta = beta))
  }

  .stats <- function(yhat, ycond, k) {
    ssefull <- as.numeric(crossprod(yhat - ycond))
    ssered <- as.numeric(crossprod(ycond))
    deltasse <- ssered - ssefull
    f <- (deltasse / k) / (ssefull / n)
    p <- -pf(f, k, n - (1 + r + k), log.p = TRUE)
    r2 <- 1 - ssefull / ssered
    return(list(p = p, r2 = r2))
  }

  .minp_stats <- function(z) {
    zcond <- scale(M %*% z, center = FALSE, scale = TRUE)
    qhats <- purrr::map(ks, function(k) .reg(zcond, k)$qhat)
    .tmp <- purrr::map2(qhats, ks, function(qhat, k) .stats(qhat, zcond, k))
    ps <- purrr::map_dbl(.tmp, 'p')
    r2s <- purrr::map_dbl(.tmp, 'r2')
    k_ <- which.min(ps)
    return(list(k = ks[k_], p = ps[k_], r2 = r2s[k_]))
  }

  # get non-null f-test p-value
  .tmp <- .minp_stats(y)
  k <- .tmp$k
  p <- .tmp$p
  r2 <- .tmp$r2
  if (k == max(ks)) {
    warning(glue::glue('data supported use of {k} NAM PCs, which is the maximum considered. Consider allowing more PCs by using the "ks" argument.'))
  }

  # compute coefficients and r2 with chosen model
  ycond <- scale(M %*% y, center = FALSE, scale = TRUE)
  .tmp <- .reg(ycond, k)
  yhat <- .tmp$qhat
  beta <- .tmp$beta
  r2_perpc <- (beta / as.numeric(sqrt(crossprod(ycond))))**2

  ncorrs <- V[, 1:k, drop = FALSE] %*% (sqrt(sv[1:k]) * beta / n)
  rownames(ncorrs) <- rownames(V)

  set.seed(seed)
  y_ <- .conditional_permutation(batches_vec, y, Nnull)
  .tmp <- apply(y_, 2, .minp_stats)
  nullminps <- purrr::map_dbl(.tmp, 'p')
  nullr2s <- purrr::map_dbl(.tmp, 'r2')

  pfinal <- (sum(nullminps <= p + 1e-8) + 1) / (Nnull + 1)
  if (sum(nullminps <= p + 1e-8) == 0) {
    warning('global association p-value attained minimal possible value. Consider increasing Nnull')
  }


  res <- list(
    p = pfinal,
    nullminps = nullminps,
    k = k,
    ncorrs = ncorrs,
    yhat = yhat,
    ycond = ycond,
    ks = ks,
    beta = beta,
    r2 = r2,
    r2_perpc = r2_perpc,
    nullr2_mean = mean(nullr2s),
    nullr2_std = sd(nullr2s)
  )

  if (return_nam) {
    res[['NAM_embeddings']] <- nam_res$NAM_nbhdXpc
    res[['NAM_loadings']] <- nam_res$NAM_sampleXpc
    res[['NAM_svs']] <- nam_res$NAM_svs
    res[['NAM_varexp']] <- nam_res$NAM_varexp
    res[['NAM']] <- t(NAM)
  }

  seurat_object[['cna']] <- Seurat::CreateDimReducObject(
    embeddings = res$NAM_embeddings,
    loadings = res$NAM_loadings,
    stdev = res$NAM_svs,
    assay = if (is.null(assay)) "RNA" else assay,
    key = key,
    misc = res
  )



  obj@nam_pcs <- nam_res$NAM_nbhdXpc
  obj@NAM_matrix <- t(NAM)


  return(obj)
}
