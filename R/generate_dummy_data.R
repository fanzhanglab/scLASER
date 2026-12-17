#' Simulate longitudinal single-cell metadata
#'
#' @description
#' Simulates per-cell metadata for a longitudinal single-cell study in which
#' subjects are sampled at several visits and split into two outcome groups
#' (for example responders and non-responders). Selected cell types change in
#' abundance over visits, differently in each group, so the data contain a
#' known time-by-outcome interaction for benchmarking and power analysis.
#'
#' @details
#' For every sample (subject x visit), each major cell type receives about
#' `n_cells` cells and each minor cell type about
#' `n_cells * relative_abundance` cells, drawn uniformly within
#' `+/- sd_celltypes` of that target. Cell types are named `"A"`, `"B"`, ...
#' (majors first, then minors).
#'
#' Abundance changes are multiplicative: a count `n` becomes
#' `round(n * (1 + effect))`. They can be specified in two ways:
#'
#' * **Effect design matrices** (recommended). Supply both
#'   `effect_mat_progressor` and `effect_mat_control`, numeric matrices with
#'   one row per cell type and one column per visit. Entry `[k, t]` is the
#'   proportional change of cell type `k` at visit `t`, for example `0.3` for
#'   a 30% increase. Row names, if present, must be the cell type letters.
#'   This overrides `interaction_type`, `fc_interact`, `visit_effects_*` and
#'   `direction_by_cluster`.
#' * **Built-in patterns.** The first `n_major_interact_celltypes` major and
#'   last `n_minor_interact_celltypes` minor cell types are "interacting".
#'   Their effect in the outcome group (`disease = 1`) follows
#'   `interaction_type`: `"specific"` changes visit 1 only by `fc_interact`;
#'   `"differential"` changes every visit by `fc_interact`; `"opposite"`
#'   alternates `+fc_interact` and `-fc_interact` across visits. The control
#'   group is unchanged unless `visit_effects_control` is given.
#'
#' The function calls [set.seed()] with `seed`, so it changes the global
#' random number stream.
#'
#' @param n_cells Integer. Target number of cells per major cell type per
#'   sample.
#' @param sd_celltypes Numeric between 0 and 1. Relative half-width of the
#'   uniform range around each target count.
#' @param n_major_cell_types Integer. Number of major (abundant) cell types.
#' @param n_minor_cell_types Integer. Number of minor (rare) cell types.
#' @param relative_abundance Numeric. Size of a minor cell type relative to a
#'   major one.
#' @param n_major_interact_celltypes Integer. Number of major cell types with
#'   a built-in effect (ignored when design matrices are given).
#' @param n_minor_interact_celltypes Integer. Number of minor cell types with
#'   a built-in effect (ignored when design matrices are given).
#' @param n_individuals Integer. Number of subjects.
#' @param n_batchs Integer. Number of batches; subjects are assigned to
#'   batches in turn.
#' @param interaction_feature Character. Name of the time variable, used only
#'   to label the `interaction` column.
#' @param time_points Integer, at least 2. Number of visits (coded
#'   `0, 1, ..., time_points - 1`).
#' @param test_var Character. Name of the outcome variable. Outcome values are
#'   always stored in `disease`; if `test_var` differs, a copy is added under
#'   that name.
#' @param prop_disease Numeric between 0 and 1. Proportion of subjects in the
#'   outcome group (`disease = 1`).
#' @param fc_interact Numeric. Effect size used by the built-in patterns.
#' @param interaction_type One of `"specific"`, `"differential"` or
#'   `"opposite"`; the built-in pattern (see Details).
#' @param seed Integer. Random seed.
#' @param visit_effects_progressor Optional numeric vector of length
#'   `time_points` with outcome-group effects per visit, replacing the
#'   built-in pattern.
#' @param visit_effects_control Optional numeric vector of length
#'   `time_points` with control-group effects per visit. Defaults to zeros.
#' @param direction_by_cluster Optional vector of `1` and `-1`, one per
#'   interacting cell type (recycled), giving the sign of each cell type's
#'   effect.
#' @param effect_mat_progressor Optional numeric matrix
#'   (cell types x `time_points`) of effects in the outcome group. Must be
#'   given together with `effect_mat_control`.
#' @param effect_mat_control Optional numeric matrix of the same shape with
#'   effects in the control group.
#'
#' @return A `data.frame` with one row per simulated cell (rows shuffled) and
#'   columns:
#'   \describe{
#'     \item{`sample_id`}{Sample identifier, `"<subject>_V<visit>"`.}
#'     \item{`cell_type`}{Cell type label (`"A"`, `"B"`, ...).}
#'     \item{`subject_id`}{Subject identifier.}
#'     \item{`visit`}{Visit number, starting at 0.}
#'     \item{`sex`}{Simulated sex, 0 or 1.}
#'     \item{`disease`}{Outcome group, 0 (control) or 1.}
#'     \item{`age`, `bmi`}{Simulated subject covariates.}
#'     \item{`batch`}{Batch, a factor.}
#'     \item{`interaction`}{Label `"<interaction_feature>:<test_var>"`.}
#'     \item{`interact_term`}{Product of visit and outcome.}
#'   }
#'
#' @seealso [generate_pseudo_pcs_time()] to simulate a matching embedding,
#'   [plot_celltype_proportions()] to visualise the simulated trajectories,
#'   and `vignette("data-simulation", package = "scLASER")`.
#' @export
#'
#' @examples
#' # Built-in pattern: cell types A and F rise at visit 1 in the outcome group
#' sim <- generate_dummy_data(
#'   n_cells = 30, n_major_cell_types = 4, n_minor_cell_types = 2,
#'   n_individuals = 8, time_points = 2, fc_interact = 0.5,
#'   interaction_type = "specific", seed = 1
#' )
#' head(sim)
#' table(sim$cell_type, sim$visit)
#'
#' # Design matrices: cell type A grows steadily in the outcome group
#' cell_types <- LETTERS[1:6]
#' E_prog <- matrix(0, 6, 3, dimnames = list(cell_types, paste0("V", 0:2)))
#' E_ctrl <- E_prog
#' E_prog["A", ] <- c(0, 0.3, 0.6)
#' sim3 <- generate_dummy_data(
#'   n_cells = 30, n_major_cell_types = 4, n_minor_cell_types = 2,
#'   n_individuals = 8, time_points = 3, seed = 1,
#'   effect_mat_progressor = E_prog, effect_mat_control = E_ctrl
#' )
#' nrow(sim3)
generate_dummy_data <- function(
  n_cells = 3000,                  # baseline cells per major cell type per sample
  sd_celltypes = 0.10,             # relative sd for counts
  n_major_cell_types = 7,
  n_minor_cell_types = 3,
  relative_abundance = 0.10,       # minor vs major baseline ratio
  n_major_interact_celltypes = 1,  # how many majors are "interacting"
  n_minor_interact_celltypes = 1,  # how many minors are "interacting"
  n_individuals = 30,
  n_batchs = 4,

  interaction_feature = "visit",   # kept for labeling
  time_points = 4,                 # >= 2; works for 3+
  test_var = "disease",
  prop_disease = 0.50,

  fc_interact = 0.10,              # effect magnitude used by defaults below
  interaction_type = c("specific","differential","opposite"),
  seed = 1234,

  visit_effects_progressor = NULL, # multiplicative change: +0.1 means +10% vs baseline
  visit_effects_control    = NULL, # default 0s
  direction_by_cluster     = NULL, # +1/-1 for interacting clusters, recycled as needed

  effect_mat_progressor    = NULL, # cell_type x time_points matrix for progressors
  effect_mat_control       = NULL  # same for controls
) {
  set.seed(seed)
  interaction_type <- match.arg(interaction_type)

  # --- Basic setup ----
  n_cell_types <- n_major_cell_types + n_minor_cell_types
  stopifnot(time_points >= 2, n_cell_types >= 1)

  cell_types <- LETTERS[seq_len(n_cell_types)]
  major_idx  <- seq_len(n_major_cell_types)
  minor_idx  <- if (n_minor_cell_types > 0) (n_major_cell_types + seq_len(n_minor_cell_types)) else integer(0)

  # which cell types are "interacting" (first some majors, last some minors)
  interact_idx <- c(
    head(major_idx, n_major_interact_celltypes),
    tail(seq_len(n_cell_types), n_minor_interact_celltypes)
  )
  interact_idx <- intersect(interact_idx, seq_len(n_cell_types))  # guard rails
  interact_cell_types <- cell_types[interact_idx]

  # --- Subjects and visits ----
  subject_id <- paste0("SUB_", seq_len(n_individuals))
  disease_vec <- c(rep(1L, round(n_individuals * prop_disease)),
                   rep(0L, n_individuals - round(n_individuals * prop_disease)))
  disease_vec <- sample(disease_vec, n_individuals)

  sex_vec <- sample(c(0L, 1L), n_individuals, replace = TRUE)          # 0/1
  age_vec <- sample(18:60, n_individuals, replace = TRUE)
  bmi_vec <- sample(15:35, n_individuals, replace = TRUE)
  batch_vec <- rep(seq_len(n_batchs), length.out = n_individuals)

  subjects <- data.frame(
    subject_id = subject_id,
    sex   = sex_vec,
    disease = disease_vec,           # canonical exposure storage
    age   = age_vec,
    bmi   = bmi_vec,
    batch = factor(batch_vec),
    stringsAsFactors = FALSE
  )

  visits <- data.frame(
    subject_id = rep(subject_id, each = time_points),
    visit      = rep(0:(time_points - 1), times = n_individuals),
    stringsAsFactors = FALSE
  )
  visits$sample_id <- paste0(visits$subject_id, "_V", visits$visit)

  meta <- merge(visits, subjects, by = "subject_id", sort = FALSE)

  # Make sure a column named `test_var` exists (even if test_var != "disease")
  if (!identical(test_var, "disease")) {
    meta[[test_var]] <- meta[["disease"]]
  }

  # Label and INTERACTION TERM (persist to output)
  meta$interaction    <- paste0(interaction_feature, ":", test_var)
  meta$interact_term  <- as.integer(meta[[interaction_feature]]) * as.integer(meta[[test_var]])

  # --- Baseline counts per (sample, cell_type) ----
  one_sample_counts <- function() {
    major_counts <- round(runif(n_major_cell_types,
                                min = n_cells * (1 - sd_celltypes),
                                max = n_cells * (1 + sd_celltypes)))
    minor_counts <- if (n_minor_cell_types > 0) {
      round(runif(n_minor_cell_types,
                  min = n_cells * relative_abundance * (1 - sd_celltypes),
                  max = n_cells * relative_abundance * (1 + sd_celltypes)))
    } else integer(0)
    c(major_counts, minor_counts)
  }

  counts_list <- replicate(nrow(meta), one_sample_counts(), simplify = FALSE)
  counts_df <- do.call(rbind, counts_list)
  colnames(counts_df) <- cell_types

  counts_long <- reshape(
    data.frame(sample_id = meta$sample_id, counts_df, check.names = FALSE),
    varying = cell_types, v.names = "count", timevar = "cell_type",
    times = cell_types, direction = "long"
  )
  rownames(counts_long) <- NULL

  # Merge disease/visit so we can apply effects
  counts_long <- merge(counts_long,
                       meta[, c("sample_id", "visit", "disease")],
                       by = "sample_id", sort = FALSE)

  # --- Build effect structure ----
  eff_vec <- numeric(nrow(counts_long))

  if (!is.null(effect_mat_progressor) || !is.null(effect_mat_control)) {
    ## ---- use design matrices if provided ----
    if (is.null(effect_mat_progressor) || is.null(effect_mat_control)) {
      stop("Both effect_mat_progressor and effect_mat_control must be provided if using design matrices.")
    }

    effect_mat_progressor <- as.matrix(effect_mat_progressor)
    effect_mat_control    <- as.matrix(effect_mat_control)

    if (ncol(effect_mat_progressor) != time_points ||
        ncol(effect_mat_control)    != time_points) {
      stop("effect_mat_* must have ncol = time_points.")
    }
    if (nrow(effect_mat_progressor) != n_cell_types ||
        nrow(effect_mat_control)    != n_cell_types) {
      stop("effect_mat_* must have nrow = n_major_cell_types + n_minor_cell_types.")
    }

    # Align rows to cell_types via rownames if present; otherwise assume in order
    if (!is.null(rownames(effect_mat_progressor))) {
      if (!all(sort(rownames(effect_mat_progressor)) == sort(cell_types))) {
        stop("Row names of effect_mat_progressor must match cell types: ",
             paste(cell_types, collapse = ", "))
      }
      effect_mat_progressor <- effect_mat_progressor[cell_types, , drop = FALSE]
    } else {
      rownames(effect_mat_progressor) <- cell_types
    }

    if (!is.null(rownames(effect_mat_control))) {
      if (!all(sort(rownames(effect_mat_control)) == sort(cell_types))) {
        stop("Row names of effect_mat_control must match cell types: ",
             paste(cell_types, collapse = ", "))
      }
      effect_mat_control <- effect_mat_control[cell_types, , drop = FALSE]
    } else {
      rownames(effect_mat_control) <- cell_types
    }

    # Map each row in counts_long to (cell_type, visit) -> effect
    row_idx <- match(counts_long$cell_type, cell_types)
    col_idx <- counts_long$visit + 1L  # visits are 0..time_points-1

    is_prog <- counts_long$disease == 1L

    eff_vec[is_prog]  <- effect_mat_progressor[cbind(row_idx[is_prog],  col_idx[is_prog])]
    eff_vec[!is_prog] <- effect_mat_control[   cbind(row_idx[!is_prog], col_idx[!is_prog])]

  } else {
    ## ---- built-in patterns: vector visit effects + direction_by_cluster ----

    # --- Default visit effects (length = time_points) ----
    if (is.null(visit_effects_progressor)) {
      if (interaction_type == "specific") {
        ve <- rep(0, time_points)
        if (time_points >= 2) ve[2] <- fc_interact  # bump V1 only
        visit_effects_progressor <- ve
      } else if (interaction_type == "differential") {
        visit_effects_progressor <- rep(fc_interact, time_points)
      } else { # "opposite": alternate +/- starting at V0
        ve <- rep(0, time_points)
        ve[seq(1, time_points, by = 2)] <- +fc_interact  # V0, V2, ...
        if (time_points >= 2) ve[seq(2, time_points, by = 2)] <- -fc_interact # V1, V3, ...
        visit_effects_progressor <- ve
      }
    }
    if (is.null(visit_effects_control)) {
      visit_effects_control <- rep(0, time_points)
    }
    stopifnot(length(visit_effects_progressor) == time_points,
              length(visit_effects_control)    == time_points)

    # Direction per interacting cluster
    if (is.null(direction_by_cluster)) {
      direction_by_cluster <- rep(1L, max(1, length(interact_cell_types)))
    }
    # recycle to interacting set length
    direction_by_cluster <- rep(direction_by_cluster, length.out = length(interact_cell_types))
    names(direction_by_cluster) <- interact_cell_types

    # Apply effects only to interacting cell types
    is_interacting <- counts_long$cell_type %in% interact_cell_types
    if (any(is_interacting)) {
      # map direction per cell type
      dir_map <- setNames(direction_by_cluster, nm = names(direction_by_cluster))
      dir_ct  <- unname(dir_map[counts_long$cell_type[is_interacting]])
      # visit effects by group
      v_idx   <- counts_long$visit[is_interacting] + 1L
      is_prog <- counts_long$disease[is_interacting] == 1L
      ve      <- ifelse(is_prog, visit_effects_progressor[v_idx], visit_effects_control[v_idx])
      eff_vec[is_interacting] <- dir_ct * ve
    }
  }

  # --- Apply effects to counts ----
  counts_long$adj_count <- pmax(0L, round(counts_long$count * (1 + eff_vec)))

  # --- Expand to per-cell rows and attach metadata (INCLUDING interact_term) ----
  rep_each <- function(x, times) if (length(x) == 0) x else rep(x, times = times)
  expanded <- data.frame(
    sample_id = rep_each(counts_long$sample_id, counts_long$adj_count),
    cell_type = rep_each(counts_long$cell_type, counts_long$adj_count),
    stringsAsFactors = FALSE
  )

  # Merge metadata; keep interaction + interact_term
  keep_cols <- c("sample_id","subject_id","visit","sex","disease","age","bmi","batch",
                 "interaction","interact_term")
  dummy_data <- merge(expanded, meta[, keep_cols], by = "sample_id", sort = FALSE)

  # Shuffle rows for realism
  if (nrow(dummy_data) > 1) {
    dummy_data <- dummy_data[sample.int(nrow(dummy_data)), , drop = FALSE]
    rownames(dummy_data) <- NULL
  }

  dummy_data
}
