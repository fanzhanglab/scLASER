#' Plot cell-type proportions across visits
#'
#' @description
#' Draws one panel per cell type showing, for every subject, the percentage
#' of that subject's cells belonging to the cell type at each visit. Lines
#' connect a subject's visits and are coloured by outcome group, so
#' time-by-outcome changes in abundance are easy to see.
#'
#' @param object A [scLASER][scLASER-class] object whose `metadata` contains
#'   the columns `subject_id`, `visit`, `cell_type` and `disease_var`.
#' @param highlight_cell_types Optional character vector of cell types to mark
#'   with an asterisk in the panel titles, for example the cell types simulated
#'   to change. `NULL` marks none.
#' @param disease_var Character. Column of `object@metadata` holding the
#'   outcome group.
#' @param disease_labels Named character vector mapping outcome values to
#'   display labels, for example `c("0" = "Non-responder", "1" = "Responder")`.
#' @param disease_colors Named character vector mapping the display labels
#'   (the values of `disease_labels`) to colours.
#'
#' @return Invisibly, the `ggplot` object. The plot is also printed.
#'
#' @seealso [generate_dummy_data()].
#' @export
#'
#' @examples
#' sim <- generate_dummy_data(
#'   n_cells = 30, n_major_cell_types = 4, n_minor_cell_types = 2,
#'   n_individuals = 8, time_points = 3, fc_interact = 0.5,
#'   interaction_type = "differential", seed = 1
#' )
#' obj <- scLASER(metadata = sim)
#' plot_celltype_proportions(
#'   obj,
#'   highlight_cell_types = c("A", "F"),
#'   disease_labels = c("0" = "Non-responder", "1" = "Responder"),
#'   disease_colors = c("Non-responder" = "#4DAF4A", "Responder" = "#984EA3")
#' )
plot_celltype_proportions <- function(
    object,
    highlight_cell_types = NULL,
    disease_var = "disease",
    disease_labels,
    disease_colors
) {
  stopifnot(inherits(object, "scLASER"))

  data <- object@metadata
  if (!is.data.frame(data) || nrow(data) == 0) {
    stop("metadata slot is empty in the scLASER object.")
  }


  req <- c("subject_id", "visit", "cell_type", disease_var)
  miss <- setdiff(req, names(data))
  if (length(miss)) stop("Missing columns in metadata: ", paste(miss, collapse = ", "))

  prop_data <- data %>%
    dplyr::group_by(
      .data$subject_id,
      .data$visit,
      .data[[disease_var]],
      .data$cell_type
    ) %>%
    dplyr::summarise(count = dplyr::n(), .groups = "drop") %>%
    dplyr::group_by(.data$subject_id, .data$visit, .data[[disease_var]]) %>%
    dplyr::mutate(
      n_total       = sum(.data$count),
      prop          = .data$count / .data$n_total,
      proportion    = 100 * .data$prop,
      sd_prop       = sqrt(.data$prop * (1 - .data$prop) / .data$n_total),
      sd_percent    = 100 * .data$sd_prop,
      visit_label   = paste0("V", .data$visit),
      disease_label = dplyr::recode(as.character(.data[[disease_var]]), !!!disease_labels)
    ) %>%
    dplyr::ungroup()

  # Mark selected cell types with an asterisk
  if (!is.null(highlight_cell_types)) {
    prop_data <- dplyr::mutate(
      prop_data,
      cell_type2 = dplyr::if_else(
        .data$cell_type %in% highlight_cell_types,
        paste0(.data$cell_type, "*"),
        .data$cell_type
      )
    )
  } else {
    prop_data$cell_type2 <- prop_data$cell_type
  }

  p_prop <- ggplot2::ggplot(
    prop_data,
    ggplot2::aes(
      x     = .data$visit_label,
      y     = .data$proportion,
      group = .data$subject_id,
      color = .data$disease_label
    )
  ) +
    ggplot2::geom_line(alpha = 0.4) +
    ggplot2::geom_point(size = 2) +
    ggplot2::facet_wrap(ggplot2::vars(.data$cell_type2), nrow = 2) +
    ggplot2::scale_color_manual(values = disease_colors) +
    ggplot2::labs(
      x     = "Visit",
      y     = "Proportion (%)",
      color = "Disease Status"
    ) +
    ggplot2::theme_classic() +
    ggplot2::theme(
      legend.position = "bottom",
      strip.text      = ggplot2::element_text(size = 14),
      axis.text       = ggplot2::element_text(size = 12),
      axis.title      = ggplot2::element_text(size = 14),
      legend.text     = ggplot2::element_text(size = 12),
      legend.title    = ggplot2::element_text(size = 13)
    )

  print(p_prop)
  invisible(p_prop)
}
