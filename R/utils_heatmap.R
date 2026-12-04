# Heatmap layout shared by the Features and Holdouts tabs: row order, and a
# height and y axis that give every row a readable label.

# Pixels per heatmap row; fits an 11px label with a little space.
.HEATMAP_ROW_PX <- 16

#' Heatmap rows in display order: most shared first
#'
#' Rows with a value in more columns come first (a feature found in more
#' models or groups), then rows with the higher mean absolute value across the
#' columns they have, then by name.
#'
#' @param z Numeric matrix, NA where a row has no value in that column.
#' @return Row indices in display order.
#' @keywords internal
#' @noRd
.heatmap_row_order <- function(z) {
  n <- rowSums(!is.na(z))
  avg <- rowSums(abs(z), na.rm = TRUE) / pmax(n, 1)
  name <- if (is.null(rownames(z))) seq_len(nrow(z)) else rownames(z)
  order(-n, -avg, name)
}


#' Heatmap height that fits a label on every row
#'
#' @param n_rows Number of heatmap rows.
#' @param margin Pixels for the column labels, title and padding.
#' @param min Smallest height, so short heatmaps still fill their box.
#' @return Height in pixels.
#' @keywords internal
#' @noRd
.heatmap_height <- function(n_rows, margin = 140, min = 400) {
  max(min, n_rows * .HEATMAP_ROW_PX + margin)
}


#' Heatmap y axis that labels every row
#'
#' Plotly drops category labels it thinks would crowd; a tick on every
#' category keeps them all, and .heatmap_height() gives them room.
#'
#' @param ... Other y-axis settings.
#' @return A plotly axis list.
#' @keywords internal
#' @noRd
.heatmap_yaxis <- function(...) {
  utils::modifyList(list(
    title = "", autorange = "reversed", dtick = 1,
    tickfont = list(size = 11), automargin = TRUE
  ), list(...))
}


#' Heatmap x axis that labels every column, along the top
#'
#' @param ... Other x-axis settings.
#' @return A plotly axis list.
#' @keywords internal
#' @noRd
.heatmap_xaxis <- function(...) {
  utils::modifyList(list(
    title = "", tickangle = -45, side = "top", dtick = 1,
    tickfont = list(size = 11), automargin = TRUE
  ), list(...))
}
