# Misc cross-cutting helpers.


#' Drop rows with a missing or blank isolation country
#'
#' Single definition of "has a usable country name" so every country-based
#' view (map, top-5 summary, Sankey) excludes both `NA` and `""`.
#'
#' @param data Tibble with a `genome.isolation_country` column.
#' @return `data` without rows whose country is `NA` or an empty string.
#' @keywords internal
#' @noRd
filter_valid_country <- function(data) {
  dplyr::filter(
    data,
    !is.na(.data$genome.isolation_country),
    nzchar(trimws(.data$genome.isolation_country))
  )
}


#' Locate a parquet by filename, preferring `results_root` over packaged extdata
#'
#' @param fname File name to look for.
#' @param results_root Optional user results root, searched first.
#' @return The full file path, or `NULL` when the file isn't found in either
#'   location.
#' @keywords internal
#' @noRd
find_parquet <- function(fname, results_root = NULL) {
  .find_file_in_subdirs(results_root, fname) %||%
    .find_file_in_subdirs(system.file("extdata", package = "amRviz"), fname)
}


#' Empty plotly placeholder with an explanatory message
#'
#' Returned by plots_* functions when there's nothing to draw. The message is
#' centered in the plot and wrapped onto several lines, so a long one fits a
#' narrow box instead of running off the edge. Sets an explicit trace type so
#' plotly doesn't warn about guessing one at render.
#'
#' @param msg Message shown in the middle of the plot.
#' @param width Characters per line before the message wraps.
#' @return A `plotly` htmlwidget.
#' @keywords internal
#' @noRd
plotly_placeholder <- function(msg, width = 50) {
  text <- paste(strwrap(msg, width = width), collapse = "<br>")
  plotly::plot_ly(type = "scatter", mode = "markers") |>
    plotly::layout(
      xaxis = list(visible = FALSE),
      yaxis = list(visible = FALSE),
      annotations = list(list(
        text = text, x = 0.5, y = 0.5, xref = "paper", yref = "paper",
        showarrow = FALSE, font = list(size = 14, color = "#555555")
      ))
    )
}


# Species code regex (note: Esp. includes escaped period)
SPECIES_PATTERN <- "(Efa|Sau|Kpn|Aba|Pae|Esp\\.?)"


#' Normalise species codes for comparison
#'
#' Makes "Esp." and "Esp" equivalent by removing a single trailing dot, so
#' species filters match regardless of the trailing-dot convention. NA-safe.
#'
#' @param x Character vector (or coercible) of species codes.
#' @return A character vector with any single trailing dot removed.
#' @keywords internal
#' @noRd
normalize_species <- function(x) {
  x_chr <- as.character(x)
  x_chr[is.na(x_chr)] <- NA_character_
  stringr::str_replace_all(x_chr, "\\.$", "")
}


#' Derive drug/class choices for the holdouts tab
#'
#' Restricts to stratified (country/year, non-baseline) models, optionally
#' filters to one species, and returns the sorted unique drug/class labels.
#'
#' @param perf_data Combined performance tibble from loadMLResults().
#' @param bug Optional 3-letter species code to filter to.
#' @return A sorted character vector of unique drug/class choices (empty when
#'   there are no matching rows).
#' @keywords internal
#' @noRd
getHoldoutsDrugChoices <- function(perf_data, bug = NULL) {
  if (is.null(perf_data) || !is.data.frame(perf_data) || !nrow(perf_data)) {
    return(character(0))
  }

  # Filter to stratified models only (country or year, not baseline)
  df <- perf_data |>
    dplyr::filter(!is.na(.data$strat_label) & nzchar(.data$strat_label))

  if ("species" %in% names(df)) {
    df <- df |> dplyr::mutate(species = normalize_species(.data$species))
  }

  if (!is.null(bug) && "species" %in% names(df)) {
    bug_norm <- normalize_species(bug)
    df <- dplyr::filter(df, .data$species %in% bug_norm)
  }

  if (!nrow(df)) {
    return(character(0))
  }

  x <- as.character(df$drug_or_class)
  x[!is.na(x) & nzchar(trimws(x))] |>
    unique() |>
    sort()
}
