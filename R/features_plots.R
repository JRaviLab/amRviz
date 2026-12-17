# Feature importance visualisations.


#' Wide importance rows as a feature x group matrix, most shared first
#'
#' Rows are ordered by .heatmap_row_order(): features in the most groups
#' first, then by mean importance across those groups.
#'
#' @param vi_wider Wide importance tibble with a `cluster_name` column.
#' @param group_cols Names of the group (value) columns.
#' @return A numeric matrix with features as row names and groups as columns.
#' @keywords internal
#' @noRd
.vi_matrix <- function(vi_wider, group_cols) {
  z <- vi_wider |>
    dplyr::select("cluster_name", dplyr::all_of(group_cols)) |>
    tibble::column_to_rownames("cluster_name") |>
    as.matrix()
  z[.heatmap_row_order(z), , drop = FALSE]
}


#' Heatmap columns with similar importance patterns next to each other
#'
#' Hierarchical clustering (average linkage) of the columns on their
#' importance, with a feature missing from a column counted as 0.
#'
#' @param z Feature x group importance matrix.
#' @return Column indices in display order; unchanged for two columns or fewer.
#' @keywords internal
#' @noRd
.heatmap_col_order <- function(z) {
  if (ncol(z) <= 2) {
    return(seq_len(ncol(z)))
  }
  z[is.na(z)] <- 0
  stats::hclust(stats::dist(t(z)), method = "average")$order
}


#' The heatmap's grouping column for a view
#' @param feature_importance_tabset "across_bug" or "across_drug".
#' @keywords internal
#' @noRd
.feature_group_column <- function(feature_importance_tabset) {
  if (identical(feature_importance_tabset, "across_drug")) "drug_or_class" else "species"
}


#' Top-feature rows of the Features tab's selection
#'
#' Baseline models only: no country or year stratification, and not
#' cross-tested. Rows are enriched with annotations, and labeled by
#' `cluster_name` (the feature ID when there are no annotations).
#'
#' @param data Top-features tibble from loadTopFeat() / topFeatures().
#' @param bug Species code(s) to include.
#' @param amr_drug Drug/class identifier(s) to include.
#' @param model_scale Molecular scale (feature_type) to include.
#' @param data_type_ Data encoding(s) (feature_subtype) to include.
#' @param results_root Optional results root for the annotation lookup.
#' @return The rows, one per model and feature; an empty tibble when none match.
#' @keywords internal
#' @noRd
.feature_rows <- function(data, bug, amr_drug, model_scale, data_type_,
                          results_root = NULL) {
  if (is.null(data) || !is.data.frame(data) || !nrow(data)) {
    return(tibble::tibble())
  }

  bug_norm <- normalize_species(bug)

  # Filter top features using new amRml column names:
  #   feature_type  = molecular scale (genes/domains/proteins/struct) for baseline
  #   feature_subtype = encoding (binary/counts)
  #   drug_or_class = drug/class abbreviation
  #   strat_label   = NA for baseline (no country/year stratification)
  #   cross_test    = TRUE for models tested on another drug, left out
  top_features_df <- data |>
    dplyr::mutate(species = normalize_species(.data$species)) |>
    dplyr::filter(.data$species %in% bug_norm) |>
    dplyr::filter(.data$drug_or_class %in% amr_drug) |>
    dplyr::filter(.data$feature_type %in% model_scale) |>
    dplyr::filter(.data$feature_subtype %in% data_type_) |>
    dplyr::filter(is.na(.data$strat_label) | !nzchar(.data$strat_label))
  if ("cross_test" %in% names(top_features_df)) {
    top_features_df <- dplyr::filter(top_features_df, !.data$cross_test %in% TRUE)
  }

  if (!nrow(top_features_df)) {
    return(tibble::tibble())
  }

  # Add feature labels when the cluster annotation lookup is available.
  top_features_df <- dplyr::bind_rows(lapply(
    unique(top_features_df$species),
    function(sp) enrich_with_annotations(
      top_features_df[top_features_df$species == sp, ],
      species_code = sp, results_root = results_root
    )
  ))
  if (!"cluster_name" %in% names(top_features_df)) {
    top_features_df$cluster_name <- top_features_df$Variable
  }
  dplyr::filter(top_features_df, !is.na(.data$cluster_name))
}


#' The heatmap's table, from .feature_rows()
#'
#' @param rows Output of .feature_rows().
#' @param group_column "species" or "drug_or_class".
#' @param top_n_features Number of features per group, or "all".
#' @keywords internal
#' @noRd
.feature_table <- function(rows, group_column, top_n_features) {
  if (!nrow(rows)) {
    out <- tibble::tibble(
      group = character(0), cluster_name = character(0), Importance = numeric(0)
    )
    return(dplyr::rename(out, !!group_column := "group"))
  }
  top_features_df <- rows |>
    dplyr::group_by(!!rlang::sym(group_column), .data$cluster_name) |>
    dplyr::summarize(Importance = max(.data$Importance, na.rm = TRUE), .groups = "drop")

  # Relative to each group's most important feature (that one is 1). Dividing,
  # rather than stretching to 0-1, keeps the least important feature shown
  # above 0: it is still a top feature.
  top_features_df <- top_features_df |>
    dplyr::group_by(!!rlang::sym(group_column)) |>
    dplyr::mutate(Importance = {
      top <- max(.data$Importance, na.rm = TRUE)
      if (top > 0) .data$Importance / top else rep(1, dplyr::n())
    }) |>
    dplyr::ungroup()

  # Slice top N features per group
  if (!identical(top_n_features, "all")) {
    top_features_df <- top_features_df |>
      dplyr::group_by(!!rlang::sym(group_column)) |>
      dplyr::slice_max(order_by = .data$Importance, n = as.numeric(top_n_features)) |>
      dplyr::ungroup()
  }
  top_features_df
}


#' Top features the Features tab's heatmap draws
#'
#' Each feature's highest importance in each group (species for "across_bug",
#' drug or class for "across_drug"), relative to the group's most important
#' feature, then the `top_n_features` of each group.
#'
#' @inheritParams .feature_rows
#' @param top_n_features Number of features per group, or "all".
#' @param feature_importance_tabset "across_bug" or "across_drug".
#' @return A tibble with the group column (`species` or `drug_or_class`),
#'   `cluster_name` and `Importance`; empty when nothing matches.
#' @keywords internal
#' @noRd
featureImportanceTable <- function(data, bug, amr_drug, model_scale, data_type_,
                                   top_n_features, feature_importance_tabset,
                                   results_root = NULL) {
  .feature_table(
    .feature_rows(data, bug, amr_drug, model_scale, data_type_, results_root),
    .feature_group_column(feature_importance_tabset),
    top_n_features
  )
}


#' Model rows behind the Features tab's heatmap, for the table under it
#'
#' The rows of each feature the heatmap shows, one per model, so the table
#' follows every control the heatmap does. Columns that only identify the run
#' or are the same on every row after the filter are left out (`task_id`,
#' `shuffled`, `strat_label`, `strat_value`, `strat_value_test`, `cross_test`,
#' `species_label`, `metadata_path`), drugs and classes are named in full, as
#' "gentamicin (GEN)", and `Sign` becomes `direction` ("Resistant" or
#' "Susceptible"). Source ORB identity is kept for the COG chart and hidden
#' from the displayed table.
#'
#' @inheritParams featureImportanceTable
#' @param names Name lookups from amrNames().
#' @return A tibble, empty when nothing matches.
#' @keywords internal
#' @noRd
featureImportanceRows <- function(data, bug, amr_drug, model_scale, data_type_,
                                  top_n_features, feature_importance_tabset,
                                  results_root = NULL, names = amrNames(data)) {
  rows <- .feature_rows(data, bug, amr_drug, model_scale, data_type_, results_root)
  if (!nrow(rows)) {
    return(rows)
  }
  group_column <- .feature_group_column(feature_importance_tabset)
  shown <- .feature_table(rows, group_column, top_n_features)
  rows <- dplyr::semi_join(rows, shown, by = c(group_column, "cluster_name"))
  rows <- .enrich_orb_feature_hits(rows)
  if ("metadata_path" %in% names(rows)) {
    rows$source_orb_id <- dplyr::coalesce(rows[["source_orb_id"]] %||% NA_character_, rows$metadata_path)
  }
  # cluster_name only adds anything when annotations named the features.
  if (identical(rows$cluster_name, rows$Variable)) {
    rows$cluster_name <- NULL
  }
  rows$drug_or_class <- .amr_label(rows$drug_or_class, names$drug)
  # A direction instead of amRml's Sign, as on the Holdouts tab: "NEG" points
  # to Resistant and "POS" to Susceptible.
  if ("Sign" %in% names(rows)) {
    rows$direction <- dplyr::case_when(
      rows$Sign == "NEG" ~ "Resistant",
      rows$Sign == "POS" ~ "Susceptible"
    )
    rows$Sign <- NULL
  }
  rows |>
    dplyr::select(-dplyr::any_of(c(
      "task_id", "shuffled", "strat_label", "strat_value", "strat_value_test",
      "cross_test", "species_label", "metadata_path"
    )))
}


#' Feature-importance heatmap across species or drugs
#'
#' Draws featureImportanceTable(): top features across bugs (across_bug) or
#' drugs (across_drug), relative to each group's most important feature.
#' Feature labels come from an annotation join when available, otherwise the
#' raw Variable id. Features in the most groups come first, then those with
#' the higher mean importance, and every row is labeled. Across drugs, drugs
#' with similar importance patterns sit together (hierarchical clustering).
#'
#' @inheritParams featureImportanceTable
#' @param annotated_dir,amrdata_root Currently unused; kept for call-site
#'   consistency.
#' @param names Name lookups from amrNames(), for drug and class names.
#' @return A plotly heatmap, or NULL when there is nothing to plot.
#' @keywords internal
#' @noRd
makeFeatureImportancePlot <- function(
  data, bug, amr_drug, model_scale, data_type_,
  top_n_features, feature_importance_tabset,
  annotated_dir = NULL,
  amrdata_root = NULL,
  results_root = NULL,
  names = amrNames(data)
) {
  top_features_df <- featureImportanceTable(
    data, bug, amr_drug, model_scale, data_type_,
    top_n_features, feature_importance_tabset, results_root
  )
  if (!nrow(top_features_df)) {
    return(NULL)
  }

  # Build wide matrix
  if (feature_importance_tabset == "across_bug") {
    vi_wider <- top_features_df |>
      dplyr::select("cluster_name", "Importance", "species") |>
      dplyr::distinct() |>
      tidyr::pivot_wider(names_from = "species", values_from = "Importance")

    group_cols <- setdiff(colnames(vi_wider), "cluster_name")
    if (!length(group_cols)) {
      return(NULL)
    }

    vi_mat <- .vi_matrix(vi_wider, group_cols)

    # ESKAPE species first, then the rest alphabetically. Every selected
    # species stays.
    eskape_order <- c("Efa", "Sau", "Kpn", "Aba", "Pae", "Esp")
    eskape <- intersect(eskape_order, colnames(vi_mat))
    col_ord <- c(eskape, sort(setdiff(colnames(vi_mat), eskape)))
    vi_mat <- vi_mat[, col_ord, drop = FALSE]
  }

  if (feature_importance_tabset == "across_drug") {
    top_features_df <- top_features_df |>
      dplyr::mutate(
        drug_or_class = stringr::str_trim(as.character(.data$drug_or_class))
      )

    vi_wider <- top_features_df |>
      dplyr::select("cluster_name", "Importance", "drug_or_class") |>
      dplyr::group_by(.data$cluster_name, .data$drug_or_class) |>
      dplyr::summarise(
        Importance = max(.data$Importance, na.rm = TRUE), .groups = "drop"
      ) |>
      tidyr::pivot_wider(
        names_from = "drug_or_class", values_from = "Importance"
      )

    group_cols <- setdiff(colnames(vi_wider), "cluster_name")
    if (!length(group_cols)) {
      return(NULL)
    }

    vi_mat <- .vi_matrix(vi_wider, group_cols)
    # Drugs with similar importance patterns side by side.
    vi_mat <- vi_mat[, .heatmap_col_order(vi_mat), drop = FALSE]
  }

  if (!exists("vi_mat") || !length(vi_mat)) {
    return(NULL)
  }

  # Drugs and classes named in full, as "gentamicin (GEN)"; species as codes.
  x <- colnames(vi_mat)
  if (identical(feature_importance_tabset, "across_drug")) {
    x <- .amr_label(x, names$drug)
  }

  plotly::plot_ly(
    x = x,
    y = rownames(vi_mat),
    z = vi_mat,
    type = "heatmap",
    # Fixed 0-1 color range, so color shows importance relative to the top
    # feature rather than stretching the lowest one shown to the palest color.
    colorscale = list(c(0, "#c8e8e8"), c(1, "#4e9a9a")),
    zmin = 0, zmax = 1,
    colorbar = list(title = "Importance\n(relative to\ntop feature)"),
    hovertemplate = paste0(
      "<b>Feature:</b> %{y}<br>",
      "<b>Group:</b> %{x}<br>",
      "<b>Importance:</b> %{z:.2f} of the top feature<extra></extra>"
    ),
    # Tall enough to label every row; the box around it scrolls.
    height = .heatmap_height(nrow(vi_mat), min = 600)
  ) |>
    plotly::layout(
      xaxis = .heatmap_xaxis(),
      yaxis = .heatmap_yaxis(),
      margin = list(l = 200, b = 20, t = 80)
    )
}


#' Strip standalone "NA" tokens from a COG_name string
#'
#' The annotation source stores unnamed COG name slots as the literal string
#' "NA". Splits on `;` first so tokens adjacent to a semicolon get caught too.
#' Used by the commented-out COG block below;
#' @param x Character vector of `COG_name` values.
#' @return Cleaned vector; `NA_character_` where no real name remains.
#' @keywords internal
#' @noRd
.clean_cog_name <- function(x) {
  clean_one <- function(s) {
    if (is.na(s)) return(NA_character_)
    kept <- character(0)
    for (p in trimws(strsplit(s, ";", fixed = TRUE)[[1]])) {
      toks <- setdiff(strsplit(p, "[[:space:]]+")[[1]], c("NA", ""))
      if (length(toks)) kept <- c(kept, paste(toks, collapse = " "))
    }
    if (!length(kept)) NA_character_ else paste(kept, collapse = "; ")
  }
  vapply(x, clean_one, character(1), USE.NAMES = FALSE)
}


#' Horizontal bar chart of the most common clusters
#'
#' Counts cluster occurrences across the features in an annotation-enriched
#' top-features tibble and shows the `top_n` most frequent.
#'
#' @param enriched_tbl Top features with COG annotations or legacy protein clusters.
#' @param top_n Number of categories to display.
#' @return A horizontal plotly bar chart (empty placeholder when there are no
#'   annotations).
#' @keywords internal
#' @noRd
makeClusterBarChart <- function(enriched_tbl, top_n = 15) {
  if (is.null(enriched_tbl) || !nrow(enriched_tbl)) {
    return(plotly_placeholder("No annotations available"))
  }

  if ("COG" %in% names(enriched_tbl)) {
    counts <- enriched_tbl |>
      dplyr::select(dplyr::any_of(c("source_orb_id", "species", "feature_type")), "Variable", "COG") |>
      dplyr::distinct() |>
      tidyr::separate_rows("COG", sep = ",") |>
      dplyr::mutate(COG = trimws(.data$COG)) |>
      dplyr::filter(!is.na(.data$COG), nzchar(.data$COG)) |>
      dplyr::distinct() |>
      dplyr::count(label = .data$COG, name = "n")
    title <- "COGs mapped to top features"
  } else if ("cluster" %in% names(enriched_tbl)) {
    if (!"cluster_name" %in% names(enriched_tbl)) enriched_tbl$cluster_name <- NA_character_
    counts <- enriched_tbl |>
      dplyr::filter(!is.na(.data$cluster), nzchar(.data$cluster)) |>
      dplyr::distinct(.data$Variable, .data$cluster, .data$cluster_name) |>
      dplyr::count(.data$cluster, .data$cluster_name, name = "n") |>
      dplyr::mutate(label = dplyr::if_else(
        is.na(.data$cluster_name) | !nzchar(.data$cluster_name), .data$cluster,
        paste0(.data$cluster, ": ", stringr::str_trunc(.data$cluster_name, 40))
      ))
    title <- "Top protein clusters mapped to top features"
  } else {
    return(plotly_placeholder("No annotations available"))
  }
  if (!nrow(counts)) {
    return(plotly_placeholder(
      if ("COG" %in% names(enriched_tbl)) "No COGs in selection" else "No clusters in selection"
    ))
  }
  counts <- counts |>
    dplyr::arrange(dplyr::desc(.data$n), .data$label) |>
    dplyr::slice_head(n = top_n)

  counts$label <- factor(counts$label, levels = rev(counts$label))

  plotly::plot_ly(
    data = counts,
    type = "bar",
    orientation = "h",
    x = ~n,
    y = ~label,
    marker = list(color = "#5b8db8"),
    hovertemplate = paste0(
      "<b>%{y}</b><br>Features: %{x}<extra></extra>"
    )
  ) |>
    plotly::layout(
      title = list(
        text = title,
        x = 0, font = list(size = 13)
      ),
      xaxis = list(title = "Features"),
      yaxis = list(title = ""),
      margin = list(l = 10, t = 50, r = 20, b = 40)
    )
}


#' Render comma-separated ids as HTML links
#'
#' @param ids A single string of comma-separated ids (or NA).
#' @param make_url Function mapping one id to its URL.
#' @return The ids rendered as comma-separated `<a>` links, or `ids` unchanged
#'   when empty/NA.
#' @keywords internal
#' @noRd
.link_ids <- function(ids, make_url) {
  if (is.na(ids) || !nzchar(ids)) {
    return(ids)
  }
  parts <- trimws(strsplit(ids, ",", fixed = TRUE)[[1]])
  linked <- vapply(parts, function(id) {
    paste0(
      "<a href='", make_url(id), "' target='_blank' ",
      "style='color:#1a73e8; text-decoration: underline;'>",
      id, "</a>"
    )
  }, character(1))
  paste(linked, collapse = ", ")
}


#' Build an interactive feature-importance table
#'
#' Formats numeric columns, reorders to a preferred column order, and renders
#' clickable links (accession -> NCBI, cluster -> BV-BRC) as a
#' DT datatable.
#'
#' @param feature_import_table Feature-importance tibble to display.
#' @return A `DT::datatable` HTML widget.
#' @keywords internal
#' @noRd
makeFeatureImportTable <- function(feature_import_table) {
  # Early exit for empty/zero-column data
  if (is.null(feature_import_table) || ncol(feature_import_table) == 0) {
    return(DT::datatable(tibble::tibble(), options = list(dom = "t"), rownames = FALSE))
  }

  # Preferred display order (only those that exist will be used)
  cols_priority <- c(
    "species", "drug_or_class", "Variable",
    "cluster", "cluster_name", "COG", "AMRFinder",
    "Gene", "Annotation", "accession",
    "feature_type", "feature_subtype", "Importance", "direction"
  )
  existing <- intersect(cols_priority, names(feature_import_table))

  # Scientific notation for fractional numbers only; whole numbers such as
  # seeds stay as they are.
  fractional <- function(x) is.numeric(x) && any(x != round(x), na.rm = TRUE)
  feature_import_table <- feature_import_table |>
    dplyr::select(-dplyr::any_of("source_orb_id")) |>
    dplyr::mutate(
      dplyr::across(where(fractional), ~ formatC(.x, format = "e", digits = 3))
    ) |>
    # Reorder for display: preferred columns first, then everything else
    dplyr::select(dplyr::all_of(existing), dplyr::everything())

  tbl <- feature_import_table
  if ("accession" %in% names(tbl)) {
    tbl <- tbl |>
      dplyr::mutate(accession = stringr::str_split_i(.data$accession, "\\.", 1)) |>
      dplyr::mutate(accession = dplyr::case_when(
        !is.na(.data$accession) ~ stringr::str_glue(
          "<a href='https://www.ncbi.nlm.nih.gov/genome/annotation_prok/evidence/{accession}'",
          " target='_blank' style='color:#1a73e8; text-decoration: underline;'>{accession}</a>"
        ),
        TRUE ~ .data$accession
      ))
  }
  # Link cluster (fig IDs) to BV-BRC, one <a> per unique id (comma-sep cells).
  if ("cluster" %in% names(tbl)) {
    tbl$cluster <- vapply(tbl$cluster, function(ids) {
      .link_ids(ids, function(id) {
        paste0(
          "https://www.bv-brc.org/view/Feature/",
          utils::URLencode(id, reserved = TRUE)
        )
      })
    }, character(1))
  }
  DT::datatable(
    tbl,
    options = list(scrollX = TRUE, autoWidth = FALSE, orderClasses = TRUE),
    class = "display nowrap stripe",
    rownames = FALSE,
    width = "100%",
    escape = intersect(c("COG", "AMRFinder"), names(tbl)),
    selection = "single"
  )
}
