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

  # Map UI scale label to singular for annotated file matching
  scale <- dplyr::case_when(
    model_scale == "proteins" ~ "protein",
    model_scale == "domains" ~ "domain",
    model_scale == "genes" ~ "gene",
    TRUE ~ model_scale
  )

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

  # TODO(HMMER PR): restore COG/ARG annotation join once cross-scale features
  # land. Attempt to load annotated files for COG name lookup
  # ann_dirs <- c(
  #   annotated_dir,
  #   system.file("extdata", "Annotated", package = "amRviz")
  # )
  # ann_dirs <- ann_dirs[!is.null(ann_dirs) & nzchar(ann_dirs) & dir.exists(ann_dirs)]

  # annotated_files <- character(0)
  # if (length(ann_dirs) > 0) {
  #   annotated_files <- unlist(lapply(ann_dirs, function(d) {
  #     fls <- list.files(
  #       d,
  #       pattern = stringr::str_flatten(bug_norm, collapse = "|"),
  #       full.names = TRUE
  #     )
  #     Filter(function(x) grepl(scale, x, fixed = TRUE), fls)
  #   }))
  # }

  # has_annotation <- length(annotated_files) > 0

  # if (has_annotation) {
  #   annotated_table <- purrr::map_dfr(annotated_files, function(x) {
  #     sp <- stringr::str_extract(basename(x), SPECIES_PATTERN)
  #     arrow::read_parquet(x) |>
  #       dplyr::mutate(species = normalize_species(sp))
  #   })

    # join_by_expr <- switch(paste(group_column, scale, sep = "_"),
    #   "species_protein" = join_by(Variable == "proteinID", "species" == "species"),
    #   "species_domain" = join_by(Variable == "PfamID", "species" == "species"),
    #   "species_gene" = join_by(Variable == "Gene", "species" == "species"),
    #   "drug_or_class_protein" = join_by(Variable == "proteinID"),
    #   "drug_or_class_domain" = join_by(Variable == "PfamID"),
    #   "drug_or_class_gene" = join_by(Variable == "Gene"),
    #   NULL
    # )

    # if (scale == "protein") {
    #   annotated_table <- annotated_table |>
    #     dplyr::mutate(proteinID = stringr::str_replace(.data$proteinID, "\\|", "."))
    # }
    # if (scale == "domain") {
    #   top_features_df <- top_features_df |>
    #     dplyr::mutate(Variable = stringr::str_split_i(.data$Variable, "_", 1))
    # }

    # if (!is.null(join_by_expr)) {
    #   top_features_df <- tryCatch(
    #     top_features_df |>
    #       dplyr::inner_join(annotated_table, by = join_by_expr) |>
    #       dplyr::filter(!is.na(.data$cluster_name)),
    #     error = function(e) {
    #       message("Annotation join failed: ", conditionMessage(e))
    #       top_features_df
    #     }
    #   )
    # }
 #}

  # If no annotation join produced cluster_name, fall back to Variable
  # if (!"cluster_name" %in% names(top_features_df)) {
  #   top_features_df <- top_features_df |>
  #     dplyr::mutate(cluster_name = .data$Variable)
  # }

  # Replace opaque feature IDs (e.g. "group_6367") with human-readable names
  # from {scale}_names.parquet when available.
  # name_map <- load_feature_name_map(
  #   species_code = bug_norm[1],
  #   model_scale = model_scale,
  #   amrdata_root = amrdata_root,
  #   results_root = results_root
  # )
  # if (!is.null(name_map) && nrow(name_map)) {
  #   # Domain variables in top features look like "PF21279_IPR...": split
  #   # on "_" to extract the join key.
  #   join_key <- if (scale == "domain") {
  #     stringr::str_split_i(top_features_df$cluster_name, "_", 1)
  #   } else {
  #     top_features_df$cluster_name
  #   }
  #   lookup <- stats::setNames(name_map$label, name_map$Variable)
  #   new_label <- lookup[join_key]
  #   # Keep original id only when no label is available or it's blank
  #   replace <- !is.na(new_label) & nzchar(new_label)
  #   top_features_df$cluster_name[replace] <- paste0(
  #     top_features_df$cluster_name[replace],
  #     " (", new_label[replace], ")"
  #   )
  # }
  # if (!nrow(top_features_df)) {
  #   return(NULL)
  # }

  # Enrich per-species so each subset uses its own species_code, then drop
  # features that didn't match an annotation (nothing to place on the y-axis).
  # Without any cluster annotations (amRml runs on ORBs have no
  # cluster_feature.parquet yet), label each feature by its ID instead.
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
#' "Susceptible").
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
#' @param enriched_tbl Annotation-enriched top-features tibble (needs a `cluster`
#'   column; see enrich_with_annotations()).
#' @param top_n Number of clusters to display.
#' @return A horizontal plotly bar chart (empty placeholder when there are no
#'   annotations).
#' @keywords internal
#' @noRd
makeClusterBarChart <- function(enriched_tbl, top_n = 15) {
  if (is.null(enriched_tbl) || !nrow(enriched_tbl) ||
    !"cluster" %in% names(enriched_tbl)) {
    return(plotly_placeholder("No annotations available"))
  }

  # Split the comma-separated cluster cells and count occurrences per Variable.
  cluster_df <- enriched_tbl |>
    dplyr::filter(!is.na(.data$cluster), nzchar(.data$cluster)) |>
    dplyr::select("Variable", "cluster", dplyr::any_of("cluster_name")) |>
    dplyr::distinct()

  if (!nrow(cluster_df)) {
    return(plotly_placeholder("No clusters in selection"))
  }

  # cluster_name is optional on the input; dplyr::count() below needs the
  # column to exist even when every value is NA.
  if (!"cluster_name" %in% names(cluster_df)) {
    cluster_df$cluster_name <- NA_character_
  }

  # TODO(HMMER PR): restore per-feature COG splitting once cross-scale
  # features land. This pairs with the annotation-join TODO above.
  # rows <- do.call(rbind, lapply(seq_len(nrow(cluster_df)), function(i) {
  #   cogs <- trimws(strsplit(cluster_df$COG[i], ",", fixed = TRUE)[[1]])
  #   # .clean_cog_name() strips "NA" placeholder tokens the source stuffs in.
  #   clean <- if ("COG_name" %in% names(cluster_df)) {
  #     .clean_cog_name(cluster_df$COG_name[i])
  #   } else {
  #     NA_character_
  #   }
  #   names <- if (!is.na(clean)) {
  #     n <- trimws(strsplit(clean, ";", fixed = TRUE)[[1]])
  #     rep_len(n, length(cogs))
  #   } else {
  #     rep(NA_character_, length(cogs))
  #   }
  #   data.frame(COG = cogs, COG_name = names, stringsAsFactors = FALSE)
  # }))

  counts <- cluster_df |>
    dplyr::filter(nzchar(.data$cluster)) |>
    dplyr::count(.data$cluster, .data$cluster_name, name = "n") |>
    dplyr::arrange(dplyr::desc(.data$n)) |>
    dplyr::slice_head(n = top_n) |>
    dplyr::mutate(
      label = dplyr::if_else(
        is.na(.data$cluster_name) | !nzchar(.data$cluster_name),
        .data$cluster,
        paste0(
          .data$cluster, ": ",
          stringr::str_trunc(.data$cluster_name, 40)
        )
      )
    )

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
        text = "Top protein clusters mapped to top features",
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
#' clickable links (accession -> NCBI, cluster -> BV-BRC, COG -> NCBI COG) as a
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
    "cluster", "cluster_name", 
    # "COG", "COG_name","COG_description", 
    # "ARG_name", "ARG_description",
    "Gene", "Annotation", "accession",
    "feature_type", "feature_subtype", "Importance", "direction"
  )
  existing <- intersect(cols_priority, names(feature_import_table))

  # Scientific notation for fractional numbers only; whole numbers such as
  # seeds stay as they are.
  fractional <- function(x) is.numeric(x) && any(x != round(x), na.rm = TRUE)
  feature_import_table <- feature_import_table |>
    dplyr::mutate(
      dplyr::across(where(fractional), ~ formatC(.x, format = "e", digits = 3))
    ) |>
    # dplyr::mutate(dplyr::across(
    #   dplyr::any_of("ARG_name"),
    #   ~ stringr::str_replace_all(.x, "non-ARG", "-")
    # )) |>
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
  # Link COG ids (comma-separated) to the NCBI COG page.
  # if ("COG" %in% names(tbl)) {
  #   tbl$COG <- vapply(tbl$COG, function(ids) {
  #     .link_ids(ids, function(id) {
  #       paste0("https://www.ncbi.nlm.nih.gov/research/cog/cog/", id)
  #     })
  #   }, character(1))
  # }

  DT::datatable(
    tbl,
    options = list(scrollX = TRUE, autoWidth = FALSE, orderClasses = TRUE),
    class = "display nowrap stripe",
    rownames = FALSE,
    width = "100%",
    escape = FALSE,
    selection = "single"
  )
}
