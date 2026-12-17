# Feature/cluster/COG + drug-class annotation lookups and enrichment.


#' Load the drug -> drug-class lookup table
#'
#' Reads the packaged `drug_class_map.tsv` and returns the distinct
#' antibiotic-name / drug-class pairs.
#'
#' @return A tibble with columns `drug.antibiotic_name` and `drug_class`.
#' @keywords internal
#' @noRd
loadDrugClassMap <- function() {
  drug_class_map_fp <- system.file(
    "extdata", "drug_class_map.tsv",
    package = "amRviz"
  )
  message(stringr::str_glue(
    "loadDrugClassMap(): Looking for TSV at: {drug_class_map_fp}"
  ))
  readr::read_tsv(here(drug_class_map_fp), show_col_types = FALSE) |>
    dplyr::select(drug.antibiotic_name, drug_class) |>
    dplyr::distinct()
}


#' Load a feature-id -> human-readable name mapping
#'
#' Searches the amRdata-style layout
#' (`{root}/{species_dir}/{gene|domain|protein}_names.parquet`) across the
#' amrdata_root, results_root, and packaged extdata, then normalises the result
#' to `{Variable, label}`.
#'
#' @param species_code Species code (currently unused in the lookup; kept for
#'   call-site consistency).
#' @param model_scale Molecular scale ("genes", "proteins", or "domains").
#' @param amrdata_root Optional amRdata data root, searched first.
#' @param results_root Optional user results root, searched next.
#' @return A tibble with columns `Variable` and `label`, or NULL when no
#'   matching parquet is found.
#' @keywords internal
#' @noRd
load_feature_name_map <- function(species_code, model_scale,
                                  amrdata_root = NULL,
                                  results_root = NULL) {
  scale <- dplyr::case_when(
    model_scale == "proteins" ~ "protein",
    model_scale == "domains" ~ "domain",
    model_scale == "genes" ~ "gene",
    TRUE ~ model_scale
  )
  fname <- paste0(scale, "_names.parquet")

  roots <- c(
    amrdata_root, results_root,
    system.file("extdata", package = "amRviz")
  )
  roots <- roots[!is.null(roots) & nzchar(roots) & dir.exists(roots)]

  fp <- NULL
  for (r in roots) {
    fp <- .find_file_in_subdirs(r, fname)
    if (!is.null(fp)) break
  }
  if (is.null(fp)) {
    return(NULL)
  }

  df <- tryCatch(arrow::read_parquet(fp), error = function(e) NULL)
  if (is.null(df) || !nrow(df)) {
    return(NULL)
  }

  # Normalise to {Variable, label}
  if (scale == "gene" && all(c("Gene", "Annotation") %in% names(df))) {
    return(tibble::tibble(Variable = df$Gene, label = df$Annotation))
  }
  if (scale == "protein" &&
    all(c("proteinID", "proteinName") %in% names(df))) {
    # proteinID uses "fig|624..." but the top-features Variable it is matched
    # against uses "fig.624...", so normalise "|" -> "." (as the annotated-join
    # path in makeFeatureImportancePlot() also does) or the lookup never hits.
    return(tibble::tibble(
      Variable = stringr::str_replace(df$proteinID, "\\|", "."),
      label = df$proteinName
    ))
  }
  if (scale == "domain" && all(c("DB.ID", "SignDesc") %in% names(df))) {
    # domain ids need deduping since one Pfam can occur many times
    agg <- df |>
      dplyr::distinct(.data$DB.ID, .data$SignDesc) |>
      dplyr::group_by(.data$DB.ID) |>
      dplyr::summarise(
        label = dplyr::first(.data$SignDesc),
        .groups = "drop"
      )
    return(tibble::tibble(Variable = agg$DB.ID, label = agg$label))
  }
  NULL
}

.ann_cache <- new.env(parent = emptyenv())

#' Load cluster annotations for a species
#'
#' Reads `cluster_feature.parquet` + `protein_names.parquet` from `results_root`
#' (else packaged extdata). Cached per-session since these parquets don't change.
#'
#' @param species_code Species code (currently unused; kept for call-site
#'   consistency).
#' @param results_root Optional user results root, searched first.
#' @return The annotations tibble, or NULL when a parquet is missing.
#' @keywords internal
#' @noRd

load_feature_annotations <- function(species_code, results_root = NULL) {
  key <- paste(species_code %||% "", results_root %||% "", sep = "|")
  if (!is.null(.ann_cache[[key]])) return(.ann_cache[[key]])

  feature_fp <- find_parquet("cluster_feature.parquet", results_root)
  protein_fp <- find_parquet("protein_names.parquet", results_root)
  if (is.null(feature_fp) || is.null(protein_fp)) return(NULL)

  result <- dplyr::left_join(
    arrow::read_parquet(feature_fp),
    arrow::read_parquet(protein_fp),
    by = c("cluster" = "proteinID")
  ) |>
    dplyr::rename(cluster_name = "proteinName")

  .ann_cache[[key]] <- result
  result
}


#' Enrich a top-features tibble with cluster annotations
#'
#' Normalizes feature IDs for the cluster lookup and uses its first cluster
#' and label for each feature. Returns `tbl` unchanged when no annotations are found.
#'
#' @param tbl Top-features tibble (must contain a `Variable` column).
#' @param species_code Species code passed to load_feature_annotations().
#' @param results_root Optional user results root.
#' @return `tbl` with cluster columns joined on, or unchanged when no
#'   annotations are available.
#' @keywords internal
#' @noRd
enrich_with_annotations <- function(tbl, species_code, results_root = NULL) {
  if (is.null(tbl) || !nrow(tbl) || !"Variable" %in% names(tbl)) {
    return(tbl)
  }
  ann <- load_feature_annotations(species_code, results_root)
  if (is.null(ann) || !nrow(ann)) {
    return(tbl)
  }

  # Legacy annotations use simplified lookup keys. Preserve the model's ID.
  tbl <- tbl |>
    dplyr::mutate(
      .annotation_key = dplyr::case_when(
        feature_type == "domains" ~ sub("_.+$", "", Variable),
        feature_type == "proteins" ~ sub("fig.", "fig|", Variable, fixed = TRUE),
        feature_type == "args" ~ sub(
          "^X", "",
          gsub("\\.NCBIFAM", "", Variable)
        ),
        TRUE ~ Variable
      )
    )

  # Filter to only the features actually present in tbl before aggregating.
  # The annotation table has ~2M rows; without this, group_by/summarise runs
  # over all of them on every call.
  ann_collapsed <- ann |>
    dplyr::filter(.data$feature %in% tbl$.annotation_key) |>
    dplyr::group_by(.data$feature) |>
    dplyr::summarise(
      cluster = dplyr::first(.data$cluster),
      cluster_name = dplyr::first(.data$cluster_name),
      .groups = "drop"
    )

  tbl |>
    dplyr::left_join(ann_collapsed, by = c(".annotation_key" = "feature")) |>
    dplyr::select(-".annotation_key")
}

# Map selected model features to proteins, then look up the proteins' hits.
.orb_feature_annotations <- function(features, orb_dir) {
  types <- union(c("cogs", "args"), intersect(features$feature_type, names(.DYAD_PROTEIN_FILES)))
  hits <- stats::setNames(lapply(types, function(type) {
    table <- .read_parquet_safe(file.path(orb_dir, .DYAD_PROTEIN_FILES[[type]]), verbose = FALSE)
    if (all(c("protein", "query_name") %in% names(table))) {
      table <- table[!is.na(table$protein) & !is.na(table$query_name) & nzchar(table$query_name), ]
      dplyr::distinct(table, .data$protein, .data$query_name)
    }
  }), types)
  if (is.null(hits$cogs) && is.null(hits$args)) return(NULL)

  # AMRFinder display labels can collapse distinct model predictors.
  predictor_key <- function(type, id) {
    type <- rep_len(type, length(id))
    dplyr::if_else(type %in% "args", id, .network_feature_name(type, id))
  }
  dyads <- if ("genes" %in% features$feature_type) .read_dyads(orb_dir)
  links <- dplyr::bind_rows(
    tibble::tibble(feature_type = "proteins",
                   key = .network_feature_name("proteins", features$Variable[features$feature_type %in% "proteins"]),
                   protein = key),
    if (!is.null(dyads)) tibble::tibble(feature_type = "genes", key = dyads$gene, protein = dyads$protein),
    dplyr::bind_rows(lapply(names(hits), function(type) {
      table <- hits[[type]]
      if (!is.null(table) && nrow(table)) {
        tibble::tibble(feature_type = type, key = predictor_key(type, make.names(table$query_name)),
                       protein = table$protein)
      }
    }))
  ) |>
    dplyr::filter(!is.na(.data$key), !is.na(.data$protein)) |>
    dplyr::distinct()
  proteins <- features |>
    dplyr::mutate(key = predictor_key(.data$feature_type, .data$Variable)) |>
    dplyr::inner_join(links, by = c("feature_type", "key"), relationship = "many-to-many") |>
    dplyr::distinct(.data$feature_type, .data$Variable, .data$protein)

  labels <- c(cogs = "COG", args = "AMRFinder")
  for (type in names(labels)) {
    label <- labels[[type]]
    table <- hits[[type]]
    if (is.null(table)) next
    annotated <- dplyr::inner_join(proteins, table, by = "protein", relationship = "many-to-many") |>
      dplyr::group_by(.data$feature_type, .data$Variable) |>
      dplyr::summarise(!!label := paste(sort(unique(.data$query_name)), collapse = ", "), .groups = "drop")
    features <- dplyr::left_join(features, annotated, by = c("feature_type", "Variable"))
  }
  features
}

.enrich_orb_feature_hits <- function(rows) {
  if (!"metadata_path" %in% names(rows)) return(rows)
  paths <- unique(rows$metadata_path[!is.na(rows$metadata_path) & nzchar(rows$metadata_path)])
  annotations <- dplyr::bind_rows(lapply(paths, function(path) {
    features <- rows[rows$metadata_path %in% path, c("feature_type", "Variable")] |>
      dplyr::distinct()
    annotated <- .orb_feature_annotations(features, dirname(path))
    if (!is.null(annotated)) dplyr::mutate(annotated, metadata_path = path)
  }))
  if (!nrow(annotations)) return(rows)
  dplyr::left_join(rows, annotations, by = c("metadata_path", "feature_type", "Variable"))
}
