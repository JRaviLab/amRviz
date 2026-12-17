# Load evidence for a single run.
.load_crap_evidence <- function(run_dirs) {
  if (length(run_dirs) != 1L) return(NULL)
  run <- run_dirs[[1L]]
  manifest <- .amrml_manifest(run)
  rescoring <- manifest$artifacts$feature_rescoring
  bundled <- !is.null(rescoring$live)
  if (bundled) {
    if (!identical(rescoring$live$status, "ready") ||
        !identical(rescoring$live$schema_version, 1L)) return(NULL)
    dir <- .amrml_rescoring_dir(run)
    if (is.na(dir)) return(NULL)
    models_path <- file.path(dir, .RESCORING_MODELS)
    profile_path <- file.path(dir, "parameters.json")
  } else {
    # Local previews predating bundle exports used a generation marker.
    root <- file.path(run, "results", "crap-live")
    marker <- file.path(root, "current.json")
    if (!file.exists(marker)) return(NULL)
    current <- tryCatch(jsonlite::read_json(marker), error = function(e) NULL)
    if (!isTRUE(current$schema == 1L) || !rlang::is_string(current$directory) ||
        !grepl("^evidence-[[:alnum:]]+$", current$directory)) return(NULL)
    dir <- file.path(root, current$directory)
    models_path <- file.path(dir, "models.parquet")
    profile_path <- file.path(dir, "profile.json")
  }

  links_path <- file.path(dir, "feature-dyad.parquet")
  seeds_path <- file.path(dir, "feature-seeds.parquet")
  sources <- c(seeds_path, models_path, profile_path)
  if (!all(file.exists(c(sources, links_path)))) return(NULL)
  checksums <- unname(suppressWarnings(tools::md5sum(sources)))
  profile <- tryCatch(jsonlite::read_json(profile_path), error = function(e) NULL)
  if (is.null(profile)) return(NULL)
  columns <- c("species", "drug_label", "drug_or_class", "feature_type",
               "feature_subtype", "seed", "nonshuffled_MCC", "MCC_diff")
  models <- .read_parquet_safe(models_path, verbose = FALSE)
  if (!all(columns %in% names(models))) return(NULL)
  if (bundled) {
    if (!"is_qualified" %in% names(models)) return(NULL)
    models <- models[models$is_qualified %in% TRUE, columns]
    profile <- profile$parameters
  }
  if (!is.list(profile) || !is.numeric(profile$MCC_threshold) ||
      length(profile$MCC_threshold) != 1L) return(NULL)
  record <- .amrml_run_record(run)
  summary_path <- file.path(dir, "feature-summary.parquet")
  summary <- if (!bundled && file.exists(summary_path)) {
    rows <- .read_parquet_safe(summary_path, verbose = FALSE)
    if (nrow(rows)) rows
  }
  seeds <- .read_parquet_safe(seeds_path, verbose = FALSE)
  links <- .read_parquet_safe(links_path, verbose = FALSE)
  seed_columns <- c(head(columns, -2L), "variable", "feature", "sign", "contribution",
                    "rank_score", "cum_contrib", "in_core", "n_fitted_seeds")
  if (!nrow(seeds) || !all(seed_columns %in% names(seeds)) ||
      !all(c("feature", "dyad") %in% names(links))) return(NULL)
  if (!is.null(summary)) summary$species <- rep(record$species, nrow(summary))
  models$species <- rep(record$species, nrow(models))
  seeds$species <- rep(record$species, nrow(seeds))
  list(summary = summary, links = links, models = models,
       profile = profile, metadata_path = record$metadata_path, seeds = seeds,
       cache_checksums = checksums)
}

.crap_coverage_options <- function(evidence) {
  totals <- sort(unique(evidence$seeds$n_fitted_seeds))
  fractions <- dplyr::bind_rows(lapply(totals, function(total) {
    data.frame(value = paste(seq_len(total), total, sep = "/"), fraction = seq_len(total) / total)
  }))
  fractions <- dplyr::arrange(dplyr::distinct(fractions, fraction, .keep_all = TRUE), fraction)
  # Keep the saved profile's exact equality rule as its own choice when its
  # threshold is below full coverage. Other choices are always lower bounds.
  saved <- evidence$profile$seed_ratio_threshold
  labels <- paste0(fractions$value, " seeds")
  if (isTRUE(saved == 1)) {
    labels[fractions$fraction == 1] <- paste0(labels[fractions$fraction == 1], " (saved)")
    default <- fractions$value[fractions$fraction == 1]
  } else {
    label <- if (is.null(saved)) "Saved profile (any coverage)" else
      paste0("Saved profile (exactly ", format(100 * saved, digits = 3), "%)")
    labels <- c(label, labels)
    default <- "saved"
  }
  values <- if (identical(default, "saved")) c("saved", fractions$value) else fractions$value
  list(choices = stats::setNames(values, labels), default = default,
       fractions = stats::setNames(fractions$fraction, fractions$value))
}

.crap_seed_state <- function(evidence, bug, delta_mcc) {
  models <- rescoredModels(evidence$models, bug,
    list(mcc = evidence$profile$MCC_threshold, delta_mcc = delta_mcc))
  if (!is.null(evidence$summary) && delta_mcc == 0 && isTRUE(evidence$profile$filter_model) &&
      isTRUE(evidence$profile$compare_to_shuffled)) {
    return(list(models = models, summary = evidence$summary))
  }

  key <- .crap_cache_key(evidence, bug, delta_mcc)
  cache <- if (!is.null(key)) tryCatch(
    suppressWarnings(BiocFileCache::BiocFileCache(ask = FALSE)),
    error = function(e) NULL
  )
  if (!is.null(cache)) {
    summary <- tryCatch({
      paths <- .crap_cache_paths(cache, key)
      paths <- paths[file.exists(paths)]
      if (length(paths)) arrow::read_parquet(paths[[1L]])
    }, error = function(e) NULL)
    if (!is.null(summary)) return(list(models = models, summary = summary))
  }
  summary <- .crap_compute_summary(evidence$seeds, models)
  if (!is.null(cache)) .crap_write_cache(cache, key, summary)
  list(models = models, summary = summary)
}

.crap_cache_key <- function(evidence, bug, delta_mcc) {
  # Cache the initial Network view and the zero-MCC summary.
  if (!delta_mcc %in% c(0, .NETWORK_CRAP_DEFAULTS$delta_mcc) ||
      !nrow(evidence$seeds)) return(NULL)
  species <- evidence$seeds$species[[1L]]
  if (!isTRUE(normalize_species(species) == normalize_species(bug)) ||
      !isTRUE(grepl("^[A-Za-z0-9_-]+$", species))) return(NULL)
  checksums <- evidence$cache_checksums
  if (!length(checksums) || anyNA(checksums)) return(NULL)
  # Bump the version when summary calculation changes.
  paste(c("amRviz_crap_v1", species, delta_mcc, checksums), collapse = "-")
}

.crap_cache_paths <- function(cache, key) {
  hits <- BiocFileCache::bfcquery(cache, key, field = "rname", exact = TRUE)
  if (nrow(hits)) BiocFileCache::bfcpath(cache, hits$rid) else character()
}

.crap_write_cache <- function(cache, key, summary) {
  tryCatch({
    paths <- .crap_cache_paths(cache, key)
    path <- if (length(paths)) paths[[1L]] else
      BiocFileCache::bfcnew(cache, key, ext = ".parquet")[[1L]]
    temporary <- tempfile(".crap-", tmpdir = dirname(path))
    on.exit(unlink(temporary), add = TRUE)
    arrow::write_parquet(summary, temporary, compression = "zstd")
    invisible(suppressWarnings(file.rename(temporary, path)))
  }, error = function(e) invisible(FALSE))
}

.crap_compute_summary <- function(seeds, models) {
  # Keep the original fitted-seed denominator after applying the MCC filter.
  con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE))
  on.exit(DBI::dbDisconnect(con))
  duckdb::duckdb_register(con, "scored", seeds)
  duckdb::duckdb_register(con, "passing", models)
  summary <- DBI::dbGetQuery(con, "
    SELECT species, drug_label, drug_or_class, feature_type, feature_subtype,
           variable, feature,
           count(*)::DOUBLE / max(n_fitted_seeds) AS seed_ratio,
           median(rank_score) AS median_rank_score,
           stddev_samp(rank_score) AS rank_score_sd,
           stddev_samp(rank_score) / nullif(avg(rank_score), 0) AS rank_score_cv,
           median(contribution) AS median_contribution,
           median(cum_contrib) AS median_cum_contrib,
           median(cum_contrib - contribution) AS median_prior_cum_contrib,
           bool_and(in_core) AS in_core,
           count(DISTINCT sign) + max(CASE WHEN sign IS NULL THEN 1 ELSE 0 END) = 1 AS sign_consistent,
           CASE WHEN sign_consistent THEN min(sign) ELSE 'MIXED' END AS sign
    FROM scored
    SEMI JOIN passing USING (species, drug_label, drug_or_class, feature_type, feature_subtype, seed)
    GROUP BY ALL
    ORDER BY species, drug_label, drug_or_class, feature_type, feature_subtype, variable
  ")
  tibble::as_tibble(summary)
}

.crap_network_scores <- function(evidence, bug, cutoff, delta_mcc, both_subtypes,
                                 min_seed_coverage = NULL, cumulative = NULL,
                                 seed_state = .crap_seed_state(evidence, bug, delta_mcc)) {
  keys <- c("species", "drug_label", "drug_or_class")
  representation <- c(keys, "feature_type", "feature_subtype")
  profile <- evidence$profile
  cumulative <- cumulative %||% profile$cumulative_contribution_threshold
  models <- seed_state$models
  features <- seed_state$summary |>
    dplyr::semi_join(models, by = representation) |>
    dplyr::group_by(dplyr::across(dplyr::all_of(keys))) |>
    dplyr::mutate(cutoff = stats::quantile(.data$median_rank_score, cutoff, na.rm = TRUE)) |>
    dplyr::ungroup() |>
    dplyr::filter(
      if (!is.null(min_seed_coverage)) .data$seed_ratio >= min_seed_coverage else
        if (!is.null(profile$seed_ratio_threshold)) .data$seed_ratio == profile$seed_ratio_threshold else TRUE,
      # A one-seed feature has no sample CV. Explicit partial coverage
      # allows it without treating its variation as zero.
      .data$seed_ratio == 1 | .data$rank_score_cv <= profile$cv_threshold |
        (!is.null(min_seed_coverage) & is.na(.data$rank_score_sd)),
      .data$in_core, .data$sign_consistent,
      cumulative == Inf | .data$median_prior_cum_contrib < cumulative,
      .data$median_rank_score >= .data$cutoff,
      !profile$compare_median_to_sd_rank_score | .data$median_rank_score > .data$rank_score_sd
    )
  if (isTRUE(both_subtypes) || isTRUE(profile$found_in_both_subtypes)) {
    features <- features |>
      dplyr::group_by(dplyr::across(dplyr::all_of(c(keys, "feature_type", "variable")))) |>
      dplyr::filter(all(c("binary", "counts") %in% .data$feature_subtype)) |>
      dplyr::ungroup()
  }

  # Recompute the same scores as amRml's discovery from links to the new
  # feature set. Display limits are handled later by networkTablesRescored().
  dyads <- .crap_dyad_scores(features, evidence$links, keys)
  features$feature_type <- unname(.AMRML_FEATURE_TYPES[features$feature_type])
  features$metadata_path <- rep(evidence$metadata_path, nrow(features))
  models$feature_type <- unname(.AMRML_FEATURE_TYPES[models$feature_type])
  list(features = features, dyads = dyads, models = models)
}

# Score each drug's dyads from the features that reach them: how many
# features reach the dyad, which ones, and their median scores.
# Low seed coverage can give 100k+ dyads, so this works on all dyads at
# once instead of one dyad at a time.
.crap_dyad_scores <- function(features, links, keys) {
  joined <- dplyr::inner_join(
    features[c(keys, "feature", "median_rank_score", "median_contribution")],
    links[c("feature", "dyad")],
    by = "feature", relationship = "many-to-many"
  )
  grouped <- dplyr::group_by(joined, dplyr::across(dplyr::all_of(c(keys, "dyad"))))
  dyads <- dplyr::group_keys(grouped)
  group <- dplyr::group_indices(grouped)
  n_groups <- nrow(dyads)
  dyads$frequency <- tabulate(group, n_groups)

  # Each dyad's features, sorted as sort() would sort them.
  ranked <- match(joined$feature, sort(unique(joined$feature)))
  listed <- !duplicated(data.frame(group, ranked))
  order_listed <- order(group[listed], ranked[listed])
  features_by_dyad <- split(
    joined$feature[listed][order_listed],
    factor(group[listed][order_listed], levels = seq_len(n_groups))
  )
  dyads$variables_csv <- vapply(features_by_dyad, paste, character(1),
                                collapse = ",", USE.NAMES = FALSE)

  dyads$dyad_median_rank_score <- .median_by_group(joined$median_rank_score, group, n_groups)
  dyads$dyad_median_contribution <- .median_by_group(joined$median_contribution, group, n_groups)
  dyads
}

# Median of `x` within each group, matching stats::median() (NA if any value
# in the group is NA).
.median_by_group <- function(x, group, n_groups) {
  size <- tabulate(group, n_groups)
  sorted <- x[order(group, x)]
  start <- cumsum(size) - size + 1L
  median <- (sorted[start + (size - 1L) %/% 2L] + sorted[start + size %/% 2L]) / 2
  has_na <- tabulate(group[is.na(x)], n_groups) > 0L
  median[has_na] <- NA_real_
  median
}
