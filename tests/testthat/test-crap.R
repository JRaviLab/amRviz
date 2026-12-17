test_that("the live CRAP reader handles an amRml bundle and an unavailable profile", {
  orb <- dirname(make_orb(withr::local_tempdir()))
  run <- make_amrml_run(file.path(orb, "amRml", "exported"), list(
    artifacts = list(feature_rescoring = list(
      status = "ready", directory = "results/rescoring",
      live = list(status = "ready", schema_version = 1L)
    ))
  ))
  dir <- file.path(run, "results", "rescoring")
  dir.create(dir)
  keys <- tibble::tibble(
    species = "Hin", drug_label = "drug", drug_or_class = "AMP",
    feature_type = "DefenseCas", feature_subtype = "binary", seed = 1L
  )
  arrow::write_parquet(dplyr::mutate(keys,
    variable = "f", feature = "defense:f", sign = "POS", contribution = 1,
    rank_score = 1, cum_contrib = 1, in_core = TRUE, n_fitted_seeds = 1L
  ), file.path(dir, "feature-seeds.parquet"))
  arrow::write_parquet(tibble::tibble(feature = "defense:f", dyad = "protein|f"),
                       file.path(dir, "feature-dyad.parquet"))
  arrow::write_parquet(dplyr::mutate(keys,
    nonshuffled_MCC = 0.3, MCC_diff = 0, is_qualified = FALSE
  ), file.path(dir, "optimal_models.parquet"))
  for (name in c("qualified_features.parquet", "qualified_dyads.parquet")) {
    arrow::write_parquet(keys[0, ], file.path(dir, name))
  }
  profile <- file.path(dir, "parameters.json")
  jsonlite::write_json(list(parameters = list(MCC_threshold = 0.5)), profile, auto_unbox = TRUE)

  evidence <- .load_crap_evidence(run)
  expect_identical(evidence$seeds$feature_type, "DefenseCas")
  expect_equal(nrow(.crap_seed_state(evidence, "Hin", 0.1)$summary), 0L)
  writeLines("{", profile)
  expect_null(.load_crap_evidence(run))
})

test_that("CRAP reaggregates passing seed rows and preserves the fitted denominator", {
  seeds <- tibble::tibble(
    species = "Sso", drug_label = "drug", drug_or_class = "AMP",
    feature_type = "gene", feature_subtype = "binary", seed = 1:3,
    variable = "f", feature = "gene:f", sign = c("NEG", "POS", "POS"),
    contribution = c(0.1, 0.4, 0.6), rank_score = c(0.2, 0.8, 1),
    cum_contrib = c(0.4, 0.5, 0.6), in_core = c(FALSE, TRUE, TRUE),
    n_fitted_seeds = 3L
  )
  keys <- c("species", "drug_label", "drug_or_class", "feature_type", "feature_subtype", "seed")
  models <- dplyr::mutate(seeds[keys], nonshuffled_MCC = 0.7, MCC_diff = c(0.1, 0.5, 0.6))
  evidence <- list(
    seeds = seeds, models = models, metadata_path = NA_character_,
    links = tibble::tibble(feature = "gene:f", dyad = "protein|f"),
    profile = list(MCC_threshold = 0.5, seed_ratio_threshold = 1, cv_threshold = 1,
                   cumulative_contribution_threshold = 0.75,
                   compare_median_to_sd_rank_score = FALSE)
  )
  options <- .crap_coverage_options(evidence)
  expect_identical(unname(options$choices), c("1/3", "2/3", "3/3"))
  expect_identical(options$default, "3/3")
  state <- .crap_seed_state(evidence, "Sso", 0.4)
  expect_identical(state$models$seed, c(2L, 3L))
  expect_equal(state$summary$seed_ratio, 2/3)
  expect_equal(state$summary$median_rank_score, 0.9)
  expect_equal(state$summary$median_contribution, 0.5)
  expect_true(state$summary$in_core)
  expect_equal(state$summary$sign, "POS")
  full <- .crap_network_scores(evidence, "Sso", 0.95, 0.4, FALSE, seed_state = state)
  partial <- .crap_network_scores(evidence, "Sso", 0.95, 0.4, FALSE,
                                  min_seed_coverage = 2/3, seed_state = state)
  expect_equal(nrow(full$dyads), 0)
  expect_equal(partial$dyads$dyad_median_rank_score, 0.9)
  expect_equal(partial$dyads$dyad_median_contribution, 0.5)
  at_cutoff <- function(cumulative) {
    .crap_network_scores(evidence, "Sso", 0.95, 0.4, FALSE,
      min_seed_coverage = 2/3, cumulative = cumulative, seed_state = state)
  }
  expect_equal(nrow(at_cutoff(0)$features), 0L)
  expect_identical(at_cutoff(Inf), partial)

  core <- list(
    available_species = function() "Sso",
    topFeatures = function() tibble::tibble(),
    rescoring = function() NULL,
    crap_evidence = function() evidence
  )
  shiny::testServer(networkServer, args = list(core = core), {
    session$setInputs(network_bug_id = "Sso", network_rescored = "yes",
      network_view = "dyads", network_feature_types = "genes", network_resc_delta = 0.4,
      network_crap_seed_coverage = "2/3")
    expect_true(use_live_crap())
    expect_identical(available_feature_types(), "genes")
    expect_equal(output$network_dyad_link_count, "Showing 1 of 1 eligible drug-to-dyad links")
    session$setInputs(network_crap_cumulative = 0)
    expect_equal(output$network_dyad_link_count, "Showing 0 of 0 eligible drug-to-dyad links")
    session$setInputs(network_view = "features", network_crap_cumulative_enabled = FALSE)
    expect_equal(output$network_feature_link_count, "Showing 1 of 1 eligible drug-to-feature links")
  })

  previous_cache <- BiocFileCache::getBFCOption("CACHE")
  withr::defer(BiocFileCache::setBFCOption("CACHE", previous_cache))
  BiocFileCache::setBFCOption("CACHE", withr::local_tempdir())
  cache <- BiocFileCache::BiocFileCache(ask = FALSE)
  evidence$models$MCC_diff[[3L]] <- 0.9
  evidence$cache_checksums <- "first"
  initial <- .crap_seed_state(evidence, "Sso", 0.75)
  expect_equal(nrow(initial$summary), 1L)
  key <- .crap_cache_key(evidence, "Sso", 0.75)
  hit <- BiocFileCache::bfcquery(cache, key, field = "rname", exact = TRUE)
  expect_length(hit$rpath, 1L)
  expect_true(file.exists(BiocFileCache::bfcpath(cache, hit$rid)))

  compute <- .crap_compute_summary
  local_mocked_bindings(.crap_compute_summary = function(...) stop("Cache miss"))
  expect_equal(.crap_seed_state(evidence, "Sso", 0.75), initial)
  evidence$cache_checksums <- "changed"
  expect_error(.crap_seed_state(evidence, "Sso", 0.75), "Cache miss")
  local_mocked_bindings(.crap_compute_summary = compute)
  blocked <- withr::local_tempfile()
  file.create(blocked)
  BiocFileCache::setBFCOption("CACHE", blocked)
  expect_equal(.crap_seed_state(evidence, "Sso", 0.75), initial)
})

test_that("dyad scores match a one-dyad-at-a-time summary", {
  keys <- c("species", "drug_label", "drug_or_class")
  features <- tibble::tibble(
    species = "Hin", drug_label = "drug",
    drug_or_class = c("AMP", "AMP", "AMP", "TET", "TET"),
    feature = c("gene:b", "gene:A", "cog:c", "gene:b", "gene:a"),
    median_rank_score = c(0.9, 0.4, NA, 0.7, 0.2),
    median_contribution = c(0.3, 0.1, 0.2, 0.5, 0.4)
  )
  links <- tibble::tibble(
    feature = c("gene:b", "gene:A", "cog:c", "gene:b", "gene:a", "gene:a"),
    dyad = c("p1|g1", "p1|g1", "p2|g2", "p2|g2", "p1|g1", "p3|g3")
  )
  expected <- features |>
    dplyr::inner_join(links, by = "feature", relationship = "many-to-many") |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c(keys, "dyad")))) |>
    dplyr::summarise(
      frequency = dplyr::n(),
      variables_csv = paste(sort(unique(.data$feature)), collapse = ","),
      dyad_median_rank_score = stats::median(.data$median_rank_score),
      dyad_median_contribution = stats::median(.data$median_contribution),
      .groups = "drop"
    )
  expect_equal(.crap_dyad_scores(features, links, keys), expected,
               ignore_attr = TRUE)
})
