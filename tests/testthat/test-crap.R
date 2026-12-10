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

  core <- list(
    available_species = function() "Sso",
    topFeatures = function() tibble::tibble(),
    rescoring = function() NULL,
    crap_evidence = function() evidence
  )
  shiny::testServer(networkServer, args = list(core = core), {
    session$setInputs(network_bug_id = "Sso", network_rescored = "yes")
    expect_true(use_live_crap())
    expect_identical(available_feature_types(), "genes")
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
