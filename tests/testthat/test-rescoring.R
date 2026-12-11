## Tests for amRml's feature rescoring: reading it from a run (R/utils_rescoring.R)
## and drawing it in the network.

# Rescored features of two drugs. AMP has four features in its core group; DDE
# is found in both encodings. TET has one. "mdr" rows are left out.
rescoring_features <- function() {
  row <- function(drug, type, variable, subtype, score, contr, prior, cum,
                  sign = "NEG", label = "drug") {
    tibble::tibble(
      species = "Hin", drug_label = label, drug_or_class = drug,
      feature_type = type, feature_subtype = subtype, variable = variable,
      seed_ratio = 1, median_rank_score = score, median_contribution = contr,
      median_prior_cum_contrib = prior, median_cum_contrib = cum, sign = sign
    )
  }
  dplyr::bind_rows(
    row("AMP", "Pfam", "DDE", "binary", 1.00, 0.40, 0.00, 0.40),
    row("AMP", "Pfam", "DDE", "counts", 0.95, 0.30, 0.00, 0.30, "POS"),
    row("AMP", "gene", "g1", "binary", 0.90, 0.20, 0.40, 0.60),
    row("AMP", "gene", "g2", "binary", 0.80, 0.10, 0.60, 0.70),
    row("AMP", "gene", "g3", "counts", 0.70, 0.05, 0.70, 0.75),
    row("TET", "AMRFinder", "tetA", "binary", 1.00, 0.70, 0.00, 0.70, "POS", "drug_class"),
    row("MDR", "gene", "gx", "binary", 1.00, 1.00, 0.00, 1.00, "NEG", "mdr")
  )
}

# The model fits those features were scored from: the encodings of each group,
# with MCC and the shuffled-label MCC.
rescoring_models <- function() {
  fit <- function(drug, type, subtype, mcc, shuffled, label = "drug") {
    tibble::tibble(
      species = "Hin", drug_label = label, drug_or_class = drug,
      feature_type = type, feature_subtype = subtype, seed = 1, model = "LR",
      nonshuffled_MCC = mcc, shuffled_MCC = shuffled, MCC_diff = mcc - shuffled
    )
  }
  dplyr::bind_rows(
    fit("AMP", "Pfam", "binary", 0.90, 0.10),
    fit("AMP", "Pfam", "counts", 0.70, 0.10),
    fit("AMP", "gene", "binary", 0.80, 0.30),
    fit("AMP", "gene", "counts", 0.55, 0.05),
    fit("TET", "AMRFinder", "binary", 0.90, 0.00, "drug_class"),
    fit("MDR", "gene", "binary", 0.90, 0.00, "mdr")
  )
}

# Dyads reached by those features, as "protein|gene" with prefixed features.
rescoring_dyads <- function() {
  tibble::tibble(
    species = "Hin", drug_label = c("drug", "drug", "drug_class"),
    drug_or_class = c("AMP", "AMP", "TET"),
    dyad = c("fig|1.peg.1|g1", "fig|9.peg.9|g9...g8", "fig|2.peg.2|g4"),
    variables_csv = c("pfam:DDE,gene:g1,protein:fig|1.peg.1", "gene:g2", "amr:tetA"),
    dyad_median_rank_score = c(0.99, 0.80, 0.95),
    dyad_median_contribution = c(0.30, 0.10, 0.70),
    frequency = c(3, 1, 1)
  )
}

# A run with rescoring inside an ORB; returns the ORB's results root.
make_rescored_run <- function(root, ready = TRUE) {
  mp <- make_orb(root, folder = "Hin", user_bacs = "Haemophilus influenzae")
  run <- make_amrml_run(
    file.path(dirname(mp), "amRml", "run"),
    manifest = list(artifacts = list(feature_rescoring = list(
      status = if (ready) "ready" else "running",
      directory = "results/rescoring", path_mode = "relative_to_manifest"
    )))
  )
  dir.create(file.path(run, "results", "rescoring"))
  arrow::write_parquet(
    dplyr::mutate(rescoring_features(), is_all_seeds = TRUE),
    file.path(run, "results", "rescoring", "qualified_features.parquet")
  )
  arrow::write_parquet(
    rescoring_dyads(), file.path(run, "results", "rescoring", "qualified_dyads.parquet")
  )
  arrow::write_parquet(
    dplyr::mutate(rescoring_models(), is_qualified = TRUE),
    file.path(run, "results", "rescoring", "optimal_models.parquet")
  )
  list(root = root, run = run, orb = dirname(mp))
}

load_rescoring_features <- function() {
  .load_rescoring_source(make_rescored_run(withr::local_tempdir(), TRUE)$run,
    verbose = FALSE
  )
}

# ── reading ─────────────────────────────────────────────────────────────────

test_that("a run's rescoring is found through its manifest", {
  made <- make_rescored_run(withr::local_tempdir())
  expect_equal(
    .amrml_rescoring_dir(made$run),
    file.path(made$run, "results/rescoring")
  )
  # A run without the artifact, or one not marked ready, has none.
  expect_true(is.na(.amrml_rescoring_dir(make_rescored_run(withr::local_tempdir(), FALSE)$run)))
  bare <- make_amrml_run(file.path(withr::local_tempdir(), "amRml", "run"))
  expect_true(is.na(.amrml_rescoring_dir(bare)))
  expect_null(.load_rescoring_source(bare))
})

test_that("loadRescoring reads drugs and classes under the tabs' names", {
  made <- make_rescored_run(withr::local_tempdir())
  resc <- loadRescoring(made$root, made$run, verbose = FALSE)
  expect_named(resc, c("features", "dyads", "models"))
  # MDR fits are left out of the models too.
  expect_equal(nrow(resc$models), 5)
  expect_setequal(resc$models$feature_type, c("domains", "genes", "args"))
  # MDR targets are left out; feature types are named as the tabs name them.
  expect_equal(nrow(resc$features), 6)
  expect_setequal(resc$features$feature_type, c("domains", "genes", "args"))
  # The species and metadata come from the run's ORB, not the table.
  expect_equal(unique(resc$features$species), "Hin")
  expect_true(all(file.exists(resc$features$metadata_path)))
  expect_equal(nrow(resc$dyads), 3)
  # A selected run with no rescoring gives NULL, and nothing selected too.
  bare <- make_amrml_run(file.path(withr::local_tempdir(), "amRml", "run"))
  expect_null(loadRescoring(made$root, bare, verbose = FALSE))
  expect_null(loadRescoring(made$root, NULL, verbose = FALSE))
})

test_that("v1 flags preserve the all-seed feature and qualified-fit subsets", {
  made <- make_rescored_run(withr::local_tempdir())
  dir <- file.path(made$run, "results", "rescoring")
  features <- dplyr::mutate(rescoring_features(), is_all_seeds = TRUE)
  extra <- features[rep(1L, 2L), ]
  extra$variable <- c("not_all_seeds", "unknown_seed_flag")
  extra$is_all_seeds <- c(FALSE, NA)
  arrow::write_parquet(dplyr::bind_rows(features, extra),
                       file.path(dir, "qualified_features.parquet"))
  models <- dplyr::mutate(rescoring_models(), is_qualified = TRUE)
  extra <- models[rep(1L, 2L), ]
  extra$seed <- c(2L, 3L)
  extra$is_qualified <- c(FALSE, NA)
  arrow::write_parquet(dplyr::bind_rows(models, extra),
                       file.path(dir, "optimal_models.parquet"))
  resc <- loadRescoring(made$root, made$run, verbose = FALSE)
  expect_equal(nrow(resc$features), 6L)
  expect_false(any(resc$features$variable %in% c("not_all_seeds", "unknown_seed_flag")))
  expect_equal(nrow(resc$models), 5L)
  expect_true(all(resc$models$seed == 1L))
  expect_equal(nrow(resc$dyads), 3L)
})

# ── thresholds ──────────────────────────────────────────────────────────────

amp <- function(x) x[x$drug_or_class == "AMP", ]

test_that("rescoredFeatures keeps a drug's features at its rank-score quantile", {
  resc <- load_rescoring_features()
  at <- function(...) {
    amp(rescoredFeatures(resc$features, "Hin", utils::modifyList(rescoringDefaults(), list(...))))
  }
  # The quantile is over every row of the drug, so 0 keeps all, and the
  # encodings of one feature collapse to one row.
  expect_setequal(at(quantile = 0)$Variable, c("DDE", "g1", "g2", "g3"))
  expect_equal(nrow(at(quantile = 0)), 4)
  expect_setequal(at(quantile = 0.75)$Variable, "DDE")
  # The best encoding gives the feature's scores and sign.
  best <- at(quantile = 0)
  expect_equal(best$rank_score[best$Variable == "DDE"], 1)
  expect_equal(best$sign[best$Variable == "DDE"], "NEG")
})

test_that("rescoredFeatures applies the core, cumulative and subtype thresholds", {
  resc <- load_rescoring_features()
  at <- function(...) {
    amp(rescoredFeatures(
      resc$features, "Hin",
      utils::modifyList(rescoringDefaults(), c(list(quantile = 0), list(...)))
    ))
  }
  # In the core while the share before it is below the threshold.
  expect_setequal(at(core = 0.5)$Variable, c("DDE", "g1"))
  expect_setequal(at(core = 0.3)$Variable, "DDE")
  # And its own cumulative share stays at or below the limit.
  expect_setequal(at(cumulative = 0.6)$Variable, c("DDE", "g1"))
  # Only DDE is found in both encodings.
  expect_setequal(at(both_subtypes = TRUE)$Variable, "DDE")
  expect_equal(nrow(rescoredFeatures(NULL, "Hin")), 0)
  expect_equal(nrow(rescoredFeatures(resc$features, "Sfl")), 0)
})

test_that("rescoringAll keeps everything in the rescoring", {
  resc <- load_rescoring_features()
  all <- rescoringAll()
  expect_named(all, names(rescoringDefaults()))
  # Every non-MDR feature row of AMP and TET survives; the defaults keep fewer.
  models <- rescoredModels(resc$models, "Hin", all)
  expect_equal(nrow(models), 5)
  kept <- rescoredFeatures(resc$features, "Hin", all, models)
  expect_setequal(kept$Variable, c("DDE", "g1", "g2", "g3", "tetA"))
  expect_lt(nrow(rescoredFeatures(resc$features, "Hin", rescoringDefaults())), nrow(kept))
  # One slider moves one category: the margin over shuffled drops the genes.
  strict <- utils::modifyList(all, list(delta_mcc = 0.6))
  expect_setequal(
    rescoredFeatures(resc$features, "Hin", strict, rescoredModels(resc$models, "Hin", strict))$Variable,
    c("DDE", "tetA")
  )
})

test_that("rescoredModels keeps the fits that pass the performance thresholds", {
  resc <- load_rescoring_features()
  at <- function(...) {
    rescoredModels(resc$models, "Hin", utils::modifyList(rescoringDefaults(), list(...)))
  }
  expect_equal(nrow(at()), 5)
  expect_equal(nrow(at(mcc = 0.85)), 2)
  # MCC above the shuffled fit: 0.8, 0.6, 0.5, 0.5, 0.9.
  expect_equal(nrow(at(delta_mcc = 0.55)), 3)
  expect_equal(nrow(rescoredModels(NULL, "Hin")), 0)
  expect_equal(nrow(rescoredModels(resc$models, "Sfl")), 0)
  scores <- rescoredDrugScores(at())
  amp <- scores[scores$drug_or_class == "AMP", ]
  expect_equal(c(amp$mcc, amp$delta_mcc, amp$n_fits), c(0.75, 0.55, 4))
  expect_equal(nrow(rescoredDrugScores(at(mcc = 1))), 0)
})

test_that("rescoredFeatures drops features whose fits no longer pass", {
  resc <- load_rescoring_features()
  th <- utils::modifyList(rescoringDefaults(), list(quantile = 0))
  at <- function(...) {
    th <- utils::modifyList(th, list(...))
    amp(rescoredFeatures(
      resc$features, "Hin", th, models = rescoredModels(resc$models, "Hin", th)
    ))
  }
  expect_setequal(at()$Variable, c("DDE", "g1", "g2", "g3"))
  # Only the Pfam binary fit reaches 0.85, so only its feature is left.
  expect_setequal(at(mcc = 0.85)$Variable, "DDE")
  # The genes' fits are only 0.5 above their shuffled fits, the Pfam ones 0.8
  # and 0.6.
  expect_setequal(at(delta_mcc = 0.6)$Variable, "DDE")
  expect_equal(nrow(at(mcc = 1)), 0)
})

test_that("rescoredDyads keeps the dyads that reach the features shown", {
  resc <- load_rescoring_features()
  shown <- rescoredFeatures(
    resc$features, "Hin", utils::modifyList(rescoringDefaults(), list(quantile = 0))
  )
  reached <- rescoredDyads(resc$dyads, shown)
  # The first dyad is reached by two shown features; "protein:fig|1.peg.1"
  # isn't a rescored feature of AMP, so it makes no link.
  expect_equal(sort(reached$Variable[reached$dyad == "fig|1.peg.1|g1"]), c("DDE", "g1"))
  expect_equal(reached$Variable[reached$dyad == "fig|2.peg.2|g4"], "tetA")
  expect_equal(reached$feature_type[reached$Variable == "tetA"], "args")
  # A dyad below the rank-score threshold is left out.
  strict <- rescoredDyads(
    resc$dyads, shown, utils::modifyList(rescoringDefaults(), list(dyad_rank_score = 0.9))
  )
  expect_false("fig|9.peg.9|g9...g8" %in% strict$dyad)
  expect_true("fig|9.peg.9|g9...g8" %in% reached$dyad)
  expect_equal(nrow(rescoredDyads(resc$dyads, shown[0, ])), 0)
})

# ── the network ─────────────────────────────────────────────────────────────

test_that("networkTablesRescored draws the top features of each type per drug", {
  resc <- load_rescoring_features()
  everything <- utils::modifyList(rescoringDefaults(), list(quantile = 0))
  net <- networkTablesRescored(resc, "Hin", top_n = 1, thresholds = everything)
  expect_named(net$nodes, c("id", "label", "group", "key", "info"))
  expect_true(all(c(net$links$from, net$links$to) %in% net$nodes$id))
  # One Pfam and one gene for AMP, by rank score; and TET's one ARG.
  expect_setequal(net$nodes$id[net$nodes$group != "drug"], c("domains:DDE", "genes:g1", "args:tetA"))
  unlimited <- networkTablesRescored(resc, "Hin", top_n = NULL, thresholds = everything)
  expect_true(all(c("genes:g2", "genes:g3") %in% unlimited$nodes$id))
  expect_setequal(net$nodes$id[net$nodes$group == "drug"], c("drug:AMP", "drug_class:TET"))
  # Links carry the sign of the feature's best encoding.
  expect_equal(net$links$sign[net$links$to == "args:tetA"], "POS")
  expect_equal(net$links$sign[net$links$to == "domains:DDE"], "NEG")
  expect_null(networkTablesRescored(resc, "Sfl"))
  expect_null(networkTablesRescored(NULL, "Hin"))
})

test_that("networkTablesRescored adds the rescored dyads", {
  resc <- load_rescoring_features()
  everything <- utils::modifyList(rescoringDefaults(), list(quantile = 0))
  net <- networkTablesRescored(
    resc, "Hin",
    top_n = 10, include_dyads = TRUE, thresholds = everything
  )
  dyads <- net$nodes[net$nodes$group == "dyad", ]
  # Dyads that aren't in the ORB are named as rescored, with a fused gene
  # spelled as the ORB spells it.
  expect_setequal(dyads$key, c("fig|1.peg.1|g1", "fig|9.peg.9|g9~~~g8", "fig|2.peg.2|g4"))
  expect_true(all(c(net$links$from, net$links$to) %in% net$nodes$id))
  into <- net$links[net$links$to == "dyad:fig|1.peg.1|g1", ]
  expect_setequal(into$from, c("domains:DDE", "genes:g1"))
  # The hover box gives the protein and gene read from the dyad's name.
  info <- dyads$info[dyads$key == "fig|1.peg.1|g1"]
  expect_match(info, "<b>Protein ID:</b> fig|1.peg.1", fixed = TRUE)
  expect_match(info, "<b>Gene ID:</b> g1")
  expect_false("dyad" %in% networkTablesRescored(resc, "Hin", 10, FALSE, everything)$nodes$group)
})

test_that("the hover text of a rescored network gives the scores", {
  resc <- load_rescoring_features()
  everything <- utils::modifyList(rescoringDefaults(), list(quantile = 0))
  net <- networkTablesRescored(resc, "Hin", 10, TRUE, everything)
  info <- stats::setNames(net$nodes$info, net$nodes$id)
  # A drug: the median MCC and margin over shuffled of its passing fits.
  expect_match(info[["drug:AMP"]], "<b>MCC (median of passing fits):</b> 0.75", fixed = TRUE)
  expect_match(info[["drug:AMP"]], "<b>MCC above shuffled (median):</b> 0.55", fixed = TRUE)
  expect_match(info[["drug:AMP"]], "<b>Passing fits:</b> 4", fixed = TRUE)
  expect_match(info[["drug_class:TET"]], "<b>Passing fits:</b> 1", fixed = TRUE)
  # A feature: its scores for each drug it is shown for.
  expect_match(info[["domains:DDE"]], "<b>Scores by drug:</b><br>AMP: rank score 1.00, share 0.400, seed ratio 1.00", fixed = TRUE)
  # A dyad: its scores, and how many features reach it.
  expect_match(info[["dyad:fig|1.peg.1|g1"]], "AMP: rank score 0.99, share 0.300, 3 features", fixed = TRUE)
  expect_match(info[["dyad:fig|2.peg.2|g4"]], "TET (class): rank score 0.95, share 0.700, 1 feature", fixed = TRUE)
  # A dyad that isn't in the ORB has no type to show.
  expect_match(info[["dyad:fig|2.peg.2|g4"]], "<b>Type:</b> Dyad<br>", fixed = TRUE)
  # The baseline network has no scores.
  base <- networkTables(tibble::tibble(
    species = "Sso", drug_or_class = "AMP", feature_type = "genes", Variable = "g",
    Importance = 1, strat_label = NA, cross_test = FALSE
  ), "Sso")
  expect_false(any(grepl("Scores by drug|MCC", base$nodes$info)))
})

test_that("a long list of drugs in the hover text is cut short", {
  nodes <- tibble::tibble(id = "genes:g", group = "genes", key = "g")
  scores <- list(features = tibble::tibble(
    drug_label = "drug", drug_or_class = paste0("D", 1:9), feature_type = "genes",
    Variable = "g", rank_score = seq(1, 0.92, length.out = 9), contribution = 0.1,
    seed_ratio = 1
  ))
  lines <- .score_lines(nodes, scores, max_rows = 6)
  expect_match(lines, "D1: rank score 1.00", fixed = TRUE)
  expect_match(lines, "+ 3 more", fixed = TRUE)
  expect_no_match(lines, "D7")
})

test_that("makeDrugFeatureNetwork draws the rescoring when given it", {
  skip_if_not_installed("networkD3")
  resc <- load_rescoring_features()
  net <- makeDrugFeatureNetwork(NULL, "Hin", 2, TRUE, rescoring = resc)
  expect_s3_class(net, "htmlwidget")
  expect_match(net$jsHooks$render[[2]]$code, "network-tip")
  expect_null(makeDrugFeatureNetwork(NULL, "Sfl", 2, TRUE, rescoring = resc))
})

test_that("dyad limits rank unique dyads separately for each drug", {
  resc <- load_rescoring_features()
  build <- function(n, expand = FALSE, types = NULL) {
    networkTables(NULL, "Hin", top_n = 10, rescoring = resc,
      thresholds = rescoringAll(), view = "dyad", top_dyads = n,
      show_features = expand, feature_types = types)
  }
  all <- build(NULL)
  limited <- build(1)
  expect_equal(sum(all$links$from == "drug:AMP"), 2)
  expect_equal(sum(limited$links$from == "drug:AMP"), 1)
  expect_equal(sum(limited$links$from == "drug_class:TET"), 1)
  expect_match(limited$links$to[limited$links$from == "drug:AMP"], "peg.1", fixed = TRUE)
  # Hiding all optional features leaves the limited backbone and support intact.
  hidden <- build(1, TRUE, character())
  expect_equal(hidden$links, limited$links)
  expect_equal(hidden$nodes$info, limited$nodes$info)
  # Feature view is unaffected by the dyad-view limit.
  feature <- function(n) networkTables(NULL, "Hin", top_n = 10, rescoring = resc,
    thresholds = rescoringAll(), include_dyads = TRUE, top_dyads = n)
  expect_equal(feature(1), feature(NULL))
  # Batch exports use the same selection as the shared network API.
  specs <- .exportPlanSpecs(tibble::tibble(), tibble::tibble(),
    list(code = "Hin", label = "Hin"), character(), NULL, NULL,
    rescoring = resc, network_view = "dyad", network_top_dyads = 1)
  spec <- Filter(function(x) x$name == "drug_feature_network", specs)[[1]]
  exported <- spec$build()
  expect_equal(sum(exported$x$nodes$group == "dyad"), sum(limited$nodes$group == "dyad"))
  for (invalid in list(0, -1, 1.5, NA_real_, Inf, "1", c(1, 2))) {
    expect_error(build(invalid), "positive whole number or NULL")
  }
})

test_that("the best dyad can be supported by a feature below the feature-view limit", {
  resc <- load_rescoring_features()
  resc$dyads$dyad_median_rank_score[2] <- 1
  build <- function(top_n) networkTables(
    NULL, "Hin", top_n = top_n, rescoring = resc, thresholds = rescoringAll(),
    view = "dyad", top_dyads = 1, show_features = TRUE
  )
  graph <- build(1)
  expect_equal(graph, build(10))
  winner <- graph$links$to[graph$links$from == "drug:AMP"]
  expect_match(winner, "peg.9", fixed = TRUE)
  expect_equal(graph$links$to[graph$links$from == winner], "genes:g2")

  features <- networkTables(NULL, "Hin", top_n = 1, rescoring = resc,
                            thresholds = rescoringAll(), view = "feature")
  expect_false("genes:g2" %in% features$nodes$id)
})

test_that("the Network tab explains an empty rescored feature selection", {
  resc <- load_rescoring_features()
  core <- list(available_species = function() "Hin",
    topFeatures = function() tibble::tibble(), rescoring = function() resc)
  shiny::testServer(networkServer, args = list(core = core), {
    session$setInputs(network_bug_id = "Hin",
      network_rescored = "yes", network_view = "features",
      network_feature_types = "DefenseCas", network_resc_delta = 0,
      network_resc_quantile = 0)
    expect_error(output$drug_feature_network, "No features match the selected types and filters.", fixed = TRUE)
    session$setInputs(network_view = "dyads", network_resc_delta = 1.2)
    expect_error(output$drug_feature_network, "No dyads match the current filters.", fixed = TRUE)
  })
})

test_that("the Network limits dyads by rank per drug and retains their hover scores", {
  resc <- load_rescoring_features()
  core <- list(available_species = function() "Hin",
    topFeatures = function() tibble::tibble(), rescoring = function() resc)
  shiny::testServer(networkServer, args = list(core = core), {
    session$setInputs(network_bug_id = "Hin",
      network_top_dyads = 10, network_rescored = "yes", network_view = "dyads",
      network_feature_types = c("args", "domains", "genes"),
      network_resc_delta = 0, network_resc_quantile = 0)
    count <- function() sum(jsonlite::fromJSON(output$drug_feature_network)$x$nodes$group == "dyad")
    expect_equal(count(), 3)
    expect_equal(output$network_dyad_link_count, "Showing 3 of 3 eligible drug-to-dyad links")
    expect_true(dyad_view())
    session$setInputs(network_top_dyads = 1)
    expect_equal(count(), 2)
    session$setInputs(network_dyad_features = TRUE)
    expect_equal(output$network_dyad_link_count, "Showing 2 of 3 eligible drug-to-dyad links")
    session$setInputs(network_view = "features")
    expect_false(dyad_view())
    before <- jsonlite::fromJSON(output$drug_feature_network)$x
    session$setInputs(network_top_dyads = 5)
    expect_equal(jsonlite::fromJSON(output$drug_feature_network)$x, before)
    feature_count <- function() sum(jsonlite::fromJSON(output$drug_feature_network)$x$nodes$group != "drugs/drug classes")
    session$setInputs(network_top_n = 3)
    wider <- feature_count()
    session$setInputs(network_top_n = 1)
    expect_lt(feature_count(), wider)
    expect_equal(output$network_feature_link_count, "Showing 3 of 5 eligible drug-to-feature links")
    session$setInputs(network_feature_types = "genes", network_crap_cumulative = 50)
    expect_equal(output$network_feature_link_count, "Showing 1 of 1 eligible drug-to-feature links")
  })
  graph <- networkTables(NULL, "Hin", top_n = 10, rescoring = resc,
                         view = "dyad", thresholds = rescoringAll(), top_dyads = 1)
  expect_equal(attr(graph, "dyad_rank_range"), c(0.95, 0.99))
  dyad_info <- graph$nodes$info[graph$nodes$group == "dyad"]
  expect_true(all(grepl("rank score", dyad_info, fixed = TRUE)))
})

test_that("editing the dyad limit preserves the last valid graph", {
  resc <- load_rescoring_features()
  core <- list(available_species = function() "Hin",
    topFeatures = function() tibble::tibble(), rescoring = function() resc)
  shiny::testServer(networkServer, args = list(core = core), {
    session$setInputs(network_bug_id = "Hin",
      network_top_dyads = 1, network_rescored = "yes", network_view = "dyads",
      network_feature_types = c("args", "domains", "genes"),
      network_resc_delta = 0, network_resc_quantile = 0)
    count <- function() sum(jsonlite::fromJSON(output$drug_feature_network)$x$nodes$group == "dyad")
    expect_equal(count(), 2)
    for (invalid in list(NA_real_, NULL, numeric(), 0, -1, 1.5, Inf)) {
      session$setInputs(network_top_dyads = invalid)
      expect_equal(top_dyads(), 1)
      expect_equal(count(), 2)
    }
    session$setInputs(network_top_dyads = 2)
    expect_equal(top_dyads(), 2)
    expect_equal(count(), 3)
    session$setInputs(network_top_dyads = NA_real_, network_reset = 1)
    expect_equal(top_dyads(), 10)
  })
})

test_that("Network feature-type availability follows the selected models and species", {
  resc <- load_rescoring_features()
  raw <- shiny::reactiveVal(tibble::tibble(
    species = c("Hin", "Hin", "Hin", "Sfl"),
    feature_type = c("domains", "genes", "proteins", "DefenseCas"),
    strat_label = c(NA, "country", NA, NA),
    cross_test = c(FALSE, FALSE, TRUE, FALSE)
  ))
  core <- list(available_species = function() c("Hin", "Sfl"),
    topFeatures = raw, rescoring = function() resc)
  shiny::testServer(networkServer, args = list(core = core), {
    session$setInputs(network_bug_id = "Hin", network_rescored = "no")
    expect_setequal(available_feature_types(), "domains")
    # Current graph filters do not turn supported types into unsupported ones.
    session$setInputs(network_rescored = "yes", network_resc_delta = 1.2,
      network_feature_types = character())
    expect_setequal(available_feature_types(), c("args", "domains", "genes"))
    session$setInputs(network_bug_id = "Sfl")
    expect_setequal(available_feature_types(), "DefenseCas")
    session$setInputs(network_bug_id = "Hin", network_rescored = "no")
    raw(dplyr::bind_rows(shiny::isolate(raw()), tibble::tibble(
      species = "Hin", feature_type = "cogs", strat_label = NA_character_, cross_test = FALSE)))
    session$flushReact()
    expect_setequal(available_feature_types(), c("domains", "cogs"))
  })
})

test_that("the Network tab draws rescored features only when asked and available", {
  made <- make_rescored_run(withr::local_tempdir())
  resc <- loadRescoring(made$root, made$run, verbose = FALSE)
  core <- list(
    available_species = function() "Hin",
    topFeatures = function() tibble::tibble(),
    rescoring = function() resc
  )
  shiny::testServer(networkServer, args = list(core = core), {
    session$setInputs(
      network_bug_id = "Hin", network_include_dyads = FALSE,
      network_rescored = "no",
      network_feature_types = c("args", "cogs", "domains", "genes", "proteins")
    )
    expect_false(use_rescoring())
    session$setInputs(
      network_rescored = "yes", network_resc_delta = 0,
      network_resc_quantile = 0, network_resc_both = FALSE
    )
    expect_true(use_rescoring())
    expect_true(nzchar(output$drug_feature_network))
  })
  none <- utils::modifyList(core, list(rescoring = function() NULL))
  shiny::testServer(networkServer, args = list(core = none), {
    session$setInputs(network_rescored = "yes")
    expect_false(use_rescoring())
    expect_match(output$network_rescoring_note$html, "no rescoring")
  })
})

test_that("networkUI has the rescoring radio and its threshold sliders", {
  html <- as.character(networkUI("network"))
  expect_match(html, "network-network_rescored", fixed = TRUE)
  expect_match(html, "network-workspace network-controls-left", fixed = TRUE)
  for (label in c("Enable", "Disable", "Feature rank cutoff", "Cumulative contribution cutoff")) {
    expect_match(html, label, fixed = TRUE)
  }
  expect_lt(regexpr("network-network_top_dyads", html)[[1]],
            regexpr("network-network_resc_delta", html)[[1]])
  # Grouped by model performance, features and dyads.
  expect_match(html, "network-sliders-grey", fixed = TRUE)
  expect_match(html, "Model performance", fixed = TRUE)
  # Seed coverage is discrete and Top dyads per drug is a number input.
  expect_equal(lengths(regmatches(html, gregexpr('class="js-range-slider"', html, fixed = TRUE))), 4)
  expect_equal(lengths(regmatches(html, gregexpr('role="switch"', html, fixed = TRUE))), 3)
  expect_match(html, 'id="network-network_top_n"', fixed = TRUE)
  expect_no_match(html, "network-network_top_n_enabled", fixed = TRUE)
  for (id in c("resc_delta", "resc_quantile", "crap_cumulative")) {
    expect_match(html, paste0('id="network-network_', id, '_enabled"'), fixed = TRUE)
  }
  for (id in c("delta", "quantile", "both")) {
    expect_match(html, paste0("network-network_resc_", id), fixed = TRUE)
  }
  for (id in c("crap_seed_coverage", "crap_cumulative", "dyad_members", "dyad_features", "top_dyads")) {
    expect_match(html, paste0("network-network_", id), fixed = TRUE)
  }
  for (gone in c("network_resc_mcc", "network_resc_core", "network_resc_cumulative", "network_resc_dyad")) {
    expect_no_match(html, gone, fixed = TRUE)
  }
})

test_that("Network slider switches bypass the cutoff and retain the selected values", {
  core <- list(
    available_species = function() "Hin",
    topFeatures = function() tibble::tibble(),
    rescoring = function() load_rescoring_features()
  )
  shiny::testServer(networkServer, args = list(core = core), {
    session$setInputs(network_bug_id = "Hin", network_rescored = "yes",
      network_resc_delta = 0.6,
      network_resc_quantile = 60, network_crap_cumulative = 12)
    expect_equal(network_thresholds()[c("delta_mcc", "quantile", "cumulative")],
                 list(delta_mcc = 0.6, quantile = 0.6, cumulative = 0.12))
    session$setInputs(network_resc_delta_enabled = FALSE,
      network_resc_quantile_enabled = FALSE, network_crap_cumulative_enabled = FALSE)
    expect_equal(network_thresholds()[c("delta_mcc", "quantile", "cumulative")],
                 list(delta_mcc = -Inf, quantile = 0, cumulative = Inf))
    session$setInputs(network_resc_delta_enabled = TRUE,
      network_resc_quantile_enabled = TRUE, network_crap_cumulative_enabled = TRUE)
    expect_equal(network_thresholds()[c("delta_mcc", "quantile", "cumulative")],
                 list(delta_mcc = 0.6, quantile = 0.6, cumulative = 0.12))
  })
})

test_that("a saved contribution cutoff includes the crossing feature and can be bypassed", {
  features <- rescoring_features()[1:2, ]
  features$variable <- c("first", "second")
  features$median_prior_cum_contrib <- c(0, 0.04)
  features$median_cum_contrib <- c(0.04, 0.08)
  features$metadata_path <- NA_character_
  at <- function(cutoff) rescoredFeatures(features, "Hin",
    utils::modifyList(rescoringAll(), list(cumulative = cutoff)))
  expect_equal(nrow(at(0)), 0L)
  expect_identical(at(0.01)$Variable, "first")
  expect_setequal(at(Inf)$Variable, c("first", "second"))

  models <- rescoring_models()[1, ]
  models$MCC_diff <- NA_real_
  expect_equal(nrow(rescoredModels(models, "Hin", list(mcc = 0, delta_mcc = 0))), 0L)
  expect_equal(nrow(rescoredModels(models, "Hin", list(mcc = 0, delta_mcc = -Inf))), 1L)
})


test_that("v1 rescoring retains structural feature types and dyad links", {
  made <- make_rescored_run(withr::local_tempdir())
  dir <- file.path(made$run, "results", "rescoring")
  features <- dplyr::mutate(rescoring_features()[1, ],
    feature_type = "struct", variable = "g1_g2_g3", is_all_seeds = TRUE)
  models <- dplyr::mutate(rescoring_models()[1, ], feature_type = "struct", is_qualified = TRUE)
  dyads <- dplyr::mutate(rescoring_dyads()[1, ], variables_csv = "struct:g1_g2_g3")
  arrow::write_parquet(features, file.path(dir, "qualified_features.parquet"))
  arrow::write_parquet(models, file.path(dir, "optimal_models.parquet"))
  arrow::write_parquet(dyads, file.path(dir, "qualified_dyads.parquet"))
  resc <- loadRescoring(made$root, made$run, verbose = FALSE)
  expect_identical(resc$features$feature_type, "struct")
  expect_identical(resc$models$feature_type, "struct")
  shown <- rescoredFeatures(resc$features, "Hin", rescoringAll())
  reached <- rescoredDyads(resc$dyads, shown)
  expect_identical(reached$feature_type, "struct")
  expect_identical(reached$Variable, "g1_g2_g3")
})
