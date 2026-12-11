# Each dashboard tab run on its own with shiny::testServer(), using the
# packaged Shigella demo data. The Metadata tab is tested in test-metadata.R.

# Shared data in the shape setupServerCore() returns, built from the demo data
# without starting the app.
demo_core <- function() {
  perf <- suppressMessages(loadMLResults(verbose = FALSE))
  top <- suppressMessages(loadTopFeat(verbose = FALSE))
  list(
    queryData = function() perf,
    topFeatures = function() top,
    available_species = function() c("Shigella sonnei" = "Sso"),
    filtered_top_features = function() {
      top[is.na(top$strat_label) & !top$cross_test, ]
    },
    loadDrugClassMapRec = function() tibble::tibble()
  )
}

test_that("setupServerCore loads the demo results and lists their species", {
  shiny::testServer(
    function(id) {
      shiny::moduleServer(id, function(input, output, session) {
        core <- setupServerCore(NULL, shiny::reactive(NULL))
      })
    },
    {
      session$flushReact()
      expect_gt(nrow(core$queryData()), 0)
      expect_identical(unname(core$available_species()), "Sso")
    }
  )
})

test_that("setupServerCore leaves cross-tested rows out of the baseline features", {
  shiny::testServer(
    function(id) {
      shiny::moduleServer(id, function(input, output, session) {
        core <- setupServerCore(NULL, shiny::reactive(NULL))
      })
    },
    {
      session$flushReact()
      core$topFeatures(tibble::tibble(
        Variable = c("a", "b", "c"),
        strat_label = NA_character_,
        cross_test = c(FALSE, TRUE, NA)
      ))
      expect_equal(core$filtered_top_features()$Variable, c("a", "c"))
    }
  )
})

test_that("resultsSourceServer returns no selection in demo mode", {
  shiny::testServer(resultsSourceServer, args = list(results_root = NULL), {
    expect_null(session$getReturned()())
  })
})

test_that("resultsSourceServer offers the runs under a results root", {
  root <- system.file("extdata", package = "amRviz")
  shiny::testServer(resultsSourceServer, args = list(results_root = root), {
    expect_match(
      output$results_species_selector_ui$html, "Shigella sonnei \\(amRml run"
    )
  })
})

test_that("modelPerfServer renders the performance plots for a species", {
  shiny::testServer(
    modelPerfServer,
    args = list(core = demo_core()),
    {
      session$setInputs(
        bug_perf_id = "Sso", model_scale = "genes", data_type = "binary",
        model_metrics = "mcc", drug_class_perf_id = "all",
        drug_perf_id = "AMP"
      )
      expect_true(nzchar(output$model_perfomance_plot))
      expect_true(nzchar(output$mcc_heatmap))
    }
  )
})

test_that("featureImportanceServer renders the across-bug plot and table", {
  shiny::testServer(
    featureImportanceServer,
    args = list(core = demo_core()),
    {
      session$setInputs(
        across_bug_id = "drug", bug_search_amr_across_bug = "Sso",
        bug_drug_comp_model_scale = "genes", feature_data_type = "binary",
        top_n_features = 10, feature_importance_tabset = "across_bug",
        amr_drug_across_bug = "AMP"
      )
      expect_identical(bug_norm_input(), "Sso")
      expect_true(nzchar(output$across_bug_feature_importance_plot))
      expect_gt(nrow(enriched_across_bug()), 0)
    }
  )
})

test_that("crossModelComparisonServer renders the holdout plots", {
  shiny::testServer(
    crossModelComparisonServer,
    args = list(core = demo_core()),
    {
      session$setInputs(bug_cross_model_comparison_id = "Sso")
      expect_true(nzchar(output$cross_model_ridge_country))
    }
  )
})

test_that("holdout top features explain a drug with only cross-tested models", {
  shiny::testServer(
    crossModelComparisonServer,
    args = list(core = demo_core()),
    {
      # In the demo, FLQ has cross-tested country models only.
      session$setInputs(
        bug_cross_model_comparison_id = "Sso",
        drug_cross_model_comparison_id = "FLQ",
        cross_model_comparison = "country", cross_model_top_n_features = 5
      )
      # The placeholder wraps long messages onto lines split by <br>.
      expect_match(
        gsub("<br>", " ", output$cross_model_feature_importance_plot, fixed = TRUE),
        "No fluoroquinolones (FLQ) models were trained and tested within a single country",
        fixed = TRUE
      )
    }
  )
})

test_that("networkServer renders the drug-feature network", {
  shiny::testServer(
    networkServer,
    args = list(core = demo_core()),
    {
      session$setInputs(network_bug_id = "Sso", network_top_n = 5,
        network_feature_types = names(SCALE_COLORS))
      expect_true(nzchar(output$drug_feature_network))
    }
  )
})

test_that("queryDataServer shows the chosen performance columns", {
  shiny::testServer(
    queryDataServer,
    args = list(core = demo_core()),
    {
      session$setInputs(query_data_columns = c("species", "mcc"))
      expect_true(nzchar(output$queryDataTable))
    }
  )
})

test_that("the model tabs show nothing, rather than errors, before results load", {
  empty <- tibble::tibble()
  core <- list(
    queryData = function() empty, topFeatures = function() empty,
    available_species = function() character(0),
    filtered_top_features = function() empty,
    loadDrugClassMapRec = function() tibble::tibble()
  )
  shiny::testServer(featureImportanceServer, args = list(core = core), {
    session$setInputs(across_bug_id = "drug", across_drug_id = "drug")
    expect_null(enriched_across_bug())
    expect_null(enriched_across_drug())
  })
  shiny::testServer(crossModelComparisonServer, args = list(core = core), {
    expect_no_error(output$cross_model_feature_importance_table)
  })
})

test_that("all performance plots honor one, multiple, or no selected bugs", {
  core <- demo_core()
  first <- core$queryData()
  second <- first
  second$species <- "Sar"
  second$species_label <- "Staphylococcus argenteus"
  combined <- dplyr::bind_rows(first, second)
  core$queryData <- function() combined
  core$available_species <- function() c(Sso = "Sso", Sar = "Sar")
  received <- new.env()
  draw <- function(name) function(data, ...) {
    received[[name]] <- unique(data$species)
    plotly_placeholder("Test plot")
  }
  local_mocked_bindings(makeModelPerformancePlot = draw("detail"),
                        makeMCCStripPlot = draw("strip"),
                        makeMCCHeatmap = draw("heatmap"))
  shiny::testServer(modelPerfServer, args = list(core = core), {
    for (bugs in list("Sso", c("Sso", "Sar"), "Sar", character())) {
      session$setInputs(bug_perf_id = bugs)
      output$model_perfomance_plot
      output$mcc_strip_plot
      output$mcc_heatmap
      for (plot in c("detail", "strip", "heatmap")) {
        expect_setequal(received[[plot]], bugs)
      }
    }
  })
})
