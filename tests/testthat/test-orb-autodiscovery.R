make_completed_orb <- function(root, folder, finished = "2026-11-30 12:00:00",
                               status = "ready", run_status = "success") {
  path <- make_orb(root, folder = folder, user_bacs = folder)
  manifest <- jsonlite::read_json(path)
  manifest$artifacts$amRml_input$status <- status
  manifest$artifacts$amRml_input$producer_run_id <- "processing"
  manifest$runs <- list(list(run_id = "processing", status = run_status,
                            finished_at = finished))
  jsonlite::write_json(manifest, path, auto_unbox = TRUE)
  path
}

test_that("discovery requires readable metadata and successful completed processing", {
  root <- normalizePath(withr::local_tempdir(), winslash = "/")
  ready <- make_completed_orb(root, "Ready")
  building <- make_completed_orb(root, "Building", status = "building")
  failed <- make_completed_orb(root, "Failed", run_status = "failed")
  prepared <- make_orb(root, folder = "Prepared")
  missing <- make_completed_orb(root, "Missing")
  unlink(file.path(dirname(missing), "metadata.parquet"))
  corrupt <- file.path(root, "broken.json")
  writeLines("not JSON", corrupt)
  expect_equal(.completed_registered_orbs(c(ready, building, failed, prepared,
                                           missing, corrupt, tempfile()))$manifest_path, ready)
  expect_equal(nrow(.completed_registered_orbs(character())), 0L)
})

test_that("completion time orders ORBs and a newer unfinished manifest blocks old readiness", {
  root <- normalizePath(withr::local_tempdir(), winslash = "/")
  old <- make_completed_orb(root, "Old", "2026-11-29 12:00:00")
  new <- make_completed_orb(root, "New")
  Sys.setFileTime(old, Sys.time() + 10)
  expect_equal(.completed_registered_orbs(c(old, new))$manifest_path, c(new, old))
  rebuilding <- file.path(dirname(new), "manifest_rebuilding.json")
  file.copy(new, rebuilding)
  manifest <- jsonlite::read_json(rebuilding)
  manifest$artifacts$amRml_input$status <- "building"
  jsonlite::write_json(manifest, rebuilding, auto_unbox = TRUE)
  Sys.setFileTime(rebuilding, Sys.time() + 20)
  expect_equal(.completed_registered_orbs(c(old, new, rebuilding))$manifest_path, old)
})

test_that("launch selects newest ORB while offering all registered sources", {
  root <- normalizePath(withr::local_tempdir(), winslash = "/")
  old <- make_completed_orb(root, "Old", "2026-11-29 12:00:00")
  new <- make_completed_orb(root, "New")
  old_run <- make_amrml_run(file.path(dirname(old), "amRml", "old"))
  new_run <- make_amrml_run(file.path(dirname(new), "amRml", "new"))
  local_mocked_bindings(.registered_orb_manifests = function() c(old, new),
                        .local_orb_manifests = function() character())
  expect_message(app <- launchAMRDashboard(auto_discover = TRUE), "Opening newest completed ORB: New")
  env <- environment(app$serverFuncSource())
  expect_equal(env$results_root, dirname(new))
  expect_equal(unname(env$metadata_choices), c(file.path(dirname(new), "metadata.parquet"),
                                             file.path(dirname(old), "metadata.parquet")))
  expect_setequal(unname(env$result_sources), c(old_run, new_run))
  expect_setequal(env$selected_sources, c(old_run, new_run))
  shiny::testServer(resultsSourceServer, args = list(
    results_root = env$results_root, result_sources = env$result_sources,
    selected_sources = env$selected_sources
  ), {
    expect_match(output$results_species_selector_ui$html, old_run, fixed = TRUE)
    expect_match(output$results_species_selector_ui$html, new_run, fixed = TRUE)
    session$setInputs(results_species_dirs = old_run)
    expect_equal(session$getReturned()(), old_run)
  })
  shiny::testServer(metadataServer, args = list(
    results_root = env$results_root, metadata_choices = env$metadata_choices
  ), {
    expect_equal(unname(choices), unname(env$metadata_choices))
  })
  unlink(new_run, recursive = TRUE)
  expect_message(app <- launchAMRDashboard(auto_discover = TRUE), "Opening newest")
  expect_equal(environment(app$serverFuncSource())$selected_sources, old_run)
})

test_that("explicit paths and demo bypass discovery, and an empty registry falls back", {
  local_mocked_bindings(.completed_registered_orbs = function() stop("unexpected discovery"))
  app <- launchAMRDashboard()
  expect_s3_class(app, "shiny.appobj")
  env <- environment(app$serverFuncSource())
  expect_null(env$results_root)
  expect_match(as.character(env$ui), "Demo data", fixed = TRUE)
  root <- normalizePath(withr::local_tempdir(), winslash = "/")
  make_orb(root)
  expect_s3_class(launchAMRDashboard(root), "shiny.appobj")
  for (flag in list(NA, NULL, 1, c(TRUE, FALSE))) {
    expect_error(launchAMRDashboard(auto_discover = flag), "TRUE or FALSE")
  }
  local_mocked_bindings(.completed_registered_orbs = function() .empty_orbs())
  expect_message(app <- launchAMRDashboard(auto_discover = TRUE), "using the bundled demo")
  expect_null(environment(app$serverFuncSource())$results_root)
})


test_that("nearby suite directories supplement registry discovery without duplicates", {
  root <- normalizePath(withr::local_tempdir(), winslash = "/")
  paths <- vapply(c("amRdata", "amRml", "amRviz"), function(package) {
    make_completed_orb(file.path(root, package, "data"), package)
  }, character(1))
  for (start in c(root, file.path(root, "amRviz"))) {
    expect_true(all(paths %in% .local_orb_manifests(start)))
  }
  local_mocked_bindings(.registered_orb_manifests = function() paths[1],
                        .local_orb_manifests = function() paths)
  expect_setequal(.completed_registered_orbs()$manifest_path, unname(paths))
  expect_equal(nrow(.completed_registered_orbs()), 3L)
})

test_that("visualization-only ORBs need ready readable model results", {
  root <- normalizePath(withr::local_tempdir(), winslash = "/")
  path <- make_completed_orb(root, "Viz", status = "not_ready")
  expect_equal(nrow(.completed_registered_orbs(path)), 0L)
  run <- make_amrml_run(file.path(dirname(path), "amRml", "run"),
    manifest = list(artifacts = list(amRviz_input = list(status = "ready"))))
  expect_equal(.completed_registered_orbs(path)$manifest_path, path)
  run_manifest <- file.path(run, "manifest.json")
  manifest <- jsonlite::read_json(run_manifest)
  manifest$artifacts$amRviz_input$status <- "building"
  jsonlite::write_json(manifest, run_manifest, auto_unbox = TRUE)
  expect_equal(nrow(.completed_registered_orbs(path)), 0L)
  manifest$artifacts$amRviz_input$status <- "ready"
  jsonlite::write_json(manifest, run_manifest, auto_unbox = TRUE)
  unlink(file.path(run, "results", "performance.parquet"))
  expect_equal(nrow(.completed_registered_orbs(path)), 0L)
})

test_that("auto-discovery loads each species into the shared model-tab choices", {
  root <- normalizePath(withr::local_tempdir(), winslash = "/")
  paths <- vapply(c("Sso", "Hin"), function(code) {
    path <- make_completed_orb(root, code)
    manifest <- jsonlite::read_json(path)
    manifest$dataset_id <- code
    jsonlite::write_json(manifest, path, auto_unbox = TRUE)
    path
  }, character(1))
  runs <- vapply(paths, function(path) {
    make_amrml_run(file.path(dirname(path), "amRml", "latest"))
  }, character(1))
  older <- make_amrml_run(file.path(dirname(paths[1]), "amRml", "older"))
  Sys.setFileTime(file.path(older, "manifest.json"), Sys.time() - 60)
  local_mocked_bindings(.registered_orb_manifests = function() unname(paths),
                        .local_orb_manifests = function() character())
  suppressMessages(app <- launchAMRDashboard(auto_discover = TRUE))
  env <- environment(app$serverFuncSource())
  expect_setequal(env$selected_sources, unname(runs))
  expect_true(older %in% env$result_sources)
  shiny::testServer(function(id) {
    shiny::moduleServer(id, function(input, output, session) {
      selected <- shiny::reactiveVal(env$selected_sources)
      core <- setupServerCore(env$results_root, selected, default_species = "Sso")
    })
  }, {
    session$flushReact()
    expect_equal(unname(core$available_species()), c("Sso", "Hin"))
    expect_setequal(unique(core$topFeatures()$species), c("Sso", "Hin"))
    selected(unname(runs[1]))
    session$flushReact()
    expect_equal(unname(core$available_species()), "Sso")
    selected(character())
    session$flushReact()
    expect_length(core$available_species(), 0L)
    expect_equal(nrow(core$topFeatures()), 0L)
    expect_null(core$rescoring())
  })
})

test_that("species selection carries between Metadata and the model tabs", {
  root <- normalizePath(withr::local_tempdir(), winslash = "/")
  paths <- vapply(c("Sso", "Sar", "Abu"), function(code) {
    path <- make_completed_orb(root, code)
    manifest <- jsonlite::read_json(path)
    manifest$dataset_id <- code
    jsonlite::write_json(manifest, path, auto_unbox = TRUE)
    file.path(dirname(path), "metadata.parquet")
  }, character(1))
  shiny::testServer(function(input, output, session) {
    messages <- new.env()
    session$sendInputMessage <- function(inputId, message) messages[[inputId]] <- message
    loaded <- shiny::reactiveVal(FALSE)
    core <- list(available_species = function() c(Sso = "Sso", Sar = "Sar"),
                 results_loaded = loaded)
    active <- syncSpeciesSelection(input, session, core, paths, "Sar")
  }, {
    session$flushReact()
    session$setInputs(tabselected = "Metadata", `metadata-bug_metadata_id` = unname(paths["Sso"]))
    expect_equal(active(), "Sso")
    expect_null(output$orb_model_status)
    for (id in c("model_perf-bug_perf_id", "features-bug_search_amr_across_drug",
                 "network-network_bug_id",
                 "holdouts-bug_cross_model_comparison_id")) {
      expect_equal(messages[[id]]$value, "Sso")
    }
    session$setInputs(tabselected = "Network", `network-network_bug_id` = "Sar")
    expect_equal(active(), "Sar")
    expect_equal(messages[["metadata-bug_metadata_id"]]$value, unname(paths["Sar"]))
    expect_equal(messages[["model_perf-bug_perf_id"]]$value, "Sar")
    session$setInputs(tabselected = "model_perf_tab", `model_perf-bug_perf_id` = c("Sar", "Sso"))
    expect_equal(active(), "Sar")
    expect_null(messages[["features-bug_search_amr_across_bug"]])
    session$setInputs(`features-bug_search_amr_across_bug` = "Sso")
    expect_equal(active(), "Sar")
    session$setInputs(tabselected = "Metadata", `metadata-bug_metadata_id` = unname(paths["Abu"]))
    expect_equal(active(), "Abu")
    session$setInputs(`features-bug_search_amr_across_drug` = "Sar")
    expect_equal(active(), "Abu")
    expect_null(output$orb_model_status)
    session$setInputs(tabselected = "model_perf_tab")
    expect_null(output$orb_model_status)
    loaded(TRUE)
    session$flushReact()
    for (tab in c("model_perf_tab", "Bug/Drug feature comparison", "Model holdouts", "Network")) {
      session$setInputs(tabselected = tab)
      expect_match(output$orb_model_status$html, "No fitted models available for this ORB", fixed = TRUE)
    }
    for (tab in c("home", "Metadata", "query_datatable")) {
      session$setInputs(tabselected = tab)
      expect_null(output$orb_model_status)
    }
    session$setInputs(tabselected = "Network")
    session$setInputs(tabselected = "Network", `network-network_bug_id` = "Sar")
    expect_null(output$orb_model_status)
  })
})

test_that("model availability waits for the initial results selection to load", {
  manifest <- make_orb(withr::local_tempdir())
  root <- dirname(manifest)
  run <- make_amrml_run(file.path(root, "amRml", "run"))
  shiny::testServer(function(id) {
    shiny::moduleServer(id, function(input, output, session) {
      selected <- shiny::reactiveVal(NULL)
      core <- setupServerCore(root, selected)
    })
  }, {
    session$flushReact()
    expect_false(core$results_loaded())
    selected(run)
    session$flushReact()
    expect_true(core$results_loaded())
    expect_length(core$available_species(), 1L)
  })
})
