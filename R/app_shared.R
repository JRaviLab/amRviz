# Shared data for the tab modules: the results-folder selector and the loaded
# ML results every model tab reads.


#' Results-folder selector UI
#'
#' Placeholder for the result-folder selector, which is only shown when
#' the app is given a `results_root`. Placed inside the Query Data tab by
#' launchAMRDashboard().
#'
#' @param id Module id; must match the id passed to `resultsSourceServer()`.
#' @return A shiny `uiOutput`.
#' @keywords internal
#' @noRd
resultsSourceUI <- function(id) {
  shiny::uiOutput(shiny::NS(id, "results_species_selector_ui"))
}


#' Results-folder selector server
#'
#' Lists the amRml runs under `results_root`
#' (see listResultSources()) and lets the user pick which to load.
#'
#' @param id Module id; must match the id passed to `resultsSourceUI()`.
#' @param results_root User results root, or NULL for the packaged demo data.
#' @param result_sources Optional named run paths from registry discovery.
#' @param selected_sources Initial selected runs; NULL selects all choices.
#' @return A reactive returning the selected result folders (NULL until
#'   the user's selection is available, and always NULL in demo mode).
#' @keywords internal
#' @noRd
resultsSourceServer <- function(id, results_root, result_sources = NULL,
                                 selected_sources = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    output$results_species_selector_ui <- shiny::renderUI({
      if (is.null(results_root) || !nzchar(results_root)) {
        return(NULL)
      }

      choices <- result_sources %||% listResultSources(results_root)
      if (!length(choices)) {
        return(shiny::div(
          class = "note-box",
          paste("No amRml results found under:", results_root)
        ))
      }

      shiny::selectizeInput(
        inputId = session$ns("results_species_dirs"),
        label = "Select results",
        choices = choices,
        selected = selected_sources %||% unname(choices),
        multiple = TRUE,
        options = list(
          plugins = list("remove_button"),
          placeholder = "Select results..."
        )
      )
    })

    # The selector sits on the Query Data tab. Build it even while that tab is
    # hidden, so the model tabs get the selected results without the user
    # visiting Query Data first.
    shiny::outputOptions(
      output, "results_species_selector_ui",
      suspendWhenHidden = FALSE
    )

    shiny::reactive(input$results_species_dirs)
  })
}


#' Load the ML results shared by the model tabs
#'
#' @param results_root User results root, or NULL for the packaged demo data.
#' @param result_dirs Reactive returning the selected result folders, from
#'   resultsSourceServer().
#' @param default_species Optional species code to place first in tab selectors.
#' @return A named list of reactives: `queryData`, `topFeatures`, `rescoring`,
#'   `available_species`, `filtered_top_features`, `loadDrugClassMapRec`.
#' @keywords internal
#' @noRd
setupServerCore <- function(results_root, result_dirs, default_species = NULL) {
  # Performance metrics + top features, refreshed when the selection changes.
  queryData <- shiny::reactiveVal(tibble::tibble())
  topFeatures <- shiny::reactiveVal(tibble::tibble())
  # Rescored features and dyads of the selected runs, or NULL when none has any.
  rescoring <- shiny::reactiveVal(NULL)
  results_loaded <- shiny::reactiveVal(FALSE)

  shiny::observeEvent(
    list(results_root, result_dirs()),
    {
      if (!is.null(results_root) && nzchar(results_root)) {
        if (!length(result_dirs())) {
          queryData(tibble::tibble())
          topFeatures(tibble::tibble())
          rescoring(NULL)
          # A metadata-only ORB has nothing to wait for. Otherwise NULL is
          # also the selector's initial value before the browser connects.
          results_loaded(!length(listResultSources(results_root)))
          return()
        }
      }

      queryData(loadMLResults(
        results_root = results_root,
        result_dirs = result_dirs()
      ))
      topFeatures(loadTopFeat(
        results_root = results_root,
        result_dirs = result_dirs()
      ))
      rescoring(loadRescoring(
        results_root = results_root,
        result_dirs = result_dirs()
      ))
      results_loaded(TRUE)
    },
    ignoreInit = FALSE
  )

  # Species choices from ML perf data; excludes "cross"/"MDR" pseudo-species.
  available_species <- shiny::reactive({
    df <- queryData()
    if (is.null(df) || !nrow(df)) {
      return(character(0))
    }
    if (!all(c("species", "species_label") %in% names(df))) {
      return(character(0))
    }
    pairs <- df |>
      dplyr::filter(!(.data$species %in% c("cross", "MDR"))) |>
      dplyr::distinct(.data$species, .data$species_label)
    choices <- pairs$species
    labels <- gsub("_", " ", pairs$species_label)
    if (is.null(results_root)) labels <- paste0(labels, " (demo)")
    names(choices) <- labels
    choices <- sort(choices)
    if (length(default_species)) {
      choices <- choices[order(!choices %in% default_species)]
    }
    choices
  })

  # Baseline (non-stratified, non-cross-test) slice consumed by the FI plots and tables.
  filtered_top_features <- shiny::reactive({
    tf <- topFeatures()
    if (is.null(tf) || !nrow(tf)) {
      return(tibble::tibble())
    }
    tf |>
      dplyr::filter(is.na(.data$strat_label) | !nzchar(.data$strat_label)) |>
      dplyr::filter(!.data$cross_test %in% TRUE)
  })

  loadDrugClassMapRec <- shiny::reactive({
    loadDrugClassMap() |>
      dplyr::select(drug.antibiotic_name, drug_class) |>
      dplyr::distinct()
  })

  list(
    queryData = queryData,
    topFeatures = topFeatures,
    rescoring = rescoring,
    crap_evidence = shiny::reactive(.load_crap_evidence(result_dirs())),
    results_loaded = results_loaded,
    available_species = available_species,
    filtered_top_features = filtered_top_features,
    loadDrugClassMapRec = loadDrugClassMapRec
  )
}


# Keep the single-species selectors together. Metadata uses a parquet path;
# model tabs use the dataset ID from that parquet's ORB manifest.
syncSpeciesSelection <- function(input, session, core, metadata_choices,
                                 default_species = NULL) {
  metadata_species <- vapply(unname(metadata_choices), function(path) {
    orbs <- .list_available_orbs(.find_orb_manifests(dirname(path)))
    if (nrow(orbs)) orbs$dataset_id[1] else NA_character_
  }, character(1))
  active <- shiny::reactiveVal(default_species)
  model_tabs <- c(
    "model_perf-bug_perf_id" = "model_perf_tab",
    "features-bug_search_amr_across_drug" = "Bug/Drug feature comparison",
    "holdouts-bug_cross_model_comparison_id" = "Model holdouts",
    "network-network_bug_id" = "Network"
  )
  model_ids <- names(model_tabs)
  metadata_id <- "metadata-bug_metadata_id"
  for (id in c(metadata_id, model_ids)) {
    local({
      selector <- id
      shiny::observeEvent(input[[selector]], {
        tab <- if (identical(selector, metadata_id)) "Metadata" else model_tabs[[selector]]
        initializing <- identical(selector, metadata_id) && !length(active())
        if (!identical(input$tabselected, tab) && !initializing) return()
        value <- input[[selector]]
        if (identical(selector, metadata_id)) {
          value <- metadata_species[match(value, unname(metadata_choices))]
        }
        if (length(value) == 1L && !is.na(value) && nzchar(value)) active(unname(value))
      }, ignoreInit = TRUE)
    })
  }
  shiny::observe({
    species <- active()
    shiny::req(length(species) == 1L)
    available <- unname(core$available_species())
    for (id in model_ids) {
      selected <- species[species %in% available]
      if (!identical(shiny::isolate(input[[id]]), selected)) {
        shiny::freezeReactiveValue(input, id)
        shiny::updateSelectizeInput(session, id, selected = selected)
      }
    }
    current_metadata <- shiny::isolate(input[[metadata_id]])
    current_species <- unname(metadata_species[match(current_metadata, unname(metadata_choices))])
    if (identical(current_species, species)) return()
    selected <- unname(metadata_choices[match(species, metadata_species)])
    if (length(selected) && !is.na(selected) &&
        !identical(shiny::isolate(input[[metadata_id]]), selected)) {
      shiny::freezeReactiveValue(input, metadata_id)
      shiny::updateSelectizeInput(session, metadata_id, selected = selected)
    }
  })
  session$output$orb_model_status <- shiny::renderUI({
    if (!isTRUE(input$tabselected %in% unname(model_tabs)) || !core$results_loaded()) return(NULL)
    species <- active()
    if (!length(species) || species %in% core$available_species()) return(NULL)
    shiny::div(class = "note-box", role = "status",
      "No fitted models available for this ORB")
  })
  invisible(active)
}
