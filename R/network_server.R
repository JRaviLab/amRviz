# Drug-feature network tab.

.NETWORK_CRAP_DEFAULTS <- list(delta_mcc = 0.75, rank_percentile = 75, importance_percent = 75)

#' Drug-Feature Network tab server
#'
#' @param id Module id; must match the id passed to `networkUI()`.
#' @param core Shared data from setupServerCore().
#' @param results_root User results root, or NULL for the packaged demo data.
#'   Unused: the network reads each model's own ORB.
#' @return NULL, invisibly.
#' @keywords internal
#' @noRd
networkServer <- function(id, core, results_root = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    # Species choices come from the loaded ML results.
    shiny::observe({
      choices <- core$available_species()
      sel <- if (length(choices)) choices[[1]] else NULL
      shiny::updateSelectizeInput(session, "network_bug_id",
        choices = choices, selected = sel
      )
    })

    crap_evidence <- shiny::reactive({
      if (is.null(core$crap_evidence)) return(NULL)
      evidence <- core$crap_evidence()
      if (is.null(evidence) || !any(normalize_species(evidence$seeds$species) %in%
                                   normalize_species(input$network_bug_id))) return(NULL)
      evidence
    })
    coverage_options <- shiny::reactive({
      evidence <- crap_evidence()
      if (!is.null(evidence)) .crap_coverage_options(evidence)
    })
    reset_crap_filters <- function(profile) {
      defaults <- .NETWORK_CRAP_DEFAULTS
      shiny::updateSliderInput(session, "network_resc_delta", value = defaults$delta_mcc)
      shiny::updateSliderInput(session, "network_resc_quantile",
                              value = defaults$rank_percentile)
      coverage <- coverage_options()
      if (!is.null(coverage)) {
        shiny::updateSelectInput(session, "network_crap_seed_coverage",
                                choices = coverage$choices, selected = coverage$default)
      }
      shiny::updateSliderInput(session, "network_crap_cumulative",
                              value = defaults$importance_percent)
      shiny::updateCheckboxInput(session, "network_resc_both", value = isTRUE(profile$found_in_both_subtypes))
    }
    shiny::observeEvent(crap_evidence(), reset_crap_filters(crap_evidence()$profile))
    use_live_crap <- shiny::reactive({
      identical(input$network_rescored, "yes") && !is.null(crap_evidence())
    })
    output$network_has_crap <- shiny::reactive(!is.null(crap_evidence()))
    shiny::outputOptions(output, "network_has_crap", suspendWhenHidden = FALSE)

    # Rescored features are drawn when asked for and the run has them.
    use_rescoring <- shiny::reactive({
      if (!identical(input$network_rescored, "yes")) return(FALSE)
      if (use_live_crap()) return(TRUE)
      resc <- core$rescoring()
      !is.null(resc) && any(normalize_species(resc$features[["species"]]) %in%
                             normalize_species(input$network_bug_id))
    })
    dyad_view <- shiny::reactive({
      use_rescoring() && identical(input$network_view, "dyads")
    })
    output$network_dyad_view_active <- dyad_view
    shiny::outputOptions(output, "network_dyad_view_active", suspendWhenHidden = FALSE)
    available_feature_types <- shiny::reactive({
      rescored <- use_rescoring()
      if (use_live_crap()) {
        return(unique(unname(.AMRML_FEATURE_TYPES[crap_evidence()$seeds$feature_type])))
      }
      rows <- if (rescored) core$rescoring()$features else core$topFeatures()
      if (is.null(rows) || !nrow(rows)) return(character())
      rows <- rows[normalize_species(rows$species) %in% normalize_species(input$network_bug_id), ]
      if (!rescored) {
        rows <- rows[is.na(rows$strat_label) | !nzchar(rows$strat_label), ]
        rows <- rows[!rows$cross_test %in% TRUE, ]
      }
      unique(rows$feature_type)
    })
    # A numeric field can be empty while someone replaces its value.
    # Keep the last valid limit until a positive whole number is entered.
    top_dyads <- shiny::reactiveVal(10)
    shiny::observeEvent(input$network_top_dyads, {
      value <- input$network_top_dyads
      if (is.numeric(value) && length(value) == 1L && is.finite(value) &&
          value >= 1 && value == floor(value)) top_dyads(value)
    }, ignoreNULL = FALSE)

    shiny::observeEvent(input$network_reset, {
      top_dyads(10)
      shiny::updateSliderInput(session, "network_top_n", value = 2)
      for (id in c("network_resc_delta", "network_resc_quantile", "network_crap_cumulative")) {
        shiny::updateCheckboxInput(session, paste0(id, "_enabled"), value = TRUE)
      }
      shiny::updateNumericInput(session, "network_top_dyads", value = 10)
      shiny::updateCheckboxGroupInput(session, "network_feature_types", selected = names(SCALE_COLORS))
      shiny::updateCheckboxInput(session, "network_include_dyads", value = FALSE)
      shiny::updateCheckboxInput(session, "network_weighted_edges", value = TRUE)
      shiny::updateCheckboxInput(session, "network_dyad_features", value = FALSE)
      shiny::updateCheckboxInput(session, "network_dyad_members", value = FALSE)
      shiny::updateRadioButtons(session, "network_rescored", selected = "no")
      shiny::updateRadioButtons(session, "network_view", selected = "dyads")
      reset_crap_filters(crap_evidence()$profile)
    })

    slider_value <- function(id, initial, off) {
      if (identical(input[[paste0(id, "_enabled")]], FALSE)) return(off)
      input[[id]] %||% initial
    }
    minimum_delta <- shiny::reactive(
      slider_value("network_resc_delta", .NETWORK_CRAP_DEFAULTS$delta_mcc, -Inf)
    )
    rank_cutoff <- shiny::reactive(
      slider_value("network_resc_quantile", .NETWORK_CRAP_DEFAULTS$rank_percentile, 0) / 100
    )
    contribution_cutoff <- shiny::reactive(
      slider_value("network_crap_cumulative", .NETWORK_CRAP_DEFAULTS$importance_percent, Inf) / 100
    )
    live_seed_state <- shiny::reactive({
      if (!use_live_crap()) return(NULL)
      .crap_seed_state(crap_evidence(), input$network_bug_id, minimum_delta())
    })
    live_scores <- shiny::reactive({
      if (!use_live_crap()) return(NULL)
      evidence <- crap_evidence()
      fractions <- coverage_options()$fractions
      coverage <- input$network_crap_seed_coverage
      .crap_network_scores(evidence, input$network_bug_id,
        rank_cutoff(), minimum_delta(), isTRUE(input$network_resc_both),
        min_seed_coverage = if (length(coverage) && coverage %in% names(fractions)) fractions[[coverage]],
        cumulative = contribution_cutoff(),
        seed_state = live_seed_state())
    })
    network_scores <- shiny::reactive({
      if (use_live_crap()) live_scores() else core$rescoring()
    })
    network_thresholds <- shiny::reactive(utils::modifyList(rescoringAll(), list(
      mcc = if (use_live_crap()) crap_evidence()$profile$MCC_threshold else rescoringAll()$mcc,
      delta_mcc = if (use_live_crap()) -Inf else minimum_delta(),
      quantile = if (use_live_crap()) 0 else rank_cutoff(),
      cumulative = if (use_live_crap()) Inf else contribution_cutoff(),
      both_subtypes = !use_live_crap() && isTRUE(input$network_resc_both)
    )))

    # Keep disabled controls' selections, enable controls that still apply
    shiny::observe({
      shinyjs::toggleClass("network_workspace", "network-controls-left",
        condition = identical(input$network_control_layout, "left"))
      rescored <- use_rescoring()
      features_visible <- !dyad_view() || isTRUE(input$network_dyad_features)
      shinyjs::toggleState("network_include_dyads", condition = !dyad_view())
      shinyjs::toggleClass("network_include_dyads_hint", "text-muted", condition = dyad_view())
      # Apply both restrictions together so changing views cannot re-enable
      # types without model-derived features. Preserve their selections.
      shinyjs::runjs(sprintf("{
        var group = document.getElementById(%s);
        if (group) group.querySelectorAll('input[type=checkbox]').forEach(function(input) {
          var supported = %s.indexOf(input.value) !== -1;
          input.disabled = !%s || !supported;
          var label = input.closest('label');
          label.classList.toggle('text-muted', input.disabled);
          label.title = !supported ? 'No model support for this feature type in the selected runs/species.' :
            (input.disabled ? 'Enable Show scoring features to select feature types.' : '');
        });
      }", jsonlite::toJSON(session$ns("network_feature_types"), auto_unbox = TRUE),
        jsonlite::toJSON(as.character(available_feature_types()), auto_unbox = FALSE),
        jsonlite::toJSON(features_visible, auto_unbox = TRUE)))
      shinyjs::toggleClass("network_feature_types_panel", "text-muted", condition = !features_visible)
      for (id in c("network_view", "network_resc_quantile", "network_resc_quantile_enabled",
                   "network_crap_cumulative", "network_crap_cumulative_enabled", "network_resc_both")) {
        shinyjs::toggleState(id, condition = rescored)
      }
      shinyjs::toggleState("network_dyad_features", condition = dyad_view())
      shinyjs::toggleState("network_dyad_members", condition = dyad_view())
      shinyjs::toggleState("network_top_dyads", condition = dyad_view())
      models <- if (rescored) {
        if (use_live_crap()) crap_evidence()$models else core$rescoring()$models
      }
      has_models <- rescored && any(normalize_species(models[["species"]]) %in%
                                     normalize_species(input$network_bug_id))
      shinyjs::toggleState("network_resc_delta", condition = has_models)
      shinyjs::toggleState("network_resc_delta_enabled", condition = has_models)
    })

    output$network_rescoring_note <- shiny::renderUI({
      if (identical(input$network_rescored, "yes") && !use_rescoring()) {
        shiny::tags$span(
          "The selected runs have no rescoring.",
          style = "font-size: 12px; color: #a33b52;"
        )
      }
    })

    output$network_crap_counts <- shiny::renderText({
      if (!use_live_crap()) return(NULL)
      scores <- live_scores()
      sprintf("%s qualifying feature rows · %s seed fits passed",
        format(nrow(scores$features), big.mark = ","),
        format(nrow(scores$models), big.mark = ","))
    })
    shiny::outputOptions(output, "network_crap_counts", suspendWhenHidden = FALSE)

    network_widget <- shiny::reactive({
      shiny::req(input$network_bug_id)
      show_dyads <- dyad_view()
      top_n <- input$network_top_n %||% 2L
      if (!show_dyads && !length(input$network_feature_types)) return(NULL)
      if (use_rescoring()) {
        makeDrugFeatureNetwork(
          NULL,
          input$network_bug_id,
          top_n = top_n,
          include_dyads = isTRUE(input$network_include_dyads),
          rescoring = network_scores(),
          view = if (show_dyads) "dyad" else "feature",
          show_features = isTRUE(input$network_dyad_features),
          show_members = isTRUE(input$network_dyad_members),
          feature_types = input$network_feature_types %||% character(),
          weighted_edges = isTRUE(input$network_weighted_edges),
          top_dyads = if (show_dyads) top_dyads(),
          thresholds = network_thresholds()
        )
      } else {
        makeDrugFeatureNetwork(
          core$topFeatures(),
          input$network_bug_id,
          top_n = top_n,
          include_dyads = isTRUE(input$network_include_dyads),
          feature_types = input$network_feature_types %||% character(),
          weighted_edges = isTRUE(input$network_weighted_edges)
        )
      }
    })

    link_count_text <- function() {
      counts <- attr(network_widget(), "link_counts") %||% c(shown = 0L, eligible = 0L)
      label <- if (dyad_view()) "drug-to-dyad" else "drug-to-feature"
      sprintf("Showing %s of %s eligible %s links",
        format(counts[["shown"]], big.mark = ","),
        format(counts[["eligible"]], big.mark = ","), label)
    }
    output$network_feature_link_count <- shiny::renderText({
      if (!dyad_view()) link_count_text()
    })
    output$network_dyad_link_count <- shiny::renderText({
      if (dyad_view()) link_count_text()
    })

    output$drug_feature_network <- networkD3::renderForceNetwork({
      shiny::req(input$network_bug_id)
      if (!dyad_view()) {
        shiny::validate(shiny::need(length(input$network_feature_types) > 0,
                                   "Please select at least one feature type."))
      }
      net <- network_widget()
      shiny::validate(shiny::need(!is.null(net), if (dyad_view()) {
        "No dyads match the current filters."
      } else {
        "No features match the selected types and filters."
      }))
      htmlwidgets::onRender(net, .NETWORK_LAYOUT_JS, data = list(
        reset = input$network_reset %||% 0,
        ready = identical(input$network_rescored, "no") &&
          isTRUE((input$network_top_n %||% 2L) == 2L) &&
          setequal(input$network_feature_types, names(SCALE_COLORS)) &&
          !isTRUE(input$network_include_dyads) && isTRUE(input$network_weighted_edges)
      ))
    })

    invisible(NULL)
  })
}
