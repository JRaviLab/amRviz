# Model Performance tab: cascading selectors, boxplots, and MCC overview heatmaps.

#' Model Performance tab server
#'
#' @param id Module id; must match the id passed to `modelPerfUI()`.
#' @param core Shared data from setupServerCore().
#' @return NULL, invisibly.
#' @keywords internal
#' @noRd
modelPerfServer <- function(id, core) {
  shiny::moduleServer(id, function(input, output, session) {
    # Species choices come from the loaded ML results.
    shiny::observe({
      choices <- core$available_species()
      shiny::updateSelectizeInput(session, "bug_perf_id",
        choices = choices, selected = if (length(choices)) choices[[1]] else NULL
      )
    })

    # Every plot uses the same species selection, including the overview plots.
    selected_data <- shiny::reactive({
      data <- core$queryData()
      if (!nrow(data)) return(data)
      data[normalize_species(data$species) %in%
        normalize_species(input$bug_perf_id), , drop = FALSE]
    })

    # Refresh the drug-class dropdown to classes present for the selected bug.
    shiny::observeEvent(input$bug_perf_id, {
      shiny::req(input$bug_perf_id, nrow(core$queryData()) > 0L)
      data <- core$queryData() |>
        dplyr::filter(
          normalize_species(.data$species) %in%
            normalize_species(input$bug_perf_id)
        ) |>
        dplyr::filter(is.na(.data$strat_label) | !nzchar(.data$strat_label))
      drug_class_vec <- data |>
        dplyr::filter(.data$drug_label == "drug_class") |>
        dplyr::pull(.data$drug_or_class) |>
        unique() |>
        sort()

      shiny::updateSelectInput(
        session,
        inputId  = "drug_class_perf_id",
        choices  = c("all", drug_class_vec),
        selected = "all"
      )
    })

    # Refresh the drug dropdown; restrict via metadata class -> drug mapping unless "all".
    shiny::observeEvent(list(input$drug_class_perf_id, input$bug_perf_id), {
      shiny::req(input$drug_class_perf_id, nrow(core$queryData()) > 0L)
      base_data <- core$queryData() |>
        dplyr::filter(
          normalize_species(.data$species) %in%
            normalize_species(input$bug_perf_id)
        ) |>
        dplyr::filter(is.na(.data$strat_label) | !nzchar(.data$strat_label))
      drug_vec <- base_data |>
        dplyr::filter(.data$drug_label == "drug") |>
        dplyr::pull(.data$drug_or_class) |>
        unique() |>
        sort()

      if (input$drug_class_perf_id != "all") {
        sp_codes <- normalize_species(input$bug_perf_id)
        meta_paths <- core$queryData() |>
          dplyr::filter(normalize_species(.data$species) %in% sp_codes) |>
          dplyr::pull(.data$metadata_path) |>
          unique()
        meta <- dplyr::bind_rows(lapply(
          meta_paths[!is.na(meta_paths)], .read_parquet_safe,
          verbose = FALSE
        ))
        if (nrow(meta) && all(c("class_abbr", "drug_abbr") %in% names(meta))) {
          drugs_in_class <- meta |>
            dplyr::filter(.data$class_abbr %in% input$drug_class_perf_id) |>
            dplyr::pull(.data$drug_abbr) |>
            unique()
          drug_vec <- intersect(drug_vec, drugs_in_class)
        }
        shiny::updateSelectInput(
          session,
          inputId  = "drug_perf_id",
          choices  = drug_vec,
          selected = if (length(drug_vec)) drug_vec[1] else NULL
        )
      } else {
        shiny::updateSelectInput(
          session,
          inputId = "drug_perf_id",
          choices = drug_vec,
          selected = if ("GEN" %in% drug_vec) {
            "GEN"
          } else if (length(drug_vec)) {
            drug_vec[1]
          } else {
            NULL
          }
        )
      }
    })

    # Scale choices: the molecular scales present in the loaded results.
    shiny::observe({
      choices <- .scale_choices(unique(core$queryData()[["feature_type"]]))
      shiny::updateSelectInput(session, "model_scale",
        choices = choices, selected = choices
      )
    })

    output$model_perfomance_plot <- plotly::renderPlotly({
      makeModelPerformancePlot(
        selected_data(),
        input$bug_perf_id,
        input$model_scale,
        input$data_type,
        input$model_metrics,
        input$drug_class_perf_id,
        input$drug_perf_id
      )
    })

    output$mcc_strip_plot <- plotly::renderPlotly({
      makeMCCStripPlot(
        selected_data(),
        selected_drug_class = input$drug_class_perf_id,
        selected_drug       = input$drug_perf_id
      )
    })

    output$mcc_heatmap <- plotly::renderPlotly({
      makeMCCHeatmap(
        selected_data(),
        selected_drug_class = input$drug_class_perf_id
      )
    })

    invisible(NULL)
  })
}
