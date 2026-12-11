#' Metadata UI Tab
#' @param id Module id; must match the id passed to `metadataServer()`.
#' @return A tabPanel for metadata visualization
#' @keywords internal
metadataUI <- function(id) {
  ns <- shiny::NS(id)
  shiny::tabPanel(
    title = "Metadata",
    icon = shiny::icon("globe"),
    shiny::fluidPage(
      # Main Content Section
      shiny::column(
        width = 12,
        amr_select(
          ns("bug_metadata_id"),
          "Bug",
          choices = character(0),
          multiple = FALSE,
          selected = NULL
        )
      ),
      shiny::fluidRow(
        # Quick Stats Section
        shiny::column(
          width = 12,
          shiny::div(
            class = "quick-stats-container",
            style = "padding: 10px; margin-bottom: 20px; border: 1px solid lightgray; border-radius: 5px;",
            shiny::uiOutput(ns("quick_metadata_stats"))
          )
        )
      ),
      shiny::fluidRow(
        shiny::column(
          width = 6,
          shiny::div(
            class = "plot-container",
            shiny::div(
              class = "plot-header",
              style = "text-align: center; font-family: 'Arial', sans-serif; font-size: 14px; margin-top: 8px; margin-bottom: 8px;",
              "AMR phenotypes by drug"
            ),
            tabBox(
              id = ns("phenotype_tabset"),
              width = 12,
              shiny::tabPanel("Genomes tested", styledBox(ns("resistance_vs_susceptible_ui"))),
              shiny::tabPanel("% resistant by drug", styledBox(ns("resistance_by_drug_ui"))),
              shiny::tabPanel("% resistant by drug class", styledBox(ns("resistance_by_class_ui")))
            )
          )
        ),
        shiny::column(
          width = 6,
          shiny::div(
            class = "plot-container",
            shiny::div(
              class = "plot-header",
              style = "text-align: center; font-family: 'Arial', sans-serif; font-size: 14px; margin-top: 8px; margin-bottom: 8px;",
              "Where and when genomes were collected"
            ),
            tabBox(
              id = ns("geo_tabset"),
              width = 12,
              shiny::tabPanel("Map", styledBox(ns("geo_isolate_plot_ui"))),
              shiny::tabPanel("By country and year", styledBox(ns("country_year_ui")))
            )
          )
        )
      ),
      shiny::fluidRow(
        shiny::column(
          width = 6,
          shiny::div(
            class = "plot-container",
            shiny::div(
              class = "plot-header",
              style = "text-align: center; font-family: 'Arial', sans-serif; font-size: 14px; margin-top: 8px; margin-bottom: 8px;",
              "AMR phenotypes over time"
            ),
            tabBox(
              id = ns("time_tabset"),
              width = 12,
              shiny::tabPanel("All drugs", styledBox(ns("r_s_across_time_ui"))),
              shiny::tabPanel("% resistant by drug and year", styledBox(ns("drug_year_ui")))
            )
          )
        ),
        shiny::column(
          width = 6,
          shiny::div(
            class = "plot-container",
            shiny::uiOutput(ns("isolation_source_header")),
            tabBox(
              id = ns("isolation_source_tabset"),
              width = 12,
              shiny::tabPanel(
                "Isolation sources",
                styledBox(ns("isolation_source_ui"))
              ),
              shiny::tabPanel(
                "Hosts",
                styledBox(ns("host_isolate_plot_ui"))
              )
            )
          )
        )
      ),
      shiny::fluidRow(
        shiny::column(
          width = 6,
          shiny::div(
            class = "plot-container",
            shiny::div(
              class = "plot-header",
              style = "text-align: center; font-family: 'Arial', sans-serif; font-size: 14px; margin-top: 8px; margin-bottom: 8px;",
              "Multidrug resistance"
            ),
            styledBox(ns("mdr_ui"))
          )
        ),
        shiny::column(
          width = 6,
          shiny::div(
            class = "plot-container",
            shiny::div(
              class = "plot-header",
              style = "text-align: center; font-family: 'Arial', sans-serif; font-size: 14px; margin-top: 8px; margin-bottom: 8px;",
              "Most common resistance profiles"
            ),
            styledBox(ns("profiles_ui"))
          )
        )
      ),
      shiny::fluidRow(
        shiny::column(
          width = 12,
          shiny::div(
            class = "plot-container",
            shiny::div(
              class = "plot-header",
              style = paste0(
                "text-align: center; font-family: 'Arial', sans-serif;",
                " font-size: 14px; margin-top: 10px; margin-bottom: 8px;"
              ),
              paste(
                "Resistance flow:",
                "phenotype -> drug class -> drug ->",
                "country -> host -> isolation source"
              )
            ),
            shiny::fluidRow(
              style = "padding: 0 10px;",
              shiny::column(
                width = 8,
                shiny::selectInput(
                  inputId = ns("metadata_sankey_classes"),
                  label = shiny::tags$label(
                    "Drug classes (top 3 by default) - the flow colors come from the drug classes",
                    style = "font-size: 13px;"
                  ),
                  choices = NULL,
                  selected = NULL,
                  multiple = TRUE,
                  selectize = TRUE,
                  width = "100%"
                )
              ),
              shiny::column(
                width = 4,
                shiny::sliderInput(
                  inputId = ns("metadata_sankey_countries"),
                  label = shiny::tags$label(
                    "Countries shown by name (the rest are grouped by continent)",
                    style = "font-size: 13px;"
                  ),
                  min = 1, max = 30, value = 8, step = 1, width = "100%"
                ),
                shiny::radioButtons(
                  inputId = ns("metadata_sankey_drug_labels"),
                  label = shiny::tags$label(
                    "Drug and class labels",
                    style = "font-size: 13px;"
                  ),
                  choices = c("Short names" = "short", "Codes only" = "codes"),
                  selected = "short",
                  inline = TRUE
                )
              )
            ),
            shinycssloaders::withSpinner(
              networkD3::sankeyNetworkOutput(
                ns("metadata_sankey"),
                height = "550px"
              )
            )
          )
        )
      )
    )
  )
}
