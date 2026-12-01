#' AMR Shiny dashboard application
#'
#' Creates and returns a Shiny application for exploring antimicrobial
#' resistance data and machine learning model results.
#'
#' @param results_root File path to a folder holding amRml results: an amRdata
#'        ORB with amRml runs inside it (at `{orb}/amRml/{run}/`), or a folder
#'        of ORBs (such as the amRdata data folder). If `NULL` (default), the
#'        application opens the newest completed ORB found in BiocFileCache
#'        or nearby suite data directories,
#'        or the bundled demo when none are available. Other completed
#'        ORBs remain available in the dashboard's existing selectors; the latest
#'        ready model run per ORB is loaded by default.
#'        Must be an existing directory containing a readable ORB manifest
#'        and its metadata file. Extract ZIP archives before supplying a path.
#' @param amrdata_root File path to the root directory containing amRdata
#'        annotation parquets (e.g. `cluster_feature.parquet`,
#'        `gene_names.parquet`). If `NULL` (default), `~/amRdata/data` is used
#'        when present; otherwise annotation-based features are disabled.
#' @param auto_discover Look for completed ORBs when `results_root`
#'        is `NULL`. Searches `data/` in the working directory and
#'        `amRdata/data`, `amRml/data`, and `amRviz/data` under the working
#'        directory or its parent, plus `~/amRdata/data`. Visualization-only
#'        ORBs with ready amRviz results are also eligible. Set to `FALSE`
#'        to use the bundled demo explicitly.
#'
#' @return A Shiny application object
#' @export
#' @importFrom utils head write.csv
#' @importFrom shinyjs useShinyjs
#' @examples
#' if (interactive()) {
#'   app <- launchAMRDashboard()
#'   shiny::runApp(app)
#' }
launchAMRDashboard <- function(results_root = NULL,
                               amrdata_root = NULL, auto_discover = TRUE) {
  if (!is.logical(auto_discover) || length(auto_discover) != 1L || is.na(auto_discover)) {
    stop("`auto_discover` must be TRUE or FALSE.", call. = FALSE)
  }
  metadata_choices <- result_sources <- selected_sources <- default_species <- NULL
  if (is.null(results_root) && auto_discover) {
    orbs <- .completed_registered_orbs()
    if (nrow(orbs)) {
      results_root <- orbs$orb_dir[1]
      default_species <- orbs$dataset_id[1]
      choices <- .orb_choices(orbs)
      metadata_choices <- choices[match(orbs$metadata_path, choices)]
      result_sources <- .registered_result_sources(orbs)
      # Model-tab species selectors are populated from loaded results. Load
      # one latest run per ORB so every discovered species can be selected.
      selected_sources <- unname(result_sources[
        !duplicated(dirname(dirname(result_sources)))
      ])
      message("Opening newest completed ORB: ", orbs$label[1], " (", results_root,
        "). Other discovered ORBs are available in the dashboard selectors.")
    } else {
      message("No completed ORBs found; using the bundled demo.")
    }
  }
  if (!is.null(results_root)) {
    if (!is.character(results_root) || length(results_root) != 1L ||
        is.na(results_root) || !nzchar(trimws(results_root))) {
      stop("`results_root` must be a single non-empty directory path or NULL for automatic discovery.",
        call. = FALSE)
    }
    results_root <- path.expand(results_root)
    if (!file.exists(results_root)) {
      stop("`results_root` does not exist: ", results_root, call. = FALSE)
    }
    if (!dir.exists(results_root)) {
      if (grepl("[.]zip$", results_root, ignore.case = TRUE)) {
        stop("`results_root` is a ZIP archive. Extract it first, then supply the extracted ORB directory or its parent folder.",
          call. = FALSE)
      }
      stop("`results_root` must be a directory, not a file: ", results_root,
        call. = FALSE)
    }
    results_root <- normalizePath(results_root, winslash = "/", mustWork = TRUE)
    if (!nrow(.list_available_orbs(.find_orb_manifests(results_root)))) {
      stop("No readable ORB found under `results_root`: ", results_root,
        ". Supply an ORB directory or a folder containing ORBs, with a valid manifest and its metadata file.",
        call. = FALSE)
    }
  }
  # Default amrdata_root: ~/amRdata/data if it exists
  if (is.null(amrdata_root)) {
    default_amrdata <- file.path(path.expand("~"), "amRdata", "data")
    if (dir.exists(default_amrdata)) amrdata_root <- default_amrdata
  }
  # UI
  ui <- shiny::tagList(
    shinyjs::useShinyjs(),
    shiny::tags$head(shiny::includeCSS(system.file("app/www/style.css", package = "amRviz"))),
    shiny::tags$head(
      shiny::tags$style(shiny::HTML("
                      .innerbox {
                        /*border: 2px solid black;*/
                        box-shadow: 2px 2px 3px 3px #ccc;
                        margin: auto;
                        padding: 20px;
                      }

                      .bord {
                        margin: auto;
                        padding: 20px;
                      }

                      .lightblue-link{
                        color:#11aad9;
                      }

                      .iMargin{
                        margin: 5px;
                      }

                     a{
                        color: #141414;
                        text-decoration:none;
                      }


                      a:visited{
                        color:none;
                      }

                      .noDec{
                        color:white;
                        text-decoration:none;
                      }

                      .zoom:hover {
                        /*color:white;*/
                        transform: scale(1.3);
                      }

                      .note-box {
                        margin: auto;
                        margin-top: 10px;
                        margin-bottom: 10px;
                        width: 80%;
                        border: 1px solid #78adff;
                        padding: 10px;
                        background-color: #b7dceb;
                        border-radius: 5px;
                        text-align: center;
                      }

                      /* App header (title row, above nav tabs) */
                      .amr-app-header {
                        background-color: #2b2b2b;
                        padding: 14px 24px;
                        display: flex;
                        justify-content: space-between;
                        align-items: center;
                        border-bottom: 1px solid #3a3a3a;
                      }
                      .amr-app-header-title {
                        color: #ffffff;
                        font-weight: bold;
                        font-size: 26px;
                        letter-spacing: 1.5px;
                        font-family: sans-serif;
                      }
                      .amr-app-header-logo img {
                        height: 60px;
                        border-radius: 50%;
                      }

                      /* Navbar (tabs row) - dark theme matching app header */
                      .navbar {
                        background-color: #1a1a1a !important;
                        border: none !important;
                        margin-bottom: 0 !important;
                        min-height: 44px !important;
                        border-radius: 0 !important;
                      }
                      .navbar-default {
                        background-color: #1a1a1a !important;
                        border-color: #1a1a1a !important;
                      }
                      /* hide the empty brand spacer */
                      .navbar-brand {
                        display: none !important;
                      }
                      .navbar-nav > li > a {
                        color: #cccccc !important;
                        font-size: 14px !important;
                        padding: 13px 18px !important;
                        transition: background-color 0.2s, color 0.2s;
                      }
                      .navbar-nav > li > a:hover {
                        color: #ffffff !important;
                        background-color: #333333 !important;
                      }
                      .navbar-nav > li.active > a,
                      .navbar-nav > li.active > a:focus,
                      .navbar-nav > li.active > a:hover {
                        color: #ffffff !important;
                        background-color: #2b2b2b !important;
                        border-bottom: 3px solid #5b9bd5 !important;
                      }
                      .home-tab-icon {
                        font-size: 16px;
                      }
                    "))
    ),
    # App header: title row separate from the nav tabs
    shiny::tags$div(
      class = "amr-app-header",
      shiny::tags$div(
        class = "amr-app-header-title",
        "amRviz"
      ),
      shiny::tags$div(
        class = "amr-app-header-logo",
        shiny::tags$img(src = "www/logo.png", onerror = "this.style.display='none'")
      )
    ),
    shiny::navbarPage(
      id = "tabselected",
      selected = "home",
      title = "",
      header = shiny::uiOutput("orb_model_status"),
      # 2. Home icon tab (right of AMR dashboard)
      shiny::tabPanel(
        title = shiny::icon("home", class = "home-tab-icon"),
        value = "home",
        shiny::fluidPage(
          style = "max-width: 960px; margin: 0 auto; padding: 24px 16px;",

          # Overview & Features
          shiny::h3("Overview and Features",
            style = "font-weight: bold; margin-bottom: 12px;"
          ),
          shiny::tags$p("amRviz allows users to:"),
          shiny::tags$ul(
            style = "line-height: 2; margin-bottom: 16px;",
            shiny::tags$li("Explore AMR model performance across species, drugs, and drug classes."),
            shiny::tags$li("Compare predictive performance across molecular feature scales (gene, protein, domain, structure)."),
            shiny::tags$li("Identify key genomic features driving resistance predictions."),
            shiny::tags$li("Analyze model generalization across geography and time."),
            shiny::tags$li("Visualize and filter isolate metadata and model results interactively.")
          ),
          shiny::tags$p(
            style = "margin-bottom: 28px;",
            shiny::tags$em("amRviz is interactive, modular, and scalable for exploring AMR data and machine learning outputs.")
          ),

          # Workflow figure
          shiny::div(
            style = "text-align: center; margin-bottom: 32px;",
            shiny::tags$img(
              src = "www/amr_overview.png",
              style = "max-width: 70%; border-radius: 6px; box-shadow: 0 2px 10px rgba(0,0,0,0.12);",
              onerror = "this.style.display='none'"
            )
          ),
          shiny::tags$hr(),
          shiny::h2("amR: an R package suite to predict antimicrobial resistance in bacterial pathogens"),
          shiny::tags$p(
            shiny::tags$strong("Authors: "),
            "Evan P Brenner^, Abhirupa Ghosh^, Emily A Boyer, Charmie K Vang, Ethan P Wolfe, Alexander P McKim, Raymond L Lesiyon, David Mayer, Janani Ravi*."
          ),
          shiny::tags$p(
            "Department of Biomedical Informatics, Center for Health Artificial Intelligence, University of Colorado Anschutz, Aurora, CO 80045.",
            shiny::tags$span(style = "font-style: italic", " ^Co-primary authors contributing equally. *Corresponding author: janani.ravi@cuanschutz.edu")
          ),
          shiny::tags$p(
            shiny::tags$strong("Keywords: "),
            "antimicrobial resistance, machine learning, bacterial genomics, pangenomics, interpretable models, drug resistance prediction, multiscale features, R package"
          ),
          shiny::br(),
          shiny::h4("Abstract"),
          shiny::tags$strong("Motivation: "),
          shiny::tags$p("Identifying antimicrobial resistance (AMR) in bacterial pathogens is critical for diagnostics and treatment, but resistance is a complex trait arising from diverse mechanisms spanning multiple molecular scales. Existing computational approaches often function as black boxes and rarely explore cross-species or multi-drug patterns. We developed amR, an integrated R package suite providing a complete framework from bacterial genome sequences to interpretable AMR predictions, enabling identification of resistance mechanisms across species and drugs."),
          shiny::tags$strong("Results: "),
          shiny::tags$p("The amR suite contains three modular packages. amRdata interfaces with BV-BRC to download and process bacterial genomes with paired antimicrobial susceptibility testing data, constructs pangenomes, and extracts features at gene/protein cluster, protein domain, and structural variant scales, along with annotating protein clusters with Clusters of Orthologous Genes and ResFinder AMR-associated features. Data are stored in memory-efficient Parquet and DuckDB formats. amRml trains interpretable machine learning models per species-drug combination, calculates feature importance and comprehensive performance metrics, and provides rich ground for mechanism discovery. amRviz provides an interactive Shiny dashboard to explore metadata distributions, model performance across species and drugs, visualize top predictive AMR features, and analyze cross-model patterns (including across geographic/temporal strata). The suite has been applied to ESKAPE pathogens, achieving balanced accuracies above 0.80. With thousands of genomes, multi-scale features, and interpretable models, amR provides an accessible, comprehensive framework for AMR research."),
          shiny::tags$strong("Availability and implementation: "),
          shiny::tags$p(
            "amR is developed in R. We use Dockerized software for data curation and feature extraction, perform modeling with the tidymodels framework, and visualize results using Shiny. The suite is available at: ",
            shiny::tags$a(href = "https://github.com/JRaviLab/amR", "https://github.com/JRaviLab/amR"), "."
          ),
          shiny::tags$p(
            shiny::tags$strong("Contact: "),
            shiny::tags$a(href = "mailto:janani.ravi@cuanschutz.edu", "janani.ravi@cuanschutz.edu")
          ),
          shiny::tags$hr(),
        )
      ),
      # other tabs
      metadataUI("metadata"),
      modelPerfUI("model_perf"),
      featureImportanceUI("features"),
      crossModelComparisonUI("holdouts"),
      networkUI("network"),
      queryDataUI("query", source_ui = resultsSourceUI("source"))
    ),
    shiny::tags$footer(
      class = "footer",
      shiny::tags$div(
        "(c) JRaviLab 2026 | ",
        shiny::tags$a(href = "https://jravilab.github.io", "jravilab.github.io"),
        " | ",
        shiny::tags$a(href = "https://twitter.com/jravilab", "@jravilab"),
        " | janani.ravi@cuanschutz.edu |",
        shiny::tags$a(
          href = "https://docs.google.com/forms/d/e/1FAIpQLSdwFo5Wwt_t4WGthDGgc1EYhvvKagUEb3RiNLdsbnpDlYTk7Q/viewform?usp=dialog",
          shiny::icon("question-circle"),
          " Help Doc"
        )
      )
    ),
  )
  ## Server
  server <- function(input, output, session) {
    # Result folders chosen on the Query Data tab (user mode only).
    result_dirs <- resultsSourceServer("source", results_root,
      result_sources = result_sources, selected_sources = selected_sources)

    # ML results shared by the model tabs. `core` is a named list of reactive
    # accessors; each tab module fills its own selectors from it.
    core <- setupServerCore(results_root, result_dirs, default_species)

    # Metadata tab
    metadataServer("metadata", results_root, metadata_choices = metadata_choices)

    # Model Performance + Performance overview tabs (includes the bug/class/drug
    # cascading selector observers).
    modelPerfServer("model_perf", core)

    # Bug/Drug feature comparison tab
    featureImportanceServer("features", core, results_root, amrdata_root)

    # Model-holdouts tab
    crossModelComparisonServer("holdouts", core)

    # Drug-feature network tab
    networkServer("network", core, results_root)

    # Query data + top-features tables and CSV downloads
    queryDataServer("query", core)

    syncSpeciesSelection(input, session, core, metadata_choices %||%
      listMetadataSpecies(results_root), default_species)
  }

  # Register inst/app/www/ so images and CSS are served from the package
  shiny::addResourcePath(
    "www",
    system.file("app/www", package = "amRviz")
  )

  # Return the Shiny application object
  shiny::shinyApp(ui = ui, server = server)
}
