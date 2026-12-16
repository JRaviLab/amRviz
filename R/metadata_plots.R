# Metadata tab data prep and visualizations, shared by the dashboard and
# exportAMRVisualizations().
#
# Each plot draws one table, built by a function in the "Tables" section
# below (metadataSummary(), metadataAvailability(), metadataByCountry(),
# metadataByYear(), metadataByHost(), metadataBySource(), metadataSankey()).
# One metadata row is one genome tested against one drug, so a table counts
# either genomes or genome-drug records, and its columns say which.


#' Styled summary-statistic card
#'
#' @param title Caption shown beneath the value.
#' @param value Value (string or tag) shown prominently.
#' @param icon_name Font Awesome icon name.
#' @param bg_color Background color.
#' @param text_color Text color (default "white").
#' @return A shiny `div` styled as a stat card.
#' @keywords internal
#' @noRd
quickStatBox <- function(title, value, icon_name, bg_color,
                         text_color = "white") {
  shiny::div(
    style = glue::glue("
      background-color: {bg_color};
      color: {text_color};
      padding: 10px 14px;
      margin: 4px 3px;
      border-radius: 10px;
      box-shadow: 0 2px 6px rgba(0,0,0,0.12);
      display: flex;
      justify-content: space-between;
      align-items: center;
      min-height: 55px;
      font-family: sans-serif;
    "),
    shiny::div(
      shiny::div(
        style = "font-size: 18px; font-weight: bold; line-height: 1.2;",
        value
      ),
      shiny::div(
        style = "font-size: 11px; margin-top: 3px; opacity: 0.9;",
        title
      )
    ),
    shiny::div(
      style = "font-size: 24px; opacity: 0.4;",
      shiny::icon(icon_name)
    )
  )
}


#' Summary statistic cards for the metadata tab
#'
#' Draws metadataSummary(): totals (records, genomes, drugs, classes,
#' resistant and susceptible records) and the top-5 drugs, classes, and
#' countries.
#'
#' @param data Metadata tibble (one row per genome-drug record).
#' @return A shiny `tagList` of stat cards.
#' @keywords internal
#' @noRd
makeQuickStats <- function(data) {
  s <- metadataSummary(data)
  top_list <- function(x) {
    shiny::tags$span(
      style = "font-size:11px; line-height:1.5;",
      shiny::HTML(paste(x, collapse = "<br/>"))
    )
  }
  summary_paragraph <- shiny::tags$p(
    style = "font-weight: bold; padding: 4px 4px 4px; font-family: sans-serif; font-size: 14px;",
    stringr::str_glue("Data summary for {stringr::str_to_sentence(s$species)}")
  )
  shiny::tagList(
    summary_paragraph,
    shiny::fluidRow(
      shiny::column(4, quickStatBox("Genome-drug records", s$records, "database", "#3c5a6f")),
      shiny::column(4, quickStatBox("Unique genomes", s$genomes, "dna", "#7aab6e")),
      shiny::column(4, quickStatBox("Drugs tested", s$drugs, "pills", "#9b7fba"))
    ),
    shiny::fluidRow(
      shiny::column(4, quickStatBox("Resistant records", s$resistant_records, "virus", PHENOTYPE_COLORS[["Resistant"]])),
      shiny::column(4, quickStatBox("Susceptible records", s$susceptible_records, "shield-halved", PHENOTYPE_COLORS[["Susceptible"]])),
      shiny::column(4, quickStatBox("Drug classes", s$drug_classes, "layer-group", "#8b6b7a"))
    ),
    shiny::fluidRow(
      shiny::column(4, quickStatBox("Top 5 drugs", top_list(s$top_drugs), "star", "#4e9a9a")),
      shiny::column(4, quickStatBox("Top 5 drug classes", top_list(s$top_drug_classes), "list", "#6a6f4e")),
      shiny::column(4, quickStatBox("Top 5 countries", top_list(s$top_countries), "globe", "#d4735e"))
    )
  )
}


#' Shared look for the metadata bar and line charts
#'
#' @param x_text_size Font size of the x-axis labels; the per-drug charts use a
#'   smaller one so their ~40 drug names fit at 45 degrees.
#' @keywords internal
#' @noRd
.metadata_theme <- function(x_text_size = 10) {
  ggplot2::theme_bw() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = x_text_size),
      axis.text.y = ggplot2::element_text(size = 10),
      legend.title = ggplot2::element_text(size = 12),
      legend.text = ggplot2::element_text(size = 10),
      axis.title = ggplot2::element_text(size = 10)
    )
}


#' Stacked bar of genomes tested per drug, by phenotype
#'
#' @param data Output of metadataAvailability().
#' @return A plotly stacked bar chart.
#' @keywords internal
#' @noRd
makeDataAvailabilityPlot <- function(data) {
  if (is.null(data) || !nrow(data)) {
    return(plotly_placeholder("No phenotype data"))
  }
  g <- ggplot2::ggplot(
    data,
    ggplot2::aes(
      x = .data$drug_abbr,
      y = .data$genomes,
      color = .data$phenotype,
      fill = .data$phenotype,
      text = paste0(
        "Drug: ", .name_with_abbr(.data$drug, .data$drug_abbr),
        "<br>Phenotype: ", .data$phenotype,
        "<br>Genomes: ", .data$genomes
      )
    )
  ) +
    ggplot2::geom_col() +
    ggplot2::scale_fill_manual(values = PHENOTYPE_COLORS, na.value = "gray70") +
    ggplot2::scale_color_manual(values = PHENOTYPE_COLORS, na.value = "gray70") +
    .metadata_theme(x_text_size = 9) +
    ggplot2::labs(
      x = "Drug", y = "No. of genomes",
      color = "AMR phenotype", fill = "AMR phenotype"
    )
  plotly::ggplotly(g, tooltip = "text")
}


#' World choropleth of genomes by country
#'
#' @param data Output of metadataByCountry().
#' @return A plotly choropleth map.
#' @keywords internal
#' @noRd
makeGeoChloroPlot <- function(data) {
  data <- data[!is.na(data$iso3), , drop = FALSE]
  if (!nrow(data)) {
    return(plotly_placeholder("No country data"))
  }
  plotly::plot_ly(
    data = data,
    type = "choropleth",
    locations = ~iso3,
    z = ~genomes,
    text = ~ paste0(
      country, "<br>Genomes: ", genomes, "<br>Genome-drug records: ", records
    ),
    hoverinfo = "text",
    colorscale = list(
      c(0, "#fdf3e6"),
      c(0.25, "#f0d3a5"),
      c(0.5, "#e2ad6a"),
      c(0.75, "#d4872a"),
      c(1, "#9a5e1c")
    ),
    marker = list(line = list(width = 0.5, color = "white"))
  ) |>
    plotly::colorbar(title = list(text = "No. of genomes", font = list(size = 14))) |>
    plotly::layout(
      geo = list(
        projection = list(type = "natural earth"),
        showcoastlines = TRUE,
        showland = TRUE,
        landcolor = "lightgrey"
      ),
      font = list(size = 14)
    )
}


#' Resistant and susceptible records per collection year
#'
#' @param data Output of metadataByYear().
#' @param amr_drug Drug to title the plot with, or "all".
#' @return A plotly line/point time series.
#' @keywords internal
#' @noRd
makeTimeSeriesAMRPlot <- function(data, amr_drug) {
  if (is.null(data) || !nrow(data)) {
    return(plotly_placeholder("No collection years recorded"))
  }
  title <- if (identical(amr_drug, "all")) {
    "AMR phenotypes by collection year"
  } else {
    stringr::str_glue("AMR phenotypes by collection year for {amr_drug}")
  }
  g <- ggplot2::ggplot(
    data,
    ggplot2::aes(
      x = .data$year,
      y = .data$records,
      colour = .data$phenotype,
      text = paste0(
        "Year: ", .data$year,
        "<br>Phenotype: ", .data$phenotype,
        "<br>Genome-drug records: ", .data$records
      )
    )
  ) +
    ggplot2::geom_line(ggplot2::aes(group = .data$phenotype)) +
    ggplot2::geom_point(alpha = 0.6) +
    ggplot2::scale_color_manual(values = PHENOTYPE_COLORS, na.value = "gray70") +
    ggplot2::labs(
      title = title, x = "Collection year", y = "Genome-drug records",
      colour = "AMR phenotype"
    ) +
    .metadata_theme()
  plotly::ggplotly(g, tooltip = "text")
}


#' Stacked bar of records per drug, by host
#'
#' @param data Output of metadataByHost().
#' @return A plotly stacked bar chart.
#' @keywords internal
#' @noRd
makeHostIsolatePlot <- function(data) {
  if (is.null(data) || !nrow(data)) {
    return(plotly_placeholder("No hosts recorded"))
  }
  g <- ggplot2::ggplot(
    data,
    ggplot2::aes(
      x = .data$drug_abbr,
      y = .data$records,
      fill = .data$host,
      text = paste0(
        "Drug: ", .name_with_abbr(.data$drug, .data$drug_abbr),
        "<br>Host: ", .data$host,
        "<br>Genome-drug records: ", .data$records
      )
    )
  ) +
    ggplot2::geom_col(position = "stack") +
    ggplot2::scale_fill_manual(
      values = meta_palette(length(unique(data$host))), na.value = "gray70"
    ) +
    .metadata_theme(x_text_size = 9) +
    ggplot2::labs(x = "Drug", y = "Genome-drug records", fill = "Host")
  plotly::ggplotly(g, tooltip = "text")
}


#' Stacked bar of records per drug, by isolation source
#'
#' @param data Output of metadataBySource().
#' @return A plotly stacked bar chart.
#' @keywords internal
#' @noRd
makeIsolationSourcesPlot <- function(data) {
  if (is.null(data) || !nrow(data)) {
    return(plotly_placeholder("No isolation sources recorded"))
  }
  sources <- levels(data$source)
  named <- setdiff(sources, c("other", "not recorded"))
  colors <- c(
    stats::setNames(meta_palette(length(named)), named),
    other = "#b5b5b5", `not recorded` = "#e0e0e0"
  )
  g <- ggplot2::ggplot(
    data,
    ggplot2::aes(
      x = .data$drug_abbr,
      y = .data$records,
      fill = .data$source,
      text = paste0(
        "Drug: ", .name_with_abbr(.data$drug, .data$drug_abbr),
        "<br>Source: ", .data$source,
        "<br>Genome-drug records: ", .data$records
      )
    )
  ) +
    ggplot2::geom_col(position = "stack") +
    ggplot2::scale_fill_manual(
      values = colors[sources],
      labels = stringr::str_trunc(sources, width = 24)
    ) +
    .metadata_theme(x_text_size = 9) +
    ggplot2::labs(x = "Drug", y = "Genome-drug records", fill = "Isolation source")
  plotly::ggplotly(g, tooltip = "text")
}


#' Multi-tier resistance-flow Sankey
#'
#' Draws metadataSankey(): phenotype -> drug class -> antibiotic -> country ->
#' host -> isolation source.
#'
#' @param data Metadata tibble (one row per genome-drug record).
#' @param drug_classes Drug classes to keep (NULL = top `max_classes` by count).
#' @param max_classes Number of top drug classes to keep when none are given.
#' @param top_countries Number of countries shown by name; the rest are
#'   grouped by continent.
#' @param drug_labels "short" for shortened drug and class names with their
#'   codes, or "codes" for the codes alone.
#' @return A `networkD3` sankeyNetwork widget, or NULL when there is nothing to
#'   draw.
#' @keywords internal
#' @noRd
makeMetadataSankey <- function(data, drug_classes = NULL,
                               max_classes = 3, top_countries = 8,
                               drug_labels = "short") {
  flow <- metadataSankey(
    data, drug_classes, max_classes, top_countries, drug_labels
  )
  if (is.null(flow)) {
    return(NULL)
  }
  # networkD3 keeps only a group's first word when picking its color, so the
  # groups go in with no spaces.
  key <- function(x) gsub("\\s+", "_", x)
  nodes <- as.data.frame(flow$nodes)
  nodes$group <- key(nodes$group)
  links <- data.frame(
    source = match(flow$links$from, nodes$id) - 1,
    target = match(flow$links$to, nodes$id) - 1,
    value = flow$links$records,
    group = key(flow$links$drug_class)
  )

  # Sankey-specific muted palette. Resistant and Susceptible take the phenotype
  # colours the other plots use; the class colors are deliberately lower-
  # saturation than META_COLORS so the translucent link bands don't read as
  # bright pastels at the Sankey's default opacity.
  class_palette <- c(
    "#7a8a9b", # muted slate blue
    "#c4a991", # dusty peach
    "#9ab18a", # sage green
    "#a99c8f", # warm taupe
    "#8b6b7a", # mauve
    "#4e9a9a", # teal
    "#c4a35a", # mustard
    "#9b7fba", # dusty purple
    "#d4735e", # terracotta
    "#6a6f4e" # olive
  )
  # A fixed color for every group, so changing the classes, countries or
  # labels shown never reshuffles them. Each class keeps its place among all
  # the species' classes.
  domain <- key(c("Resistant", "Susceptible", flow$classes, .SANKEY_NEUTRAL))
  colors <- c(
    PHENOTYPE_COLORS[["Resistant"]], PHENOTYPE_COLORS[["Susceptible"]],
    rep_len(class_palette, length(flow$classes)), "#b8b8b8"
  )
  json <- function(x) paste0('["', paste(x, collapse = '","'), '"]')
  colour_scale <- networkD3::JS(paste0(
    "d3.scaleOrdinal().domain(", json(domain), ").range(", json(colors),
    ").unknown('#b8b8b8')"
  ))

  networkD3::sankeyNetwork(
    Links = links,
    Nodes = nodes,
    Source = "source",
    Target = "target",
    Value = "value",
    NodeID = "label",
    NodeGroup = "group",
    LinkGroup = "group",
    colourScale = colour_scale,
    fontSize = 12,
    nodeWidth = 25,
    sinksRight = FALSE
  )
}


#' Share of resistant, intermediate and susceptible results per group
#'
#' Horizontal bars filled to 100%, most resistant on top. The resistant part
#' starts at 0%, so its length reads straight off the axis.
#'
#' @param data Output of metadataResistance().
#' @param unit What `total` counts, for the hover text and axis
#'   ("genome-drug records" or "genomes").
#' @param top_n Number of groups shown, by `total`.
#' @return A plotly horizontal bar chart.
#' @keywords internal
#' @noRd
makeResistanceSharePlot <- function(data, unit = "genome-drug records",
                                    top_n = 30) {
  if (is.null(data) || !nrow(data)) {
    return(plotly_placeholder("No phenotype data"))
  }
  shown <- utils::head(data[order(-data$total), , drop = FALSE], top_n)
  shown$label <- .name_with_abbr(shown$label, shown$abbr)
  order <- shown$label[order(shown$pct_resistant, shown$total)]
  long <- tidyr::pivot_longer(
    shown, c("resistant", "intermediate", "susceptible"),
    names_to = "phenotype", values_to = "n"
  ) |>
    dplyr::filter(.data$n > 0) |>
    dplyr::mutate(
      phenotype = factor(
        stringr::str_to_sentence(.data$phenotype),
        levels = c("Susceptible", "Intermediate", "Resistant")
      ),
      share = .data$n / .data$total,
      label = factor(.data$label, levels = order)
    )
  g <- ggplot2::ggplot(
    long,
    ggplot2::aes(
      x = .data$share,
      y = .data$label,
      fill = .data$phenotype,
      text = paste0(
        .data$label,
        "<br>", .data$phenotype, ": ", .data$n, " of ", .data$total,
        " ", unit, " (", round(100 * .data$share), "%)"
      )
    )
  ) +
    ggplot2::geom_col(width = 0.75) +
    ggplot2::scale_x_continuous(
      labels = function(x) paste0(round(100 * x), "%"),
      breaks = seq(0, 1, 0.25), expand = c(0, 0)
    ) +
    ggplot2::scale_fill_manual(values = PHENOTYPE_COLORS, drop = TRUE) +
    .metadata_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 0, hjust = 0.5)) +
    ggplot2::labs(x = paste("Share of", unit), y = NULL, fill = "AMR phenotype")
  plotly::ggplotly(g, tooltip = "text") |>
    plotly::layout(legend = list(traceorder = "reversed"))
}


#' Rows x collection years heatmap, shared by the two metadata heatmaps
#'
#' Years sit at evenly spaced positions (labeled by year), so a gap in the
#' years doesn't stretch the plot, and plotly can't read them as numbers.
#' Cells with no data are blank. With more than `max_labeled_years` years the
#' numbers in the cells are left to the hover text, and about 20 years are
#' labeled on the axis.
#'
#' @param rows Row of each cell (a factor: its levels give the order, bottom
#'   to top).
#' @param years Year of each cell.
#' @param value Color value of each cell.
#' @param label Number written in each cell.
#' @param hover Hover text of each cell.
#' @param colorbar,colorscale,zmin,zmax Passed to plotly.
#' @param max_labeled_years Most years whose cells still show their number.
#' @return A plotly heatmap.
#' @keywords internal
#' @noRd
.year_heatmap <- function(rows, years, value, label, hover, colorbar,
                          colorscale, zmin = NULL, zmax = NULL,
                          max_labeled_years = 25) {
  row_levels <- levels(droplevels(rows))
  year_levels <- sort(unique(years))
  shape <- c(length(row_levels), length(year_levels))
  idx <- cbind(match(as.character(rows), row_levels), match(years, year_levels))
  z <- matrix(NA_real_, shape[1], shape[2])
  text <- matrix("", shape[1], shape[2])
  tip <- matrix("", shape[1], shape[2])
  z[idx] <- value
  text[idx] <- as.character(label)
  tip[idx] <- hover
  if (length(year_levels) > max_labeled_years) text[] <- ""
  ticks <- seq(1, length(year_levels), by = ceiling(length(year_levels) / 20))
  plotly::plot_ly(
    x = seq_along(year_levels), y = seq_along(row_levels), z = z,
    type = "heatmap", zmin = zmin, zmax = zmax, xgap = 1, ygap = 1,
    colorscale = colorscale, colorbar = colorbar,
    text = text, texttemplate = "%{text}", textfont = list(size = 10),
    hovertext = tip, hoverinfo = "text"
  ) |>
    plotly::layout(
      xaxis = list(
        title = "Collection year", tickmode = "array",
        tickvals = ticks, ticktext = year_levels[ticks],
        tickangle = -45, showgrid = FALSE, zeroline = FALSE
      ),
      yaxis = list(
        title = "", tickmode = "array",
        tickvals = seq_along(row_levels), ticktext = row_levels,
        showgrid = FALSE, zeroline = FALSE
      ),
      plot_bgcolor = "#ffffff"
    )
}


#' Heatmap of the share of resistant records per drug and year
#'
#' @param data Output of metadataDrugYear().
#' @return A plotly heatmap: color is the share resistant, from susceptible
#'   blue to resistant amber, and each cell shows its number of records.
#'   Years with no records for a drug are blank.
#' @keywords internal
#' @noRd
makeDrugYearHeatmap <- function(data) {
  if (is.null(data) || !nrow(data) || dplyr::n_distinct(data$year) < 2) {
    return(plotly_placeholder("Too few collection years recorded"))
  }
  lookup <- dplyr::distinct(data, .data$drug, .data$drug_abbr)
  drug <- factor(
    .name_with_abbr(data$drug, data$drug_abbr),
    levels = .name_with_abbr(
      levels(data$drug),
      lookup$drug_abbr[match(levels(data$drug), lookup$drug)]
    )
  )
  .year_heatmap(
    rows = drug, years = data$year, value = data$pct_resistant,
    label = data$total,
    hover = paste0(
      drug, ", ", data$year,
      "<br>Resistant: ", data$resistant, " of ", data$total,
      " genome-drug records (", round(100 * data$pct_resistant), "%)"
    ),
    colorbar = list(title = "% resistant", tickformat = ".0%"),
    colorscale = list(
      c(0, PHENOTYPE_COLORS[["Susceptible"]]),
      c(0.5, "#f4f1ea"),
      c(1, PHENOTYPE_COLORS[["Resistant"]])
    ),
    zmin = 0, zmax = 1
  )
}


#' Heatmap of genomes per country and collection year
#'
#' @param data Output of metadataCountryYear().
#' @return A plotly heatmap of genome counts; each cell shows its count.
#' @keywords internal
#' @noRd
makeCountryYearHeatmap <- function(data) {
  if (is.null(data) || !nrow(data) ||
    dplyr::n_distinct(data$year) < 2 || dplyr::n_distinct(data$country) < 2) {
    return(plotly_placeholder("Too few countries or years recorded"))
  }
  .year_heatmap(
    rows = data$country, years = data$year, value = data$genomes,
    label = data$genomes,
    hover = paste0(data$country, ", ", data$year, "<br>Genomes: ", data$genomes),
    colorbar = list(title = "Genomes"),
    colorscale = list(c(0, "#fdf3e6"), c(0.5, "#e2ad6a"), c(1, "#9a5e1c"))
  )
}


#' Bar chart of genomes by number of resistant drug classes
#'
#' @param data Output of metadataMdr().
#' @return A plotly bar chart colored by `group` (fewer than 2 classes, 2, or 3
#'   or more), with the share resistant to 2 or more, and to 3 or more, in the
#'   title.
#' @keywords internal
#' @noRd
makeMdrPlot <- function(data) {
  if (is.null(data) || !nrow(data) || !sum(data$genomes)) {
    return(plotly_placeholder("No resistant-class counts recorded"))
  }
  groups <- .mdr_groups()
  total <- sum(data$genomes)
  pct <- function(min_classes) {
    round(100 * sum(data$genomes[data$classes >= min_classes]) / total)
  }
  g <- ggplot2::ggplot(
    data,
    ggplot2::aes(
      x = factor(.data$classes),
      y = .data$genomes,
      fill = .data$group,
      text = paste0(
        "Resistant to ", .data$classes, " drug class",
        ifelse(.data$classes == 1, "", "es"),
        "<br>Genomes: ", .data$genomes
      )
    )
  ) +
    ggplot2::geom_col(width = 0.8) +
    ggplot2::scale_fill_manual(
      values = stats::setNames(MDR_COLORS[names(groups)], groups),
      drop = FALSE
    ) +
    .metadata_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 0, hjust = 0.5)) +
    ggplot2::labs(
      title = sprintf(
        paste(
          "%d%% of %s genomes resist %d or more drug classes",
          "(%d%% resist %d or more)"
        ),
        pct(.MDR_MIN_CLASSES), format(total, big.mark = ","), .MDR_MIN_CLASSES,
        pct(.MDR_STANDARD_CLASSES), .MDR_STANDARD_CLASSES
      ),
      x = "Number of drug classes resistant to", y = "Genomes", fill = NULL
    )
  plotly::ggplotly(g, tooltip = "text") |>
    plotly::layout(legend = list(orientation = "h", y = -0.25))
}


#' Bar chart of the most common resistance profiles
#'
#' @param data Output of metadataProfiles().
#' @return A plotly horizontal bar chart, most common profile on top.
#' @keywords internal
#' @noRd
makeProfilesPlot <- function(data) {
  if (is.null(data) || !nrow(data)) {
    return(plotly_placeholder("No resistance profiles recorded"))
  }
  data$profile <- factor(data$profile, levels = rev(data$profile))
  g <- ggplot2::ggplot(
    data,
    ggplot2::aes(
      x = .data$genomes,
      y = .data$profile,
      text = paste0(
        "Resistant to: ", .data$profile,
        "<br>Drug classes: ", .data$classes,
        "<br>Genomes: ", .data$genomes
      )
    )
  ) +
    ggplot2::geom_col(fill = PHENOTYPE_COLORS[["Resistant"]], width = 0.75) +
    .metadata_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 0, hjust = 0.5)) +
    ggplot2::labs(x = "Genomes", y = "Resistant drug classes")
  plotly::ggplotly(g, tooltip = "text")
}


# ---- Reading metadata ----

#' List the species that have metadata
#'
#' The ORBs whose manifests are found under `results_root` (species and
#' metadata file from each manifest). Without `results_root`, the packaged demo
#' ORB.
#'
#' @param results_root User results root, or NULL for the packaged demo data.
#' @return A sorted named character vector (names = display labels, values =
#'   metadata parquet paths), or empty when none are found.
#' @keywords internal
#' @noRd
listMetadataSpecies <- function(results_root = NULL) {
  .orb_choices(.metadata_orbs(results_root))
}


#' The ORBs that listMetadataSpecies() lists
#'
#' @param results_root User results root, or NULL for the packaged demo data.
#' @return A `.list_available_orbs()` tibble, with each ORB's species code
#'   (`dataset_id`), label and metadata path.
#' @keywords internal
#' @noRd
.metadata_orbs <- function(results_root = NULL) {
  root <- if (!is.null(results_root) && nzchar(results_root)) {
    results_root
  } else {
    system.file("extdata", package = "amRviz")
  }
  .list_available_orbs(.find_orb_manifests(root))
}


#' Name drugs and drug classes in full, with their abbreviations
#'
#' Rewrites `genome_drug.antibiotic` as "amikacin (AMK)" and `drug_class` as
#' "aminoglycosides (AMG)", from the metadata's `drug_abbr` and `class_abbr`,
#' with underscores shown as spaces. A name with no abbreviation, or metadata
#' without the abbreviation columns, keeps its full name.
#'
#' @param df Metadata tibble.
#' @return `df` with the drug and class names relabelled.
#' @keywords internal
#' @noRd
.label_drugs <- function(df) {
  label <- function(name, abbr) {
    name <- gsub("_", " ", name, fixed = TRUE)
    has_abbr <- !is.na(name) & !is.na(abbr) & nzchar(abbr)
    ifelse(has_abbr, paste0(name, " (", abbr, ")"), name)
  }
  if (all(c("genome_drug.antibiotic", "drug_abbr") %in% names(df))) {
    df$genome_drug.antibiotic <- label(df$genome_drug.antibiotic, df$drug_abbr)
  }
  if (all(c("drug_class", "class_abbr") %in% names(df))) {
    df$drug_class <- label(df$drug_class, df$class_abbr)
  }
  df
}


#' Read and row-bind metadata parquets for one or more species
#'
#' Drugs and drug classes are named in full with their abbreviations (see
#' `.label_drugs()`).
#'
#' @param sources Named character vector of metadata parquet paths, as
#'   listMetadataSpecies() returns; names are the species labels.
#' @return A tibble with a `species` column set to each source's label, or an
#'   empty tibble when no metadata parquet is found.
#' @keywords internal
#' @noRd
readSpeciesMetadata <- function(sources) {
  labels <- names(sources) %||% rep(NA_character_, length(sources))
  purrr::map_dfr(seq_along(sources), function(i) {
    fp <- sources[[i]]
    if (!is.na(fp) && file.exists(fp)) {
      arrow::read_parquet(fp) |>
        dplyr::mutate(species = labels[[i]]) |>
        .label_drugs()
    } else {
      tibble::tibble()
    }
  })
}



# ---- Tables ----

#' Tidy a free-text category: trimmed, lower case, blanks as NA
#'
#' Hosts and isolation sources are typed by hand in BV-BRC, so "Feces",
#' "feces " and "feces" are the same category.
#'
#' @param x Character vector.
#' @return `x` lower-cased with runs of spaces squished, and NA where blank.
#' @keywords internal
#' @noRd
.clean_category <- function(x) {
  x <- stringr::str_squish(stringr::str_to_lower(as.character(x)))
  x[!is.na(x) & !nzchar(x)] <- NA_character_
  x
}


#' Each record's drug abbreviation, for axis labels
#'
#' The per-drug charts list ~40 drugs, too many full names to read along an
#' axis, so they label bars with amRdata's `drug_abbr` (e.g. "AMP") and give the
#' full name on hover.
#'
#' @param meta Metadata tibble from readSpeciesMetadata().
#' @return A character vector: `drug_abbr`, or the drug name where it is
#'   missing.
#' @keywords internal
#' @noRd
.drug_abbr <- function(meta) {
  drug <- as.character(meta$genome_drug.antibiotic)
  if (!"drug_abbr" %in% names(meta)) {
    return(drug)
  }
  dplyr::coalesce(as.character(meta$drug_abbr), drug)
}


#' A drug or drug class name with its abbreviation, for display
#'
#' Plots show "amikacin (AMK)"; the tables keep the plain name and the
#' abbreviation in separate columns. Underscores become spaces. The
#' abbreviation is left off where it is missing or the same as the name.
#'
#' @param name Drug or drug class names.
#' @param abbr Their abbreviations.
#' @return A character vector.
#' @keywords internal
#' @noRd
.name_with_abbr <- function(name, abbr) {
  name <- as.character(name)
  abbr <- as.character(abbr)
  shown <- gsub("_", " ", name, fixed = TRUE)
  has <- !is.na(name) & !is.na(abbr) & nzchar(abbr) & abbr != name
  ifelse(has, paste0(shown, " (", abbr, ")"), shown)
}


#' Abbreviation of each drug or drug class name in the metadata
#'
#' @param meta Metadata tibble from readSpeciesMetadata().
#' @param name_col,abbr_col Name column and its abbreviation column.
#' @param names Names to look up.
#' @return A character vector of abbreviations, NA where there is none.
#' @keywords internal
#' @noRd
.lookup_abbr <- function(meta, name_col, abbr_col, names) {
  if (!all(c(name_col, abbr_col) %in% names(meta))) {
    return(rep(NA_character_, length(names)))
  }
  pairs <- dplyr::distinct(
    tibble::tibble(name = meta[[name_col]], abbr = as.character(meta[[abbr_col]]))
  ) |>
    dplyr::filter(!is.na(.data$abbr), nzchar(.data$abbr))
  pairs$abbr[match(names, pairs$name)]
}


#' Numbers behind the summary cards
#'
#' @param meta Metadata tibble from readSpeciesMetadata().
#' @return A list: `species`, `records` (genome-drug records), `genomes`,
#'   `drugs`, `drug_classes`, `resistant_records`, `susceptible_records`, and
#'   `top_drugs`, `top_drug_classes`, `top_countries` (up to 5 each, by
#'   records).
#' @keywords internal
#' @noRd
metadataSummary <- function(meta) {
  top <- function(x, n = 5) {
    x <- x[!is.na(x) & nzchar(trimws(x))]
    names(utils::head(sort(table(x), decreasing = TRUE), n))
  }
  phenotype <- meta$genome_drug.resistant_phenotype
  list(
    species = unique(meta$species)[1] %||% NA_character_,
    records = nrow(meta),
    genomes = length(unique(meta$genome.genome_id)),
    drugs = length(unique(meta$genome_drug.antibiotic)),
    drug_classes = length(unique(stats::na.omit(meta$drug_class))),
    resistant_records = sum(phenotype %in% "Resistant"),
    susceptible_records = sum(phenotype %in% "Susceptible"),
    top_drugs = top(meta$genome_drug.antibiotic),
    top_drug_classes = top(meta$drug_class),
    top_countries = top(filter_valid_country(meta)$genome.isolation_country)
  )
}


#' Genomes tested per drug and phenotype
#'
#' @param meta Metadata tibble from readSpeciesMetadata().
#' @return A tibble with `drug`, `drug_abbr`, `phenotype` and `genomes`, the
#'   input to makeDataAvailabilityPlot().
#' @keywords internal
#' @noRd
metadataAvailability <- function(meta) {
  meta |>
    dplyr::mutate(drug_abbr = .drug_abbr(meta)) |>
    dplyr::distinct(
      .data$genome.genome_id, .data$genome_drug.antibiotic, .data$drug_abbr,
      .data$genome_drug.resistant_phenotype
    ) |>
    dplyr::count(
      drug = .data$genome_drug.antibiotic, .data$drug_abbr,
      phenotype = .data$genome_drug.resistant_phenotype,
      name = "genomes"
    )
}


#' Genomes and records per isolation country
#'
#' Countries are matched to ISO3 codes for the map; regions that aren't
#' countries (for example "Southeast Asia") get NA and aren't drawn.
#'
#' @param meta Metadata tibble from readSpeciesMetadata().
#' @return A tibble with `country`, `iso3`, `genomes` and `records`, the input
#'   to makeGeoChloroPlot().
#' @keywords internal
#' @noRd
metadataByCountry <- function(meta) {
  meta |>
    filter_valid_country() |>
    dplyr::group_by(country = .data$genome.isolation_country) |>
    dplyr::summarise(
      genomes = dplyr::n_distinct(.data$genome.genome_id),
      records = dplyr::n(),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      iso3 = suppressWarnings(countrycode::countrycode(
        .data$country,
        origin = "country.name", destination = "iso3c"
      )),
      .after = "country"
    )
}


#' Records per collection year and phenotype
#'
#' @param meta Metadata tibble from readSpeciesMetadata().
#' @return A tibble with `year`, `phenotype` and `records`, the input to
#'   makeTimeSeriesAMRPlot(). Rows without a collection year are left out.
#' @keywords internal
#' @noRd
metadataByYear <- function(meta) {
  meta |>
    dplyr::filter(!is.na(.data$genome.collection_year)) |>
    dplyr::count(
      year = .data$genome.collection_year,
      phenotype = .data$genome_drug.resistant_phenotype,
      name = "records"
    )
}


#' Records per drug and host
#'
#' @param meta Metadata tibble from readSpeciesMetadata().
#' @return A tibble with `drug`, `drug_abbr`, `host` (lower case) and
#'   `records`, the input to makeHostIsolatePlot(). Rows without a host are left out.
#' @keywords internal
#' @noRd
metadataByHost <- function(meta) {
  meta |>
    dplyr::mutate(
      host = .clean_category(.data$genome.host_common_name),
      drug_abbr = .drug_abbr(meta)
    ) |>
    dplyr::filter(!is.na(.data$host)) |>
    dplyr::count(
      drug = .data$genome_drug.antibiotic, .data$drug_abbr, .data$host,
      name = "records"
    )
}


#' Records per drug and isolation source
#'
#' Keeps the `top_n` most recorded sources and groups the rest as "other";
#' rows without a source are "not recorded", so they aren't mistaken for
#' other sources.
#'
#' @param meta Metadata tibble from readSpeciesMetadata().
#' @param top_n Number of sources shown by name.
#' @return A tibble with `drug`, `drug_abbr`, `source` (a factor: named sources by records,
#'   then "other", then "not recorded") and `records`, the input to
#'   makeIsolationSourcesPlot().
#' @keywords internal
#' @noRd
metadataBySource <- function(meta, top_n = 10) {
  source <- .clean_category(meta$genome.isolation_source)
  ranked <- names(sort(table(source), decreasing = TRUE))
  named <- utils::head(ranked, top_n)
  source <- dplyr::case_when(
    is.na(source) ~ "not recorded",
    source %in% named ~ source,
    TRUE ~ "other"
  )
  tibble::tibble(
    drug = meta$genome_drug.antibiotic, drug_abbr = .drug_abbr(meta),
    source = source
  ) |>
    dplyr::count(.data$drug, .data$drug_abbr, .data$source, name = "records") |>
    dplyr::mutate(source = factor(
      .data$source,
      levels = intersect(c(named, "other", "not recorded"), .data$source)
    ))
}


# Label for a Sankey host or isolation source with no value recorded.
.SANKEY_MISSING <- "not recorded"

# Color group for Sankey country, host and source nodes, drawn in one gray.
.SANKEY_NEUTRAL <- ".neutral"

# Longest drug or drug class name shown in full on the Sankey; longer names
# are cut short so the labels don't overlap.
.SANKEY_NAME_CHARS <- 16L

#' Short Sankey label for a drug or drug class
#'
#' Shortens the name before the abbreviation that `.label_drugs()` adds, so
#' "trimethoprim-sulfamethoxazole (SXT)" becomes "trimethoprim-... (SXT)".
#'
#' @param x Drug or drug class labels, "name (CODE)" or just a name.
#' @param style "short" for the shortened name and code, or "codes" for the
#'   code alone ("SXT"); a label with no code keeps its shortened name.
#' @return Labels with the name cut to `.SANKEY_NAME_CHARS` characters plus an
#'   ellipsis; the abbreviation is kept whole.
#' @keywords internal
#' @noRd
.sankey_label <- function(x, style = c("short", "codes")) {
  style <- match.arg(style)
  pattern <- "^(.*\\S) \\(([^()]+)\\)$"
  has_code <- grepl(pattern, x)
  name <- ifelse(has_code, sub(pattern, "\\1", x), x)
  code <- ifelse(has_code, sub(pattern, " (\\2)", x), "")
  if (style == "codes") {
    name[has_code] <- sub(pattern, "\\2", x[has_code])
    code[has_code] <- ""
  }
  name <- gsub("_", " ", name, fixed = TRUE)
  long <- nchar(name) > .SANKEY_NAME_CHARS
  name[long] <- paste0(
    trimws(substr(name[long], 1, .SANKEY_NAME_CHARS - 1)), "…"
  )
  paste0(name, code)
}

#' Group the less common countries by continent
#'
#' @param country Country names.
#' @param top_n Number of countries, by record count, that keep their own name.
#' @return `country`, with the rest renamed "Other: <continent>", or
#'   "Other countries" when the continent is unknown.
#' @keywords internal
#' @noRd
.group_countries <- function(country, top_n) {
  top <- names(utils::head(sort(table(country), decreasing = TRUE), top_n))
  rest <- !country %in% top
  continent <- suppressWarnings(countrycode::countrycode(
    country[rest], "country.name", "continent"
  ))
  country[rest] <- ifelse(
    is.na(continent), "Other countries", paste0("Other: ", continent)
  )
  country
}

#' Nodes and links for the resistance-flow Sankey
#'
#' Flows from phenotype to drug class, drug, country, host and isolation
#' source, for the chosen drug classes (or the top `max_classes` by records).
#' A missing host or isolation source is shown as "not recorded"; records
#' missing a phenotype, drug, drug class or valid country are left out.
#' Countries beyond the `top_countries` most recorded are grouped by
#' continent, and isolation sources beyond the 8 most recorded as "other".
#' Long drug and drug class names are shortened, keeping the abbreviation, or
#' shown as the abbreviation alone.
#' Link widths count genome-drug records, not genomes.
#'
#' @param meta Metadata tibble (one row per genome-drug record).
#' @param drug_classes Drug classes to keep (NULL = top `max_classes`).
#' @param max_classes Number of top drug classes to keep when none are given.
#' @param top_countries Number of countries shown by name.
#' @param drug_labels "short" for shortened names with codes, or "codes" for
#'   the codes alone.
#' @return A list of `nodes` (`id`, unique across tiers, `label`, `tier` and
#'   the color `group`), `links` (`from` and `to` node ids, `records`, and the
#'   `drug_class` that colors them) and `classes` (every drug class in `meta`,
#'   sorted, which fixes each class's color), or NULL when there is nothing to
#'   draw.
#' @keywords internal
#' @noRd
metadataSankey <- function(meta, drug_classes = NULL, max_classes = 3,
                           top_countries = 8, drug_labels = "short") {
  required <- c(
    "genome_drug.resistant_phenotype", "genome_drug.antibiotic",
    "genome.isolation_country", "genome.host_common_name",
    "genome.isolation_source", "drug_class"
  )
  if (is.null(meta) || !is.data.frame(meta) || !nrow(meta) ||
    !all(required %in% names(meta))) {
    return(NULL)
  }
  df <- meta |>
    filter_valid_country() |>
    dplyr::transmute(
      phenotype = .data$genome_drug.resistant_phenotype,
      drug_class = .data$drug_class,
      drug = .data$genome_drug.antibiotic,
      country = .data$genome.isolation_country,
      # Many genomes have no host or isolation source; dropping them would
      # drop whole countries (e.g. every Australian S. sonnei genome).
      host = dplyr::coalesce(
        .clean_category(.data$genome.host_common_name), .SANKEY_MISSING
      ),
      source = dplyr::coalesce(
        .clean_category(.data$genome.isolation_source), .SANKEY_MISSING
      )
    ) |>
    dplyr::filter(
      .data$phenotype %in% c("Resistant", "Susceptible"),
      !is.na(.data$drug_class), !is.na(.data$drug)
    )
  if (!nrow(df)) {
    return(NULL)
  }

  if (is.null(drug_classes) || !length(drug_classes)) {
    drug_classes <- names(utils::head(
      sort(table(df$drug_class), decreasing = TRUE), max_classes
    ))
  }
  # Every class for this species, so each keeps its color whichever are shown.
  all_classes <- sort(unique(df$drug_class))
  df <- df[df$drug_class %in% drug_classes, , drop = FALSE]
  if (!nrow(df)) {
    return(NULL)
  }
  top_sources <- names(utils::head(sort(table(df$source), decreasing = TRUE), 8))
  df$source[!df$source %in% top_sources] <- "other"
  df$country <- .group_countries(df$country, top_countries)

  # A node's id includes its tier, so a value appearing in two tiers (a host
  # and an isolation source both called "human") stays two nodes.
  tiers <- c("phenotype", "drug_class", "drug", "country", "host", "source")
  id <- function(tier, value) paste0(tier, ":", value)
  links <- dplyr::bind_rows(lapply(seq_len(length(tiers) - 1), function(i) {
    df |>
      dplyr::count(
        from = id(tiers[i], .data[[tiers[i]]]),
        to = id(tiers[i + 1], .data[[tiers[i + 1]]]),
        .data$drug_class,
        name = "records"
      )
  }))
  nodes <- dplyr::bind_rows(lapply(tiers, function(tier) {
    tibble::tibble(label = unique(df[[tier]]), tier = tier)
  })) |>
    dplyr::mutate(id = id(.data$tier, .data$label), .before = 1)
  # Color group: phenotypes by name, drug classes by class, drugs by their
  # class, and every other node in one neutral group.
  drug_class_of <- df$drug_class[match(nodes$label, df$drug)]
  nodes$group <- dplyr::case_when(
    nodes$tier %in% c("phenotype", "drug_class") ~ nodes$label,
    nodes$tier == "drug" ~ drug_class_of,
    TRUE ~ .SANKEY_NEUTRAL
  )
  # Shorter drug and drug class names, so the labels don't overlap.
  short <- nodes$tier %in% c("drug", "drug_class")
  nodes$label[short] <- .sankey_label(nodes$label[short], drug_labels)

  list(
    nodes = nodes, links = links[c("from", "to", "records", "drug_class")],
    classes = all_classes
  )
}


#' Most-represented drug classes, the default sankey selection
#'
#' @param meta Metadata tibble from readSpeciesMetadata().
#' @param n Number of classes to return.
#' @return A character vector of up to `n` drug classes, or NULL when `meta`
#'   has no `drug_class` column or no rows.
#' @keywords internal
#' @noRd
topDrugClasses <- function(meta, n = 3) {
  if (!nrow(meta) || !"drug_class" %in% names(meta)) {
    return(NULL)
  }
  meta |>
    dplyr::filter(!is.na(.data$drug_class)) |>
    dplyr::count(.data$drug_class, name = "records") |>
    dplyr::arrange(dplyr::desc(.data$records)) |>
    dplyr::slice_head(n = n) |>
    dplyr::pull(.data$drug_class)
}


# ---- Resistance tables (shares, heatmaps, multidrug resistance) ----

# Fewest records a drug needs to get its own row in the drug x year heatmap.
.METADATA_MIN_RECORDS <- 10L

# Genomes resistant to at least this many drug classes count toward the
# multidrug-resistant percentage, as in amRdata's metadata summary.
.MDR_MIN_CLASSES <- 2L
# The standard multidrug-resistant definition, 3 or more classes (Magiorakos et
# al. 2012), which the plot still shows in its own color.
.MDR_STANDARD_CLASSES <- 3L

# The multidrug-resistance plot's groups, in legend order.
.mdr_groups <- function() {
  c(
    below = paste0("Resistant to fewer than ", .MDR_MIN_CLASSES, " classes"),
    two = paste0("Resistant to ", .MDR_MIN_CLASSES, " classes"),
    three_plus = paste0(
      "Multidrug resistant (", .MDR_STANDARD_CLASSES, " or more classes)"
    )
  )
}


#' Resistant, intermediate and susceptible counts per group
#'
#' @param df Tibble with a `phenotype` column and the grouping columns.
#' @param ... Grouping columns.
#' @return One row per group, with `resistant`, `intermediate`,
#'   `susceptible`, `total` and `pct_resistant` (0 to 1).
#' @keywords internal
#' @noRd
.phenotype_counts <- function(df, ...) {
  df |>
    dplyr::group_by(...) |>
    dplyr::summarise(
      resistant = sum(.data$phenotype == "Resistant"),
      intermediate = sum(.data$phenotype == "Intermediate"),
      susceptible = sum(.data$phenotype == "Susceptible"),
      total = dplyr::n(),
      .groups = "drop"
    ) |>
    dplyr::mutate(pct_resistant = .data$resistant / .data$total)
}


#' Records with a resistant, intermediate or susceptible phenotype
#' @keywords internal
#' @noRd
.phenotype_records <- function(meta) {
  meta |>
    dplyr::mutate(phenotype = .data$genome_drug.resistant_phenotype) |>
    dplyr::filter(.data$phenotype %in% c("Resistant", "Intermediate", "Susceptible"))
}


#' One row per genome: its year, country and resistant drug classes
#'
#' Genome-level fields are the same on each of a genome's records, so the
#' first recorded value is kept.
#'
#' @param meta Metadata tibble from readSpeciesMetadata().
#' @return A tibble with `genome`, `year`, `country`, `classes` (number of
#'   resistant drug classes) and `profile` (the resistant classes, joined by
#'   "_", as amRdata writes them).
#' @keywords internal
#' @noRd
.metadata_genomes <- function(meta) {
  first <- function(x) x[!is.na(x)][1]
  col <- function(name, empty) if (name %in% names(meta)) meta[[name]] else empty
  country <- as.character(col("genome.isolation_country", NA_character_))
  country[!is.na(country) & !nzchar(trimws(country))] <- NA_character_
  profile <- as.character(col("resistant_classes", NA_character_))
  profile[!is.na(profile) & !nzchar(trimws(profile))] <- NA_character_
  tibble::tibble(
    genome = meta$genome.genome_id,
    year = suppressWarnings(as.numeric(col("genome.collection_year", NA_real_))),
    country = country,
    classes = suppressWarnings(as.numeric(col("num_resistant_classes", NA_real_))),
    profile = profile
  ) |>
    dplyr::group_by(.data$genome) |>
    dplyr::summarise(dplyr::across(dplyr::everything(), first), .groups = "drop")
}


#' Share of resistant results per drug or per drug class
#'
#' Per drug, each genome-drug record counts once. Per drug class, a genome
#' counts once per class: resistant if it is resistant to any drug in the
#' class, otherwise intermediate if any is intermediate, otherwise
#' susceptible.
#'
#' @param meta Metadata tibble from readSpeciesMetadata().
#' @param by "drug" or "class".
#' @return A tibble with `label` (drug or drug class), `abbr` (its
#'   abbreviation, or NA), `resistant`,
#'   `intermediate`, `susceptible`, `total` (records per drug, genomes per
#'   class) and `pct_resistant`, most resistant first. The input to
#'   makeResistanceSharePlot().
#' @keywords internal
#' @noRd
metadataResistance <- function(meta, by = c("drug", "class")) {
  by <- match.arg(by)
  df <- .phenotype_records(meta)
  if (by == "class") {
    if (!"drug_class" %in% names(df)) {
      return(.phenotype_counts(df[0, ], label = character(0)))
    }
    df <- df |>
      dplyr::filter(!is.na(.data$drug_class), nzchar(.data$drug_class)) |>
      dplyr::group_by(.data$genome.genome_id, label = .data$drug_class) |>
      dplyr::summarise(
        phenotype = dplyr::case_when(
          any(.data$phenotype == "Resistant") ~ "Resistant",
          any(.data$phenotype == "Intermediate") ~ "Intermediate",
          TRUE ~ "Susceptible"
        ),
        .groups = "drop"
      )
  } else {
    df <- dplyr::mutate(df, label = .data$genome_drug.antibiotic)
  }
  abbr_cols <- if (by == "class") {
    c("drug_class", "class_abbr")
  } else {
    c("genome_drug.antibiotic", "drug_abbr")
  }
  df |>
    dplyr::filter(!is.na(.data$label)) |>
    .phenotype_counts(.data$label) |>
    dplyr::mutate(
      abbr = .lookup_abbr(meta, abbr_cols[1], abbr_cols[2], .data$label),
      .after = "label"
    ) |>
    dplyr::arrange(dplyr::desc(.data$pct_resistant), dplyr::desc(.data$total))
}


#' Share of resistant records per drug and collection year
#'
#' @param meta Metadata tibble from readSpeciesMetadata().
#' @param min_records Drugs with fewer dated records than this are left out.
#' @return A tibble with `drug`, `drug_abbr` (or NA), `year`, `resistant`,
#'   `total` (records) and
#'   `pct_resistant`, the input to makeDrugYearHeatmap(). `drug` is a factor,
#'   least resistant overall first. Rows without a year are left out.
#' @keywords internal
#' @noRd
metadataDrugYear <- function(meta, min_records = .METADATA_MIN_RECORDS) {
  dated <- .phenotype_records(meta) |>
    dplyr::mutate(
      drug = .data$genome_drug.antibiotic,
      year = suppressWarnings(as.numeric(.data$genome.collection_year))
    ) |>
    dplyr::filter(!is.na(.data$year), !is.na(.data$drug))
  overall <- .phenotype_counts(dated, .data$drug) |>
    dplyr::filter(.data$total >= min_records) |>
    dplyr::arrange(.data$pct_resistant, .data$total)
  dated |>
    dplyr::filter(.data$drug %in% overall$drug) |>
    .phenotype_counts(.data$drug, .data$year) |>
    dplyr::select("drug", "year", "resistant", "total", "pct_resistant") |>
    dplyr::mutate(
      drug_abbr = .lookup_abbr(meta, "genome_drug.antibiotic", "drug_abbr", .data$drug),
      .after = "drug"
    ) |>
    dplyr::mutate(drug = factor(.data$drug, levels = overall$drug))
}


#' Genomes per isolation country and collection year
#'
#' @param meta Metadata tibble from readSpeciesMetadata().
#' @param top_n Number of countries shown by name; the rest are "other".
#' @return A tibble with `country` (a factor: fewest genomes first, "other"
#'   before all of them), `year` and `genomes`, the input to
#'   makeCountryYearHeatmap(). Genomes without a country or year are left out.
#' @keywords internal
#' @noRd
metadataCountryYear <- function(meta, top_n = 15) {
  g <- .metadata_genomes(meta) |>
    dplyr::filter(!is.na(.data$country), !is.na(.data$year))
  ranked <- names(sort(table(g$country), decreasing = TRUE))
  named <- utils::head(ranked, top_n)
  g$country <- ifelse(g$country %in% named, g$country, "other")
  levels <- rev(intersect(c(named, "other"), g$country))
  g |>
    dplyr::count(.data$country, .data$year, name = "genomes") |>
    dplyr::mutate(country = factor(.data$country, levels = levels))
}


#' Genomes by number of resistant drug classes
#'
#' @param meta Metadata tibble from readSpeciesMetadata().
#' @return A tibble with `classes` (0 to the most seen), `genomes`, `mdr`
#'   (TRUE at `.MDR_MIN_CLASSES` or more, counted in the percentage) and
#'   `group` (a factor of `.mdr_groups()`: fewer than 2 classes, 2, or 3 or
#'   more), the input to makeMdrPlot(). Empty when the metadata has no
#'   resistant-class counts.
#' @keywords internal
#' @noRd
metadataMdr <- function(meta) {
  g <- .metadata_genomes(meta) |>
    dplyr::filter(!is.na(.data$classes))
  if (!nrow(g)) {
    return(tibble::tibble(
      classes = numeric(0), genomes = integer(0), mdr = logical(0),
      group = factor(character(0), levels = .mdr_groups())
    ))
  }
  groups <- .mdr_groups()
  tibble::tibble(classes = seq(0, max(g$classes))) |>
    dplyr::left_join(dplyr::count(g, .data$classes, name = "genomes"), by = "classes") |>
    dplyr::mutate(
      genomes = dplyr::coalesce(.data$genomes, 0L),
      mdr = .data$classes >= .MDR_MIN_CLASSES,
      group = factor(
        dplyr::case_when(
          .data$classes >= .MDR_STANDARD_CLASSES ~ groups[["three_plus"]],
          .data$classes >= .MDR_MIN_CLASSES ~ groups[["two"]],
          TRUE ~ groups[["below"]]
        ),
        levels = groups
      )
    )
}


#' Most common combinations of resistant drug classes
#'
#' @param meta Metadata tibble from readSpeciesMetadata().
#' @param top_n Number of combinations kept.
#' @return A tibble with `profile` (class abbreviations joined by " + "),
#'   `classes` and `genomes`, most genomes first, the input to
#'   makeProfilesPlot(). Genomes resistant to no class are left out.
#' @keywords internal
#' @noRd
metadataProfiles <- function(meta, top_n = 15) {
  .metadata_genomes(meta) |>
    dplyr::filter(!is.na(.data$profile), !is.na(.data$classes), .data$classes > 0) |>
    dplyr::count(.data$profile, .data$classes, name = "genomes", sort = TRUE) |>
    utils::head(top_n) |>
    dplyr::mutate(profile = gsub("_", " + ", .data$profile, fixed = TRUE))
}
