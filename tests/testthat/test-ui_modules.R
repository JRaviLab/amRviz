## Tests for UI module functions

test_that("queryDataUI returns a shiny tabPanel", {
  result <- queryDataUI("query")
  expect_s3_class(result, "shiny.tag")
  expect_true("shiny.tag" %in% class(result))
})

test_that("metadataUI returns a shiny tabPanel", {
  result <- metadataUI("metadata")
  expect_s3_class(result, "shiny.tag")
})

test_that("modelPerfUI returns a shiny tabPanel", {
  result <- modelPerfUI("model_perf")
  expect_s3_class(result, "shiny.tag")
})

test_that("featureImportanceUI returns a shiny tabPanel", {
  result <- featureImportanceUI("features")
  expect_s3_class(result, "shiny.tag")
})

test_that("crossModelComparisonUI returns a shiny tabPanel", {
  result <- crossModelComparisonUI("holdouts")
  expect_s3_class(result, "shiny.tag")
})

# ── UI helper functions ──────────────────────────────────────────────────────

test_that("quickStatBox returns a shiny tag", {
  result <- quickStatBox("Test Title", "42", "database", "#3c5a6f")
  expect_s3_class(result, "shiny.tag")
})

test_that("quickStatBox accepts custom colors", {
  result <- quickStatBox(
    "Title", "100",
    icon_name = "dna", bg_color = "#fff", text_color = "black"
  )
  expect_s3_class(result, "shiny.tag")
})

test_that("amr_select returns a shiny tag with selectInput", {
  result <- amr_select(
    "test_id", "Test Label",
    choices = c("A", "B", "C")
  )
  expect_s3_class(result, "shiny.tag")
})

test_that("amr_select respects multiple parameter", {
  result_multi <- amr_select(
    "id1", "Label", c("A", "B"),
    multiple = TRUE
  )
  result_single <- amr_select(
    "id2", "Label", c("A", "B"),
    multiple = FALSE
  )
  expect_s3_class(result_multi, "shiny.tag")
  expect_s3_class(result_single, "shiny.tag")
})

test_that("amr_button returns a shiny tag with actionButton", {
  result <- amr_button(
    "btn_id", "Click Me", "download", "btn-primary"
  )
  expect_s3_class(result, "shiny.tag")
})

test_that("launchAMRDashboard returns a shiny.appobj", {
  app <- launchAMRDashboard(auto_discover = FALSE)
  expect_s3_class(app, "shiny.appobj")
})

test_that("the dashboard UI has no duplicate element IDs", {
  # Shiny binds only one input per ID, so a copy of a control silently breaks.
  ui <- shiny::tagList(
    metadataUI("metadata"), modelPerfUI("model_perf"),
    featureImportanceUI("features"), crossModelComparisonUI("holdouts"),
    networkUI("network"), resultsSourceUI("source")
  )
  html <- htmltools::renderTags(ui)$html
  ids <- regmatches(html, gregexpr('\\bid="[^"]+"', html))[[1]]
  # Only the tabs' own IDs; spinners and tab panels get generated ones.
  ids <- grep('^id="(metadata|model_perf|features|holdouts|network|source)-', ids, value = TRUE)
  expect_gt(length(ids), 0)
  expect_identical(unique(ids[duplicated(ids)]), character(0))
})
