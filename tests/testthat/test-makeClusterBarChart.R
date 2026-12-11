## Tests for makeClusterBarChart

test_that("COG bars count each COG once per feature across model rows", {
  rows <- tibble::tibble(
    species = "Hin", feature_type = "genes", Variable = c("f1", "f1", "f2", "f3"),
    COG = c("COG0001, COG0001", "COG0001, COG0002", "COG0001", NA_character_)
  )
  bars <- plotly::plotly_build(makeClusterBarChart(rows))$x$data[[1L]]
  expect_identical(stats::setNames(as.integer(bars$x), as.character(bars$y)),
                   c(COG0001 = 2L, COG0002 = 1L))
})

test_that("COG counts distinguish ORB producers and deduplicate their exported copies", {
  rows <- tibble::tibble(
    source_orb_id = c("original", "original", "independent"),
    species = "Hin", feature_type = "genes", Variable = "g1", COG = "COG0001"
  )
  bars <- plotly::plotly_build(makeClusterBarChart(rows))$x$data[[1L]]
  expect_identical(as.integer(bars$x), 2L)
})

test_that("makeClusterBarChart returns plotly placeholder for NULL input", {
  result <- makeClusterBarChart(NULL)
  expect_s3_class(result, "plotly")
})

test_that("makeClusterBarChart returns plotly placeholder for zero-row data", {
  df <- tibble::tibble()
  result <- makeClusterBarChart(df)
  expect_s3_class(result, "plotly")
})

test_that("makeClusterBarChart returns plotly placeholder when cluster column is missing", {
  df <- tibble::tibble(
    Variable = c("gene1", "gene2"),
    Importance = c(0.5, 0.3)
  )
  result <- makeClusterBarChart(df)
  expect_s3_class(result, "plotly")
})

test_that("makeClusterBarChart returns plotly placeholder when all clusters are NA/empty", {
  df <- tibble::tibble(
    Variable = c("gene1", "gene2"),
    cluster = c(NA_character_, ""),
    Importance = c(0.5, 0.3)
  )
  result <- makeClusterBarChart(df)
  expect_s3_class(result, "plotly")
})

test_that("makeClusterBarChart returns plotly bar chart for valid data", {
  df <- tibble::tibble(
    Variable = c("gene1", "gene2", "gene3", "gene4"),
    cluster = c("fig|1.1.peg.1", "fig|1.1.peg.2", "fig|1.1.peg.1", "fig|1.1.peg.3"),
    cluster_name = c("Translation", "Transcription", "Translation", "Replication"),
    Importance = c(0.5, 0.3, 0.4, 0.2)
  )
  result <- makeClusterBarChart(df)
  expect_s3_class(result, "plotly")
})

test_that("makeClusterBarChart handles duplicate cluster cells", {
  df <- tibble::tibble(
    Variable = c("gene1", "gene2", "gene3"),
    cluster = c("fig|1.1.peg.1", "fig|1.1.peg.2", "fig|1.1.peg.1"),
    Importance = c(0.5, 0.3, 0.2)
  )
  result <- makeClusterBarChart(df)
  expect_s3_class(result, "plotly")
})

test_that("makeClusterBarChart respects top_n parameter", {
  df <- tibble::tibble(
    Variable = paste0("gene", 1:20),
    cluster = paste0("fig|1.1.peg.", 1:20),
    Importance = runif(20)
  )
  result <- makeClusterBarChart(df, top_n = 5)
  expect_s3_class(result, "plotly")
})

test_that(".clean_cog_name strips standalone NA tokens", {
  expect_equal(.clean_cog_name("Alanine racemase NA NA NA"), "Alanine racemase")
  expect_equal(
    .clean_cog_name("D-serine deaminase NA"), "D-serine deaminase"
  )
  # NA tokens in the middle collapse too
  expect_equal(.clean_cog_name("foo NA bar"), "foo bar")
})

test_that(".clean_cog_name returns NA when nothing meaningful remains", {
  expect_true(is.na(.clean_cog_name("NA")))
  expect_true(is.na(.clean_cog_name("NA NA NA")))
  expect_true(is.na(.clean_cog_name(NA_character_)))
})

test_that(".clean_cog_name strips NA tokens adjacent to semicolons", {
  expect_equal(
    .clean_cog_name("Foo NA NA NA; Bar NA NA"),
    "Foo; Bar"
  )
  expect_equal(
    .clean_cog_name("Foo NA; NA; Bar"),
    "Foo; Bar"
  )
})

test_that(".clean_cog_name leaves clean names untouched and is vectorised", {
  expect_equal(.clean_cog_name("Beta-lactamase class C"), "Beta-lactamase class C")
  expect_equal(
    .clean_cog_name(c("Helicase NA", "NA", "Transcription")),
    c("Helicase", NA, "Transcription")
  )
})
