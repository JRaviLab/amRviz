test_that("package loads", {
  expect_true(TRUE)
})

test_that("plotly_placeholder centers and wraps a long message", {
  msg <- paste(
    "No aminoglycosides (AMG) models were trained and tested within a",
    "single country, so there are no top features to compare."
  )
  p <- plotly::plotly_build(plotly_placeholder(msg))
  note <- p$x$layout$annotations[[1]]
  expect_equal(c(note$x, note$y), c(0.5, 0.5))
  lines <- strsplit(note$text, "<br>", fixed = TRUE)[[1]]
  expect_gt(length(lines), 1)
  expect_true(all(nchar(lines) <= 50))
  expect_equal(paste(lines, collapse = " "), msg)
})
