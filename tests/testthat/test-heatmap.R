test_that(".heatmap_row_order puts rows in more columns first, then by mean", {
  z <- matrix(
    c(
      0.9, NA, NA, # one column, high
      0.2, 0.3, NA, # two columns, low
      0.8, -0.6, NA, # two columns, higher mean |value|
      0.1, 0.1, 0.1 # every column
    ),
    ncol = 3, byrow = TRUE,
    dimnames = list(c("a", "b", "c", "d"), NULL)
  )
  expect_equal(rownames(z)[.heatmap_row_order(z)], c("d", "c", "b", "a"))
  # Ties fall back to the row name.
  tied <- matrix(1, 2, 1, dimnames = list(c("y", "x"), NULL))
  expect_equal(rownames(tied)[.heatmap_row_order(tied)], c("x", "y"))
})

test_that(".heatmap_height leaves room for every row label", {
  expect_equal(.heatmap_height(3), 400)
  expect_gte(.heatmap_height(100), 100 * .HEATMAP_ROW_PX)
})

test_that(".heatmap_yaxis ticks every row and keeps overrides", {
  axis <- .heatmap_yaxis(title = "Features")
  expect_equal(axis$dtick, 1)
  expect_equal(axis$autorange, "reversed")
  expect_equal(axis$title, "Features")
  expect_equal(.heatmap_xaxis()$dtick, 1)
  expect_equal(.heatmap_xaxis()$side, "top")
})
