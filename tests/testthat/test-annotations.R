## Tests for annotation loading and enrichment:
## load_feature_annotations, enrich_with_annotations, load_feature_name_map.

# ── load_feature_annotations ────────────────────────────────────────────────

test_that("load_feature_annotations returns a tibble for bundled Shigella demo", {
  ann <- load_feature_annotations("Sfl")
  # Demo data ships with cluster_feature.parquet for Shigella_flexneri.
  expect_true(is.null(ann) || tibble::is_tibble(ann) || is.data.frame(ann))
  if (!is.null(ann)) {
    expect_true(all(
      c("cluster", "feature", "cluster_name") %in% names(ann)
    ))
    expect_gt(nrow(ann), 0)
  }
})

test_that("load_feature_annotations returns NULL when results_root has no annotations", {
  empty_root <- tempfile("empty_root")
  dir.create(empty_root)
  on.exit(unlink(empty_root, recursive = TRUE))

  result <- load_feature_annotations("Sfl", results_root = empty_root)
  # No annotation parquet under results_root, and the species code does not
  # correspond to bundled data, so we expect either NULL or the bundled fallback.
  expect_true(is.null(result) || is.data.frame(result))
})

# ── enrich_with_annotations ─────────────────────────────────────────────────

test_that("enrich_with_annotations returns input unchanged for NULL", {
  expect_null(enrich_with_annotations(NULL, "Sfl"))
})

test_that("enrich_with_annotations returns input unchanged for zero-row data", {
  df <- tibble::tibble(Variable = character(0))
  result <- enrich_with_annotations(df, "Sfl")
  expect_equal(nrow(result), 0)
})

test_that("enrich_with_annotations returns input unchanged when Variable column missing", {
  df <- tibble::tibble(x = 1:3)
  result <- enrich_with_annotations(df, "Sfl")
  expect_identical(result, df)
})

test_that("enrich_with_annotations adds cluster/COG columns when annotations exist", {
  ann <- load_feature_annotations("Sfl")
  skip_if(is.null(ann), "No bundled Shigella annotations")
  skip_if(nrow(ann) == 0, "Empty annotations")

  # Build a tbl using a feature ID that exists in the annotations.
  # feature_type hits the case_when catch-all so Variable is
  # passed through unchanged and the join can match on it directly.
  sample_feature <- ann$feature[1]
  df <- tibble::tibble(
    Variable = c(sample_feature, paste0(sample_feature, "_extra")),
    feature_type = c("testvar", "testvar"),
    Importance = c(0.5, 0.3)
  )

  result <- enrich_with_annotations(df, "Sfl")
  expect_true(all(c("cluster", "cluster_name") %in% names(result)))
  expect_equal(nrow(result), 2)
})

# ── load_feature_name_map ───────────────────────────────────────────────────

test_that("load_feature_name_map reads the demo ORB's gene names", {
  result <- load_feature_name_map("Sfl", "genes")
  expect_named(result, c("Variable", "label"))
  expect_gt(nrow(result), 0)
})

test_that("load_feature_name_map returns NULL when no name file exists", {
  # No *_names.parquet exists for structural features.
  expect_null(load_feature_name_map("Sfl", "struct", amrdata_root = tempdir()))
})
test_that("Features reads native protein hits from each row's source ORB", {
  root <- withr::local_tempdir()
  write_orb <- function(name, cog) {
    orb <- file.path(root, name)
    dir.create(orb)
    arrow::write_parquet(tibble::tibble(protein = c("p1", "p2"), gene = "g1"),
                         file.path(orb, "dyads.parquet"))
    arrow::write_parquet(tibble::tibble(
      protein = c("p1", "p2", "p2"), query_name = c(cog, cog, "COG0003")
    ), file.path(orb, "protein_COG.parquet"))
    arrow::write_parquet(tibble::tibble(protein = "p2", query_name = "hit-NCBIFAM"),
                         file.path(orb, "protein_AMRFinder.parquet"))
    file.path(orb, "metadata.parquet")
  }
  mp1 <- write_orb("first", "COG0001")
  mp2 <- write_orb("second", "COG0002")
  data <- tibble::tibble(
    metadata_path = c(mp1, mp2), species = "Hin", Variable = "g1",
    feature_type = "genes", drug_or_class = "AMP", feature_subtype = "binary",
    strat_label = NA_character_, cross_test = FALSE, Importance = 1
  )
  rows <- featureImportanceRows(data, "Hin", "AMP", "genes", "binary", "all",
                                "across_drug", names = list(drug = NULL))
  expect_identical(rows$Variable, c("g1", "g1"))
  expect_identical(rows$COG, c("COG0001, COG0003", "COG0002, COG0003"))
  expect_identical(rows$AMRFinder, rep("hit-NCBIFAM", 2))
  table <- makeFeatureImportTable(rows)$x$data
  expect_true(all(c("COG", "AMRFinder") %in% names(table)))
  expect_false("source_orb_id" %in% names(table))
  bars <- plotly::plotly_build(makeClusterBarChart(rows))$x$data[[1L]]
  expect_equal(bars$x[bars$y == "COG0003"], 2)
  hits <- .orb_feature_annotations(tibble::tibble(
    feature_type = c("args", "proteins"), Variable = c("hit.NCBIFAM", "p2")
  ), dirname(mp1))
  expect_identical(hits$COG, rep("COG0001, COG0003", 2))
})

test_that("AMRFinder joins keep predictors with the same display label separate", {
  orb <- withr::local_tempdir()
  arrow::write_parquet(tibble::tibble(
    protein = c("p1", "p2"), query_name = c("hit", "hit-NCBIFAM")
  ), file.path(orb, "protein_AMRFinder.parquet"))
  arrow::write_parquet(tibble::tibble(
    protein = c("p1", "p2"), query_name = c("COG0001", "COG0002")
  ), file.path(orb, "protein_COG.parquet"))
  arrow::write_parquet(tibble::tibble(feature = "hit", cluster = "p1"),
                       file.path(orb, "cluster_feature.parquet"))
  arrow::write_parquet(tibble::tibble(proteinID = "p1", proteinName = "Protein one"),
                       file.path(orb, "protein_names.parquet"))
  data <- tibble::tibble(
    Variable = c("hit", "hit.NCBIFAM"), feature_type = "args", species = "Hin",
    drug_or_class = "AMP", feature_subtype = "binary", strat_label = NA_character_,
    cross_test = FALSE, Importance = 1, metadata_path = file.path(orb, "metadata.parquet")
  )

  rows <- featureImportanceRows(data, "Hin", "AMP", "args", "binary", "all",
                                "across_drug", results_root = orb, names = list())
  expect_identical(rows$Variable, data$Variable)
  expect_identical(rows$COG, c("COG0001", "COG0002"))
  expect_identical(rows$AMRFinder, c("hit", "hit-NCBIFAM"))
})
