## Tests for makeMetadataSankey

test_that("makeMetadataSankey returns NULL for NULL input", {
  expect_null(makeMetadataSankey(NULL))
})

test_that("makeMetadataSankey returns NULL for non-data.frame input", {
  expect_null(makeMetadataSankey("not a data frame"))
  expect_null(makeMetadataSankey(list(a = 1)))
})

test_that("makeMetadataSankey returns NULL for zero-row data", {
  df <- tibble::tibble()
  expect_null(makeMetadataSankey(df))
})

test_that("makeMetadataSankey returns NULL when required columns are missing", {
  df <- tibble::tibble(
    genome_drug.antibiotic = "ampicillin",
    drug_class = "beta-lactams"
  )
  expect_null(makeMetadataSankey(df))
})

test_that("makeMetadataSankey returns NULL when all rows are filtered out", {
  df <- tibble::tibble(
    genome_drug.resistant_phenotype = c("Indeterminate", "Intermediate"),
    genome_drug.antibiotic = c("ampicillin", "tetracycline"),
    genome.isolation_country = c("USA", "Canada"),
    genome.host_common_name = c("Human", "Bovine"),
    genome.isolation_source = c("blood", "feces"),
    drug_class = c("beta-lactams", "tetracyclines")
  )
  expect_null(makeMetadataSankey(df))
})

test_that("makeMetadataSankey returns a Sankey htmlwidget for valid data", {
  skip_if_not_installed("networkD3")

  df <- tibble::tibble(
    genome_drug.resistant_phenotype = rep(c("Resistant", "Susceptible"), 3),
    genome_drug.antibiotic = rep(c("ampicillin", "tetracycline"), 3),
    genome.isolation_country = rep(c("USA", "Canada", "UK"), 2),
    genome.host_common_name = rep(c("Human", "Bovine"), 3),
    genome.isolation_source = rep(c("blood", "feces", "urine"), 2),
    drug_class = rep(c("beta-lactams", "tetracyclines"), 3)
  )

  result <- makeMetadataSankey(df)
  expect_s3_class(result, "htmlwidget")
})

test_that("makeMetadataSankey respects max_classes parameter", {
  skip_if_not_installed("networkD3")

  df <- tibble::tibble(
    genome_drug.resistant_phenotype = rep("Resistant", 6),
    genome_drug.antibiotic = rep("ampicillin", 6),
    genome.isolation_country = rep("USA", 6),
    genome.host_common_name = rep("Human", 6),
    genome.isolation_source = rep("blood", 6),
    drug_class = c("a", "a", "b", "b", "c", "d")
  )

  result <- makeMetadataSankey(df, max_classes = 2)
  expect_s3_class(result, "htmlwidget")
})

test_that("the Sankey keeps records with no host or isolation source", {
  # Country A has no host or source recorded; dropping those records would
  # drop the country from the Sankey.
  df <- data.frame(
    genome_drug.resistant_phenotype = c("Resistant", "Susceptible", "Resistant"),
    genome_drug.antibiotic = c("ampicillin", "ampicillin", "ampicillin"),
    genome.isolation_country = c("Australia", "Australia", "France"),
    genome.host_common_name = c(NA, "", "Human"),
    genome.isolation_source = c(NA, NA, "blood"),
    drug_class = "PEN",
    stringsAsFactors = FALSE
  )
  flow <- metadataSankey(df)
  labels <- split(flow$nodes$label, flow$nodes$tier)
  expect_setequal(labels$country, c("Australia", "France"))
  expect_true(.SANKEY_MISSING %in% labels$host)
  expect_true(.SANKEY_MISSING %in% labels$source)
  # Every record reaches the last tier.
  to_source <- flow$links[startsWith(flow$links$to, "source:"), ]
  expect_equal(sum(to_source$records), 3)
})

test_that("the Sankey shortens long drug and class names, keeping the code", {
  expect_equal(
    .sankey_label(c(
      "ampicillin (AMP)", "trimethoprim-sulfamethoxazole (SXT)",
      "penicillins-beta_lactamase_inhibitors (PEN-BLI)", "colistin",
      "trimethoprim_derivatives"
    )),
    c(
      "ampicillin (AMP)", "trimethoprim-su\u2026 (SXT)",
      "penicillins-bet\u2026 (PEN-BLI)", "colistin", "trimethoprim de\u2026"
    )
  )
  df <- data.frame(
    genome_drug.resistant_phenotype = "Resistant",
    genome_drug.antibiotic = "trimethoprim-sulfamethoxazole (SXT)",
    genome.isolation_country = "France",
    genome.host_common_name = "Human",
    genome.isolation_source = "blood",
    drug_class = "trimethoprim-sulfonamides (TMD-SUL)",
    stringsAsFactors = FALSE
  )
  flow <- metadataSankey(df)
  labels <- split(flow$nodes$label, flow$nodes$tier)
  expect_equal(labels$drug, "trimethoprim-su\u2026 (SXT)")
  expect_equal(labels$drug_class, "trimethoprim-su\u2026 (TMD-SUL)")
})

test_that("the Sankey groups less common countries by region", {
  df <- data.frame(
    genome_drug.resistant_phenotype = "Resistant",
    genome_drug.antibiotic = "ampicillin",
    genome.isolation_country = c(rep("Australia", 3), rep("China", 2), "India", "Nepal", "Brazil"),
    genome.host_common_name = "Human",
    genome.isolation_source = "blood",
    drug_class = "PEN",
    stringsAsFactors = FALSE
  )
  flow <- metadataSankey(df, top_countries = 2)
  countries <- flow$nodes$label[flow$nodes$tier == "country"]
  expect_setequal(countries, c(
    "Australia", "China", "Other: Asia", "Other: Americas"
  ))
  # Grouping keeps every record.
  to_country <- flow$links[startsWith(flow$links$to, "country:"), ]
  expect_equal(sum(to_country$records), 8)
  # Enough room shows every country by name.
  all <- metadataSankey(df, top_countries = 30)
  expect_setequal(all$nodes$label[all$nodes$tier == "country"], unique(df$genome.isolation_country))
})

test_that("the Sankey can label drugs and classes by code alone", {
  expect_equal(
    .sankey_label(
      c("trimethoprim-sulfamethoxazole (SXT)", "aminoglycosides (AMG)", "colistin"),
      style = "codes"
    ),
    c("SXT", "AMG", "colistin")
  )
  df <- data.frame(
    genome_drug.resistant_phenotype = "Resistant",
    genome_drug.antibiotic = "trimethoprim-sulfamethoxazole (SXT)",
    genome.isolation_country = "France",
    genome.host_common_name = "Human",
    genome.isolation_source = "blood",
    drug_class = "trimethoprim-sulfonamides (TMD-SUL)",
    stringsAsFactors = FALSE
  )
  flow <- metadataSankey(df, drug_labels = "codes")
  labels <- split(flow$nodes$label, flow$nodes$tier)
  expect_equal(labels$drug, "SXT")
  expect_equal(labels$drug_class, "TMD-SUL")
})

test_that("Sankey colors stay the same whatever labels, countries or classes are shown", {
  skip_if_not_installed("networkD3")
  df <- data.frame(
    genome_drug.resistant_phenotype = c("Resistant", "Susceptible", "Resistant", "Resistant"),
    genome_drug.antibiotic = c("ampicillin (AMP)", "ampicillin (AMP)", "gentamicin (GEN)", "tetracycline (TET)"),
    genome.isolation_country = c("Australia", "China", "India", "France"),
    genome.host_common_name = "Human",
    genome.isolation_source = "blood",
    drug_class = c("penicillins (PEN)", "penicillins (PEN)", "aminoglycosides (AMG)", "tetracyclines (TET)"),
    stringsAsFactors = FALSE
  )
  flow <- metadataSankey(df, drug_classes = c("penicillins (PEN)", "aminoglycosides (AMG)"))
  group <- stats::setNames(flow$nodes$group, flow$nodes$id)
  # Drugs take their class's color; places and hosts share one neutral color.
  expect_equal(group[["drug:ampicillin (AMP)"]], "penicillins (PEN)")
  expect_equal(group[["drug_class:aminoglycosides (AMG)"]], "aminoglycosides (AMG)")
  expect_equal(unique(group[startsWith(names(group), "country:")]), .SANKEY_NEUTRAL)
  # Every class of the species is in the color domain, even ones not shown.
  expect_equal(flow$classes, sort(unique(df$drug_class)))

  scale <- function(...) makeMetadataSankey(df, ...)$x$options$colourScale
  base <- scale(drug_classes = "penicillins (PEN)")
  expect_identical(scale(drug_classes = "penicillins (PEN)", drug_labels = "codes"), base)
  expect_identical(scale(drug_classes = "penicillins (PEN)", top_countries = 1), base)
  expect_identical(scale(drug_classes = c("penicillins (PEN)", "tetracyclines (TET)")), base)
})
