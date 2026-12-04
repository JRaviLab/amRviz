test_that("the launcher rejects invalid path arguments", {
  for (path in list("", "   ", NA_character_, character(), c("a", "b"), 1, list("a"))) {
    expect_error(launchAMRDashboard(results_root = path), "single non-empty directory path")
  }
  expect_error(launchAMRDashboard(results_root = tempfile()), "does not exist")
})

test_that("the launcher explains ZIP archives and other file inputs", {
  root <- withr::local_tempdir()
  for (name in c("bundle.zip", "bundle.ZIP")) {
    path <- file.path(root, name)
    writeLines("archive placeholder", path)
    expect_error(launchAMRDashboard(results_root = path), "Extract it first")
  }
  path <- file.path(root, "notes.txt")
  writeLines("not an ORB", path)
  expect_error(launchAMRDashboard(results_root = path), "directory, not a file")
})

test_that("the launcher rejects directories without a readable ORB", {
  root <- withr::local_tempdir()
  expect_error(launchAMRDashboard(results_root = root), "No readable ORB")
  writeLines("not JSON", file.path(root, "manifest_broken.json"))
  expect_error(launchAMRDashboard(results_root = root), "No readable ORB")
  missing_metadata <- withr::local_tempdir()
  make_orb(missing_metadata, metadata = FALSE)
  expect_error(launchAMRDashboard(results_root = missing_metadata), "metadata file")
})

test_that("metadata-only ORBs and their parent directories remain valid", {
  root <- withr::local_tempdir()
  manifest <- make_orb(root)
  expect_length(listResultSources(root), 0)
  for (path in c(dirname(manifest), dirname(dirname(manifest)), root)) {
    expect_s3_class(launchAMRDashboard(results_root = path), "shiny.appobj")
  }
})

test_that("model ORBs and the demo remain valid launcher inputs", {
  root <- withr::local_tempdir()
  manifest <- make_orb(root)
  make_amrml_run(file.path(dirname(manifest), "amRml", "run"))
  expect_s3_class(launchAMRDashboard(results_root = root), "shiny.appobj")
  expect_s3_class(launchAMRDashboard(auto_discover = FALSE), "shiny.appobj")
  expect_s3_class(launchAMRDashboard(
    results_root = system.file("extdata", package = "amRviz")), "shiny.appobj")
})
