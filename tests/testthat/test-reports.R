# Report functions
library(celda)
context("Testing the HTML reports")

data(sceCeldaCG, envir = environment())

test_that("The reports name missing packages before rendering (#516)", {
  skip_if_not_installed("rmarkdown")
  requirePackage <- base::requireNamespace
  local_mocked_bindings(
    requireNamespace = function(package, ...) {
      !package %in% c("singleCellTK", "kableExtra") &&
        requirePackage(package, ...)
    },
    .package = "base"
  )
  local_mocked_bindings(
    render = function(...) stop("rendering started"),
    .package = "rmarkdown"
  )
  folder <- withr::local_tempdir()

  expect_error(
    reportCeldaCGPlotResults(sceCeldaCG, "celda_UMAP", output_dir = folder),
    "not installed: 'singleCellTK', 'kableExtra'. Install them with",
    fixed = TRUE
  )
  # The run report has no kableExtra tables
  expect_error(
    reportCeldaCGRun(sceCeldaCG, L = 10, K = 5, output_dir = folder),
    "BiocManager::install(c('singleCellTK'))",
    fixed = TRUE
  )
})
