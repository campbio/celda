# celdaGridSearch
library(celda)

gsSim <- selectFeatures(
  simulateCells("celda_C", S = 2, C = 50, G = 40, K = 3)
)

test_that("celdaGridSearch with one core doesn't start a cluster (#533)", {
  # Workers in a cluster load the installed celda, not the code in this
  # session, and fail when none is installed (#533).
  local_mocked_bindings(
    makeCluster = function(...) stop("makeCluster was called"),
    .package = "parallel"
  )
  expect_no_error(
    res <- celdaGridSearch(gsSim,
      model = "celda_C",
      paramsTest = list(K = 3),
      paramsFixed = list(sampleLabel = sampleLabel(gsSim)),
      maxIter = 2,
      nchains = 1,
      cores = 1,
      verbose = FALSE,
      perplexity = FALSE
    )
  )
  expect_identical(nrow(runParams(res)), 1L)
  expect_s4_class(resList(res)[[1]], "celda_C")
})

# GitHub issue #484: non-integer counts must be rejected
test_that("celdaGridSearch stops on non-integer counts", {
  fractional <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = as.matrix(counts(gsSim)) + 0.5)
  )
  fractional <- selectFeatures(fractional, minCount = 0, minCell = 0)
  expect_error(
    celdaGridSearch(fractional,
      model = "celda_C",
      paramsTest = list(K = 3),
      maxIter = 2,
      nchains = 1,
      verbose = FALSE,
      perplexity = FALSE
    ),
    regexp = "'x' must contain whole-number counts"
  )
})
