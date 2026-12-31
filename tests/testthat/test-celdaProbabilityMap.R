# celdaProbabilityMap
library(celda)
context("Testing celdaProbabilityMap")

data(sceCeldaC)
sampleProbability <- function(sce) {
  factorizeMatrix(sce, type = "proportion")$proportions$sample
}
expected <- sampleProbability(sceCeldaC)

# The matrix shown in the first heatmap
.absoluteProbability <- function(plots) {
  plots@ht_list[[1]]@matrix
}

test_that("celdaProbabilityMap works without featureSubset (#499)", {
  x <- .moveToCustom(sceCeldaC)
  shown <- NULL
  expect_no_error(
    shown <- .absoluteProbability(
      celdaProbabilityMap(x, altExpName = "custom", level = "sample")
    )
  )
  expect_equal(shown, expected)
})

test_that("celdaProbabilityMap shows the altExpName model (#499)", {
  # "featureSubset" holds a model with the same K but the labels reversed
  k <- seq_len(nlevels(celdaClusters(sceCeldaC)))
  reversed <- recodeClusterZ(sceCeldaC, from = k, to = rev(k))
  expect_false(isTRUE(all.equal(sampleProbability(reversed), expected)))

  x <- .moveToCustom(sceCeldaC, other = altExp(reversed, "featureSubset"))
  plots <- celdaProbabilityMap(x, altExpName = "custom", level = "sample")
  expect_equal(.absoluteProbability(plots), expected)
})
