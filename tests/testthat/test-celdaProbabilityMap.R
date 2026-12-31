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

test_that("celdaProbabilityMap works for celda_CG with one sample (#500)", {
  data(sceCeldaCG, envir = environment())
  results <- altExp(sceCeldaCG, "featureSubset")
  results$celda_sample_label <- factor(rep("Sample_1", ncol(results)))
  metadata(results)$celda_parameters$sampleLevels <- "Sample_1"
  altExp(sceCeldaCG, "featureSubset") <- results

  plots <- NULL
  expect_no_error(plots <- celdaProbabilityMap(sceCeldaCG, level = "sample"))
  # Relative abundance needs two samples, so there is only one heatmap
  expect_s4_class(plots, "Heatmap")
  expect_equal(plots@matrix, sampleProbability(sceCeldaCG))
  expect_equal(ncol(plots@matrix), 1)
})
