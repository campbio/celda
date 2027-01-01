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

test_that("celdaProbabilityMap leaves out clusters without cells (#578)", {
  data(sceCeldaCG, envir = environment())
  results <- altExp(sceCeldaCG)
  clusters <- as.integer(as.character(results$celda_cell_cluster))
  clusters[clusters == 3] <- 2L
  results$celda_cell_cluster <- factor(clusters, levels = 1:5)
  altExp(sceCeldaCG) <- results
  plots <- celdaProbabilityMap(sceCeldaCG, level = "sample")
  for (heatmap in plots@ht_list) {
    expect_identical(rownames(heatmap@matrix), paste0("K", c(1, 2, 4, 5)))
    expect_false(anyNA(heatmap@matrix))
  }
})

test_that("celdaProbabilityMap shows equal shares as average (#578)", {
  data(sceCeldaCG, envir = environment())
  # Cluster 1 has 2 of 10 cells in both samples. The shares of a sample don't
  # add up to exactly 1, so dividing by their sum again would make them differ.
  for (sce in list(sceCeldaC, sceCeldaCG)) {
    sce <- sce[, 1:20]
    results <- altExp(sce)
    results$celda_cell_cluster <- factor(
      rep(c(1:3, 1:2), c(2, 7, 1, 2, 8)),
      levels = seq_len(metadata(results)$celda_parameters$K)
    )
    results$celda_sample_label <- factor(rep(c("a", "b"), each = 10))
    metadata(results)$celda_parameters$sampleLevels <- c("a", "b")
    altExp(sce) <- results
    plots <- celdaProbabilityMap(sce, level = "sample")
    shown <- plots@ht_list[[2]]@matrix
    expect_equal(unname(shown["K1", ]), c(0, 0))
    expect_true(all(shown["K2", ] != 0))
  }
})

test_that("celdaProbabilityMap works for one cell population in use (#578)", {
  data(sceCeldaCG, envir = environment())
  results <- altExp(sceCeldaCG)
  results$celda_cell_cluster <- factor(rep(1, ncol(results)), levels = 1:5)
  altExp(sceCeldaCG) <- results
  plots <- NULL
  expect_no_error(plots <- celdaProbabilityMap(sceCeldaCG))
  shown <- if (!is.null(plots)) plots@ht_list[[2]]@matrix
  expect_identical(dim(shown), c(10L, 1L))
  expect_true(all(shown == 0))
})
