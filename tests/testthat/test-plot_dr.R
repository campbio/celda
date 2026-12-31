# plotDimReduceFeature
library(SingleCellExperiment)

# Fixed values, so no random seed is needed
countsMat <- matrix(c(1, 5, 2, 8, 3, 6, 4, 9, 7, 2,
                      3, 1, 6, 2, 9, 4, 8, 5, 2, 7,
                      6, 3, 1, 7, 2, 8, 5, 4, 9, 3),
                    nrow = 3,
                    byrow = TRUE,
                    dimnames = list(c("A", "B", "C"), paste0("cell", 1:10)))
dim1 <- seq_len(10)
dim2 <- rev(seq_len(10))

# Labels that the plot shows on its facet panels, in panel order
.facetLabels <- function(g) {
  panels <- data.frame(facet = levels(g$data$facet))
  unname(unlist(g$facet$params$labeller(panels)))
}

test_that("plotDimReduceFeature keeps headers on the right panels", {
  expect_warning(
    g <- plotDimReduceFeature(countsMat,
                              features = c("A", "missing", "C"),
                              dim1 = dim1,
                              dim2 = dim2,
                              headers = c("hA", "hMissing", "hC")),
    regexp = "not present in 'x': missing"
  )
  expect_equal(levels(g$data$facet), c("A", "C"))
  expect_equal(.facetLabels(g), c("hA", "hC"))
})

test_that("plotDimReduceFeature keeps displayName labels on the right panels", {
  sce <- SingleCellExperiment(assays = list(counts = countsMat))
  rowData(sce)$symbol <- c("symA", "symB", "symC")
  altExp(sce, "featureSubset") <- sce
  reducedDim(altExp(sce, "featureSubset"), "dr") <- cbind(dim1, dim2)

  expect_warning(
    g <- plotDimReduceFeature(sce,
                              features = c("symA", "missing", "symC"),
                              reducedDimName = "dr",
                              displayName = "symbol"),
    regexp = "not present in 'x': missing"
  )
  expect_equal(levels(g$data$facet), c("A", "C"))
  expect_equal(.facetLabels(g), c("symA", "symC"))
})

test_that("plotDimReduceFeature uses headers over displayName", {
  sce <- SingleCellExperiment(assays = list(counts = countsMat))
  rowData(sce)$symbol <- c("symA", "symB", "symC")
  altExp(sce, "featureSubset") <- sce
  reducedDim(altExp(sce, "featureSubset"), "dr") <- cbind(dim1, dim2)

  expect_warning(
    g <- plotDimReduceFeature(sce,
                              features = c("symA", "missing", "symC"),
                              reducedDimName = "dr",
                              displayName = "symbol",
                              headers = c("hA", "hMissing", "hC")),
    regexp = "not present in 'x': missing"
  )
  expect_equal(levels(g$data$facet), c("A", "C"))
  expect_equal(.facetLabels(g), c("hA", "hC"))
})

test_that("plotDimReduceFeature checks headers length with displayName", {
  sce <- SingleCellExperiment(assays = list(counts = countsMat))
  rowData(sce)$symbol <- c("symA", "symB", "symC")
  altExp(sce, "featureSubset") <- sce
  reducedDim(altExp(sce, "featureSubset"), "dr") <- cbind(dim1, dim2)

  expect_error(
    plotDimReduceFeature(sce,
                         features = c("symA", "symC"),
                         reducedDimName = "dr",
                         displayName = "symbol",
                         headers = c("hA", "hB", "hC")),
    regexp = "must be the same length as .features. \\(3 and 2\\)"
  )
})

test_that("plotDimReduceFeature falls back to displayName if exactMatch FALSE", {
  sce <- SingleCellExperiment(assays = list(counts = countsMat))
  rowData(sce)$symbol <- c("symA", "symB", "symC")
  altExp(sce, "featureSubset") <- sce
  reducedDim(altExp(sce, "featureSubset"), "dr") <- cbind(dim1, dim2)

  expect_warning(
    g <- plotDimReduceFeature(sce,
                              features = c("symA", "symC"),
                              reducedDimName = "dr",
                              displayName = "symbol",
                              headers = c("hA", "hC"),
                              exactMatch = FALSE),
    regexp = "not used because .exactMatch. is FALSE"
  )
  expect_equal(.facetLabels(g), c("symA", "symC"))
})

# plotDimReduceModule
# Module probabilities by cell; module 2 has the same value in every cell
moduleProbability <- matrix(c(0.1, 0.2, 0.3, 0.4,
                              0, 0, 0, 0,
                              0.9, 0.8, 0.7, 0.6),
                            nrow = 3,
                            byrow = TRUE,
                            dimnames = list(c("L1", "L2", "L3"),
                                            paste0("cell", 1:4)))

.modulePlotData <- function(probability, modules = NULL) {
  g <- .plotDimReduceModule(
    dim1 = 1:4, dim2 = 4:1,
    factorized = list(proportions = list(cell = probability)),
    modules = modules, rescale = TRUE, limits = c(0, 1), size = 1,
    xlab = "x", ylab = "y", colorLow = "grey90", colorHigh = "red",
    ncol = NULL, decreasing = FALSE
  )
  g$data
}

test_that("plotDimReduceModule keeps the order of modules (#501)", {
  for (modules in list(c("3", "1", "2"), c(3, 1, 2))) {
    data <- .modulePlotData(moduleProbability, modules)
    expect_equal(levels(data$facet), c("L3", "L1", "L2"))
  }
  # Each panel still shows its own module
  third <- data[data$facet == "L3", ]
  expect_equal(third$Expression[order(third$x)], c(1, 2 / 3, 1 / 3, 0))

  # Numbers are module names, not positions
  rownames(moduleProbability) <- c("L3", "L1", "L2")
  data <- .modulePlotData(moduleProbability, c(1, 3, 2))
  expect_equal(levels(data$facet), c("L1", "L3", "L2"))
})

test_that("plotDimReduceModule allows unknown and repeated modules (#501)", {
  data <- NULL
  expect_no_error(data <- .modulePlotData(moduleProbability, c("99", "1")))
  expect_equal(levels(data$facet), "L1")
  data <- NULL
  expect_no_error(
    data <- .modulePlotData(moduleProbability, c("1", "1", "2"))
  )
  expect_equal(levels(data$facet), c("L1", "L2"))
  expect_error(.modulePlotData(moduleProbability, "99"), "do not exist")
})

test_that("plotDimReduceModule rescales a constant module to 0 (#502)", {
  for (value in c(0, 0.5)) {
    moduleProbability["L2", ] <- value
    data <- .modulePlotData(moduleProbability)
    expect_equal(data$Expression[data$facet == "L2"], rep(0, 4))
    # The other modules still span 0 to 1
    expect_equal(range(data$Expression[data$facet == "L1"]), c(0, 1))
    expect_equal(range(data$Expression[data$facet == "L3"]), c(0, 1))
  }
})
