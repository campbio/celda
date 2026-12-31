# GitHub issue #492: celda_G stores counts as a dgCMatrix
test_that("clusterProbability works for celda_G on sparse counts", {
  simG <- simulateCells("celda_G", L = 3, C = 20, G = 30, seed = 1)
  sce <- selectFeatures(simG, minCount = 1, minCell = 1)
  res <- celda_G(sce, L = 3, maxIter = 2, nchains = 1, verbose = FALSE)
  altExp <- SingleCellExperiment::altExp(res)
  sparse <- methods::as(
    as.matrix(SummarizedExperiment::assay(altExp, "counts")), "dgCMatrix")
  SummarizedExperiment::assay(altExp, "counts") <- sparse
  SingleCellExperiment::altExp(res) <- altExp
  expect_no_error(prob <- clusterProbability(res)$yProbability)
  expect_identical(dim(prob), c(nrow(altExp), 3L))
  expect_equal(rowSums(prob), rep(1, nrow(altExp)))

  # The same labels and counts as a dense matrix give the same result
  dense <- res
  SummarizedExperiment::assay(altExp, "counts") <- as.matrix(sparse)
  SingleCellExperiment::altExp(dense) <- altExp
  expect_equal(prob, clusterProbability(dense)$yProbability)
})

# GitHub issue #542
test_that("clusterProbability works after a sample is removed", {
  # Two overlapping cell types, in different proportions in each sample, so
  # that the probabilities depend on which sample a cell belongs to
  type <- rep(c(1, 2, 1, 2, 1, 2), c(5, 5, 8, 2, 2, 8))
  sample <- rep(c("A", "B", "C"), each = 10)
  set.seed(1)
  counts <- vapply(type, function(i) {
    stats::rpois(20, rep(if (i == 1) c(2, 1) else c(1, 2), each = 10))
  }, integer(20))
  dimnames(counts) <- list(paste0("g", 1:20), paste0("c", 1:30))
  fits <- list(
    celda_C(counts, sampleLabel = sample, K = 2, maxIter = 2, nchains = 1,
      verbose = FALSE),
    celda_CG(counts, sampleLabel = sample, K = 2, L = 3, maxIter = 2,
      nchains = 1, verbose = FALSE)
  )
  for (fit in fits) {
    subset <- fit[, sample != "A"]
    expect_length(unique(celdaClusters(subset)), 2)
    clean <- subset
    sampleLabel(clean) <- droplevels(sampleLabel(clean))
    expect_no_error(prob <- clusterProbability(subset))
    expect_equal(prob, clusterProbability(clean))
  }
})
