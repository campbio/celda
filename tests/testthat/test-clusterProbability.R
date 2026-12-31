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
