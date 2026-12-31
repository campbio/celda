# GitHub issue #542
test_that("perplexity is correct after a sample is removed", {
  data(sceCeldaC)
  keep <- sampleLabel(sceCeldaC) != "Sample_1"
  sce <- sceCeldaC[, keep]
  altExp <- SingleCellExperiment::altExp(sce)
  counts <- as.matrix(SummarizedExperiment::assay(altExp, "counts"))
  param <- S4Vectors::metadata(altExp)$celda_parameters
  z <- as.integer(celdaClusters(sce))
  s <- as.character(sampleLabel(sce))

  # Marginal log-likelihood of each cell, computed directly
  phi <- vapply(seq_len(param$K), function(k) {
    n <- rowSums(counts[, z == k, drop = FALSE]) + param$beta
    n / sum(n)
  }, numeric(nrow(counts)))
  logLik <- vapply(seq_len(ncol(counts)), function(i) {
    theta <- tabulate(z[s == s[i]], param$K) + param$alpha
    matrixStats::logSumExp(
      colSums(counts[, i] * log(phi)) + log(theta / sum(theta)))
  }, numeric(1))
  expected <- exp(-sum(logLik) / sum(counts))

  expect_no_error(res <- perplexity(sce))
  expect_equal(res, expected)
})

test_that("perplexity of a celda_CG subset matches refreshed labels", {
  data(sceCeldaCG)
  sce <- sceCeldaCG[, sampleLabel(sceCeldaCG) != "Sample_1"]
  clean <- sce
  altExp <- SingleCellExperiment::altExp(clean)
  altExp$celda_sample_label <- droplevels(altExp$celda_sample_label)
  S4Vectors::metadata(altExp)$celda_parameters$sampleLevels <-
    levels(altExp$celda_sample_label)
  SingleCellExperiment::altExp(clean) <- altExp
  expect_no_error(res <- perplexity(sce))
  expect_equal(res, perplexity(clean))
})

test_that("perplexity ignores unused sample levels in a celda model", {
  data(celdaCSim, celdaCMod, celdaCGSim, celdaCGMod)
  for (x in list(list(celdaCSim, celdaCMod), list(celdaCGSim, celdaCGMod))) {
    unused <- x[[2]]
    unused@sampleLabel <- factor(as.character(sampleLabel(unused)),
      levels = c("Sample_0", levels(sampleLabel(unused))))
    expect_no_error(res <- perplexity(x[[1]]$counts, unused))
    expect_equal(res, perplexity(x[[1]]$counts, x[[2]]))
  }
})
