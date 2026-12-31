data(sceCeldaC, sceCeldaG, sceCeldaCG)

# GitHub issue #542
test_that("factorizeMatrix names the samples that are present", {
  for (sce in list(sceCeldaC, sceCeldaCG)) {
    for (dropped in c("Sample_1", "Sample_2", "Sample_5")) {
      keep <- sampleLabel(sce) != dropped
      expect_no_error(fm <- factorizeMatrix(sce[, keep]))
      expected <- table(celdaClusters(sce)[keep],
        droplevels(sampleLabel(sce)[keep]))
      expect_identical(colnames(fm$counts$sample), colnames(expected))
      expect_equal(unname(fm$counts$sample),
        matrix(as.integer(expected), nrow(expected)))
    }
    # Names follow the labels, not the names stored when fitting
    renamed <- sce
    newNames <- c(Sample_1 = "e", Sample_2 = "d", Sample_3 = "c",
      Sample_4 = "b", Sample_5 = "a")
    sampleLabel(renamed) <- factor(
      unname(newNames[as.character(sampleLabel(sce))]))
    before <- factorizeMatrix(sce)$counts$sample
    after <- factorizeMatrix(renamed)$counts$sample
    expect_identical(colnames(after), c("a", "b", "c", "d", "e"))
    for (sample in names(newNames)) {
      expect_identical(after[, newNames[[sample]]], before[, sample])
    }
  }
})

test_that("celdaUmap works for celda_CG after a sample is removed", {
  sce <- sceCeldaCG[, sampleLabel(sceCeldaCG) != "Sample_1"]
  expect_no_error(res <- suppressMessages(celdaUmap(sce)))
  expect_identical(
    nrow(SingleCellExperiment::reducedDim(
      SingleCellExperiment::altExp(res), "celda_UMAP")), ncol(sce))
})
