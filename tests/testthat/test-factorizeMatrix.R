data(sceCeldaC, sceCeldaG, sceCeldaCG)

# Move the features of one module, or the cells of one cluster, to group 1
emptyModule <- function(sce, module) {
  y <- celdaModules(sce)
  y[y == module] <- "1"
  celdaModules(sce) <- y
  sce
}
emptyCluster <- function(sce, cluster) {
  z <- celdaClusters(sce)
  z[z == cluster] <- "1"
  celdaClusters(sce) <- z
  sce
}

# GitHub issue #493
test_that("factorizeMatrix keeps a zero column for an empty module", {
  for (sce in list(sceCeldaG, sceCeldaCG)) {
    L <- nlevels(celdaModules(sce))
    LNames <- paste0("L", seq_len(L))
    for (module in c(L, 2)) {
      expect_no_error(fm <- factorizeMatrix(emptyModule(sce, module)))
      for (res in fm) {
        expect_identical(colnames(res$module), LNames)
        expect_true(all(res$module[, module] == 0))
      }
      expect_equal(unname(colSums(fm$posterior$module)),
        as.numeric(seq_len(L) != module))
    }
  }
})

test_that("factorizeMatrix keeps K when a cluster is empty", {
  for (sce in list(sceCeldaC, sceCeldaCG)) {
    K <- nlevels(celdaClusters(sce))
    fm <- factorizeMatrix(emptyCluster(sce, 2))
    # The cluster matrix is called "module" for celda_C
    name <- intersect(c("cellPopulation", "module"), names(fm$counts))[1]
    for (type in c("counts", "proportions")) {
      expect_identical(ncol(fm[[type]][[name]]), K)
      expect_true(all(fm[[type]][[name]][, 2] == 0))
      expect_true(all(fm[[type]]$sample[2, ] == 0))
    }
    posterior <- fm$posterior[[name]][, 2]
    expect_equal(unname(posterior), rep(1 / length(posterior),
      length(posterior)))
  }
})

test_that("factorizeMatrix works when only one group has members", {
  onlySecond <- function(mat) {
    expect_equal(unname(colSums(mat)), as.numeric(seq_len(ncol(mat)) == 2))
  }
  expect_no_error(
    fm <- factorizeMatrix(sceCeldaC[, celdaClusters(sceCeldaC) == 2]))
  onlySecond(fm$proportions$module)
  expect_no_error(
    fm <- factorizeMatrix(sceCeldaCG[, celdaClusters(sceCeldaCG) == 2]))
  onlySecond(fm$proportions$cellPopulation)
  for (sce in list(sceCeldaG, sceCeldaCG)) {
    y <- celdaModules(sce)
    y[] <- "2"
    celdaModules(sce) <- y
    expect_no_error(fm <- factorizeMatrix(sce))
    onlySecond(fm$proportions$module)
    onlySecond(fm$posterior$module)
  }
})

test_that("factorizeMatrix handles a module with only zero counts", {
  for (sce in list(sceCeldaG, sceCeldaCG)) {
    altExp <- SingleCellExperiment::altExp(sce)
    counts <- SummarizedExperiment::assay(altExp, "counts")
    counts[celdaModules(sce) == 2, ] <- 0L
    SummarizedExperiment::assay(altExp, "counts") <- counts
    SingleCellExperiment::altExp(sce) <- altExp
    expect_no_error(fm <- factorizeMatrix(sce))
    expect_true(all(fm$proportions$module[, 2] == 0))
    # delta still gives the module's features equal posterior weight
    expect_equal(sum(fm$posterior$module[, 2]), 1)
  }
})

test_that("factorizeMatrix handles an empty module in a celda model", {
  data(celdaGSim, celdaGMod)
  y <- as.integer(celdaClusters(celdaGMod)$y)
  y[y == 2] <- 1L
  model <- celdaGMod
  model@clusters$y <- y
  expect_no_error(
    fm <- factorizeMatrix(celdaGSim$counts, model, type = "posterior"))
  expect_true(all(fm$posterior$module[, 2] == 0))
})

test_that("reorderCelda and perplexity work with an empty module", {
  for (sce in list(sceCeldaG, sceCeldaCG)) {
    sce <- emptyModule(sce, 2)
    expect_no_error(perp <- perplexity(sce))
    expect_true(is.finite(perp))
    expect_no_error(res <- suppressMessages(reorderCelda(sce)))
    expect_identical(nlevels(celdaModules(res)),
      nlevels(droplevels(celdaModules(sce))))
  }
})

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
