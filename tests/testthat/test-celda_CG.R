# celda_CG
library(celda)
context("Testing celda_CG")

K <- 5
L <- 10
celdaCGSim <- simulateCells("celda_CG", K = K, L = L)
counts(celdaCGSim) <- as(counts(celdaCGSim), "dgCMatrix")
celdaCGSim <- selectFeatures(celdaCGSim, 0, 0)
modelCG <- celda_CG(celdaCGSim,
    sampleLabel = celdaCGSim$celda_sample_label,
    K = K,
    L = L,
    zInitialize = "random",
    yInitialize = "random",
    nchains = 1,
    algorithm = "EM",
    verbose = FALSE)
factorized <- factorizeMatrix(modelCG)

# celda_CG
test_that(desc = "Testing simulation and celda_CG model", {
    expect_true(all(sweep(factorized$counts$cell,
        2,
        colSums(counts(altExp(celdaCGSim))),
        "/") == factorized$proportions$cell))
    expect_equal(K,
        ncol(factorized$proportions$cellPopulation))
    expect_equal(L,
        nrow(factorized$proportions$cellPopulation))
})

# Cluster probabilities
test_that(desc = "Testing clusterProbability with celda_CG", {
    clustProb <- clusterProbability(modelCG)
    expect_true(all(round(rowSums(clustProb$zProbability), 10) == 1) &
            nrow(clustProb$zProbability) == ncol(modelCG))
    expect_true(all(round(rowSums(clustProb$yProbability), 10) == 1) &
            nrow(clustProb$yProbability) == nrow(modelCG))
    clustProb <- clusterProbability(modelCG, log = TRUE)
})

test_that(desc = paste0("Testing simulateCells celda_CG error checking with",
    " low gamma"), {
        expect_warning(simulateCells(model = "celda_CG", gamma = 0.1))
    })

test_that(desc = paste0("Testing simulateCells celda_CG, make sure all genes",
    " expressed"), {
        simCellsLow <- simulateCells(model = "celda_CG",
            G = 1000,
            C = 300,
            CRange = c(1, 100),
            NRange = c(1, 100))
        expect_true(all(rowSums(counts(simCellsLow)) > 0))
    })


# Ensure logLikelihood calculates the expected values
test_that(desc = "Testing logLikelihood functions for celda_CG", {
    expect_lt(logLikelihood(modelCG), 0)

    fakeZ <- as.integer(celdaClusters(modelCG))
    fakeZ[1] <- K + 1
    expect_error(.logLikelihoodcelda_CG(
      K = K,
      L = L,
      y = as.integer(celdaModules(modelCG)),
      z = fakeZ,
      delta = 1,
      gamma = 1,
      beta = 1,
      alpha = 1,
      s = modelCG$celda_sample_label,
      counts = counts(altExp(modelCG))),
        paste0("A cell cluster label is greater than the number ",
        "of cell clusters, K."), fixed = TRUE)

    fakeY <- as.integer(celdaModules(modelCG))
    fakeY[1] <- L + 1
    expect_error(.logLikelihoodcelda_CG(
        y = fakeY,
        z = as.integer(celdaClusters(modelCG)),
        delta = 1,
        gamma = 1,
        beta = 1,
        alpha = 1,
        K = K,
        L = L,
        s = modelCG$celda_sample_label,
        counts = counts(altExp(modelCG))),
        paste0("A feature module label is greater than the number ",
        "of feature modules, L."), fixed = TRUE)
})

# normalizeCounts
test_that(desc = "Testing normalizeCounts with celda_CG", {
    normCounts <- normalizeCounts(counts(celdaCGSim))
    expect_equal(dim(normCounts), dim(counts(celdaCGSim)))
    expect_equal(rownames(normCounts), rownames(counts(celdaCGSim)))
    expect_equal(colnames(normCounts), colnames(counts(celdaCGSim)))
    expect_error(normalizeCounts(counts(celdaCGSim),
        transformationFun = "scale"),
        "'transformationFun' needs to be of class 'function'")
    expect_error(normalizeCounts(counts(celdaCGSim), scaleFun = "scale"),
        "'scaleFun' needs to be of class 'function'")
})

# recodeClusterY
test_that(desc = "Testing recodeClusterY with celda_CG", {
    expect_error(recodeClusterY(modelCG,
        from = NULL,
        to = ""))
    expect_error(recodeClusterY(modelCG,
        from = c(1, 2, 3, 4, 5),
        to = c(1, 2, 4, 3, 6)))
    expect_error(recodeClusterY(modelCG,
        from = c(1, 2, 3, 4, 6),
        to = c(1, 2, 4, 3, 5)))
    newRecoded <- recodeClusterY(modelCG,
        from = c(1, 2, 3, 4, 5),
        to = c(3, 2, 1, 4, 5))
    expect_equal(celdaModules(modelCG) == 1, celdaModules(newRecoded) == 3)
})

# recodeClusterZ
test_that(desc = "Testing recodeClusterZ with celda_CG", {
    expect_error(recodeClusterZ(modelCG,
        from = NULL,
        to = ""))
    expect_error(recodeClusterZ(modelCG,
        from = c(1, 2, 3, 4, 5),
        to = c(1, 2, 3, 4, 6)))
    expect_error(recodeClusterZ(modelCG,
        from = c(1, 2, 3, 4, 6),
        to = c(1, 2, 3, 4, 5)))
    newRecoded <- recodeClusterZ(modelCG,
        from = c(1, 2, 3, 4, 5),
        to = c(5, 4, 3, 2, 1))
    expect_equal(celdaClusters(modelCG) == 1, celdaClusters(newRecoded) == 5)
})


# topRank
test_that(desc = "Testing topRank with celda_CG", {
    topRank <- topRank(matrix = factorized$proportions$module,
        n = 1000,
        threshold = NULL)
    expect_equal(names(topRank), c("index", "names"))
})

# celdaHeatmap
test_that(desc = "Testing celdaHeatmap with celda_CG", {
  plt <- celdaHeatmap(modelCG)
  expect_equal(class(plt), c("gtable", "gTree", "grob", "gDesc"))
})

# moduleHeatmap
test_that(desc = "Testing moduleHeatmap with celda_CG", {
    plt <- moduleHeatmap(modelCG, featureModule = c(2, 3),
                         topCells = 10, topFeatures = 10)
    expect_is(plt, "list")
})

test_that(desc = "moduleHeatmap stops on missing column or row names", {
  # Clear the main object's column names too, or altExp<- restores them
  noColnames <- modelCG
  colnames(noColnames) <- NULL
  noColnamesAltExp <- altExp(noColnames)
  colnames(noColnamesAltExp) <- NULL
  altExp(noColnames) <- noColnamesAltExp
  colnamesMessage <- paste0(
    "colnames(altExp(x, altExpName)) is NULL. ",
    "Assign column names to x and try again."
  )
  expect_error(
    moduleHeatmap(noColnames),
    regexp = colnamesMessage,
    fixed = TRUE
  )

  noRownames <- modelCG
  noRownamesAltExp <- altExp(noRownames)
  rownames(noRownamesAltExp) <- NULL
  altExp(noRownames) <- noRownamesAltExp
  rownamesMessage <- paste0(
    "rownames(altExp(x, altExpName)) is NULL. ",
    "Assign row names to x and rerun selectFeatures(x)."
  )
  expect_error(
    moduleHeatmap(noRownames),
    regexp = rownamesMessage,
    fixed = TRUE
  )
})

test_that(desc = "every label check names the cluster or module count", {
  counts <- matrix(1L, nrow = 2, ncol = 2)
  clusterMessage <- paste0(
    "A cell cluster label is greater than the number ",
    "of cell clusters, K."
  )
  moduleMessage <- paste0(
    "A feature module label is greater than the number ",
    "of feature modules, L."
  )
  expect_error(
    .logLikelihoodcelda_C(
      counts = counts,
      sampleLabel = c(1, 1),
      z = c(1L, 3L),
      K = 2,
      alpha = 1,
      beta = 1
    ),
    regexp = clusterMessage,
    fixed = TRUE
  )
  expect_error(
    .logLikelihoodcelda_G(
      counts = counts,
      y = c(1L, 3L),
      L = 2,
      beta = 1,
      delta = 1,
      gamma = 1
    ),
    regexp = moduleMessage,
    fixed = TRUE
  )
  expect_error(
    .cGDecomposeCounts(counts = counts, y = c(1L, 3L), L = 2),
    regexp = moduleMessage,
    fixed = TRUE
  )
})

test_that(desc = "celda_CG names a missing altExpName", {
  missingMessage <- paste0(
    "'noSuchAltExp' is not in altExpNames(x). ",
    "Run selectFeatures(x) first."
  )
  expect_error(
    celda_CG(
      celdaCGSim,
      K = K,
      L = L,
      altExpName = "noSuchAltExp",
      verbose = FALSE
    ),
    regexp = missingMessage,
    fixed = TRUE
  )
})

test_that(desc = "celdaModel says to run a celda model first", {
  noModel <- celdaCGSim
  S4Vectors::metadata(altExp(noModel)) <- list()
  expect_no_message(
    expect_error(
      celdaModel(noModel),
      regexp = paste0(
        "S4Vectors::metadata(altExp(sce, altExpName))$celda_parameters$model ",
        "must exist. Run a celda model (celda_C, celda_CG, or celda_G) first."
      ),
      fixed = TRUE
    )
  )
})

# celdaProbabiltyMap
test_that(desc = "Testing celdaProbabiltyMap", {
  plotObj <- celdaProbabilityMap(modelCG)
  plotObj <- celdaProbabilityMap(modelCG, level = "cellPopulation")
  expect_true(!is.null(plotObj))
})


test_that(desc = "Testing celdaUmap and celdaTsne with celda_CG", {
  modelCG <- celdaUmap(modelCG, maxCells = 100, minClusterSize = 10)
  modelCG <- celdaTsne(modelCG, maxCells = 100, minClusterSize = 10)
  plotObj <- plotDimReduceCluster(modelCG, "celda_UMAP")
  expect_true(!is.null(plotObj))
})

# featureModuleLookup
test_that(desc = "Testing featureModuleLookup with celda_CG", {
    res <- featureModuleLookup(modelCG, "Gene_1")
    expect_true(res == celdaModules(modelCG)[1])

    expect_error(featureModuleLookup(modelCG, "XXXXXXX"))
})


test_that(desc = "Testing perplexity of celda_CG", {
    expect_true(is.numeric(perplexity(modelCG)))
})

test_that(desc = "Testing featureModuleTable", {
    table <- featureModuleTable(modelCG,  outputFile = NULL)
    expect_equal(ncol(table), 10)
})

test_that(desc = "Testing plotCeldaViolin with celda_CG", {
    violin <- plotCeldaViolin(modelCG, features = "Gene_1")
    expect_is(violin, "ggplot")
})

test_that(desc = "Testing celda_CG uses the algorithm argument for z", {
  fitAlgorithm <- function(algorithm) {
    celda_CG(
      celdaCGSim,
      sampleLabel = celdaCGSim$celda_sample_label,
      K = K,
      L = L,
      algorithm = algorithm,
      nchains = 1,
      maxIter = 10,
      verbose = FALSE
    )
  }
  em <- fitAlgorithm("EM")
  gibbs <- fitAlgorithm("Gibbs")
  expect_false(isTRUE(all.equal(
    logLikelihoodHistory(em),
    logLikelihoodHistory(gibbs)
  )))
})

test_that(desc = "Testing celda_CG with zInitialize = 'fixed'", {
  zFixed <- as.integer(celdaCGSim$celda_cell_cluster)
  fixedModel <- celda_CG(
    celdaCGSim,
    sampleLabel = celdaCGSim$celda_sample_label,
    K = K,
    L = L,
    zInitialize = "fixed",
    zInit = zFixed,
    nchains = 1,
    maxIter = 10,
    verbose = FALSE
  )
  # Labels may be renumbered by reordering, but the partition is unchanged
  expect_length(unique(paste(celdaClusters(fixedModel), zFixed)), K)
  expect_error(
    celda_CG(celdaCGSim, K = K, L = L, zInitialize = "fixed", verbose = FALSE),
    "'zInit' needs to be specified"
  )
})

# GitHub issue #482: celda_CG must return the best chain, not the last one
test_that("celda_CG returns the chain with the highest log-likelihood", {
  simCG <- simulateCells("celda_CG", K = 3, L = 5, C = 50, G = 100, S = 2,
    seed = 1)
  simCG <- selectFeatures(simCG, 0, 0)

  # Fix each chain's starting populations and modules so the best chain
  # doesn't depend on small numeric differences between platforms (#536):
  # chain 2 starts from the simulated labels, chains 1 and 3 from fixed
  # random ones.
  features <- rownames(SingleCellExperiment::altExp(simCG, "featureSubset"))
  moduleLabels <- SummarizedExperiment::rowData(simCG)$celda_feature_module
  trueY <- as.integer(moduleLabels[match(features, rownames(simCG))])
  trueZ <- as.integer(simCG$celda_cell_cluster)
  randomStart <- function(n, len) sample(rep_len(seq(n), len))
  zStarts <- withr::with_seed(2, list(
    randomStart(3, ncol(simCG)), trueZ, randomStart(3, ncol(simCG))
  ))
  yStarts <- withr::with_seed(3, list(
    randomStart(5, length(features)), trueY,
    randomStart(5, length(features))
  ))
  # The true labels must use every population and module
  expect_setequal(trueZ, seq(3))
  expect_setequal(trueY, seq(5))
  # z (K = 3) is initialized before y (L = 5) in each chain, so a z call
  # starts a new chain
  chain <- 0L
  local_mocked_bindings(.initializeCluster = function(n, len, ...) {
    if (n == 3) {
      chain <<- chain %% 3L + 1L
      return(zStarts[[chain]])
    }
    yStarts[[chain]]
  })

  # Chains run one after another from a single RNG stream, so three
  # single-chain runs from the same starting seed reproduce each chain.
  # No splitting keeps each chain independent of the multi-chain
  # .celda_C() and .celda_G() calls made inside those steps.
  set.seed(1)
  multiChain <- celda_CG(
    simCG, sampleLabel = simCG$celda_sample_label,
    K = 3, L = 5, maxIter = 20, nchains = 3, zInitialize = "random",
    yInitialize = "random", splitOnIter = -1, splitOnLast = FALSE,
    seed = NULL, verbose = FALSE
  )
  # Each run must take one start per chain, in order
  expect_identical(chain, 3L)
  set.seed(1)
  singleChains <- lapply(seq(3), function(i) {
    celda_CG(
      simCG, sampleLabel = simCG$celda_sample_label,
      K = 3, L = 5, maxIter = 20, nchains = 1, zInitialize = "random",
      yInitialize = "random", splitOnIter = -1, splitOnLast = FALSE,
      seed = NULL, verbose = FALSE
    )
  })
  expect_identical(chain, 3L)
  chainLogLik <- vapply(singleChains, bestLogLikelihood, numeric(1))

  # Chain 2 starts from the true labels, so it is the best. It isn't the
  # last chain, so returning the last chain would fail the checks below.
  best <- which.max(chainLogLik)
  expect_identical(best, 2L)
  expect_equal(bestLogLikelihood(multiChain), max(chainLogLik))
  expect_equal(celdaClusters(multiChain),
    celdaClusters(singleChains[[best]]))
  expect_equal(celdaModules(multiChain),
    celdaModules(singleChains[[best]]))
  expect_equal(logLikelihoodHistory(multiChain),
    logLikelihoodHistory(singleChains[[best]]))
})

# GitHub issue #484: module sampling truncates non-integer counts
test_that("celda_CG stops on non-integer counts", {
  fractional <- counts(celdaCGSim)
  fractional[fractional > 0] <- fractional[fractional > 0] + 0.5
  expect_error(
    celda_CG(fractional, K = K, L = L, verbose = FALSE),
    regexp = "'x' must contain whole-number counts"
  )
})

# GitHub issue #540: negative counts index outside the C++ lookup tables
test_that("celda_CG stops on negative and NA counts", {
  negative <- counts(celdaCGSim)
  negative[1, 1] <- -1
  expect_error(
    celda_CG(negative, K = K, L = L, verbose = FALSE),
    regexp = "'x' must not contain negative counts"
  )
  missing <- counts(celdaCGSim)
  missing[1, 1] <- NA
  expect_error(
    celda_CG(missing, K = K, L = L, verbose = FALSE),
    regexp = "'x' must not contain NA counts"
  )
})

# GitHub issue #488: sample labels with unused factor levels
test_that("celda_CG ignores unused sample levels", {
  simCG <- simulateCells("celda_CG",
    S = 2, C = 50, G = 60, K = 3, L = 4, seed = 1
  )
  simCG <- selectFeatures(simCG, minCount = 0, minCell = 0)
  sample <- rep(c("B", "C"), length.out = ncol(simCG))
  fitCG <- function(label) {
    celda_CG(simCG,
      sampleLabel = label, K = 3, L = 4, maxIter = 3, nchains = 1,
      verbose = FALSE
    )
  }
  clean <- fitCG(factor(sample))
  # "A" comes before the used levels, "D" after them
  for (levels in list(c("A", "B", "C"), c("B", "C", "D"))) {
    expect_no_error(res <- fitCG(factor(sample, levels = levels)))
    expect_identical(celdaClusters(res), celdaClusters(clean))
    expect_identical(celdaModules(res), celdaModules(clean))
    expect_identical(bestLogLikelihood(res), bestLogLikelihood(clean))
    expect_identical(
      colnames(factorizeMatrix(res)$counts$sample), c("B", "C")
    )
  }
})
