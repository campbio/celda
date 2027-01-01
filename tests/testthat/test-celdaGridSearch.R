# celdaGridSearch
library(celda)

gsSim <- selectFeatures(
  simulateCells("celda_C", S = 2, C = 50, G = 40, K = 3)
)

test_that("celdaGridSearch with one core doesn't start a cluster (#533)", {
  # Workers in a cluster load the installed celda, not the code in this
  # session, and fail when none is installed (#533).
  local_mocked_bindings(
    makeCluster = function(...) stop("makeCluster was called"),
    .package = "parallel"
  )
  expect_no_error(
    res <- celdaGridSearch(gsSim,
      model = "celda_C",
      paramsTest = list(K = 3),
      paramsFixed = list(sampleLabel = sampleLabel(gsSim)),
      maxIter = 2,
      nchains = 1,
      cores = 1,
      verbose = FALSE,
      perplexity = FALSE
    )
  )
  expect_identical(nrow(runParams(res)), 1L)
  expect_s4_class(resList(res)[[1]], "celda_C")
})

# GitHub issue #484: non-integer counts must be rejected
test_that("celdaGridSearch stops on non-integer counts", {
  fractional <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = as.matrix(counts(gsSim)) + 0.5)
  )
  fractional <- selectFeatures(fractional, minCount = 0, minCell = 0)
  expect_error(
    celdaGridSearch(fractional,
      model = "celda_C",
      paramsTest = list(K = 3),
      maxIter = 2,
      nchains = 1,
      verbose = FALSE,
      perplexity = FALSE
    ),
    regexp = "'x' must contain whole-number counts"
  )
})

# GitHub issue #488: sample labels with unused factor levels
test_that("celdaGridSearch ignores unused sample levels", {
  sample <- rep(c("B", "C"), length.out = ncol(gsSim))
  gridSearch <- function(label) {
    celdaGridSearch(gsSim,
      model = "celda_C",
      paramsTest = list(K = 3),
      paramsFixed = list(sampleLabel = label),
      maxIter = 2,
      nchains = 1,
      verbose = FALSE,
      perplexity = FALSE
    )
  }
  clean <- gridSearch(factor(sample))
  # "A" comes before the used levels, "D" after them
  for (levels in list(c("A", "B", "C"), c("B", "C", "D"))) {
    expect_no_error(res <- gridSearch(factor(sample, levels = levels)))
    expect_identical(
      bestLogLikelihood(resList(res)[[1]]),
      bestLogLikelihood(resList(clean)[[1]])
    )
  }
})

# A quick celda_C grid search on 'gsSim'. Arguments in '...' replace or add to
# the ones below.
quickGrid <- function(...) {
  args <- list(
    x = gsSim,
    model = "celda_C",
    paramsTest = list(K = 3),
    maxIter = 1,
    nchains = 1,
    perplexity = FALSE,
    verbose = FALSE
  )
  changed <- list(...)
  args[names(changed)] <- changed
  do.call(celdaGridSearch, args)
}

# The celdaList in the result of a grid search
gridList <- function(sce) {
  S4Vectors::metadata(altExp(sce))$celda_grid_search
}

# The settings recorded for the selected model
modelSettings <- function(sce) {
  S4Vectors::metadata(altExp(sce))$celda_parameters
}

# Log likelihood and cell labels of a model or a SingleCellExperiment
fitOf <- function(x) {
  if (is(x, "SingleCellExperiment")) {
    return(list(
      modelSettings(x)$finalLogLik,
      as.integer(altExp(x)$celda_cell_cluster)
    ))
  }
  list(bestLogLikelihood(x), as.integer(celdaClusters(x)$z))
}

# The worst and the best of four one-model lists that differ only in the seed
worstAndBestLists <- function() {
  lists <- lapply(1:4, function(seed) {
    gridList(quickGrid(
      seed = seed,
      paramsFixed = list(zInitialize = "random", splitOnLast = FALSE)
    ))
  })
  logLiks <- vapply(lists, function(x) runParams(x)$logLikelihood, 0)
  expect_lt(min(logLiks), max(logLiks))
  list(
    worst = lists[[which.min(logLiks)]],
    best = lists[[which.max(logLiks)]]
  )
}

# GitHub issue #514: the best model may come from the second list
test_that("selectBestModel finds the best model in an appended list", {
  lists <- worstAndBestLists()
  expected <- fitOf(resList(lists$best)[[1]])

  appended <- appendCeldaList(lists$worst, lists$best)
  expect_equal(runParams(appended)$index, 1:2)
  expect_equal(fitOf(selectBestModel(appended)), expected)

  sce <- celdatosce(appended, as.matrix(counts(altExp(gsSim))))
  expect_equal(fitOf(selectBestModel(sce)), expected)

  # Appending to an appended list
  expect_no_warning(nested <- appendCeldaList(appended, lists$worst))
  expect_equal(runParams(nested)$index, 1:3)
  expect_equal(fitOf(selectBestModel(nested)), expected)
})

test_that("models are found in appended lists from older versions", {
  lists <- worstAndBestLists()
  expected <- fitOf(resList(lists$best)[[1]])
  bestSeed <- list(seed = runParams(lists$best)$seed)

  # Older versions repeated 'index' and recorded no settings
  old <- methods::new("celdaList",
    runParams = rbind(runParams(lists$worst), runParams(lists$best)),
    resList = c(resList(lists$worst), resList(lists$best)),
    countChecksum = countChecksum(lists$worst),
    perplexity = matrix(nrow = 0, ncol = 0)
  )
  expect_equal(runParams(old)$index, c(1, 1))
  expect_equal(fitOf(selectBestModel(old)), expected)
  expect_equal(fitOf(subsetCeldaList(old, bestSeed)), expected)
  best <- selectBestModel(old, asList = TRUE)
  expect_equal(
    bestLogLikelihood(resList(best)[[1]]),
    runParams(best)$logLikelihood
  )

  sce <- celdatosce(old, as.matrix(counts(altExp(gsSim))))
  expect_equal(fitOf(selectBestModel(sce)), expected)
  expect_equal(fitOf(subsetCeldaList(sce, bestSeed)), expected)

  # Unknown settings stay unknown after appending again
  expect_null(modelSettings(selectBestModel(sce))$zInitialize)
  for (unknown in list(old, gridList(sce))) {
    expect_no_warning(nested <- appendCeldaList(unknown, lists$best))
    expect_identical(
      nested@celdaGridSearchParameters,
      list(model = "celda_C")
    )
  }
})

test_that("appendCeldaList combines perplexity from the same resampling", {
  list1 <- gridList(quickGrid(paramsTest = list(K = 3:4), perplexity = TRUE))
  list2 <- gridList(quickGrid(paramsTest = list(K = 5:6), perplexity = TRUE))
  both <- appendCeldaList(list1, list2)
  expect_equal(
    celdaPerplexity(both),
    rbind(celdaPerplexity(list1), celdaPerplexity(list2))
  )
  expect_equal(
    runParams(both)$mean_perplexity,
    rowMeans(celdaPerplexity(both))
  )
  expect_no_error(plotGridSearchPerplexity(both))

  # Only one list has perplexity
  without <- gridList(quickGrid(paramsTest = list(K = 5:6)))
  expect_message(
    dropped <- appendCeldaList(list1, without),
    "Perplexity was removed"
  )
  expect_false("mean_perplexity" %in% colnames(runParams(dropped)))
  expect_equal(dim(celdaPerplexity(dropped)), c(0, 0))

  # Different numbers of resamplings
  resampled <- resamplePerplexity(counts(altExp(gsSim)), list2,
    doResampling = TRUE, numResample = 2
  )
  expect_message(appendCeldaList(list1, resampled), "Perplexity was removed")

  # Different counts
  otherCounts <- list2
  otherCounts@countChecksum <- "other"
  expect_message(
    expect_warning(appendCeldaList(list1, otherCounts), "countChecksums"),
    "Perplexity was removed"
  )
})

test_that("appendCeldaList checks that the lists can be combined", {
  list1 <- gridList(quickGrid(perplexity = TRUE))
  expect_no_message(expect_error(
    appendCeldaList(
      list1,
      gridList(quickGrid(paramsTest = list(K = 3, stopIter = 1:2)))
    ),
    "must have the same columns.*stopIter"
  ))

  biclusters <- function(fixed) {
    gridList(quickGrid(model = "celda_CG", paramsFixed = fixed))
  }
  fixedL4 <- biclusters(list(L = 4, alpha = 1))
  expect_error(
    appendCeldaList(list1, fixedL4),
    "must contain the same type of model.*celda_C, celda_CG"
  )
  expect_warning(
    different <- appendCeldaList(fixedL4, biclusters(list(L = 5, alpha = 1))),
    "different 'paramsFixed': L\\."
  )
  expect_identical(
    different@celdaGridSearchParameters$paramsFixed,
    list(L = NA, alpha = 1)
  )
  # The order of the entries doesn't matter
  expect_no_warning(
    appendCeldaList(fixedL4, biclusters(list(alpha = 1, L = 4)))
  )
})

test_that("appendCeldaList keeps the settings the lists share", {
  settings <- appendCeldaList(
    gridList(quickGrid(paramsTest = list(K = 3:4))),
    gridList(quickGrid(paramsTest = list(K = 4:5), maxIter = 2, seed = 1))
  )@celdaGridSearchParameters
  expect_identical(settings$model, "celda_C")
  expect_identical(settings$useAssay, "counts")
  expect_equal(settings$paramsTest, list(K = 3:5))
  expect_identical(settings$maxIter, NA)
  expect_identical(settings$seed, NA)
})

test_that("appendCeldaList treats NULL and empty paramsFixed alike", {
  noneFixed <- gridList(quickGrid(paramsFixed = NULL))
  emptyFixed <- gridList(quickGrid(paramsFixed = list()))
  expect_no_warning(both <- appendCeldaList(noneFixed, emptyFixed))
  expect_null(both@celdaGridSearchParameters$paramsFixed)
})

# GitHub issue #547: the perplexity rows must match the selected models
test_that("perplexity follows the selected models", {
  sce <- quickGrid(
    paramsTest = list(K = 3:5),
    nchains = 3,
    bestOnly = FALSE,
    perplexity = TRUE
  )
  sce <- resamplePerplexity(sce, doResampling = TRUE, numResample = 3)
  asCeldaList <- function(x) if (is(x, "celdaList")) x else gridList(x)

  for (x in list(sce, gridList(sce))) {
    best <- selectBestModel(x)
    bestList <- asCeldaList(best)
    expect_equal(
      rowMeans(celdaPerplexity(bestList)),
      runParams(bestList)$mean_perplexity
    )
    # One point for each of the three models and three resamplings
    expect_identical(nrow(plotGridSearchPerplexity(best)$data), 9L)

    subsetList <- asCeldaList(subsetCeldaList(x, list(K = 4)))
    expect_equal(
      rowMeans(celdaPerplexity(subsetList)),
      runParams(subsetList)$mean_perplexity
    )
  }

  # A single model keeps its row as a matrix
  one <- selectBestModel(
    subsetCeldaList(gridList(sce), list(K = 4)),
    asList = TRUE
  )
  expect_identical(dim(celdaPerplexity(one)), c(1L, 3L))
})

# GitHub issue #495
test_that("celdaGridSearch gives argument names in full", {
  withr::local_options(warnPartialMatchArgs = TRUE)
  expect_no_warning(quickGrid(), message = "partial argument match")
})

test_that("celdaGridSearch cleans up its cluster after an error", {
  # The workers fail whether or not celda is installed for them
  connections <- nrow(showConnections())
  expect_error(
    quickGrid(paramsFixed = list(algorithm = "none"), cores = 2)
  )
  expect_identical(nrow(showConnections()), connections)
  # A closed cluster left registered makes the next %dopar% loop fail
  expect_identical(foreach::getDoParName(), "doSEQ")
})

test_that("log file names contain the seed of the chain once", {
  logDir <- withr::local_tempdir()
  suppressMessages(quickGrid(
    paramsTest = list(K = 3:4),
    nchains = 2,
    verbose = TRUE,
    logfilePrefix = file.path(logDir, "Celda")
  ))
  expect_setequal(list.files(logDir), c(
    "Celda_index-1_chain-1_K-3_seed-12345_log.txt",
    "Celda_index-2_chain-2_K-3_seed-12346_log.txt",
    "Celda_index-3_chain-1_K-4_seed-12345_log.txt",
    "Celda_index-4_chain-2_K-4_seed-12346_log.txt"
  ))
})

# GitHub issue #496: these settings were NULL for a model selected from a
# grid search
chainSettings <- c("algorithm", "stopIter", "splitOnIter", "splitOnLast",
  "zInitialize", "yInitialize", "zInit", "yInit", "logfile")

test_that("the selected model's own settings are recorded", {
  zInit <- rep(1:3, length.out = ncol(gsSim))
  sce <- quickGrid(
    paramsTest = list(K = 3, stopIter = 1:2),
    paramsFixed = list(
      algorithm = "Gibbs",
      zInitialize = "predefined",
      zInit = zInit
    )
  )
  settings <- modelSettings(subsetCeldaList(sce, list(stopIter = 2)))
  # From paramsTest
  expect_equal(settings$stopIter, 2)
  # From paramsFixed
  expect_identical(settings$algorithm, "Gibbs")
  expect_identical(settings$zInitialize, "predefined")
  expect_identical(settings$zInit, zInit)
  # Defaults
  expect_equal(settings$splitOnIter, 10)
  expect_true(settings$splitOnLast)
  # Was the prefix, matched partially
  expect_null(settings$logfile)
})

test_that("settings match those of a direct call to the model", {
  expectSameSettings <- function(gridSearch, direct) {
    selected <- modelSettings(selectBestModel(gridSearch))
    direct <- modelSettings(direct)
    shared <- intersect(chainSettings, names(direct))
    expect_gt(length(shared), 0)
    expect_identical(selected[shared], direct[shared])
  }
  expectSameSettings(
    quickGrid(),
    celda_C(gsSim, K = 3, maxIter = 1, nchains = 1, verbose = FALSE)
  )
  expectSameSettings(
    quickGrid(model = "celda_G", paramsTest = list(L = 4)),
    celda_G(gsSim, L = 4, maxIter = 1, nchains = 1, verbose = FALSE)
  )
  # A shortened choice is recorded in full
  expectSameSettings(
    quickGrid(
      model = "celda_CG",
      paramsTest = list(K = 3, L = 4),
      paramsFixed = list(algorithm = "G")
    ),
    celda_CG(gsSim, K = 3, L = 4, algorithm = "Gibbs", maxIter = 1,
      nchains = 1, verbose = FALSE)
  )
})

test_that("settings that differ between appended lists are recorded as NA", {
  expect_warning(
    appended <- appendCeldaList(
      gridList(quickGrid(paramsFixed = list(algorithm = "EM"))),
      gridList(quickGrid(paramsFixed = list(algorithm = "Gibbs")))
    ),
    "different 'paramsFixed': algorithm"
  )
  sce <- celdatosce(appended, as.matrix(counts(altExp(gsSim))))
  settings <- modelSettings(selectBestModel(sce))
  expect_identical(settings$algorithm, NA)
  expect_identical(settings$zInitialize, "split")
})

test_that("settings that aren't known are left as NULL", {
  # recursiveSplitModule() chooses these itself, so they aren't the defaults
  sce <- recursiveSplitModule(gsSim, initialL = 2, maxL = 4, verbose = FALSE)
  settings <- modelSettings(subsetCeldaList(sce, list(L = 3)))
  expect_null(settings$stopIter)
  expect_null(settings$yInitialize)
})

test_that("appendCeldaList works on lists without recorded settings (#514)", {
  data(celdaCGGridSearchRes, envir = environment())
  # Lists saved before May 2020 don't have this slot at all
  old <- celdaCGGridSearchRes
  attr(old, "celdaGridSearchParameters") <- NULL
  expect_false(methods::.hasSlot(old, "celdaGridSearchParameters"))

  n <- length(resList(old))
  for (other in list(old, celdaCGGridSearchRes)) {
    appended <- NULL
    expect_no_error(appended <- appendCeldaList(old, other))
    expect_identical(runParams(appended)$index, seq_len(2L * n))
    expect_identical(
      appended@celdaGridSearchParameters, list(model = "celda_CG")
    )
  }
})

# GitHub issue #552: these results name the column 'log_likelihood'
test_that("selectBestModel works on recursiveSplit results", {
  modules <- recursiveSplitModule(
    gsSim,
    initialL = 2, maxL = 4, verbose = FALSE
  )
  cells <- recursiveSplitCell(gsSim, initialK = 2, maxK = 4, verbose = FALSE)
  biclusters <- recursiveSplitCell(
    gsSim,
    initialK = 2, maxK = 4, verbose = FALSE,
    yInit = celdaModules(subsetCeldaList(modules, list(L = 3)))
  )
  for (sce in list(modules, cells, biclusters)) {
    expect_gt(length(resList(sce)), 1)
    # One model for each K or L, so all of them are kept
    expect_equal(runParams(selectBestModel(sce)), runParams(sce))
    bestList <- selectBestModel(gridList(sce))
    expect_length(resList(bestList), length(resList(sce)))
  }

  # Two models for each K in a combined list: the better one is selected
  worse <- gridList(cells)
  worse@runParams$log_likelihood <- worse@runParams$log_likelihood - 1
  best <- selectBestModel(appendCeldaList(worse, gridList(cells)))
  expect_equal(
    runParams(best)$log_likelihood, runParams(cells)$log_likelihood
  )

  unknown <- gridList(cells)
  unknown@runParams$log_likelihood <- NULL
  expect_error(selectBestModel(unknown), "needs a 'logLikelihood'")
})

test_that("appendCeldaList warns when recursiveSplit settings differ", {
  splitCells <- function(...) {
    gridList(recursiveSplitCell(
      gsSim,
      initialK = 2, maxK = 3, perplexity = FALSE, verbose = FALSE, ...
    ))
  }
  splitModules <- function(...) {
    gridList(recursiveSplitModule(
      gsSim,
      initialL = 2, maxL = 3, perplexity = FALSE, verbose = FALSE, ...
    ))
  }
  samples <- rep(c("B", "A"), length.out = ncol(gsSim))
  modules <- rep(1:3, length.out = nrow(altExp(gsSim)))
  cells <- splitCells(sampleLabel = samples)
  biclusters <- splitCells(yInit = modules)

  different <- "different settings: "
  expect_warning(
    both <- appendCeldaList(cells, splitCells(sampleLabel = samples, beta = 5)),
    paste0(different, "beta\\.")
  )
  expect_warning(
    appendCeldaList(cells, splitCells(alpha = 2)),
    paste0(different, "alpha, sampleLabel\\.")
  )
  expect_warning(
    appendCeldaList(splitModules(), splitModules(gamma = 2)),
    paste0(different, "gamma\\.")
  )
  expect_warning(
    appendCeldaList(biclusters, splitCells(yInit = sort(modules))),
    paste0(different, "yInit\\.")
  )
  # The list already has models with different values
  expect_warning(appendCeldaList(both, cells), paste0(different, "beta\\."))

  # These don't change how the models compare. 'delta' isn't used by celda_C,
  # and another number of modules is shown as L.
  expect_no_warning({
    appendCeldaList(cells, splitCells(
      sampleLabel = factor(samples, levels = c("C", "B", "A")),
      beta = 1L, delta = 3, seed = 1, minCell = 4, reorder = FALSE
    ))
    oneSample <- rep("A", ncol(gsSim))
    appendCeldaList(splitCells(), splitCells(sampleLabel = oneSample))
    appendCeldaList(splitModules(), splitModules(alpha = 2, seed = 1))
    appendCeldaList(biclusters, splitCells(yInit = 4 - modules))
    appendCeldaList(biclusters, splitCells(yInit = pmin(modules, 2)))
  })
})

# GitHub issue #553
test_that("celdaGridSearch uses maxIter from paramsTest", {
  # Splits and the stopping rule would change the number of iterations
  sce <- quickGrid(
    paramsTest = list(K = 3, maxIter = 1:2),
    paramsFixed = list(stopIter = 20, splitOnLast = FALSE),
    maxIter = 5
  )
  iterations <- vapply(resList(sce), function(mod) {
    length(mod@completeLogLik) - 1
  }, 0)
  expect_equal(iterations, runParams(sce)$maxIter)
  selected <- subsetCeldaList(sce, list(maxIter = 2))
  expect_equal(modelSettings(selected)$maxIter, 2)

  # Older versions recorded and used the argument, whatever the row says
  S4Vectors::metadata(altExp(sce))$celda_grid_search@
    celdaGridSearchParameters$maxIter <- 5
  converted <- celdatosce(gridList(sce), as.matrix(counts(altExp(gsSim))))
  for (older in list(sce, converted)) {
    selected <- subsetCeldaList(older, list(maxIter = 2))
    expect_equal(modelSettings(selected)$maxIter, 5)
  }
})

test_that("celdaGridSearch stops on settings it can't use", {
  for (i in c("nchains", "verbose", "logfile", "countChecksum", "counts")) {
    setting <- stats::setNames(list(1), i)
    expect_error(
      quickGrid(paramsTest = c(list(K = 3), setting)),
      paste0("'paramsTest' can't contain ", i, "\\.")
    )
    expect_error(
      quickGrid(paramsFixed = setting),
      paste0("'paramsFixed' can't contain ", i, "\\.")
    )
  }
  expect_error(
    quickGrid(paramsFixed = list(maxIter = 2)),
    "'paramsFixed' can't contain maxIter\\."
  )
  for (i in c("zInit", "sampleLabel")) {
    setting <- stats::setNames(list(1:3), i)
    expect_error(
      quickGrid(paramsTest = c(list(K = 3), setting)),
      paste0("Use 'paramsFixed' for: ", i, "\\.")
    )
  }
  expect_error(
    quickGrid(model = "celda_G", paramsTest = list(L = 3, yInit = 1:3)),
    "Use 'paramsFixed' for: yInit\\."
  )
  expect_error(quickGrid(paramsFixed = list(K = 4)), "Repeated: K\\.")
  expect_error(quickGrid(paramsTest = list(K = 3, K = 4)), "Repeated: K\\.")
})

# GitHub issue #561: text settings became factors
test_that("celdaGridSearch accepts text settings in paramsTest", {
  tests <- list(
    celda_C = list(
      K = 3,
      algorithm = c("EM", "Gibbs"),
      zInitialize = c("split", "random")
    ),
    celda_G = list(L = 3, yInitialize = c("split", "random"))
  )
  for (model in names(tests)) {
    sce <- NULL
    expect_no_error(
      sce <- quickGrid(model = model, paramsTest = tests[[model]])
    )
    runs <- if (is.null(sce)) NULL else runParams(sce)
    expect_identical(nrow(runs), as.integer(prod(lengths(tests[[model]]))))
    for (i in seq_len(NROW(runs))) {
      args <- c(
        list(gsSim, maxIter = 1, nchains = 1, verbose = FALSE),
        as.list(runs[i, names(tests[[model]])])
      )
      direct <- do.call(model, args)
      selected <- subsetCeldaList(sce, list(index = runs$index[i]))
      expect_equal(
        modelSettings(selected)$finalLogLik, modelSettings(direct)$finalLogLik
      )
      text <- setdiff(names(tests[[model]]), c("K", "L"))
      expect_identical(
        modelSettings(selected)[text], modelSettings(direct)[text]
      )
    }
  }
})

# GitHub issue #554
test_that("perplexity plots ask for resamplePerplexity when there is none", {
  tests <- list(
    celda_C = list(K = 3:4), celda_G = list(L = 3:4),
    celda_CG = list(K = 3:4, L = 3:4)
  )
  for (model in names(tests)) {
    sce <- quickGrid(model = model, paramsTest = tests[[model]])
    for (x in list(sce, gridList(sce))) {
      expect_error(plotGridSearchPerplexity(x), "No perplexity measurements")
      expect_error(plotRPC(x), "No perplexity measurements")
    }
  }
})
