# Checks of labels and run settings. GitHub issues #472, #473, #519, #529,
# #550 and #570

# A SingleCellExperiment of 'counts' that the models accept as it is
toSce <- function(counts) {
  sce <- SingleCellExperiment::SingleCellExperiment(list(counts = counts))
  altExp(sce, "featureSubset") <- sce
  sce
}

# The same counts in each form that has its own compiled code
countForms <- function(counts) {
  counts <- as.matrix(counts)
  forms <- list(integer = counts, double = counts)
  storage.mode(forms$integer) <- "integer"
  storage.mode(forms$double) <- "double"
  forms$sparse <- methods::as(
    methods::as(forms$double, "dMatrix"), "CsparseMatrix"
  )
  forms
}

tinyCounts <- matrix(1:12, nrow = 3, ncol = 4)

test_that("the decompose functions check the labels for every caller", {
  # Also for the clusters, where only the log-likelihood functions did (#472)
  clusterMessage <-
    "A cell cluster label is greater than the number of cell clusters, K."
  moduleMessage <-
    "A feature module label is greater than the number of feature modules, L."
  s <- rep(1L, 4)
  y <- c(1L, 2L, 2L)
  z <- c(1L, 2L, 1L, 2L)
  expect_error(.cCDecomposeCounts(tinyCounts, s, z + 1L, 2),
    regexp = clusterMessage, fixed = TRUE
  )
  expect_error(.cCGDecomposeCounts(tinyCounts, s, z + 1L, y, 2, 2),
    regexp = clusterMessage, fixed = TRUE
  )
  expect_error(.cCGDecomposeCounts(tinyCounts, s, z, y + 1L, 2, 2),
    regexp = moduleMessage, fixed = TRUE
  )
  expect_error(.cGDecomposeCounts(tinyCounts, y + 1L, 2),
    regexp = moduleMessage, fixed = TRUE
  )
})

# Each log-likelihood function stops on the label 'bad'
expectLabelErrors <- function(counts, bad) {
  problem <- if (is.na(bad)) "is NA" else "is not a whole number from 1 to"
  clusterMessage <- paste("A cell cluster label", problem)
  moduleMessage <- paste("A feature module label", problem)
  s <- rep(1, 4)
  z <- c(1, 2, 1, 2)
  badZ <- c(1, 2, bad, 2)
  badY <- c(1, 2, bad)
  expect_error(.logLikelihoodcelda_C(counts, s, badZ, 2, 1, 1),
    regexp = clusterMessage
  )
  expect_error(.logLikelihoodcelda_G(counts, badY, 2, 1, 1, 1),
    regexp = moduleMessage
  )
  expect_error(
    .logLikelihoodcelda_CG(counts, s, z, badY, 2, 2, 1, 1, 1, 1),
    regexp = moduleMessage
  )
}

test_that("labels that are NA or not whole numbers from 1 stop (#473)", {
  for (bad in list(NA, 0, -1, 1.5)) {
    expectLabelErrors(countForms(tinyCounts)$integer, bad)
  }
  for (bad in list(NA, 0, -1)) {
    expectLabelErrors(countForms(tinyCounts)$sparse, bad)
  }
  # The sparse code cut 1.5 to 1, so this gave a result
  expect_error(
    .logLikelihoodcelda_C(
      countForms(tinyCounts)$sparse, rep(1, 4), c(1, 2, 1.5, 2), 2, 1, 1
    ),
    regexp = "A cell cluster label is not a whole number from 1 to K."
  )
})

# 'sce' with the counts in the given form and some NA labels
withNaLabels <- function(sce, form, rows = FALSE) {
  results <- altExp(sce)
  counts(results) <- countForms(counts(results))[[form]]
  altExp(sce) <- results
  if (rows) {
    celdaModules(sce)[1:5] <- NA
  } else {
    celdaClusters(sce)[1:5] <- NA
  }
  sce
}
labelUsers <- list(
  factorizeMatrix = factorizeMatrix, perplexity = perplexity,
  clusterProbability = clusterProbability, logLikelihood = logLikelihood,
  celdaHeatmap = celdaHeatmap
)

test_that("functions for fitted objects name an NA label (#473)", {
  data(sceCeldaCG, package = "celda", envir = environment())
  for (form in c("integer", "sparse")) {
    for (fun in labelUsers) {
      expect_error(fun(withNaLabels(sceCeldaCG, form)),
        regexp = "A cell cluster label is NA"
      )
      expect_error(fun(withNaLabels(sceCeldaCG, form, rows = TRUE)),
        regexp = "A feature module label is NA"
      )
    }
  }
})

test_that("functions for model objects name an NA label (#473)", {
  data(celdaCGMod, celdaCGSim, package = "celda", envir = environment())
  # Keep integer counts, so that they match the checksum in the model
  noZ <- celdaCGMod
  noZ@clusters$z[1:3] <- NA
  noY <- celdaCGMod
  noY@clusters$y[1:3] <- NA
  for (fun in labelUsers[c("factorizeMatrix", "perplexity", "logLikelihood")]) {
    expect_error(fun(celdaCGSim$counts, noZ),
      regexp = "A cell cluster label is NA"
    )
    expect_error(fun(celdaCGSim$counts, noY),
      regexp = "A feature module label is NA"
    )
  }
})

# Before the fix these ended the R session, so they couldn't fail here
test_that("bad labels don't crash R (#473)", {
  for (bad in list(NA, 0, -1, 1.5)) {
    expectLabelErrors(countForms(tinyCounts)$double, bad)
  }
  expectLabelErrors(countForms(tinyCounts)$sparse, 1.5)
  data(sceCeldaCG, package = "celda", envir = environment())
  for (fun in labelUsers) {
    expect_error(fun(withNaLabels(sceCeldaCG, "double")),
      regexp = "A cell cluster label is NA"
    )
  }
})

checkSim <- simulateCells("celda_CG",
  K = 3, L = 5, C = 40, G = 60, S = 1, seed = 1
)
checkSim <- selectFeatures(checkSim, minCount = 0, minCell = 0)

# One short fit for each model. Gibbs, as celda_C ignores stopIter with EM
runModels <- list(
  celda_C = function(...) {
    args <- utils::modifyList(
      list(
        x = checkSim, K = 3, algorithm = "Gibbs", maxIter = 1, nchains = 1,
        verbose = FALSE
      ),
      list(...)
    )
    do.call(celda_C, args)
  },
  celda_G = function(...) {
    args <- utils::modifyList(
      list(x = checkSim, L = 5, maxIter = 1, nchains = 1, verbose = FALSE),
      list(...)
    )
    do.call(celda_G, args)
  },
  celda_CG = function(...) {
    args <- utils::modifyList(
      list(
        x = checkSim, K = 3, L = 5, maxIter = 1, nchains = 1, verbose = FALSE
      ),
      list(...)
    )
    do.call(celda_CG, args)
  }
)
notPositive <- list(0, -1, NA, 2.5, c(1, 2), "3")

test_that("the models name a run setting they can't use (#519)", {
  for (run in runModels) {
    for (bad in notPositive) {
      expect_error(run(maxIter = bad),
        regexp = "'maxIter' must be a positive integer.", fixed = TRUE
      )
      expect_error(run(nchains = bad),
        regexp = "'nchains' must be a positive integer.", fixed = TRUE
      )
    }
    for (bad in notPositive[-1]) {
      expect_error(run(stopIter = bad),
        regexp = "'stopIter' must be 0 or a positive integer.", fixed = TRUE
      )
    }
    expect_error(run(nchains = Inf), regexp = "'nchains' must be")
  }
  for (bad in c(notPositive, Inf)) {
    expect_error(runModels$celda_C(K = bad), regexp = "'K' must be")
    expect_error(runModels$celda_G(L = bad), regexp = "'L' must be")
    expect_error(runModels$celda_CG(K = bad), regexp = "'K' must be")
    expect_error(runModels$celda_CG(L = bad), regexp = "'L' must be")
  }
})

test_that("run settings that work still do (#519)", {
  for (run in runModels) {
    expect_no_error(run(stopIter = 0))
    expect_no_error(run(maxIter = Inf, stopIter = 1))
    expect_no_error(run(maxIter = 2, stopIter = Inf))
  }
  # EM doesn't use the stopIter given
  expect_no_error(runModels$celda_C(algorithm = "EM", stopIter = -1))
})

test_that("celdaGridSearch names a run setting it can't use (#519)", {
  search <- function(maxIter = 1, nchains = 1) {
    celdaGridSearch(checkSim,
      model = "celda_C", paramsTest = list(K = 2), maxIter = maxIter,
      nchains = nchains, cores = 1, verbose = FALSE
    )
  }
  for (bad in notPositive) {
    expect_error(search(maxIter = bad), regexp = "^'maxIter' must be")
    expect_error(search(nchains = bad), regexp = "^'nchains' must be")
  }
})

# Fits two models at most, if no argument is changed
splitCells <- function(...) {
  args <- list(x = checkSim, initialK = 2, maxK = 3, verbose = FALSE)
  # Not modifyList(), which drops NULL
  new <- list(...)
  args[names(new)] <- new
  do.call(recursiveSplitCell, args)
}
splitModules <- function(...) {
  args <- list(x = checkSim, initialL = 2, maxL = 3, verbose = FALSE)
  new <- list(...)
  args[names(new)] <- new
  do.call(recursiveSplitModule, args)
}

test_that("the recursiveSplit functions name a setting (#519)", {
  for (bad in notPositive) {
    for (setting in c("initialK", "maxK", "tempL")) {
      expect_error(do.call(splitCells, stats::setNames(list(bad), setting)),
        regexp = paste0("'", setting, "' must be a positive integer."),
        fixed = TRUE
      )
    }
    for (setting in c("initialL", "maxL", "tempK")) {
      expect_error(do.call(splitModules, stats::setNames(list(bad), setting)),
        regexp = paste0("'", setting, "' must be a positive integer."),
        fixed = TRUE
      )
    }
  }
  expect_error(splitCells(initialK = Inf), regexp = "'initialK' must be")
  expect_error(splitCells(tempL = Inf), regexp = "'tempL' must be")
  expect_error(splitModules(initialL = Inf), regexp = "'initialL' must be")
})

test_that("findMetaCells and splitModule name a setting (#519)", {
  logfile <- tempfile(fileext = ".log")
  writeLines("earlier log", logfile)
  data(sceCeldaCG, package = "celda", envir = environment())
  for (bad in c(notPositive, Inf)) {
    expect_error(findMetaCells(checkSim, tempL = bad, logfile = logfile),
      regexp = "'tempL' must be a positive integer.", fixed = TRUE
    )
    expect_error(splitModule(sceCeldaCG, module = 5, n = bad),
      regexp = "'n' must be a positive integer.", fixed = TRUE
    )
  }
  # Checked before the log of an earlier run is deleted
  expect_identical(readLines(logfile), "earlier log")
  expect_no_error(splitModule(sceCeldaCG, module = 5, n = 3))
})

test_that("recursiveSplit settings that work still do (#519)", {
  fittedK <- function(res) runParams(res)$K
  fittedL <- function(res) runParams(res)$L
  expect_identical(fittedK(splitCells(tempL = 10)), 2:3)
  expect_identical(fittedK(splitCells(maxK = 1)), 2L)
  # Stops when no population or module is large enough to split
  expect_identical(fittedK(splitCells(maxK = Inf, minCell = 1000)), 2L)
  expect_identical(fittedL(splitModules(maxL = Inf, minFeature = 1000)), 2L)
  expect_identical(fittedL(splitModules(tempK = Inf)), 2:3)
  expect_identical(fittedL(splitModules(tempK = NULL)), 2:3)
})
