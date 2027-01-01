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

test_that("sparse counts with fewer cells or features than K or L (#550)", {
  data(sceCeldaCG, package = "celda", envir = environment())
  fewCells <- sceCeldaCG[, 1:3]
  fewFeatures <- sceCeldaCG
  altExp(fewFeatures) <- altExp(fewFeatures)[1:3, ]
  for (sce in list(fewCells, fewFeatures)) {
    results <- lapply(c("integer", "double", "sparse"), function(form) {
      small <- altExp(sce)
      counts(small) <- countForms(counts(small))[[form]]
      altExp(sce) <- small
      expect_no_error(ll <- logLikelihood(sce))
      expect_no_error(factorized <- factorizeMatrix(sce))
      list(ll = ll, factorized = factorized)
    })
    expect_true(is.finite(results[[1]]$ll))
    expect_equal(results[[2]], results[[1]])
    expect_equal(results[[3]], results[[1]])
  }
})

test_that("K and L can't be above the number of cells and features (#550)", {
  set.seed(1)
  counts <- matrix(stats::rpois(48, 5) + 1, nrow = 8, ncol = 6)
  for (x in lapply(countForms(counts), toSce)) {
    fit <- function(model, ...) {
      model(x, ..., maxIter = 1, nchains = 1, verbose = FALSE)
    }
    cells <- "'K' (7) is larger than the number of cells (6)."
    features <- "'L' (9) is larger than the number of features (8)."
    expect_error(fit(celda_C, K = 7), regexp = cells, fixed = TRUE)
    expect_error(fit(celda_CG, K = 7, L = 2), regexp = cells, fixed = TRUE)
    expect_error(fit(celda_G, L = 9), regexp = features, fixed = TRUE)
    expect_error(fit(celda_CG, K = 2, L = 9), regexp = features, fixed = TRUE)
    expect_no_error(fit(celda_C, K = 6))
    expect_no_error(fit(celda_G, L = 8))
  }
})

test_that("celdaGridSearch checks every K and L before it starts (#550)", {
  set.seed(1)
  counts <- matrix(stats::rpois(48, 5) + 1, nrow = 8, ncol = 6)
  search <- function(...) {
    celdaGridSearch(counts,
      model = "celda_CG", ..., maxIter = 1, nchains = 1, cores = 1,
      perplexity = FALSE, verbose = FALSE
    )
  }
  # An error from a run that had started would begin with "task 1 failed"
  cells <- "^'K' \\(7\\) is larger than the number of cells \\(6\\)\\.$"
  features <- "^'L' \\(9\\) is larger than the number of features \\(8\\)\\.$"
  expect_error(search(paramsTest = list(K = 6:7, L = 2)), regexp = cells)
  expect_error(search(paramsTest = list(K = 2, L = 8:9)), regexp = features)
  expect_error(search(paramsTest = list(L = 2), paramsFixed = list(K = 7)),
    regexp = cells
  )
  expect_error(search(paramsTest = list(K = 2), paramsFixed = list(L = 9)),
    regexp = features
  )
  for (bad in list(0, NA, 2.5, "3", factor(3))) {
    expect_error(search(paramsTest = list(K = bad, L = 2)),
      regexp = "^'K' must be a positive integer.$"
    )
    expect_error(search(paramsTest = list(K = 2), paramsFixed = list(L = bad)),
      regexp = "^'L' must be a positive integer.$"
    )
  }
  expect_no_error(
    search(paramsTest = list(K = c(2, 6)), paramsFixed = list(L = 8))
  )
})

test_that("only the default initialK and initialL are lowered (#550)", {
  set.seed(1)
  counts <- matrix(stats::rpois(8 * 30, 5) + 1, nrow = 8)
  fewFeatures <- countForms(counts)
  fewCells <- countForms(t(counts)[, 1:4])
  # The matrix method is separate, and takes dense counts only
  inputs <- list(
    list(x = fewFeatures$double, y = fewCells$double),
    list(x = toSce(fewFeatures$double), y = toSce(fewCells$double)),
    list(x = toSce(fewFeatures$sparse), y = toSce(fewCells$sparse))
  )
  for (input in inputs) {
    expect_error(
      recursiveSplitModule(input$x, initialL = 10, verbose = FALSE),
      regexp = "'initialL' (10) is larger than the number of features (8).",
      fixed = TRUE
    )
    expect_error(
      recursiveSplitCell(input$y, initialK = 5, verbose = FALSE),
      regexp = "'initialK' (5) is larger than the number of cells (4).",
      fixed = TRUE
    )
    expect_no_error(
      modules <- recursiveSplitModule(input$x, maxL = 8, verbose = FALSE)
    )
    expect_no_error(
      cells <- recursiveSplitCell(input$y, maxK = 4, verbose = FALSE)
    )
    expect_identical(as.integer(runParams(modules)$L), 8L)
    expect_identical(as.integer(runParams(cells)$K), 4L)
  }
})

test_that("a tempL above the number of features works (#550)", {
  set.seed(1)
  counts <- matrix(stats::rpois(200, 3) + 1, nrow = 10)
  expect_no_error(
    res <- recursiveSplitCell(toSce(counts),
      initialK = 2, maxK = 3, tempL = 150, verbose = FALSE
    )
  )
  expect_true(all(is.finite(runParams(res)$log_likelihood)))
})

test_that("findMetaCells works with fewer cells than initK (#550)", {
  sim <- simulateCells("celda_CG",
    S = 1, K = 2, L = 3, G = 60, CRange = c(40, 50), seed = 5
  )
  keep <- seq_len(23)
  samples <- rep(c("large", "small"), c(20, 3))
  logfile <- tempfile(fileext = ".log")
  labels <- lapply(countForms(counts(sim))[c("double", "sparse")], function(x) {
    sce <- SingleCellExperiment::SingleCellExperiment(
      list(counts = x[, keep])
    )
    expect_no_error(
      res <- findMetaCells(sce,
        initK = 5, maxK = 6, minCellMeta = 2, sampleLabel = samples,
        logfile = logfile
      )
    )
    res$metacell
  })
  expect_true(any(grepl("small", labels$sparse)))
  expect_identical(labels$sparse, labels$double)
  # The log has the number that was used for the small sample
  messages <- grep("from K =", readLines(logfile), value = TRUE)
  expect_match(messages[1], "from K = +5 +to")
  expect_match(messages[2], "from K = +3 +to")
  expect_error(findMetaCells(sim, initK = Inf),
    regexp = "'initK' must be a positive integer.", fixed = TRUE
  )
})

test_that("recursiveSplitModule works with empty first modules (#529)", {
  realG <- .celda_G
  used <- NULL
  changed <- 0
  local_mocked_bindings(
    .celda_G = function(...) {
      res <- realG(...)
      args <- list(...)
      # The first model is the only one without starting labels
      if (is.null(args$yInit) && is.null(args$yInitialize)) {
        y <- as.integer(celdaClusters(res)$y)
        y[!y %in% used] <- used[1]
        res@clusters$y <- y
        changed <<- changed + 1
      }
      res
    }
  )
  fittedL <- function() {
    res <- recursiveSplitModule(checkSim,
      initialL = 5, maxL = 7, verbose = FALSE
    )
    as.integer(runParams(res)$L)
  }
  # Modules 2 and 4 are empty, so the highest label is two above the number used
  used <- c(1, 3, 5)
  expect_no_error(fitted <- fittedL())
  expect_identical(fitted, 4:7)
  # All features in the last module
  used <- 5
  expect_no_error(fitted <- fittedL())
  expect_identical(fitted, 2:7)
  expect_identical(changed, 2)
})

test_that("starting labels are read by label, not by level (#570)", {
  labels <- rep(1:12, 2)
  # as.character() puts the levels in text order: 1, 10, 11, 12, 2, ...
  textOrder <- factor(as.character(labels))
  unusedZero <- factor(labels, levels = 0:12)
  expect_identical(.initializeCluster(12, 24, initial = labels), labels)
  expect_identical(.initializeCluster(12, 24, initial = textOrder), labels)
  expect_identical(.initializeCluster(12, 24, initial = unusedZero), labels)
})

test_that("celda_G gives the same fit for labels as factor or number (#570)", {
  yInit <- rep(1:12, length.out = nrow(checkSim))
  fit <- function(yInit) {
    res <- runModels$celda_G(
      L = 12, maxIter = 5, yInitialize = "predefined", yInit = yInit
    )
    list(y = as.integer(celdaModules(res)), ll = bestLogLikelihood(res))
  }
  numeric <- fit(yInit)
  expect_identical(fit(as.character(yInit)), numeric)
  expect_identical(fit(factor(as.character(yInit))), numeric)
  expect_identical(fit(factor(yInit, levels = 12:1)), numeric)
  expect_no_error(unusedZero <- fit(factor(yInit, levels = 0:12)))
  expect_identical(unusedZero, numeric)
})

test_that("recursiveSplitModule keeps the numbers in zInit (#570)", {
  zInit <- rep(1:12, length.out = ncol(checkSim))
  # With useMetaCells and no reordering, the first model has the labels given
  firstZ <- function(zInit) {
    res <- recursiveSplitModule(checkSim,
      initialL = 2, maxL = 3, zInit = zInit, useMetaCells = TRUE,
      reorder = FALSE, verbose = FALSE
    )
    as.integer(celdaClusters(resList(res)[[1]])$z)
  }
  expect_identical(firstZ(zInit), zInit)
  expect_identical(firstZ(factor(as.character(zInit))), zInit)
  textZero <- factor(zInit, levels = sort(as.character(0:12)))
  expect_identical(firstZ(textZero), zInit)
  # Other labels are numbered in level order, and gaps are closed
  expect_identical(firstZ(factor(letters[zInit], levels = letters)), zInit)
  expect_identical(firstZ(zInit * 2L), zInit)
})

test_that("an error about starting labels names the argument (#570)", {
  message <- function(name, size, n) {
    paste0(
      "'", name, "' must have ", size, " labels and use each whole number ",
      "from 1 to ", n, "."
    )
  }
  nCells <- ncol(checkSim)
  nFeatures <- nrow(checkSim)
  zGap <- rep(c(1, 2, 4), length.out = nCells)
  yGap <- rep(c(1, 2, 3, 4, 6), length.out = nFeatures)
  zShort <- rep(1:3, length.out = nCells - 1)
  yShort <- rep(1:5, length.out = nFeatures - 1)
  for (z in list(zGap, zShort)) {
    for (model in runModels[c("celda_C", "celda_CG")]) {
      expect_error(model(zInitialize = "predefined", zInit = z),
        regexp = message("zInit", nCells, 3), fixed = TRUE
      )
    }
  }
  for (y in list(yGap, yShort)) {
    for (model in runModels[c("celda_G", "celda_CG")]) {
      expect_error(model(yInitialize = "predefined", yInit = y),
        regexp = message("yInit", nFeatures, 5), fixed = TRUE
      )
    }
  }
  expect_error(splitModules(zInit = zShort),
    regexp = message("zInit", nCells, 3), fixed = TRUE
  )
  expect_error(splitCells(yInit = yShort),
    regexp = message("yInit", nFeatures, 5), fixed = TRUE
  )
})
