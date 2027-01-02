# Priors, starting labels and altExpName in the model functions
library(celda)

miSim <- simulateCells("celda_CG",
  S = 2, K = 4, L = 5, G = 60, CRange = c(40, 50), NRange = c(300, 600),
  seed = 1
)
miSim <- selectFeatures(miSim, minCount = 0, minCell = 0)
miCounts <- SummarizedExperiment::assay(altExp(miSim), "counts")
miZ <- as.integer(miSim$celda_cell_cluster)
miY <- as.integer(factor(rowData(altExp(miSim))$celda_feature_module))
miPriors <- list(alpha = 2, beta = 3, delta = 4, gamma = 5)

test_that("recursiveSplitModule uses the priors in every model (#528)", {
  sample <- rep(c("A", "B"), length.out = ncol(miCounts))
  branches <- list(
    tempK = list(tempK = 10), noTempK = list(tempK = NULL),
    zInit = list(zInit = miZ, sampleLabel = sample)
  )
  for (branch in names(branches)) {
    res <- do.call(recursiveSplitModule, c(
      list(miCounts, initialL = 3, maxL = 5, verbose = FALSE),
      miPriors, branches[[branch]]
    ))
    expect_length(resList(res), 3)
    for (model in resList(res)) {
      used <- params(model)
      priors <- intersect(names(miPriors), names(used))
      expect_identical(used[priors], miPriors[priors], info = branch)
      expect_equal(bestLogLikelihood(model), logLikelihood(miCounts, model),
        info = branch
      )
      if (branch == "zInit") {
        expect_identical(levels(sampleLabel(model)), c("A", "B"))
      }
    }
  }
})

test_that("the module split search uses the priors (#528)", {
  realCeldaG <- .celda_G
  used <- NULL
  local_mocked_bindings(.celda_G = function(...) {
    fit <- realCeldaG(...)
    used <<- c(used, list(params(fit)[c("beta", "delta", "gamma")]))
    fit
  })
  withr::with_seed(1, .singleSplitY(miCounts, miY, max(miY) + 1,
    beta = 3, delta = 4, gamma = 5
  ))
  expect_gt(length(used), 0)
  expect_identical(unique(used), list(miPriors[c("beta", "delta", "gamma")]))
})

test_that("recursiveSplitModule doesn't reorder with reorder = FALSE (#528)", {
  reordered <- 0
  realReorder <- .reorderCeldaG
  # The two modules of a split are also passed here, but never reordered
  local_mocked_bindings(.reorderCeldaG = function(counts, res, ...) {
    if (params(res)$L > 2) {
      reordered <<- reordered + 1
    }
    realReorder(counts, res, ...)
  })
  for (tempK in list(10, NULL)) {
    recursiveSplitModule(miCounts,
      initialL = 4, maxL = 5, tempK = tempK, reorder = FALSE, verbose = FALSE
    )
    expect_identical(reordered, 0)
  }
})

test_that("recursiveSplitModule can stop early with a small beta (#528)", {
  # The split search uses beta too, so it ends here well before maxL
  moduleLog <- withr::local_tempfile(fileext = ".log")
  res <- recursiveSplitModule(miCounts,
    initialL = 3, maxL = 20, beta = 0.01, logfile = moduleLog, verbose = TRUE
  )
  lastL <- max(runParams(res)$L)
  expect_lt(lastL, 20)
  expect_match(readLines(moduleLog),
    paste("No module could be split further; stopping at L =", lastL),
    fixed = TRUE, all = FALSE
  )
})

test_that("starting labels can't contain NA (#587)", {
  zMessage <- "'zInit' contains NA values."
  yMessage <- "'yInit' contains NA values."
  fitArgs <- list(miCounts, nchains = 1, maxIter = 1, verbose = FALSE)
  expectStop <- function(f, args, message) {
    expect_error(do.call(f, args), message, fixed = TRUE)
  }

  # NA in place of one label
  z <- replace(miZ, miZ == 4, NA)
  y <- replace(miY, miY == 5, NA)
  for (zInit in list(z, replace(z, is.na(z), NaN), factor(z))) {
    args <- c(fitArgs, list(K = 4, zInitialize = "predefined", zInit = zInit))
    expectStop(celda_C, args, zMessage)
  }
  for (zInitialize in c("predefined", "fixed")) {
    args <- c(fitArgs, list(K = 4, L = 5, zInitialize = zInitialize, zInit = z))
    expectStop(celda_CG, args, zMessage)
  }
  yArgs <- c(fitArgs, list(L = 5, yInitialize = "predefined", yInit = y))
  expectStop(celda_CG, c(yArgs, list(K = 4)), yMessage)
  expectStop(celda_G, yArgs, yMessage)

  # NA in addition to all labels, as number, NaN and factor level
  withNA <- function(labels) {
    list(
      replace(labels, 1:3, NA), replace(labels, 1:3, NaN),
      addNA(factor(replace(labels, 1:3, NA)))
    )
  }
  for (zInit in withNA(miZ)) {
    for (useMetaCells in c(TRUE, FALSE)) {
      args <- list(miCounts,
        initialL = 3, maxL = 4, zInit = zInit, useMetaCells = useMetaCells,
        verbose = FALSE
      )
      expectStop(recursiveSplitModule, args, zMessage)
    }
  }
  for (yInit in withNA(miY)) {
    args <- list(miCounts,
      initialK = 3, maxK = 4, yInit = yInit, verbose = FALSE
    )
    expectStop(recursiveSplitCell, args, yMessage)
  }
})

test_that("the model functions name a missing altExp (#471)", {
  calls <- list(
    list(celda_C, K = 2), list(celda_G, L = 2), list(celda_CG, K = 2, L = 2),
    list(celdaGridSearch, model = "celda_C", paramsTest = list(K = 2)),
    list(recursiveSplitCell), list(recursiveSplitModule)
  )
  for (call in calls) {
    args <- c(list(miSim, altExpName = "none"), call[-1])
    expect_error(do.call(call[[1]], args),
      "'none' is not in altExpNames(x). Run selectFeatures(x) first.",
      fixed = TRUE
    )
  }
  expect_error(celdaModel(miSim, altExpName = "none"),
    "'none' is not in altExpNames(sce). Run selectFeatures(sce) first.",
    fixed = TRUE
  )
})

test_that("celdaModel gives only an error for an unknown model (#474)", {
  unknown <- miSim
  models <- list(
    "celda_X", NA_character_, character(0), c("celda_C", "celda_G")
  )
  for (model in models) {
    S4Vectors::metadata(altExp(unknown))$celda_parameters <- list(model = model)
    expect_no_message(
      expect_error(celdaModel(unknown),
        "must be one of 'celda_C', 'celda_G', or 'celda_CG'",
        fixed = TRUE
      )
    )
  }
})
