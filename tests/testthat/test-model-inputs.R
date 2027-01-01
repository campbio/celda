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

test_that("starting labels can't contain NA (#587)", {
  # NA in place of one label, and NA in addition to all labels
  zReplaced <- replace(miZ, miZ == 4, NA)
  zAdded <- replace(miZ, 1:3, NA)
  yReplaced <- replace(miY, miY == 5, NA)
  yAdded <- replace(miY, 1:2, NA)
  zMessage <- "'zInit' contains NA values."
  yMessage <- "'yInit' contains NA values."
  zNaN <- replace(miZ, miZ == 4, NaN)
  for (z in list(zReplaced, zNaN, factor(zReplaced))) {
    expect_error(
      celda_C(miCounts, K = 4, zInitialize = "predefined", zInit = z,
        nchains = 1, maxIter = 1, verbose = FALSE),
      zMessage, fixed = TRUE
    )
  }
  for (zInitialize in c("predefined", "fixed")) {
    expect_error(
      celda_CG(miCounts, K = 4, L = 5, zInitialize = zInitialize,
        zInit = zReplaced, nchains = 1, maxIter = 1, verbose = FALSE),
      zMessage, fixed = TRUE
    )
  }
  expect_error(
    celda_CG(miCounts, K = 4, L = 5, yInitialize = "predefined",
      yInit = yReplaced, nchains = 1, maxIter = 1, verbose = FALSE),
    yMessage, fixed = TRUE
  )
  expect_error(
    celda_G(miCounts, L = 5, yInitialize = "predefined", yInit = yReplaced,
      nchains = 1, maxIter = 1, verbose = FALSE),
    yMessage, fixed = TRUE
  )
  for (useMetaCells in c(TRUE, FALSE)) {
    for (z in list(zAdded, replace(zAdded, 1:3, NaN), addNA(factor(zAdded)))) {
      expect_error(
        recursiveSplitModule(miCounts, initialL = 3, maxL = 4, zInit = z,
          useMetaCells = useMetaCells, verbose = FALSE),
        zMessage, fixed = TRUE
      )
    }
  }
  expect_error(
    recursiveSplitCell(miCounts, initialK = 3, maxK = 4, yInit = yAdded,
      verbose = FALSE),
    yMessage, fixed = TRUE
  )
})

test_that("every function that takes an altExp names a missing one (#471)", {
  calls <- list(
    function(...) celda_C(..., K = 2), function(...) celda_G(..., L = 2),
    function(...) celda_CG(..., K = 2, L = 2),
    function(...) celdaGridSearch(..., model = "celda_C",
      paramsTest = list(K = 2)),
    recursiveSplitCell, recursiveSplitModule
  )
  for (call in calls) {
    expect_error(call(miSim, altExpName = "none"),
      "'none' is not in altExpNames(x). Run selectFeatures(x) first.",
      fixed = TRUE
    )
  }
  expect_error(celdaModel(miSim, altExpName = "none"),
    "'none' is not in altExpNames(sce). Run selectFeatures(sce) first.",
    fixed = TRUE
  )
})

test_that("celdaModel gives one message for an unknown model (#474)", {
  unknown <- miSim
  S4Vectors::metadata(altExp(unknown))$celda_parameters$model <- "celda_X"
  expect_no_message(
    expect_error(celdaModel(unknown),
      "must be one of 'celda_C', 'celda_G', or 'celda_CG'", fixed = TRUE
    )
  )
})
