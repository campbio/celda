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
