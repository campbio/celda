# recursiveSplitCell, recursiveSplitModule, and plotRPC
library(celda)
context("Testing recursiveSplit and plotRPC")

rsSim <- simulateCells("celda_CG",
  S = 1, K = 4, L = 6, G = 150, CRange = c(80, 100), seed = 7
)
rsSim <- selectFeatures(rsSim, minCount = 0, minCell = 0)
rsY <- as.integer(factor(
  rowData(altExp(rsSim))$celda_feature_module
))
rsZ <- as.integer(rsSim$celda_cell_cluster)

# celda_C models, K varies
rsCellC <- recursiveSplitCell(rsSim,
  initialK = 2, maxK = 6, tempL = 6, verbose = FALSE
)
# celda_CG models, K varies and L is fixed
rsCellCG <- recursiveSplitCell(rsSim,
  initialK = 2, maxK = 6, yInit = rsY, verbose = FALSE
)
# celda_CG models, L varies and K is fixed
rsModuleCG <- recursiveSplitModule(rsSim,
  initialL = 3, maxL = 7, zInit = rsZ, verbose = FALSE
)

kneeLayerData <- function(g) {
  layer <- g$layers[[length(g$layers)]]
  expect_true(inherits(layer$geom, "GeomText"))
  layer$data
}

expectedKnee <- function(sce, by) {
  rp <- runParams(sce)
  rp <- rp[order(rp[[by]]), ]
  .findKnee(rp[[by]], rp$mean_perplexity, nPoints = 1)
}

samePartition <- function(a, b) {
  length(unique(paste(a, b))) == length(unique(b))
}

test_that(desc = "Testing recursiveSplitModule with character zInit", {
  zChar <- paste0("pop_", rsZ)
  for (useMeta in c(FALSE, TRUE)) {
    res <- recursiveSplitModule(rsSim,
      initialL = 3, maxL = 4, zInit = zChar, useMetaCells = useMeta,
      verbose = FALSE
    )
    expect_equal(runParams(res)$L, 3:4)
  }
  # With useMetaCells = TRUE the cell partition stays as given
  for (mod in resList(res)) {
    expect_true(samePartition(celdaClusters(mod)$z, zChar))
  }
})

test_that(desc = "Testing recursiveSplitModule useMetaCells needs zInit", {
  expect_error(
    recursiveSplitModule(rsSim, useMetaCells = TRUE, verbose = FALSE),
    "'zInit' needs to be specified"
  )
})

test_that(desc = "Testing plotRPC knees for celda_C models", {
  g <- plotRPC(rsCellC, plotKnees = TRUE, knees = 1)
  knee <- kneeLayerData(g)
  expect_equal(knee$pos, expectedKnee(rsCellC, "K"))
  # The line is drawn at the knee's position on the discrete x axis
  xLevels <- ggplot2::layer_scales(g)$x$range$range
  expect_equal(xLevels[knee$nx], as.character(knee$pos))
})

test_that(desc = "Testing plotRPC knees for celdaList input", {
  celdaList <- S4Vectors::metadata(altExp(rsCellC))$celda_grid_search
  g <- plotRPC(celdaList, plotKnees = TRUE, knees = 1)
  expect_equal(kneeLayerData(g)$pos, expectedKnee(rsCellC, "K"))
})

test_that(desc = "Testing plotRPC knees use the mean of repeated values", {
  rp <- data.frame(
    K = rep(2:7, each = 2),
    mean_perplexity = rep(c(100, 60, 40, 35, 33, 32), each = 2) +
      c(-30, 30)
  )
  g <- ggplot2::ggplot()
  knee <- kneeLayerData(.addRPCKnees(g, rp, "celda_C", knees = 1))
  expect_equal(knee$pos, .findKnee(2:7, c(100, 60, 40, 35, 33, 32)))
})

test_that(desc = "Testing plotRPC knees for celda_CG models varying K", {
  expect_no_error(g <- plotRPC(rsCellCG, plotKnees = TRUE, knees = 1))
  expect_equal(kneeLayerData(g)$pos, expectedKnee(rsCellCG, "K"))
})

test_that(desc = "Testing plotRPC knees for celda_CG models varying L", {
  g <- plotRPC(rsModuleCG, plotKnees = TRUE, knees = 1)
  expect_equal(kneeLayerData(g)$pos, expectedKnee(rsModuleCG, "L"))
})

test_that(desc = "Testing plotRPC knees reject grids varying K and L", {
  data(sceCeldaCGGridSearch)
  sce <- resamplePerplexity(sceCeldaCGGridSearch)
  expect_error(
    plotRPC(sce, plotKnees = TRUE),
    "only K or only L"
  )
})

test_that(desc = "Testing plotRPC knees argument checking", {
  expect_error(
    plotRPC(rsCellC, plotKnees = TRUE, knees = 0),
    "positive integers"
  )
  expect_error(
    plotRPC(rsCellC, plotKnees = TRUE, knees = 6),
    "cannot exceed 5\\. Requested: 6"
  )
})

test_that(desc = "Testing plotRPC builds without ggplot2 warnings", {
  withr::local_options(lifecycle_verbosity = "warning")
  for (sce in list(rsCellC, rsCellCG, rsModuleCG)) {
    expect_no_warning(ggplot2::ggplot_build(plotRPC(sce, plotKnees = TRUE)))
  }
})

test_that(desc = "Testing recursiveSplitModule useMetaCells rejects NA zInit", {
  zNA <- rsZ
  zNA[1] <- NA
  expect_error(
    recursiveSplitModule(rsSim,
      initialL = 3, maxL = 4, zInit = zNA, useMetaCells = TRUE,
      verbose = FALSE
    ),
    "'zInit' contains NA"
  )
})

test_that(desc = "Testing recursiveSplitCell clears an old tempY", {
  expect_false(is.null(S4Vectors::metadata(altExp(rsCellC))$tempY))
  rerun <- recursiveSplitCell(rsCellC,
    initialK = 2, maxK = 3, yInit = rsY, verbose = FALSE
  )
  expect_null(S4Vectors::metadata(altExp(rerun))$tempY)
})

test_that(desc = "plotRPC says why one K or L value can't be plotted", {
  oneRun <- function(params) {
    methods::new("celdaList",
      runParams = params,
      perplexity = matrix(1, nrow = 1, ncol = 1)
    )
  }
  expect_error(
    .plotRPCCG(oneRun(data.frame(K = 2, L = 3)), sep = 1, alpha = 0.5),
    regexp = paste0(
      "Only one combination of K and L is available. ",
      "Perplexity differences need at least two."
    ),
    fixed = TRUE
  )
  expect_error(
    .plotRPCC(oneRun(data.frame(K = 2)), sep = 1, alpha = 0.5),
    regexp = paste0(
      "Only one unique K value is available. ",
      "Perplexity differences need at least two."
    ),
    fixed = TRUE
  )
  expect_error(
    .plotRPCG(oneRun(data.frame(L = 3)), sep = 1, alpha = 0.5),
    regexp = paste0(
      "Only one unique L value is available. ",
      "Perplexity differences need at least two."
    ),
    fixed = TRUE
  )
})

test_that(desc = "recursiveSplitCell starts each K from the proposed split", {
  # Regression test for #483: the split from .singleSplitZ was passed as
  # zInit but ignored because zInitialize was "random"
  realSplit <- .singleSplitZ
  realCeldaC <- .celda_C
  splits <- list()
  starts <- list()
  local_mocked_bindings(
    .singleSplitZ = function(...) {
      res <- realSplit(...)
      splits[[length(splits) + 1]] <<- res$z
      res
    },
    .celda_C = function(...) {
      args <- list(...)
      if (!is.null(args[["zInit"]])) {
        starts[[length(starts) + 1]] <<- args[c("K", "zInitialize", "zInit")]
      }
      realCeldaC(...)
    }
  )
  for (tempL in list(NULL, 6)) {
    splits <- list()
    starts <- list()
    recursiveSplitCell(rsSim,
      initialK = 2, maxK = 4, tempL = tempL, verbose = FALSE
    )
    expect_gt(length(starts), 0)
    expect_length(starts, length(splits))
    for (i in seq_along(starts)) {
      expect_identical(starts[[i]][["zInitialize"]], "predefined")
      expect_identical(starts[[i]][["zInit"]], splits[[i]])
    }
  }
})

test_that(desc = "recursiveSplitCell stops when nothing can be split", {
  # Part of #483 and #485: with no population bigger than minCell, there is
  # no split to start the next model from, so splitting stops at initialK
  for (args in list(list(), list(tempL = 6), list(yInit = rsY))) {
    cellLog <- withr::local_tempfile(fileext = ".log")
    noSplit <- do.call(recursiveSplitCell, c(list(rsSim,
      initialK = 2, maxK = 4, minCell = 1000, logfile = cellLog,
      verbose = TRUE
    ), args))
    expect_identical(runParams(noSplit)$K, 2L)
    expect_true(any(grepl("No cell population could be split",
      readLines(cellLog))))
  }
})

test_that(desc = "recursiveSplitModule stops when nothing can be split", {
  # Part of #485: with no module bigger than minFeature, splitting stops at
  # initialL instead of failing
  for (args in list(list(), list(tempK = NULL), list(zInit = rsZ))) {
    moduleLog <- withr::local_tempfile(fileext = ".log")
    noSplit <- do.call(recursiveSplitModule, c(list(rsSim,
      initialL = 3, maxL = 5, minFeature = 1000, logfile = moduleLog,
      verbose = TRUE
    ), args))
    expect_identical(runParams(noSplit)$L, 3L)
    expect_true(any(grepl("No module could be split", readLines(moduleLog))))
  }
})

test_that(desc = "minCell and minFeature must be positive integers", {
  expect_error(
    recursiveSplitCell(rsSim, minCell = 0, verbose = FALSE),
    regexp = "'minCell' must be a positive integer."
  )
  expect_error(
    recursiveSplitModule(rsSim, minFeature = 0, verbose = FALSE),
    regexp = "'minFeature' must be a positive integer."
  )
})

test_that(desc = "the split search gives the new label to no existing group", {
  # Label 3 is empty, so the next K is 4, which is already in use
  withr::local_seed(12345)
  counts <- SummarizedExperiment::assay(altExp(rsSim), "counts")
  zGap <- c(1L, 2L, 4L, 4L)[rsZ]
  zSplit <- .singleSplitZ(counts, zGap, rep(1L, ncol(counts)), K = 4)
  expect_length(unique(zSplit$z), 4)
  yGap <- c(1L, 2L, 4L, 4L, 5L, 6L)[rsY]
  ySplit <- .singleSplitY(counts, yGap, L = 6)
  expect_length(unique(ySplit$y), 6)
})

test_that(desc = "recursiveSplitCell passes minCell to the split search", {
  # Regression test for #485
  realSplit <- .singleSplitZ
  used <- integer(0)
  local_mocked_bindings(
    .singleSplitZ = function(counts, z, s, K, minCell = 3, alpha = 1,
                             beta = 1) {
      used <<- c(used, minCell)
      realSplit(counts, z, s, K, minCell = minCell, alpha = alpha,
        beta = beta)
    }
  )
  recursiveSplitCell(rsSim, initialK = 2, maxK = 3, minCell = 7,
    verbose = FALSE)
  recursiveSplitCell(rsSim, initialK = 2, maxK = 3, minCell = 7, tempL = 6,
    verbose = FALSE)
  recursiveSplitCell(rsSim, initialK = 2, maxK = 3, minCell = 7, yInit = rsY,
    verbose = FALSE)
  expect_gte(length(used), 3)
  expect_true(all(used == 7))
})

test_that(desc = "recursiveSplitModule passes minFeature to the split search", {
  # Regression test for #485
  realSplit <- .singleSplitY
  used <- integer(0)
  local_mocked_bindings(
    .singleSplitY = function(counts, y, L, minFeature = 3, beta = 1,
                             delta = 1, gamma = 1) {
      used <<- c(used, minFeature)
      realSplit(counts, y, L, minFeature = minFeature, beta = beta,
        delta = delta, gamma = gamma)
    }
  )
  recursiveSplitModule(rsSim, initialL = 3, maxL = 4, minFeature = 7,
    verbose = FALSE)
  recursiveSplitModule(rsSim, initialL = 3, maxL = 4, minFeature = 7,
    tempK = NULL, verbose = FALSE)
  recursiveSplitModule(rsSim, initialL = 3, maxL = 4, minFeature = 7,
    zInit = rsZ, verbose = FALSE)
  expect_gte(length(used), 3)
  expect_true(all(used == 7))
})

test_that(desc = "recursiveSplitCell writes progress only to logfile", {
  # Regression test for #486
  cellLog <- withr::local_tempfile(fileext = ".log")
  expect_silent(recursiveSplitCell(rsSim,
    initialK = 2, maxK = 3, tempL = 6, logfile = cellLog, verbose = TRUE
  ))
  expect_true(any(grepl("Calculating perplexity", readLines(cellLog))))
})

test_that(desc = "recursiveSplitModule writes progress only to logfile", {
  # Regression test for #486, for each of the three module branches
  defaultLog <- withr::local_tempfile(fileext = ".log")
  expect_silent(recursiveSplitModule(rsSim,
    initialL = 3, maxL = 4, logfile = defaultLog, verbose = TRUE
  ))
  noTempKLog <- withr::local_tempfile(fileext = ".log")
  expect_silent(recursiveSplitModule(rsSim,
    initialL = 3, maxL = 4, tempK = NULL, logfile = noTempKLog,
    verbose = TRUE
  ))
  zInitLog <- withr::local_tempfile(fileext = ".log")
  expect_silent(recursiveSplitModule(rsSim,
    initialL = 3, maxL = 4, zInit = rsZ, logfile = zInitLog, verbose = TRUE
  ))
  for (logFile in c(defaultLog, noTempKLog, zInitLog)) {
    logLines <- readLines(logFile)
    expect_true(any(grepl("Created module", logLines)))
    expect_true(any(grepl("Calculating perplexity", logLines)))
  }
})

test_that(desc = "recursiveSplitCell first tempL model logLik uses its K", {
  # Regression test for #487: it was computed with K + 1 clusters
  firstModel <- resList(rsCellC)[[1]]
  counts <- SummarizedExperiment::assay(altExp(rsCellC), "counts")
  expectedLL <- logLikelihood(counts, firstModel)
  expect_equal(bestLogLikelihood(firstModel), expectedLL)
  expect_equal(runParams(rsCellC)$log_likelihood[1], expectedLL)
})

# celda_G models with the default tempK, L varies
rsModuleG <- recursiveSplitModule(rsSim,
  initialL = 3, maxL = 5, verbose = FALSE
)

test_that(desc = "recursiveSplitModule first tempK model logLik uses counts", {
  # Regression test for #524: it was computed on the collapsed counts
  firstModel <- resList(rsModuleG)[[1]]
  counts <- SummarizedExperiment::assay(altExp(rsModuleG), "counts")
  expectedLL <- logLikelihood(counts, firstModel)
  expect_equal(bestLogLikelihood(firstModel), expectedLL)
  expect_equal(runParams(rsModuleG)$log_likelihood[1], expectedLL)
})

test_that(desc = "recursiveSplit first tempL or tempK model has counts names", {
  # Regression test for #525: it had no feature or cell names
  for (res in list(rsCellC, rsModuleG)) {
    counts <- SummarizedExperiment::assay(altExp(res), "counts")
    firstNames <- matrixNames(resList(res)[[1]])
    expect_identical(firstNames$row, rownames(counts))
    expect_identical(firstNames$column, colnames(counts))
  }
})

# Rebuild a fitted model with its highest population or module merged into
# group 1, as if that group had emptied during sampling
dropLastGroup <- function(fit) {
  ll <- bestLogLikelihood(fit)
  if (is(fit, "celda_CG")) {
    y <- as.integer(celdaClusters(fit)$y)
    y[y == max(y)] <- 1L
    methods::new("celda_CG",
      clusters = list(z = celdaClusters(fit)$z, y = y),
      params = params(fit), completeLogLik = ll, finalLogLik = ll,
      sampleLabel = sampleLabel(fit), names = matrixNames(fit)
    )
  } else if (is(fit, "celda_G")) {
    y <- as.integer(celdaClusters(fit)$y)
    y[y == max(y)] <- 1L
    methods::new("celda_G",
      clusters = list(y = y), params = params(fit), completeLogLik = ll,
      finalLogLik = ll, names = matrixNames(fit)
    )
  } else {
    z <- as.integer(celdaClusters(fit)$z)
    z[z == max(z)] <- 1L
    methods::new("celda_C",
      clusters = list(z = z), params = params(fit), completeLogLik = ll,
      finalLogLik = ll, sampleLabel = sampleLabel(fit),
      names = matrixNames(fit)
    )
  }
}

test_that(desc = "recursiveSplitModule carries on when a module empties", {
  # The first L + 1 model loses a module; splitting should go on from the
  # proposed split rather than stop or repeat L
  realCeldaG <- .celda_G
  realCeldaCG <- .celda_CG
  nLoopFits <- 0
  dropFirst <- function(fit, args) {
    if (is.null(args[["yInit"]])) {
      return(fit)
    }
    nLoopFits <<- nLoopFits + 1
    if (nLoopFits == 1) dropLastGroup(fit) else fit
  }
  local_mocked_bindings(
    .celda_G = function(...) dropFirst(realCeldaG(...), list(...)),
    .celda_CG = function(...) dropFirst(realCeldaCG(...), list(...))
  )
  for (args in list(list(), list(tempK = NULL), list(zInit = rsZ))) {
    nLoopFits <- 0
    res <- do.call(recursiveSplitModule, c(list(rsSim,
      initialL = 3, maxL = 5, verbose = FALSE
    ), args))
    expect_identical(runParams(res)$L, 3:5)
    for (mod in resList(res)[-1]) {
      expect_length(unique(celdaClusters(mod)$y), params(mod)$L)
    }
  }
})

test_that(desc = "recursiveSplitModule reorders a rebuilt model if asked", {
  # The first L + 1 model loses a module and is rebuilt from the proposed
  # split; with reorder = TRUE that rebuild is reordered (#527)
  realCeldaG <- .celda_G
  realCeldaCG <- .celda_CG
  realModelFromSplitY <- .modelFromSplitY
  nLoopFits <- 0
  rebuildArgs <- NULL
  dropFirst <- function(fit, args) {
    if (is.null(args[["yInit"]])) {
      return(fit)
    }
    nLoopFits <<- nLoopFits + 1
    if (nLoopFits == 1) dropLastGroup(fit) else fit
  }
  local_mocked_bindings(
    .celda_G = function(...) dropFirst(realCeldaG(...), list(...)),
    .celda_CG = function(...) dropFirst(realCeldaCG(...), list(...)),
    .modelFromSplitY = function(model, counts, y, reorder) {
      rebuildArgs <<- list(model = model, counts = counts, y = y)
      realModelFromSplitY(model, counts, y, reorder)
    }
  )
  # The L of the rebuilt model in each branch is one at which the reorder
  # moves labels for this data, so that a skipped reorder is caught
  branches <- list(
    list(args = list(), L = 4L),
    list(args = list(zInit = rsZ), L = 5L)
  )
  for (b in branches) {
    for (reorder in c(TRUE, FALSE)) {
      nLoopFits <- 0
      rebuildArgs <- NULL
      runArgs <- list(rsSim,
        initialL = b$L - 1L, maxL = b$L, reorder = reorder, verbose = FALSE
      )
      res <- do.call(recursiveSplitModule, c(runArgs, b$args))
      expect_false(is.null(rebuildArgs))
      rebuilt <- resList(res)[[which(runParams(res)$L == b$L)]]
      expect_identical(is(rebuilt, "celda_CG"), !is.null(b$args$zInit))
      proposedY <- as.integer(rebuildArgs$y)
      branch <- paste0(
        "zInit set: ", !is.null(b$args$zInit), ", reorder: ", reorder
      )
      if (isTRUE(reorder)) {
        unordered <- realModelFromSplitY(rebuildArgs$model,
          rebuildArgs$counts, rebuildArgs$y,
          reorder = FALSE
        )
        if (is(unordered, "celda_CG")) {
          reordered <- .reorderCeldaCG(rebuildArgs$counts, unordered)
        } else {
          reordered <- .reorderCeldaG(rebuildArgs$counts, unordered)
        }
        expectedY <- as.integer(celdaClusters(reordered)$y)
        # The reorder has to move labels, or this test can't tell
        expect_false(identical(expectedY, proposedY), info = branch)
      } else {
        expectedY <- proposedY
      }
      expect_identical(as.integer(celdaClusters(rebuilt)$y), expectedY,
        info = branch
      )
    }
  }
})

test_that(desc = "recursiveSplit lists each K or L once after an empty group", {
  # The initial model has an empty population or module, so the first
  # split model has the same K or L; it replaces the initial model
  realCeldaC <- .celda_C
  realCeldaG <- .celda_G
  local_mocked_bindings(
    .celda_C = function(...) {
      args <- list(...)
      fit <- realCeldaC(...)
      if (identical(args[["zInitialize"]], "split")) dropLastGroup(fit) else fit
    },
    .celda_G = function(...) {
      args <- list(...)
      fit <- realCeldaG(...)
      # Only the initial module model: no yInit, and not the temporary
      # modules from .initializeSplitY, which set yInitialize
      initial <- is.null(args[["yInit"]]) &&
        is.null(args[["yInitialize"]]) && identical(args[["L"]], 3)
      if (initial) dropLastGroup(fit) else fit
    }
  )
  for (tempL in list(NULL, 6)) {
    res <- recursiveSplitCell(rsSim,
      initialK = 3, maxK = 5, tempL = tempL, verbose = FALSE
    )
    expect_identical(runParams(res)$K, 3:5)
  }
  res <- recursiveSplitModule(rsSim, initialL = 3, maxL = 5, verbose = FALSE)
  expect_identical(runParams(res)$L, 3:5)
})

# GitHub issue #484: non-integer counts must be rejected
test_that("recursiveSplitCell and Module stop on non-integer counts", {
  fractional <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = as.matrix(counts(rsSim)) + 0.5)
  )
  fractional <- selectFeatures(fractional, minCount = 0, minCell = 0)
  expect_error(
    recursiveSplitCell(fractional, initialK = 2, maxK = 3, verbose = FALSE),
    regexp = "'x' must contain whole-number counts"
  )
  expect_error(
    recursiveSplitModule(fractional,
      initialL = 3, maxL = 4, verbose = FALSE
    ),
    regexp = "'x' must contain whole-number counts"
  )
})

# GitHub issue #488: sample labels with unused factor levels
test_that("recursiveSplitCell ignores unused sample levels", {
  sample <- rep(c("B", "C"), length.out = ncol(rsSim))
  splitCells <- function(label) {
    recursiveSplitCell(rsSim,
      sampleLabel = label, initialK = 2, maxK = 3, verbose = FALSE
    )
  }
  logLiks <- function(res) {
    vapply(resList(res), bestLogLikelihood, numeric(1))
  }
  clean <- splitCells(factor(sample))
  # "A" comes before the used levels, "D" after them
  for (levels in list(c("A", "B", "C"), c("B", "C", "D"))) {
    expect_no_error(res <- splitCells(factor(sample, levels = levels)))
    expect_identical(logLiks(res), logLiks(clean))
    expect_identical(levels(sampleLabel(res)), c("B", "C"))
  }
})

test_that("recursiveSplitModule ignores unused sample levels", {
  sample <- rep(c("B", "C"), length.out = ncol(rsSim))
  splitModules <- function(label, ...) {
    recursiveSplitModule(rsSim,
      sampleLabel = label, initialL = 3, maxL = 4, verbose = FALSE, ...
    )
  }
  clean <- splitModules(factor(sample), zInit = rsZ)
  for (levels in list(c("A", "B", "C"), c("B", "C", "D"))) {
    label <- factor(sample, levels = levels)
    expect_no_error(res <- splitModules(label, zInit = rsZ))
    expect_identical(
      vapply(resList(res), bestLogLikelihood, numeric(1)),
      vapply(resList(clean), bestLogLikelihood, numeric(1))
    )
    expect_identical(levels(sampleLabel(res)), c("B", "C"))
  }
  # The default tempK doesn't use the labels but still stores them
  res <- splitModules(factor(sample, levels = c("A", "B", "C")))
  expect_identical(levels(sampleLabel(res)), c("B", "C"))
})

# GitHub issue #572: one spline was fitted across all values of L
# A celdaList with one perplexity per model. The models themselves are empty.
rpcList <- function(model, grid, perplexity) {
  methods::new("celdaList",
    runParams = data.frame(grid, mean_perplexity = perplexity),
    resList = rep(list(methods::new(model)), nrow(grid)),
    perplexity = matrix(perplexity, ncol = 1)
  )
}

# The mean changes in perplexity and the line drawn for them
rpcLine <- function(celdaList) {
  line <- as.data.frame(plotRPC(celdaList)$layers[[2]]$data)
  names(line)[grepl("^meanperpdiff", names(line))] <- "mean"
  line
}

test_that("plotRPC draws a separate line for each L", {
  # A different curve for each L
  grid <- expand.grid(K = 2:12, L = 3:5)
  perplexity <- 40 + 20 * exp(-(grid$K - 2) / 2) + sin(grid$K * grid$L) / 5
  together <- rpcLine(rpcList("celda_CG", grid, perplexity))
  for (L in 3:5) {
    ix <- grid$L == L
    alone <- rpcLine(rpcList("celda_CG", grid[ix, ], perplexity[ix]))
    expect_equal(together$spline[together$L == L], alone$spline)
    # As before for a single line
    expect_identical(
      alone$spline, stats::smooth.spline(diff(perplexity[ix]))$y
    )
  }

  # Three values of K are too few to smooth
  data(celdaCGGridSearchRes, envir = environment())
  bundled <- rpcLine(celdaCGGridSearchRes)
  expect_identical(nrow(bundled), 6L)
  expect_equal(bundled$spline, bundled$mean)
})

test_that("plotRPC works with fewer than five values of K or L", {
  for (last in 3:5) {
    values <- 2:last
    perplexity <- 20 / values
    lists <- list(
      rpcList("celda_C", data.frame(K = values), perplexity),
      rpcList("celda_G", data.frame(L = values), perplexity),
      rpcList("celda_CG", data.frame(K = values, L = 3), perplexity),
      rpcList("celda_CG", data.frame(K = 3, L = values), perplexity)
    )
    for (celdaList in lists) {
      line <- NULL
      expect_no_error(line <- rpcLine(celdaList))
      expect_equal(line$spline, diff(perplexity))
    }
  }
})

test_that("plotRPC stops when no perplexity difference can be calculated", {
  message <- "No perplexity differences can be calculated"
  for (perplexity in list(c(NA, 20), c(NA_real_, NA_real_))) {
    lists <- list(
      rpcList("celda_C", data.frame(K = 2:3), perplexity),
      rpcList("celda_G", data.frame(L = 2:3), perplexity),
      rpcList("celda_CG", data.frame(K = 2:3, L = 3), perplexity),
      rpcList("celda_CG", data.frame(K = 3, L = 2:3), perplexity)
    )
    for (celdaList in lists) {
      expect_error(plotRPC(celdaList), message)
    }
  }
  # One missing value leaves the other differences
  line <- rpcLine(rpcList("celda_C", data.frame(K = 2:5), c(9, NA, 5, 4)))
  expect_equal(line$spline, -1)
})

test_that("plotRPC labels the x axis of small grids", {
  labels <- function(model, grid, ...) {
    celdaList <- rpcList(model, grid, 20 / seq_len(nrow(grid)))
    built <- ggplot2::ggplot_build(plotRPC(celdaList, ...))
    shown <- built$layout$panel_params[[1]]$x$get_labels()
    shown[!is.na(shown)]
  }
  # 'sep' gives a label only for the first value, which isn't plotted
  both <- expand.grid(K = 4:6, L = 2:3)
  expect_identical(labels("celda_C", data.frame(K = 2:4)), c("3", "4"))
  expect_identical(labels("celda_G", data.frame(L = 2:4)), c("3", "4"))
  expect_identical(labels("celda_CG", data.frame(K = 2:4, L = 3)), c("3", "4"))
  expect_identical(labels("celda_CG", data.frame(K = 3, L = 2:4)), c("3", "4"))
  expect_identical(labels("celda_CG", both), c("5", "6"))

  # Plots with at least one label keep them as they are
  expect_identical(labels("celda_C", data.frame(K = 2:12)), c("7", "12"))
  expect_identical(labels("celda_C", data.frame(K = 2:5), sep = 2), "4")
})

test_that("plotRPC leaves out changes across a missing K and L (#581)", {
  grid <- expand.grid(K = 3:9, L = 8:10)
  perplexity <- 100 / grid$K + 200 / grid$L
  full <- rpcLine(rpcList("celda_CG", grid, perplexity))
  for (gap in c(3, 4, 9)) {
    ix <- !(grid$K == gap & grid$L == 9)
    line <- NULL
    expect_no_error(
      line <- rpcLine(rpcList("celda_CG", grid[ix, ], perplexity[ix]))
    )
    # The changes to and from the missing model
    keep <- !(full$L == 9 & full$K %in% c(gap, gap + 1))
    expect_equal(line$mean, full$mean[keep])
    expect_identical(as.character(line$K), as.character(full$K[keep]))
  }
  # No two neighbors
  expect_error(
    plotRPC(rpcList("celda_CG", data.frame(K = 3:4, L = 8:9), c(9, 8))),
    "no two neighboring models have a perplexity"
  )
})

test_that("plotGridSearchPerplexity labels the x axis of small grids (#582)", {
  labels <- function(model, grid, ...) {
    celdaList <- rpcList(model, grid, 20 / seq_len(nrow(grid)))
    built <- ggplot2::ggplot_build(plotGridSearchPerplexity(celdaList, ...))
    shown <- built$layout$panel_params[[1]]$x$get_labels()
    shown[!is.na(shown)]
  }
  .all <- function(values, ...) {
    list(
      labels("celda_C", data.frame(K = values), ...),
      labels("celda_G", data.frame(L = values), ...),
      labels("celda_CG", data.frame(K = values, L = 3), ...),
      labels("celda_CG", data.frame(K = 3, L = values), ...),
      labels("celda_CG", expand.grid(K = values, L = 2:3), ...)
    )
  }
  expect_identical(.all(3:6, sep = 10), rep(list(c("3", "4", "5", "6")), 5))
  expect_identical(.all(c(3, 5, 20)), rep(list(c("3", "5", "20")), 5))
  # Plots with a label after the first value keep them as they are
  expect_identical(.all(3:12), rep(list(c("3", "8")), 5))
})
