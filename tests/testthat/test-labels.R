# GitHub issue #549: labels keep their number when a level is missing
data(sceCeldaC, sceCeldaG, sceCeldaCG, celdaCGSim, celdaCGMod, celdaCSim,
  celdaCMod, celdaGSim, celdaGMod)

# Move cluster 2 to cluster 1 and module 3 to module 2. The unused levels are
# kept or dropped; both must give the same results.
withGap <- function(x, drop) {
  merge <- function(labels, from, to) {
    labels <- factor(labels, levels = sort(unique(as.integer(labels))))
    labels[labels == from] <- to
    if (drop) droplevels(labels) else labels
  }
  if (methods::is(x, "SingleCellExperiment")) {
    if (!is.null(celdaClusters(x))) {
      celdaClusters(x) <- merge(celdaClusters(x), 2, 1)
    }
    if (!is.null(celdaModules(x))) {
      celdaModules(x) <- merge(celdaModules(x), 3, 2)
    }
  } else {
    if (!is.null(x@clusters$z)) {
      x@clusters$z <- merge(x@clusters$z, 2, 1)
    }
    if (!is.null(x@clusters$y)) {
      x@clusters$y <- merge(x@clusters$y, 3, 2)
    }
  }
  x
}
objects <- list(celda_C = sceCeldaC, celda_G = sceCeldaG,
  celda_CG = sceCeldaCG)
kept <- lapply(objects, withGap, drop = FALSE)
dropped <- lapply(objects, withGap, drop = TRUE)
models <- list(celda_C = celdaCMod, celda_G = celdaGMod,
  celda_CG = celdaCGMod)
counts <- list(celda_C = celdaCSim$counts, celda_G = celdaGSim$counts,
  celda_CG = celdaCGSim$counts)

# 'fun' gives the same result with the unused levels dropped as with them kept
expect_same <- function(fun, types = names(kept)) {
  for (type in types) {
    expect_equal(fun(dropped[[!!type]]), fun(kept[[!!type]]))
  }
}
hasModules <- c("celda_G", "celda_CG")
hasClusters <- c("celda_C", "celda_CG")

heatmapMatrix <- function(plots) {
  # The names of the plots are numbered by ComplexHeatmap
  lapply(unname(plots@ht_list), function(plot) plot@matrix)
}
.dims <- function(sce) {
  cbind(a = seq_len(ncol(sce)), b = seq_len(ncol(sce)))
}
cellColors <- function(plot) {
  plot@top_annotation@anno_list$cell@color_mapping@colors
}

test_that(".labelsToIntegers keeps the numbers of numeric labels", {
  # Complete, and with the first, a middle or the last level missing
  expect_identical(.labelsToIntegers(factor(c(3, 1, 2))), c(3L, 1L, 2L))
  expect_identical(.labelsToIntegers(factor(c(3, 2))), c(3L, 2L))
  expect_identical(.labelsToIntegers(factor(c(4, 1, 2))), c(4L, 1L, 2L))
  expect_identical(.labelsToIntegers(factor(1:2), 3), 1:2)
  # Levels in text order, and unused levels
  expect_identical(.labelsToIntegers(factor(c("10", "2", "1"))),
    c(10L, 2L, 1L))
  expect_identical(.labelsToIntegers(factor(c(4, 1), levels = 1:4)),
    c(4L, 1L))
  # Not a factor, and missing labels
  expect_identical(.labelsToIntegers(c(4, 1)), c(4L, 1L))
  expect_identical(.labelsToIntegers(c("4", "1")), c(4L, 1L))
  expect_identical(.labelsToIntegers(factor(c(4, NA, 1)), 4),
    c(4L, NA, 1L))
  expect_null(.labelsToIntegers(NULL))
})

test_that(".labelsToIntegers numbers other labels by level", {
  expect_identical(.labelsToIntegers(factor(c("T cell", "B cell"))), 2:1)
  for (other in list("0", "-1", "1.5", "01", "Inf", "NaN", "B cell",
    "3000000000")) {
    labels <- factor(c("4", other, "1"), levels = c("1", other, "4"))
    expect_no_warning(res <- .labelsToIntegers(labels))
    expect_identical(res, c(3L, 2L, 1L))
  }
})

test_that(".labelsToIntegers stops for a label above the number of groups", {
  for (label in c("5", "3000000000", "1e20")) {
    expect_error(.labelsToIntegers(c("1", !!label), 4), "label above 4")
  }
})

test_that("factorizeMatrix, clusterProbability and perplexity match labels", {
  expect_same(factorizeMatrix)
  expect_same(clusterProbability)
  expect_same(perplexity)
  expect_same(logLikelihood)

  # Module 4 is in column "L4"
  sce <- dropped$celda_CG
  isFour <- as.character(celdaModules(sce)) == "4"
  module <- factorizeMatrix(sce)$counts$module
  expect_identical(unname(module[, "L4"] > 0), isFour)
})

test_that("model objects match labels", {
  for (type in names(models)) {
    x <- counts[[type]]
    keptMod <- withGap(models[[type]], drop = FALSE)
    droppedMod <- withGap(models[[type]], drop = TRUE)
    for (fun in list(factorizeMatrix, logLikelihood, perplexity)) {
      expect_equal(fun(x, droppedMod), fun(x, keptMod))
    }
  }
})

test_that("feature modules are looked up by label", {
  expect_same(featureModuleTable, hasModules)
  lookup <- function(sce) featureModuleLookup(sce, rownames(altExp(sce)))
  expect_same(lookup, hasModules)
  sce <- dropped$celda_CG
  expect_equal(unname(lookup(sce)),
    as.numeric(as.character(celdaModules(sce))))
})

test_that("splitModule splits the module that was asked for", {
  sce <- dropped$celda_CG
  before <- as.character(celdaModules(sce))
  after <- as.character(celdaModules(splitModule(sce, module = 4)))
  expect_true(any(before != after))
  expect_true(all(before[before != after] == "4"))
  expect_identical(setdiff(after, before), "11")
})

test_that("UMAP and t-SNE use the right clusters and modules", {
  prepare <- function(sce, maxCells = NULL) {
    model <- celdaModel(sce)
    args <- list(altExp(sce), useAssay = "counts", maxCells = maxCells,
      minClusterSize = 10, normalize = "proportion", scaleFactor = NULL,
      transformationFun = sqrt)
    if (model != "celda_C") {
      args["modules"] <- list(NULL)
    }
    fun <- switch(model,
      celda_C = .prepareCountsForDimReductionCeldaC,
      celda_G = .prepareCountsForDimReductionCeldaG,
      celda_CG = .prepareCountsForDimReductionCeldaCG)
    withr::with_seed(1, do.call(fun, args))
  }
  expect_same(prepare)
  expect_same(function(sce) prepare(sce, maxCells = 200))
})

test_that("heatmaps and violin plots show the right labels", {
  expect_same(function(sce) heatmapMatrix(celdaProbabilityMap(sce,
    level = "sample")), hasClusters)
  expect_same(function(sce) heatmapMatrix(celdaProbabilityMap(sce)),
    "celda_CG")
  expect_same(function(sce) {
    plotCeldaViolin(sce, features = rownames(sce)[1])$data
  }, hasClusters)

  # celdaHeatmap() passes the labels on to plotHeatmap()
  labels <- NULL
  local_mocked_bindings(
    plotHeatmap = function(counts, z = NULL, y = NULL, ...) {
      labels <<- list(z = z, y = y, features = rownames(counts))
    }
  )
  for (type in names(dropped)) {
    sce <- dropped[[type]]
    celdaHeatmap(sce)
    if (type != "celda_G") {
      expect_equal(as.character(labels$z), as.character(celdaClusters(sce)))
    }
    if (type != "celda_C") {
      ix <- match(labels$features, rownames(altExp(sce)))
      expect_equal(as.character(labels$y),
        as.character(celdaModules(sce))[ix])
    }
  }
})

test_that("moduleHeatmap shows the module that was asked for", {
  sce <- dropped$celda_CG
  heatmap <- moduleHeatmap(sce, featureModule = 4, topFeatures = 5)
  shown <- rownames(heatmap@matrix)
  labels <- as.character(celdaModules(sce))[
    match(shown, rownames(altExp(sce)))]
  expect_true(all(labels == "4"))

  # All modules, the default
  shown <- list()
  local_mocked_bindings(
    .plotModuleHeatmap = function(featureIndices, featureModule, ...) {
      shown[[as.character(featureModule)]] <<- featureIndices
      ComplexHeatmap::Heatmap(matrix(1:4, 2))
    }
  )
  moduleHeatmap(sce, returnAsList = TRUE)
  expect_setequal(names(shown), as.character(c(1, 2, 4:10)))
  labels <- as.character(celdaModules(sce))
  for (module in names(shown)) {
    expect_true(all(labels[shown[[!!module]]] == !!module))
  }
})

test_that("plotDimReduceModule shows the module that was asked for", {
  expect_same(function(sce) {
    reducedDim(altExp(sce), "dims") <- .dims(sce)
    plotDimReduceModule(sce, "dims", modules = "4", rescale = FALSE)$data
  }, hasModules)
})

test_that("moduleHeatmap gives every cluster its own color", {
  expected <- stats::setNames(distinctColors(4), c("1", "3", "4", "5"))
  for (sce in list(kept$celda_CG, dropped$celda_CG)) {
    colors <- cellColors(moduleHeatmap(sce, featureModule = 4))
    expect_identical(names(colors), names(expected))
    expect_identical(substr(colors, 1, 7), expected)

    # The same colors as in the other plots
    reducedDim(altExp(sce), "dims") <- .dims(sce)
    plot <- plotDimReduceCluster(sce, "dims")
    clusters <- as.character(celdaClusters(sce))
    expect_identical(ggplot2::layer_data(plot)$colour,
      unname(expected[clusters]))
    violin <- plotCeldaViolin(sce, features = rownames(altExp(sce))[1],
      plotDots = FALSE)
    expect_identical(unique(ggplot2::layer_data(violin)$fill),
      unname(expected))
  }
})

test_that("all plots use the same colors when levels are in text order", {
  sce <- sceCeldaC
  z <- as.character(celdaClusters(sce))
  suppressMessages(celdaClusters(sce) <- z)
  reducedDim(altExp(sce), "dims") <- .dims(sce)
  expected <- stats::setNames(distinctColors(10), 1:10)
  plot <- plotDimReduceCluster(sce, "dims")
  expect_identical(ggplot2::layer_data(plot)$colour, unname(expected[z]))
  violin <- plotCeldaViolin(sce, features = rownames(altExp(sce))[1],
    plotDots = FALSE)
  expect_identical(unique(ggplot2::layer_data(violin)$fill),
    unname(expected))
  expect_identical(.usedLabels(celdaClusters(sce)), as.character(1:10))
  expect_identical(.usedLabels(factor(c("b", "a"), levels = c("b", "a", "c"))),
    c("b", "a"))
})

test_that("plotDimReduceCluster highlights the cluster asked for", {
  for (sce in list(kept$celda_CG, dropped$celda_CG)) {
    reducedDim(altExp(sce), "dims") <- .dims(sce)
    plot <- plotDimReduceCluster(sce, "dims", specificClusters = 3)
    colors <- ggplot2::layer_data(plot)$colour
    expect_setequal(as.character(celdaClusters(sce))[colors != "gray92"], "3")
    expect_true(all(colors[celdaClusters(sce) == "3"] != "gray92"))
  }
})

test_that("recoding moves the labels in the mapping and keeps the levels", {
  # Swap 1 and 4; other labels stay the same
  swap <- function(labels) {
    labels <- as.character(labels)
    ifelse(labels == "1", "4", ifelse(labels == "4", "1", labels))
  }
  check <- function(res, labels) {
    expect_identical(as.character(res), swap(labels))
    expect_identical(levels(res),
      as.character(sort(as.integer(levels(labels)))))
  }
  for (sce in list(kept$celda_CG, dropped$celda_CG)) {
    check(celdaClusters(recodeClusterZ(sce, c(1, 4), c(4, 1))),
      celdaClusters(sce))
    check(celdaModules(recodeClusterY(sce, c(1, 4), c(4, 1))),
      celdaModules(sce))
  }
  for (drop in c(FALSE, TRUE)) {
    model <- withGap(celdaCGMod, drop = drop)
    check(celdaClusters(.recodeClusterZ(model, c(1, 4), c(4, 1)))$z,
      celdaClusters(model)$z)
    check(celdaClusters(.recodeClusterY(model, c(1, 4), c(4, 1)))$y,
      celdaClusters(model)$y)
  }

  # The recoded modules are in the right columns
  sce <- recodeClusterY(dropped$celda_CG, c(1, 4), c(4, 1))
  module <- factorizeMatrix(sce)$counts$module
  expect_identical(unname(module[, "L10"] > 0),
    as.character(celdaModules(sce)) == "10")
})

test_that("recoding with text keeps the levels in number order", {
  sce <- recodeClusterY(sceCeldaCG, from = c("1", "10"), to = c("10", "1"))
  expect_identical(levels(celdaModules(sce)), as.character(1:10))
  model <- .recodeClusterY(celdaCGMod, from = c("1", "10"),
    to = c("10", "1"))
  expect_identical(levels(celdaClusters(model)$y), as.character(1:10))
})

test_that("a label above K or L stops with a clear error", {
  setLast <- function(labels) {
    labels <- as.integer(labels)
    replace(labels, labels == max(labels), max(labels) + 2L)
  }
  sceZ <- sceY <- sceCeldaCG
  suppressMessages({
    celdaClusters(sceZ) <- setLast(celdaClusters(sceZ))
    celdaModules(sceY) <- setLast(celdaModules(sceY))
  })
  functions <- list(factorizeMatrix, clusterProbability, perplexity,
    logLikelihood, celdaProbabilityMap, celdaUmap, celdaTsne)
  for (fun in functions) {
    expect_error(fun(sceZ), "label above 5")
    expect_error(fun(sceY), "label above 10")
  }
  expect_error(splitModule(sceY, module = 4), "label above 10")

  for (type in names(models)) {
    model <- models[[type]]
    for (name in names(model@clusters)) {
      broken <- model
      broken@clusters[[name]] <- setLast(model@clusters[[name]])
      n <- max(model@clusters[[name]])
      expect_error(factorizeMatrix(counts[[type]], broken),
        paste("label above", n))
      expect_error(perplexity(counts[[type]], broken),
        paste("label above", n))
      expect_error(logLikelihood(counts[[type]], broken),
        paste("label above", n))
    }
  }
})

test_that("reorderCelda numbers the groups of a model without gaps", {
  for (type in names(models)) {
    for (drop in c(FALSE, TRUE)) {
      model <- withGap(models[[type]], drop = drop)
      res <- celdaClusters(reorderCelda(counts[[type]], model))
      for (labels in res[!vapply(res, is.null, logical(1))]) {
        used <- sort(unique(as.integer(as.character(labels))))
        expect_identical(used, seq_along(used))
      }
    }
  }
})

test_that("reorderCelda numbers the groups of an SCE without gaps", {
  for (sce in c(kept, dropped)) {
    res <- suppressMessages(reorderCelda(sce))
    for (labels in list(celdaClusters(res), celdaModules(res))) {
      used <- sort(unique(as.integer(as.character(labels))))
      expect_identical(used, seq_along(used))
    }
  }
})

test_that("reorderCelda numbers labels above K and L again", {
  sce <- sceCeldaCG
  z <- as.integer(celdaClusters(sce))
  y <- as.integer(celdaModules(sce))
  model <- celdaCGMod
  z[z == 5] <- 7L
  y[y == 10] <- 12L
  suppressMessages({
    celdaClusters(sce) <- z
    celdaModules(sce) <- y
  })
  model@clusters$y[model@clusters$y == 10] <- 12L
  expect_no_error(res <- reorderCelda(sce))
  expect_identical(levels(celdaClusters(res)), as.character(1:5))
  expect_identical(levels(celdaModules(res)), as.character(1:10))
  expect_no_error(res <- reorderCelda(celdaCGSim$counts, model))
  expect_setequal(as.character(celdaClusters(res)$y), as.character(1:10))
})

test_that("findMarkersTree takes the modules of a model by label", {
  keptInput <- .celdaTreeInput(withGap(celdaCGMod, drop = FALSE),
    celdaCGSim$counts)
  model <- withGap(celdaCGMod, drop = TRUE)
  droppedInput <- .celdaTreeInput(model, celdaCGSim$counts)
  expect_equal(droppedInput$features, keptInput$features)
  expect_identical(droppedInput$featureLabels,
    paste0("L", as.character(celdaClusters(model)$y)))
})
