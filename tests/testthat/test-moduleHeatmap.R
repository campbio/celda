# moduleHeatmap
library(celda)
context("Testing moduleHeatmap")

data(sceCeldaCG)
nModules <- nlevels(celdaModules(sceCeldaCG))

test_that("moduleHeatmap works without featureSubset (#498)", {
  x <- .moveToCustom(sceCeldaCG)
  plots <- NULL
  expect_no_error(
    plots <- moduleHeatmap(x, altExpName = "custom", returnAsList = TRUE)
  )
  expect_length(plots, nModules)
})

test_that("moduleHeatmap plots the modules of the altExpName model (#498)", {
  x <- .moveToCustom(sceCeldaCG, other = .threeLabelModel(sceCeldaCG))
  plots <- moduleHeatmap(x, altExpName = "custom", returnAsList = TRUE)
  expect_length(plots, nModules)
})

test_that("moduleHeatmap accepts one moduleLabel per module (#503)", {
  labels <- character()
  local_mocked_bindings(
    .plotModuleHeatmap = function(..., moduleLabel) {
      labels <<- c(labels, moduleLabel)
      ComplexHeatmap::Heatmap(matrix(1:4, 2))
    },
    .package = "celda"
  )
  .heatmaps <- function(...) {
    labels <<- character()
    moduleHeatmap(sceCeldaCG, returnAsList = TRUE, ...)
  }
  expect_no_error(
    .heatmaps(featureModule = 1:2, moduleLabel = c("A", "B"))
  )
  expect_equal(labels, c("A", "B"))
  # As before: one label for all modules, or labels made from the modules
  .heatmaps(featureModule = 1:2, moduleLabel = "A")
  expect_equal(labels, c("A", "A"))
  .heatmaps(featureModule = 2:3)
  expect_equal(labels, c("Module 2", "Module 3"))
  expect_error(.heatmaps(featureModule = 1:3, moduleLabel = c("A", "B")),
               "Invalid 'moduleLabel' length")
})

test_that("moduleHeatmap uses normalizedCounts (#504)", {
  .shown <- function(normalizedCounts) {
    moduleHeatmap(sceCeldaCG, featureModule = 1,
                  normalizedCounts = normalizedCounts)@matrix
  }
  counts <- counts(altExp(sceCeldaCG))
  norm <- normalizeCounts(counts, normalize = "proportion",
                          transformationFun = sqrt)
  expected <- moduleHeatmap(sceCeldaCG, featureModule = 1)@matrix
  for (input in list(norm, methods::as(norm, "dgCMatrix"), NULL, NA)) {
    shown <- NULL
    expect_no_error(shown <- .shown(input))
    expect_equal(shown, expected)
  }

  # Scaling makes the matrix dense, so sparse input is also tested without it
  shown <- NULL
  expect_no_error(
    shown <- moduleHeatmap(sceCeldaCG, featureModule = 1, scaleRow = NULL,
                           normalizedCounts = methods::as(norm, "dgCMatrix"))
  )
  expect_equal(
    shown@matrix,
    moduleHeatmap(sceCeldaCG, featureModule = 1, scaleRow = NULL,
                  normalizedCounts = norm)@matrix
  )

  # The matrix that is given is the one that is plotted
  other <- normalizeCounts(counts, normalize = "proportion",
                           transformationFun = log1p)
  shown <- NULL
  expect_no_error(shown <- .shown(other))
  expect_equal(
    shown,
    moduleHeatmap(sceCeldaCG, featureModule = 1,
                  transformationFun = log1p)@matrix
  )
  expect_false(isTRUE(all.equal(shown, expected)))

  # Rows and columns are used by position, so they have to match
  message <- "'normalizedCounts' must have the same row and column names"
  expect_error(.shown(norm[rev(seq_len(nrow(norm))), ]), message)
  expect_error(.shown(norm[, rev(seq_len(ncol(norm)))]), message)
  expect_error(.shown(unname(norm)), message)
})

test_that("moduleHeatmap works for celda_G models (#556)", {
  data(sceCeldaG, envir = environment())
  plots <- NULL
  expect_no_error(
    plots <- moduleHeatmap(sceCeldaG, featureModule = 1:2, returnAsList = TRUE)
  )
  expect_length(plots, 2)

  .heatmap <- function(sce) {
    res <- NULL
    expect_no_error(res <- moduleHeatmap(sce, featureModule = 2, topCells = 10))
    res
  }
  .hasColorBar <- function(heatmap) {
    !is.null(heatmap) && !is.null(heatmap@top_annotation)
  }

  # Cells are ordered by the probability of the module that is shown
  heatmap <- .heatmap(sceCeldaG)
  expect_s4_class(heatmap, "Heatmap")
  factorized <- factorizeMatrix(sceCeldaG, type = "proportion")
  probability <- sort(factorized$proportions$cell[2, ])
  cells <- if (!is.null(heatmap)) colnames(heatmap@matrix)
  expect_equal(unname(factorized$proportions$cell[2, cells]),
               unname(c(head(probability, 10), tail(probability, 10))))
  expect_false(.hasColorBar(heatmap))

  # The color bar is there only when cells have clusters
  celdaClusters(sceCeldaG) <- factor(rep(1:2, length.out = ncol(sceCeldaG)))
  expect_true(.hasColorBar(.heatmap(sceCeldaG)))
  celdaClusters(sceCeldaG) <- factor(rep(NA, ncol(sceCeldaG)), levels = 1:2)
  heatmap <- .heatmap(sceCeldaG)
  expect_s4_class(heatmap, "Heatmap")
  expect_false(.hasColorBar(heatmap))
})

test_that("moduleHeatmap uses byrow and top (#580)", {
  .layout <- function(...) {
    moduleHeatmap(sceCeldaCG, modules = 1:6, ncol = 3, ...)[[1]]
  }
  .rows <- function(page) page$layout$t[seq_len(6)]
  expect_equal(.rows(.layout()), c(1, 1, 1, 2, 2, 2))
  expect_equal(.rows(.layout(byrow = FALSE)), c(1, 2, 1, 2, 1, 2))

  # Only a title adds a row and a text
  expect_length(.layout()$grobs, 6)
  titled <- .layout(top = "All modules")$grobs
  expect_length(titled, 7)
  expect_identical(titled[[length(titled)]]$label, "All modules")
})
