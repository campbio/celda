# plotHeatmap and the functions that call it
library(celda)
context("Testing plotHeatmap")

test_that("the silent argument of the heatmap functions is deprecated (#505)", {
  data(celdaCGSim, sceCeldaCG, envir = environment())
  features <- factorizeMatrix(sceCeldaCG, type = "counts")$counts$cell
  tree <- suppressMessages(findMarkersTree(
    features, as.integer(celdaClusters(sceCeldaCG)), autoMetaclusters = FALSE
  ))
  heatmaps <- list(
    plotHeatmap = function(...) plotHeatmap(celdaCGSim$counts, ...),
    celdaHeatmap = function(...) celdaHeatmap(sceCeldaCG, ...),
    plotMarkerHeatmap = function(...) {
      plotMarkerHeatmap(tree, features, "level_1",
                        featureLabels = rownames(features), ...)
    }
  )
  for (heatmap in heatmaps) {
    # Without the argument there is no warning
    expect_no_warning(shown <- heatmap())
    expect_s3_class(shown, "gtable")
    for (silent in c(TRUE, FALSE)) {
      expect_warning(heatmap(silent = silent), "'silent' argument",
                     class = "deprecatedWarning")
    }
  }
})

test_that("plotHeatmap shows constant rows at 0 (#557)", {
  # 0.1 has a tiny standard deviation instead of 0, through rounding
  x <- rbind(zero = 0, tenth = 0.1, peak = c(1:5, 5:1), rising = 1:10)
  colnames(x) <- paste0("cell", 1:10)
  given <- NULL
  local_mocked_bindings(semiPheatmap = function(mat, ...) given <<- mat)

  # celdaHeatmap() passes on sparse counts
  for (counts in list(x, methods::as(x, "dgCMatrix"))) {
    plotHeatmap(counts, trim = NULL)
    expect_equal(dimnames(given), dimnames(x))
    expect_equal(unname(given["zero", ]), rep(0, 10))
    expect_equal(unname(given["tenth", ]), rep(0, 10))
    expect_equal(unname(given["rising", ]), as.numeric(scale(1:10)))

    # Other functions: a constant row becomes 0 only if it is NaN
    plotHeatmap(counts, scaleRow = function(row) row / sum(row), trim = NULL)
    expect_equal(unname(given["zero", ]), rep(0, 10))
    expect_equal(unname(given["tenth", ]), rep(0.1, 10))
  }

  # Missing values stay missing
  x["peak", 1] <- NA
  for (scaleRow in list(scale, function(row) row - 1)) {
    plotHeatmap(x, scaleRow = scaleRow)
    expect_equal(which(is.na(given)), which(is.na(x)))
  }
})

test_that("plotHeatmap shows only constant rows at 0 (#557)", {
  # log() of counts gives -Inf for 0, and then NaN for the whole row
  x <- rbind(varies = log(0:9), zero = log(rep(0, 10)), rising = 1:10)
  given <- NULL
  local_mocked_bindings(semiPheatmap = function(mat, ...) given <<- mat)
  for (scaleRow in list(scale, function(row) (row - mean(row)) / sd(row))) {
    plotHeatmap(x, scaleRow = scaleRow)
    expect_true(all(is.nan(given["varies", ])))
    expect_equal(given["zero", ], rep(0, 10))
    expect_equal(given["rising", ], as.numeric(scale(1:10)))
  }
})

test_that("plotHeatmap scales logical values (#557)", {
  detected <- rbind(A = 1:10 > 5, B = 1:10 > 3)
  given <- NULL
  local_mocked_bindings(semiPheatmap = function(mat, ...) given <<- mat)
  for (counts in list(detected, Matrix::Matrix(detected))) {
    given <- NULL
    expect_no_error(plotHeatmap(counts))
    expect_equal(given["B", ], as.numeric(scale(1:10 > 3)))
  }
})

test_that("plotHeatmap draws heatmaps in which every row is constant (#557)", {
  rows <- list(c(0, 0), c(0.1, 0.3))
  for (colorScheme in c("divergent", "sequential")) {
    for (symmetric in c(TRUE, FALSE)) {
      for (row in rows) {
        x <- matrix(row, nrow = 2, ncol = 10)
        for (cluster in c(TRUE, FALSE)) {
          shown <- NULL
          expect_no_error(
            shown <- plotHeatmap(x, clusterFeature = cluster,
                                 colorScheme = colorScheme,
                                 colorSchemeSymmetric = symmetric)
          )
          expect_s3_class(shown, "gtable")
        }
      }
    }
  }
})

test_that("plotHeatmap changes the breaks only if the range is empty (#557)", {
  given <- NULL
  local_mocked_bindings(semiPheatmap = function(breaks, ...) given <<- breaks)
  .range <- function(x, ...) {
    plotHeatmap(x, scaleRow = NULL, trim = NULL, ...)
    range(given)
  }
  expect_equal(.range(matrix(0, 2, 10)), c(-1, 1))
  expect_equal(.range(matrix(3, 2, 10), colorScheme = "sequential"), c(2, 4))
  # These have a range
  expect_equal(.range(matrix(3, 2, 10)), c(-3, 3))
  expect_equal(.range(matrix(1:20, 2), colorScheme = "sequential"), c(1, 20))
  # Breaks that are given are used as they are
  expect_equal(.range(matrix(0, 2, 10), breaks = c(-5, 0, 5)), c(-5, 5))
})

test_that("celdaHeatmap works for cells in which a gene has no counts (#557)", {
  data(sceCeldaCG, envir = environment())
  cells <- which(celdaClusters(sceCeldaCG) == 5)
  expect_no_error(celdaHeatmap(sceCeldaCG, cellIx = cells))
})

test_that("plotHeatmap works with one feature or one cell (#563)", {
  data(celdaCGSim, envir = environment())
  counts <- celdaCGSim$counts
  subsets <- list(
    list(featureIx = 1),
    list(featureIx = 1, y = celdaCGSim$y),
    # Scaling one cell would give only missing values
    list(cellIx = 1, scaleRow = NULL)
  )
  for (subset in subsets) {
    heatmap <- NULL
    expect_no_error(
      heatmap <- do.call(plotHeatmap, c(list(counts), subset))
    )
    expect_s3_class(heatmap, "gtable")
  }
})
