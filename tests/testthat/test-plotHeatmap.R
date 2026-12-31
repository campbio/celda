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
