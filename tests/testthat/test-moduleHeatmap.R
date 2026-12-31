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
