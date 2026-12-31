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
