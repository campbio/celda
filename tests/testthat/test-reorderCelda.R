# reorderCelda
library(celda)
context("Testing reorderCelda")

data(sceCeldaC, sceCeldaG, sceCeldaCG)

# Reverse the labels, so that reorderCelda() has something to change
.reverseLabels <- function(sce) {
  z <- celdaClusters(sce)
  y <- celdaModules(sce)
  if (!is.null(z)) {
    k <- seq_len(nlevels(z))
    sce <- recodeClusterZ(sce, from = k, to = rev(k))
  }
  if (!is.null(y)) {
    l <- seq_len(nlevels(y))
    sce <- recodeClusterY(sce, from = l, to = rev(l))
  }
  return(sce)
}

reversed <- lapply(
  list(celda_C = sceCeldaC, celda_G = sceCeldaG, celda_CG = sceCeldaCG),
  .reverseLabels
)

.expectSameLabels <- function(res, expected) {
  expect_identical(celdaClusters(res, "custom"), celdaClusters(expected))
  expect_identical(celdaModules(res, "custom"), celdaModules(expected))
}

for (model in names(reversed)) {
  sce <- reversed[[model]]
  expected <- reorderCelda(sce)

  test_that(paste("reorderCelda changes the reversed labels:", model), {
    if (model != "celda_G") {
      expect_false(identical(celdaClusters(expected), celdaClusters(sce)))
    }
    if (model != "celda_C") {
      expect_false(identical(celdaModules(expected), celdaModules(sce)))
    }
  })

  test_that(paste("reorderCelda works without featureSubset (#497):", model), {
    x <- .moveToCustom(sce)
    res <- x
    expect_no_error(res <- reorderCelda(x, altExpName = "custom"))
    .expectSameLabels(res, expected)
  })

  test_that(paste("reorderCelda uses the altExpName model (#497):", model), {
    x <- .moveToCustom(sce, other = .threeLabelModel(sce))
    res <- reorderCelda(x, altExpName = "custom")
    .expectSameLabels(res, expected)
    expect_identical(altExp(res, "featureSubset"), altExp(x, "featureSubset"))
  })
}
