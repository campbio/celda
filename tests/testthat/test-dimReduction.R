# celdaUmap() and celdaTsne()
library(SingleCellExperiment)
data(sceCeldaC, sceCeldaG, sceCeldaCG, envir = environment())

.sparseCounts <- function(sce) {
  counts(altExp(sce)) <- methods::as(counts(altExp(sce)), "dgCMatrix")
  sce
}

test_that("UMAP and t-SNE get the same matrix for sparse counts (#551)", {
  # Record the matrix that the other packages are given
  input <- NULL
  local_mocked_bindings(
    umap = function(x, ...) {
      input <<- x
      matrix(0, nrow(x), 2)
    },
    .package = "uwot"
  )
  local_mocked_bindings(
    Rtsne = function(x, ...) {
      input <<- x
      list(Y = matrix(0, nrow(x), 2))
    },
    .package = "Rtsne"
  )
  .given <- function(fun, sce, maxCells) {
    input <<- NULL
    fun(sce, maxCells = maxCells, minClusterSize = 5)
    input
  }
  for (sce in list(sceCeldaC, sceCeldaG, sceCeldaCG)) {
    for (fun in list(celdaUmap, celdaTsne)) {
      for (maxCells in list(NULL, 80)) {
        dense <- .given(fun, sce, maxCells)
        sparse <- .given(fun, .sparseCounts(sce), maxCells)
        expect_true(is.matrix(sparse))
        expect_identical(sparse, dense)
      }
    }
  }
})

test_that("celdaUmap runs for celda_C with sparse counts (#551)", {
  sce <- .sparseCounts(sceCeldaC)
  res <- sce
  expect_no_error(res <- celdaUmap(sce))
  expect_equal(nrow(reducedDims(altExp(res))$celda_UMAP), ncol(sce))
})

test_that("UMAP and t-SNE need at least two known modules (#577)", {
  # Rtsne() can end the R session for one module
  stopIfCalled <- function(...) stop("reached the other package")
  local_mocked_bindings(umap = stopIfCalled, .package = "uwot")
  local_mocked_bindings(Rtsne = stopIfCalled, .package = "Rtsne")
  for (sce in list(sceCeldaG, sceCeldaCG)) {
    for (fun in list(celdaUmap, celdaTsne)) {
      for (modules in list(1, c(1, 1), integer(0))) {
        expect_error(fun(sce, modules = modules),
                     "need at least two feature modules")
      }
      expect_error(fun(sce, modules = c(1, 99)),
                   "'modules' must be a vector of numbers between 1 and 10.",
                   fixed = TRUE)
      expect_error(fun(sce, modules = 1:2), "reached the other package")
    }
  }

  # A model with one module
  altExp <- altExp(sceCeldaG)
  rowData(altExp)$celda_feature_module <- factor(rep(1, nrow(altExp)))
  metadata(altExp)$celda_parameters$L <- 1L
  altExp(sceCeldaG) <- altExp
  expect_error(celdaUmap(sceCeldaG), "selects 1 of the 1 in the model")
  expect_error(celdaTsne(sceCeldaG), "selects 1 of the 1 in the model")
})
