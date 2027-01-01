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
