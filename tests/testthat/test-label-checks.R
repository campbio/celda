# Checks of labels and run settings. GitHub issues #472, #473, #519, #529,
# #550 and #570

# A SingleCellExperiment of 'counts' that the models accept as it is
toSce <- function(counts) {
  sce <- SingleCellExperiment::SingleCellExperiment(list(counts = counts))
  altExp(sce, "featureSubset") <- sce
  sce
}

# The same counts in each form that has its own compiled code
countForms <- function(counts) {
  counts <- as.matrix(counts)
  forms <- list(integer = counts, double = counts)
  storage.mode(forms$integer) <- "integer"
  storage.mode(forms$double) <- "double"
  forms$sparse <- methods::as(
    methods::as(forms$double, "dMatrix"), "CsparseMatrix"
  )
  forms
}

tinyCounts <- matrix(1:12, nrow = 3, ncol = 4)

test_that("the decompose functions check the labels for every caller", {
  # Also for the clusters, where only the log-likelihood functions did (#472)
  clusterMessage <-
    "A cell cluster label is greater than the number of cell clusters, K."
  moduleMessage <-
    "A feature module label is greater than the number of feature modules, L."
  s <- rep(1L, 4)
  y <- c(1L, 2L, 2L)
  z <- c(1L, 2L, 1L, 2L)
  expect_error(.cCDecomposeCounts(tinyCounts, s, z + 1L, 2),
    regexp = clusterMessage, fixed = TRUE
  )
  expect_error(.cCGDecomposeCounts(tinyCounts, s, z + 1L, y, 2, 2),
    regexp = clusterMessage, fixed = TRUE
  )
  expect_error(.cCGDecomposeCounts(tinyCounts, s, z, y + 1L, 2, 2),
    regexp = moduleMessage, fixed = TRUE
  )
  expect_error(.cGDecomposeCounts(tinyCounts, y + 1L, 2),
    regexp = moduleMessage, fixed = TRUE
  )
})
