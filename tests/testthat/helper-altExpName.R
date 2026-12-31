# Fixtures for functions that take 'altExpName'

# Move the celda results from altExp "featureSubset" to "custom". If given,
# 'other' becomes the new "featureSubset", so that two models are present.
.moveToCustom <- function(sce, other = NULL) {
  results <- altExp(sce, "featureSubset")
  altExp(sce, "featureSubset") <- NULL
  if (!is.null(other)) {
    altExp(sce, "featureSubset") <- other
  }
  altExp(sce, "custom") <- results
  return(sce)
}

# The "featureSubset" altExp of 'sce' with a different model on the same data,
# which has only three clusters and three modules
.threeLabelModel <- function(sce) {
  other <- altExp(sce, "featureSubset")
  if (!is.null(colData(other)$celda_cell_cluster)) {
    colData(other)$celda_cell_cluster <- factor(rep_len(1:3, ncol(other)))
    metadata(other)$celda_parameters$K <- 3L
  }
  if (!is.null(rowData(other)$celda_feature_module)) {
    rowData(other)$celda_feature_module <- factor(rep_len(1:3, nrow(other)))
    metadata(other)$celda_parameters$L <- 3L
  }
  return(other)
}
