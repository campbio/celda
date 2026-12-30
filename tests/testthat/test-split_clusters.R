# Integer counts with no empty rows or columns
.splitTestCounts <- function(nGenes, nCells) {
  set.seed(1)
  counts <- matrix(stats::rpois(nGenes * nCells, 5) + 1L,
    nrow = nGenes,
    ncol = nCells
  )
  storage.mode(counts) <- "integer"
  return(counts)
}

# Random second-best module probabilities: one row per gene
.splitTestYProb <- function(nGenes, L) {
  return(matrix(stats::runif(nGenes * L), nrow = nGenes, ncol = L))
}

.runCGSplitY <- function(counts, y, L, yProb, ...) {
  dc <- .cGDecomposeCounts(counts, y, L)
  return(.cGSplitY(counts,
    y = y,
    nTSByC = dc$nTSByC,
    nByTS = dc$nByTS,
    nByG = dc$nByG,
    nGByTS = dc$nGByTS,
    nM = dc$nM,
    nG = dc$nG,
    L = L,
    beta = 1,
    delta = 1,
    gamma = 1,
    yProb = yProb,
    ...
  ))
}

.runCCGSplitY <- function(counts, dc, s, z, y, K, L, yProb, ...) {
  return(.cCGSplitY(counts,
    y = y,
    mCPByS = dc$mCPByS,
    nGByCP = dc$nGByCP,
    nTSByC = dc$nTSByC,
    nTSByCP = dc$nTSByCP,
    nByG = dc$nByG,
    nByTS = dc$nByTS,
    nGByTS = dc$nGByTS,
    nCP = dc$nCP,
    s = s,
    z = z,
    K = K,
    L = L,
    nS = dc$nS,
    nG = dc$nG,
    alpha = 1,
    beta = 1,
    delta = 1,
    gamma = 1,
    yProb = yProb,
    ...
  ))
}

# GitHub issue #489: .cGSplitY kept a stale nTSByC and was only right because
# the C code changed it in place
test_that(".cGSplitY scores every candidate split on up-to-date counts", {
  L <- 4
  y <- rep(seq_len(L), each = 5)
  counts <- .splitTestCounts(20, 30)
  decomposeNames <- c("nTSByC", "nByTS", "nGByTS")
  matrices <- list(
    integer = counts,
    numeric = counts + 0,
    sparse = methods::as(counts + 0, "CsparseMatrix")
  )
  realReDecompose <- .cGReDecomposeCounts

  for (type in names(matrices)) {
    x <- matrices[[type]]
    upToDate <- logical()
    testthat::local_mocked_bindings(
      .cGReDecomposeCounts = function(counts, y, ...) {
        p <- realReDecompose(counts, y, ...)
        fresh <- .cGDecomposeCounts(counts, y, L)[decomposeNames]
        upToDate <<- c(upToDate, isTRUE(all.equal(p[decomposeNames], fresh)))
        return(p)
      },
      .package = "celda"
    )
    set.seed(2)
    res <- .runCGSplitY(x, y, L, .splitTestYProb(20, L))

    # 4 shuffles, 4 x 3 candidate splits, and the selected labels
    expect_length(upToDate, 17)
    expect_true(all(upToDate), info = type)
    expect_equal(res[decomposeNames],
      .cGDecomposeCounts(x, res$y, L)[decomposeNames],
      info = type
    )
  }
})
