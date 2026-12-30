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

# GitHub issue #490: the early returns dropped count matrices
test_that(".cCSplitZ returns all counts when no cluster can be split", {
  counts <- .splitTestCounts(20, 6)
  z <- rep(seq_len(3), each = 2)
  s <- rep(1L, 6)
  dc <- .cCDecomposeCounts(counts, s, z, 3)
  res <- .cCSplitZ(counts,
    mCPByS = dc$mCPByS,
    nGByCP = dc$nGByCP,
    nCP = dc$nCP,
    s = s,
    z = z,
    K = 3,
    nS = dc$nS,
    nG = dc$nG,
    alpha = 1,
    beta = 1,
    zProb = NULL
  )
  expect_match(res$message, "Cluster sizes too small")
  expect_identical(res$z, z)
  for (i in c("mCPByS", "nGByCP", "nCP")) {
    expect_identical(res[[i]], dc[[i]], info = i)
  }
})

test_that(".cCGSplitY returns all counts when no module can be split", {
  counts <- .splitTestCounts(6, 20)
  z <- rep(seq_len(4), each = 5)
  y <- rep(seq_len(3), each = 2)
  s <- rep(1L, 20)
  dc <- .cCGDecomposeCounts(counts, s, z, y, 4, 3)
  res <- .runCCGSplitY(counts, dc, s, z, y, K = 4, L = 3, yProb = NULL)
  expect_match(res$message, "Cluster sizes too small")
  expect_identical(res$y, y)
  for (i in c("mCPByS", "nTSByCP", "nByTS", "nGByTS", "nCP")) {
    expect_identical(res[[i]], dc[[i]], info = i)
  }
})

test_that("celda_C runs when every cluster is too small to split", {
  counts <- .splitTestCounts(20, 6)
  expect_error(
    model <- .celda_C(counts,
      K = 3,
      zInitialize = "predefined",
      zInit = rep(seq_len(3), each = 2),
      splitOnIter = 1,
      maxIter = 3,
      verbose = FALSE
    ),
    NA
  )
})

# GitHub issue #491: when only small modules are shuffled, every one of them
# pairs with the splittable module, which needed one more column than allocated
# 20 one-gene modules and a five-gene module that is costly to reassign
.smallModuleCounts <- function() {
  counts <- .splitTestCounts(25, 30)
  counts[21:25, 1:15] <- counts[21:25, 1:15] + 200L
  return(counts)
}
smallModuleY <- c(seq_len(20), rep(21L, 5))

test_that(".cGSplitY has room for every candidate split", {
  counts <- .smallModuleCounts()
  yProb <- .splitTestYProb(25, 21)
  expect_error(
    .runCGSplitY(counts, smallModuleY, 21, yProb, maxClustersToTry = 10),
    NA
  )
})

test_that(".cCGSplitY has room for every candidate split", {
  counts <- .smallModuleCounts()
  yProb <- .splitTestYProb(25, 21)
  # Keep the cells with high counts together, so the pattern isn't averaged out
  z <- rep(seq_len(3), each = 10)
  s <- rep(1L, 30)
  dc <- .cCGDecomposeCounts(counts, s, z, smallModuleY, 3, 21)
  expect_error(
    .runCCGSplitY(counts, dc, s, z, smallModuleY,
      K = 3,
      L = 21,
      yProb = yProb,
      maxClustersToTry = 10
    ),
    NA
  )
})
