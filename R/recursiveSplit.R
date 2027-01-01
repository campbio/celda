.singleSplitZ <- function(counts,
                          z,
                          s,
                          K,
                          minCell = 3,
                          alpha = 1,
                          beta = 1) {
  # Relabel to 1, ..., K - 1 so that label K, given to the new population,
  # isn't already used when z has a gap (an empty population)
  z <- as.integer(factor(z))
  zTa <- tabulate(z, K)
  zToSplit <- which(zTa > minCell)
  bestZ <- z
  bestLl <- -Inf
  for (i in zToSplit) {
    clustLabel <- .celda_C(
      counts[, z == i, drop = FALSE],
      K = 2,
      zInitialize = "random",
      splitOnIter = -1,
      splitOnLast = FALSE,
      verbose = FALSE
    )

    if (length(unique(celdaClusters(clustLabel)$z)) == 2) {
      ix <- z == i
      newZ <- z
      newZ[ix] <- ifelse(celdaClusters(clustLabel)$z == 2, i, K)
      ll <- .logLikelihoodcelda_C(counts, s, newZ, K, alpha, beta)

      if (ll > bestLl) {
        bestZ <- newZ
        bestLl <- ll
      }
    }
  }
  return(list(ll = bestLl, z = bestZ))
}


# .singleSplitZ and .singleSplitY return the labels unchanged, with one
# population or module fewer than requested, when nothing could be split:
# none had more than minCell cells or minFeature features, or no 2-way
# split was found. Then log why and return TRUE, so the caller stops
# adding models instead of starting one from labels it can't use.
.noSplitFound <- function(labels, n, type, logfile, verbose) {
  if (length(unique(labels)) == n) {
    return(FALSE)
  }
  if (type == "K") {
    what <- "No cell population could be split further;"
  } else {
    what <- "No module could be split further;"
  }
  .logMessages(date(),
    "..", what, "stopping at", type, "=", n - 1,
    logfile = logfile,
    append = TRUE,
    verbose = verbose
  )
  TRUE
}


# Add a model from a split loop to the results. The initial model can have
# empty populations or modules, so the next model's K (or L) can be at or
# below it; then replace it, so that each K or L is listed once.
.addModel <- function(resList, model, type) {
  last <- length(resList)
  if (params(model)[[type]] <= params(resList[[last]])[[type]]) {
    resList[[last]] <- model
  } else {
    resList <- c(resList, list(model))
  }
  resList
}


# With tempL or tempK, the first model is fitted on collapsed counts. Give it
# the names, count checksum, and log-likelihood of the full counts, as the
# models from the split loop have.
.firstModelOnCounts <- function(model, ll, countChecksum, names) {
  p <- params(model)
  p$countChecksum <- countChecksum
  methods::initialize(model,
    params = p,
    completeLogLik = ll,
    finalLogLik = ll,
    names = names
  )
}


# A model from a module split loop can lose a module during sampling. Return
# a model of the same class with the proposed split y instead, which has all
# L modules, and its log-likelihood on counts, so the next split starts from
# L modules. The cell loops fall back to the proposed z the same way.
.modelFromSplitY <- function(model, counts, y, reorder) {
  p <- params(model)
  y <- as.integer(y)
  if (methods::is(model, "celda_CG")) {
    z <- celdaClusters(model)$z
    ll <- .logLikelihoodcelda_CG(counts, as.integer(sampleLabel(model)),
      as.integer(z), y, p$K, p$L, p$alpha, p$beta, p$delta, p$gamma
    )
    res <- methods::new("celda_CG",
      clusters = list(z = z, y = y),
      params = p,
      completeLogLik = ll,
      finalLogLik = ll,
      sampleLabel = sampleLabel(model),
      names = matrixNames(model)
    )
    if (isTRUE(reorder)) {
      res <- .reorderCeldaCG(counts = counts, res = res)
    }
  } else {
    ll <- .logLikelihoodcelda_G(counts, y, p$L, p$beta, p$delta, p$gamma)
    res <- methods::new("celda_G",
      clusters = list(y = y),
      params = p,
      completeLogLik = ll,
      finalLogLik = ll,
      names = matrixNames(model)
    )
    if (isTRUE(reorder)) {
      res <- .reorderCeldaG(counts = counts, res = res)
    }
  }
  res
}


.singleSplitY <- function(counts,
                          y,
                          L,
                          minFeature = 3,
                          beta = 1,
                          delta = 1,
                          gamma = 1) {
  # Relabel to 1, ..., L - 1 so that label L, given to the new module,
  # isn't already used when y has a gap (an empty module)
  y <- as.integer(factor(y))
  yTa <- tabulate(y, L)
  yToSplit <- which(yTa > minFeature)

  bestY <- y
  bestLl <- -Inf
  # previousY <- y
  for (i in yToSplit) {
    clustLabel <- .celda_G(counts[y == i, , drop = FALSE],
      L = 2,
      beta = beta,
      delta = delta,
      gamma = gamma,
      yInitialize = "random",
      splitOnIter = -1,
      splitOnLast = FALSE,
      nchains = 1,
      verbose = FALSE
    )

    if (length(unique(celdaClusters(clustLabel)$y)) == 2) {
      ix <- y == i
      newY <- y
      newY[ix] <- ifelse(celdaClusters(clustLabel)$y == 2, i, L)
      ll <- .logLikelihoodcelda_G(counts, newY, L, beta, delta, gamma)

      if (ll > bestLl) {
        bestY <- newY
        bestLl <- ll
      }
    }
  }
  return(list(ll = bestLl, y = bestY))
}


#' @title Recursive cell splitting
#' @description Uses the \link{celda_C} model to cluster cells into
#'  population for range of possible K's. The cell population labels of the
#'  previous "K-1" model are used as the initial values in the current model
#'  with K cell populations. The best split of an existing cell population is
#'  found to create the K-th cluster. This procedure is much faster than
#'  randomly initializing each model with a different K. If module labels for
#'  each feature are given in 'yInit', the \link{celda_CG} model will be used to
#'  split cell populations based on those modules instead of individual
#'  features. Module labels will also be updated during sampling and thus
#'  may end up slightly different than \code{yInit}.
#' @param x A numeric \link{matrix} of counts or a
#'  \link[SingleCellExperiment:SingleCellExperiment-class]{SingleCellExperiment}
#'  with the matrix located in the assay slot under \code{useAssay}.
#'  Rows represent features and columns represent cells.
#'  Counts must be whole numbers of at least 0, with no NA values.
#' @param useAssay A string specifying the name of the
#'  \link[SummarizedExperiment]{assay}
#'  slot to use. Default "counts".
#' @param altExpName The name for the \link[SingleCellExperiment]{altExp} slot
#'  to use. Default "featureSubset".
#' @param sampleLabel Vector or factor. Denotes the sample label for each cell
#'  (column) in the count matrix. Can't contain NA. Unused factor
#'  levels are ignored.
#' @param initialK Integer. Initial number of cell populations to try. Can't be
#'  larger than the number of cells. Default \code{5}, or the number of cells if
#'  that is smaller.
#' @param maxK Integer. Maximum number of cell populations to try.
#'  Splitting stops earlier if no cell population can be split (see
#'  \code{minCell}). Default \code{25}.
#' @param tempL Integer. Number of temporary modules to identify and use in cell
#'  splitting. Only used if \code{yInit = NULL}. Collapsing features to a
#'  relatively smaller number of modules will increase the speed of clustering
#'  and tend to produce better cell populations. This number should be larger
#'  than the number of true modules expected in the dataset. Default
#'  \code{NULL.}
#' @param yInit Integer vector or factor. Module labels, one for each feature,
#'  using every number from 1 to the number of modules. Cells will be
#'  clustered using the \link{celda_CG} model based on the modules specified in
#'  \code{yInit} rather than the counts of individual features. While the
#'  features will be initialized to the module labels in \code{yInit}, the
#'  labels will be allowed to move within each new model with a different K.
#' @param alpha Numeric. Concentration parameter for Theta. Adds a pseudocount
#'  to each cell population in each sample. Default \code{1}.
#' @param beta Numeric. Concentration parameter for Phi. Adds a pseudocount to
#'  each feature in each cell (if \code{yInit} is NULL) or to each module in
#'  each cell population (if \code{yInit} is set). Default \code{1}.
#' @param delta Numeric. Concentration parameter for Psi. Adds a pseudocount
#'  to each feature in each module. Only used if \code{yInit} is set. Default 1.
#' @param gamma Numeric. Concentration parameter for Eta. Adds a pseudocount
#'  to the number of features in each module. Only used if \code{yInit} is set.
#'  Default 1.
#' @param minCell Integer. Only attempt to split cell populations with more
#'  than this many cells. Must be a positive integer. Default 3.
#' @param reorder Logical. Whether to reorder cell populations using
#'  hierarchical clustering after each model has been created. If FALSE, cell
#'  populations numbers will correspond to the split which created the cell
#'  populations (i.e. 'K15' was created at split 15, 'K16' was created at split
#'  16, etc.). Default TRUE.
#' @param seed Integer. Passed to \link[withr]{with_seed}. For reproducibility,
#'  a default value of 12345 is used. If NULL, no calls to
#'  \link[withr]{with_seed} are made.
#' @param perplexity Logical. Whether to calculate perplexity for each model.
#'  If FALSE, then perplexity can be calculated later with
#'  \link{resamplePerplexity}. Default TRUE.
#' @param doResampling Boolean. If \code{TRUE}, then each cell in the counts
#' matrix will be resampled according to a multinomial distribution to introduce
#' noise before calculating perplexity. Default \code{FALSE}.
#' @param numResample Integer. The number of times to resample the counts matrix
#' for evaluating perplexity if \code{doResampling} is set to \code{TRUE}.
#' Default \code{5}.
#' @param verbose Logical. Whether to print log messages. Default TRUE.
#' @param logfile Character. Messages will be redirected to a file named
#'  "logfile". If NULL, messages will be printed to stdout.  Default NULL.
#' @return A \link[SingleCellExperiment:SingleCellExperiment-class]{SingleCellExperiment} object. Function
#'  parameter settings and celda model results are stored in the
#'  \link[S4Vectors]{metadata} \code{"celda_grid_search"} slot. The models in
#'  the list will be of class \code{celda_C} if \code{yInit = NULL} or
#'  \code{celda_CG} if \code{zInit} is set. If \code{tempL} is set and
#'  \code{yInit} is NULL, the temporary feature modules are also saved as
#'  \code{tempY} (one module label per feature) in
#'  \code{metadata(altExp(x, altExpName))}.
#' @seealso \link{recursiveSplitModule} for recursive splitting of feature
#'  modules.
#' @export
setGeneric("recursiveSplitCell",
    function(x,
        useAssay = "counts",
        altExpName = "featureSubset",
        sampleLabel = NULL,
        initialK = 5,
        maxK = 25,
        tempL = NULL,
        yInit = NULL,
        alpha = 1,
        beta = 1,
        delta = 1,
        gamma = 1,
        minCell = 3,
        reorder = TRUE,
        seed = 12345,
        perplexity = TRUE,
        doResampling = FALSE,
        numResample = 5,
        logfile = NULL,
        verbose = TRUE) {
    standardGeneric("recursiveSplitCell")})


#' @rdname recursiveSplitCell
#' @examples
#' data(sceCeldaCG)
#' ## Create models that range from K = 3 to K = 7 by recursively splitting
#' ## cell populations into two to produce \link{celda_C} cell clustering models
#' sce <- recursiveSplitCell(sceCeldaCG, initialK = 3, maxK = 7)
#'
#' ## Alternatively, first identify features modules using
#' ## \link{recursiveSplitModule}
#' moduleSplit <- recursiveSplitModule(sceCeldaCG, initialL = 3, maxL = 15)
#' plotGridSearchPerplexity(moduleSplit)
#' moduleSplitSelect <- subsetCeldaList(moduleSplit, list(L = 10))
#'
#' ## Then use module labels for initialization in \link{recursiveSplitCell} to
#' ## produce \link{celda_CG} bi-clustering models
#' cellSplit <- recursiveSplitCell(sceCeldaCG,
#'   initialK = 3, maxK = 7, yInit = celdaModules(moduleSplitSelect))
#' plotGridSearchPerplexity(cellSplit)
#' sce <- subsetCeldaList(cellSplit, list(K = 5, L = 10))
#' @export
setMethod("recursiveSplitCell",
    signature(x = "SingleCellExperiment"),
    function(x,
        useAssay = "counts",
        altExpName = "featureSubset",
        sampleLabel = NULL,
        initialK = 5,
        maxK = 25,
        tempL = NULL,
        yInit = NULL,
        alpha = 1,
        beta = 1,
        delta = 1,
        gamma = 1,
        minCell = 3,
        reorder = TRUE,
        seed = 12345,
        perplexity = TRUE,
        doResampling = FALSE,
        numResample = 5,
        logfile = NULL,
        verbose = TRUE) {

        xClass <- "SingleCellExperiment"

        if (!altExpName %in% SingleCellExperiment::altExpNames(x)) {
            stop("'", altExpName, "' is not in altExpNames(x). Run ",
                 "selectFeatures(x) first.")
        }

        altExp <- SingleCellExperiment::altExp(x, altExpName)

        if (!useAssay %in% SummarizedExperiment::assayNames(altExp)) {
            stop(useAssay, " not in assayNames(altExp(x, altExpName))")
        }

        counts <- SummarizedExperiment::assay(altExp, i = useAssay)

        if (!is.null(yInit)) {
            model <- "celda_CG"
        } else {
            model <- "celda_C"
        }

        # Only the default is lowered for very small data
        if (missing(initialK)) {
          initialK <- min(initialK, ncol(counts))
        }

        celdaList <- .recursiveSplitCellWithSeed(counts = counts,
            sampleLabel = sampleLabel,
            initialK = initialK,
            maxK = maxK,
            tempL = tempL,
            yInit = yInit,
            alpha = alpha,
            beta = beta,
            delta = delta,
            gamma = gamma,
            minCell = minCell,
            reorder = reorder,
            seed = seed,
            perplexity = perplexity,
            doResampling = doResampling,
            numResample = numResample,
            logfile = logfile,
            verbose = verbose)

        altExp <- .createSCERecursiveSplitCell(celdaList = celdaList$celdaRes,
            sce = altExp,
            xClass = xClass,
            useAssay = useAssay,
            model = model,
            sampleLabel = sampleLabel,
            initialK = initialK,
            maxK = maxK,
            tempL = tempL,
            yInit = yInit,
            alpha = alpha,
            beta = beta,
            delta = delta,
            gamma = gamma,
            minCell = minCell,
            reorder = reorder,
            seed = seed,
            perplexity = perplexity,
            logfile = logfile,
            verbose = verbose)

        # Assigning NULL removes a tempY left by an earlier run
        S4Vectors::metadata(altExp)[["tempY"]] <- celdaList$tempY
        SingleCellExperiment::altExp(x, altExpName) <- altExp
        return(x)
    }
)


#' @rdname recursiveSplitCell
#' @examples
#' data(celdaCGSim, celdaCSim)
#' ## Create models that range from K = 3 to K = 7 by recursively splitting
#' ## cell populations into two to produce \link{celda_C} cell clustering models
#' sce <- recursiveSplitCell(celdaCSim$counts, initialK = 3, maxK = 7)
#'
#' ## Alternatively, first identify features modules using
#' ## \link{recursiveSplitModule}
#' moduleSplit <- recursiveSplitModule(celdaCGSim$counts,
#'   initialL = 3, maxL = 15)
#' plotGridSearchPerplexity(moduleSplit)
#' moduleSplitSelect <- subsetCeldaList(moduleSplit, list(L = 10))
#'
#' ## Then use module labels for initialization in \link{recursiveSplitCell} to
#' ## produce \link{celda_CG} bi-clustering models
#' cellSplit <- recursiveSplitCell(celdaCGSim$counts,
#'   initialK = 3, maxK = 7, yInit = celdaModules(moduleSplitSelect))
#' plotGridSearchPerplexity(cellSplit)
#' sce <- subsetCeldaList(cellSplit, list(K = 5, L = 10))
#' @export
setMethod("recursiveSplitCell",
    signature(x = "matrix"),
    function(x,
        useAssay = "counts",
        altExpName = "featureSubset",
        sampleLabel = NULL,
        initialK = 5,
        maxK = 25,
        tempL = NULL,
        yInit = NULL,
        alpha = 1,
        beta = 1,
        delta = 1,
        gamma = 1,
        minCell = 3,
        reorder = TRUE,
        seed = 12345,
        perplexity = TRUE,
        doResampling = FALSE,
        numResample = 5,
        logfile = NULL,
        verbose = TRUE) {

        ls <- list()
        ls[[useAssay]] <- x
        sce <- SingleCellExperiment::SingleCellExperiment(assays = ls)
        SingleCellExperiment::altExp(sce, altExpName) <- sce
        xClass <- "matrix"

        if (!is.null(yInit)) {
            model <- "celda_CG"
        } else {
            model <- "celda_C"
        }

        # Only the default is lowered for very small data
        if (missing(initialK)) {
          initialK <- min(initialK, ncol(x))
        }

        celdaList <- .recursiveSplitCellWithSeed(counts = x,
            sampleLabel = sampleLabel,
            initialK = initialK,
            maxK = maxK,
            tempL = tempL,
            yInit = yInit,
            alpha = alpha,
            beta = beta,
            delta = delta,
            gamma = gamma,
            minCell = minCell,
            reorder = reorder,
            seed = seed,
            perplexity = perplexity,
            doResampling = doResampling,
            numResample = numResample,
            logfile = logfile,
            verbose = verbose)

        altExp <- .createSCERecursiveSplitCell(celdaList = celdaList$celdaRes,
            sce = SingleCellExperiment::altExp(sce, altExpName),
            xClass = xClass,
            useAssay = useAssay,
            model = model,
            sampleLabel = sampleLabel,
            initialK = initialK,
            maxK = maxK,
            tempL = tempL,
            yInit = yInit,
            alpha = alpha,
            beta = beta,
            delta = delta,
            gamma = gamma,
            minCell = minCell,
            reorder = reorder,
            seed = seed,
            perplexity = perplexity,
            logfile = logfile,
            verbose = verbose)
        # Assigning NULL removes a tempY left by an earlier run
        S4Vectors::metadata(altExp)[["tempY"]] <- celdaList$tempY
        SingleCellExperiment::altExp(sce, altExpName) <- altExp
        return(sce)
    }
)


.recursiveSplitCellWithSeed <- function(counts,
    sampleLabel,
    initialK,
    maxK,
    tempL,
    yInit,
    alpha,
    beta,
    delta,
    gamma,
    minCell,
    reorder,
    seed,
    perplexity,
    doResampling,
    numResample,
    logfile,
    verbose) {

    if (is.null(seed)) {
        celdaList <- .recursiveSplitCell(counts = counts,
            sampleLabel = sampleLabel,
            initialK = initialK,
            maxK = maxK,
            tempL = tempL,
            yInit = yInit,
            alpha = alpha,
            beta = beta,
            delta = delta,
            gamma = gamma,
            minCell = minCell,
            reorder = reorder,
            perplexity = perplexity,
            doResampling = doResampling,
            numResample = numResample,
            logfile = logfile,
            verbose = verbose)
    } else {
        with_seed(
            seed,
            celdaList <- .recursiveSplitCell(counts = counts,
                sampleLabel = sampleLabel,
                initialK = initialK,
                maxK = maxK,
                tempL = tempL,
                yInit = yInit,
                alpha = alpha,
                beta = beta,
                delta = delta,
                gamma = gamma,
                minCell = minCell,
                reorder = reorder,
                perplexity = perplexity,
                doResampling = doResampling,
                numResample = numResample,
                logfile = logfile,
                verbose = verbose)
        )
    }

    return(celdaList)
}


.recursiveSplitCell <- function(counts,
                               sampleLabel,
                               initialK,
                               maxK,
                               tempL,
                               yInit,
                               alpha,
                               beta,
                               delta,
                               gamma,
                               minCell,
                               reorder,
                               perplexity,
                               doResampling,
                               numResample,
                               logfile,
                               verbose) {
  # A 2-way split needs at least 2 cells, so minCell must be at least 1
  if (!.isPositiveInteger(minCell)) {
    stop("'minCell' must be a positive integer.")
  }
  .checkClusterNumber(initialK, "initialK", ncol(counts), "cells")
  .checkPositiveInteger(maxK, "maxK", allowInf = TRUE)
  if (!is.null(tempL)) {
    .checkPositiveInteger(tempL, "tempL")
  }

  .logMessages(paste(rep("=", 50), collapse = ""),
    logfile = logfile,
    append = FALSE,
    verbose = verbose
  )
  .logMessages("Starting recursive cell population splitting.",
    logfile = logfile,
    append = TRUE,
    verbose = verbose
  )
  .logMessages(paste(rep("=", 50), collapse = ""),
    logfile = logfile,
    append = TRUE,
    verbose = verbose
  )

  .validateCounts(counts)

  startTime <- Sys.time()
  counts <- .processCounts(counts)
  countChecksum <- .createCountChecksum(counts)

  sampleLabel <- .processSampleLabels(sampleLabel, numCells = ncol(counts))
  s <- as.integer(sampleLabel)
  names <- list(
    row = rownames(counts),
    column = colnames(counts),
    sample = levels(sampleLabel)
  )
  tempY <- NULL
  # Branch 1: y-Init is specified
  if (!is.null(yInit)) {
    # Create collapsed module matrix
    L <- length(unique(yInit))
    .logMessages(date(),
      ".. Collapsing to",
      L,
      "modules",
      append = TRUE,
      verbose = verbose,
      logfile = logfile
    )
    overallY <- .initializeCluster(L, nrow(counts),
      initial = yInit,
      initialName = "yInit"
    )
    countsY <- .rowSumByGroup(counts, overallY, L)

    # Create initial model with initialK and predifined y labels
    .logMessages(date(),
      ".. Initializing with",
      initialK,
      "populations",
      append = TRUE,
      verbose = verbose,
      logfile = logfile)
    modelInitial <- .celda_CG(counts,
      sampleLabel = sampleLabel,
      K = as.integer(initialK),
      L = as.integer(L),
      zInitialize = "split",
      yInitialize = "predefined",
      nchains = 1,
      yInit = overallY,
      alpha = alpha,
      beta = beta,
      gamma = gamma,
      delta = delta,
      verbose = FALSE,
      reorder = reorder)
    currentK <- length(unique(celdaClusters(modelInitial)$z)) + 1
    overallZ <- as.integer(celdaClusters(modelInitial)$z)
    resList <- list(modelInitial)
    while (currentK <= maxK) {
      # previousY <- overallY
      tempSplit <- .singleSplitZ(countsY,
        overallZ,
        s,
        currentK,
        minCell = minCell,
        alpha = alpha,
        beta = beta
      )
      if (.noSplitFound(tempSplit$z, currentK, "K", logfile, verbose)) {
        break
      }
      tempModel <- .celda_CG(counts,
        sampleLabel = sampleLabel,
        K = as.integer(currentK),
        L = as.integer(L),
        yInit = overallY,
        zInit = tempSplit$z,
        nchains = 1,
        zInitialize = "predefined",
        yInitialize = "predefined",
        splitOnLast = FALSE,
        stopIter = 5,
        alpha = alpha,
        beta = beta,
        gamma = gamma,
        delta = delta,
        verbose = FALSE,
        reorder = reorder
      )

      # Calculate new decomposed counts matrix with new module labels
      # overallY = clusters(tempModel)$y
      # p = .cGReDecomposeCounts(counts, overallY, previousY, countsY,
      # nByG, L = as.integer(L))
      # countsY = p$nTSByC

      # If the number of clusters is still "currentK", then keep the
      # reordering, otherwise keep the previous configuration
      if (length(unique(celdaClusters(tempModel)$z)) == currentK) {
        overallZ <- as.integer(celdaClusters(tempModel)$z)
      } else {
        overallZ <- tempSplit$z
        ll <- .logLikelihoodcelda_CG(
          counts,
          s,
          overallZ,
          as.integer(celdaClusters(tempModel)$y),
          currentK,
          L,
          alpha,
          beta,
          delta,
          gamma
        )
        tempModel <- methods::new("celda_CG",
          clusters = list(z = overallZ, y = as.integer(celdaClusters(tempModel)$y)),
          params = list(
            K = as.integer(currentK),
            L = as.integer(L),
            alpha = alpha,
            beta = beta,
            delta = delta,
            gamma = gamma,
            countChecksum = countChecksum
          ),
          finalLogLik = ll,
          sampleLabel = sampleLabel,
          names = names
        )
      }

      resList <- .addModel(resList, tempModel, "K")
      .logMessages(date(),
        ".. Current cell population",
        currentK,
        "| logLik:",
        bestLogLikelihood(tempModel),
        append = TRUE,
        verbose = verbose,
        logfile = logfile
      )
      currentK <- length(unique(overallZ)) + 1
    }

    runK <- vapply(resList, function(mod) {
      params(mod)$K
    }, integer(1))
    runL <- vapply(resList, function(mod) {
      params(mod)$L
    }, integer(1))
    runParams <- data.frame(
      index = seq.int(1, length(resList)),
      L = as.integer(runL),
      K = as.integer(runK),
      stringsAsFactors = FALSE
    )
  } else if (!is.null(tempL)) { # Branch 2: tempL is specified
    L <- tempL
    .logMessages(date(),
      ".. Collapsing to",
      L,
      "temporary modules",
      append = TRUE,
      verbose = verbose,
      logfile = logfile
    )
    tempY <- .initializeSplitY(counts,
      L = as.integer(L),
      tempK = max(100, maxK),
      minFeature = 3
    )
    tempY <- as.integer(as.factor(tempY))
    L <- length(unique(tempY)) # Recalculate in case some modules are empty
    countsY <- .rowSumByGroup(counts, tempY, L)

    # Create initial model with initialK
    .logMessages(date(),
      ".. Initializing with",
      initialK,
      "populations",
      append = TRUE,
      verbose = verbose,
      logfile = logfile
    )
    modelInitial <- .celda_C(countsY,
      sampleLabel = sampleLabel,
      K = as.integer(initialK),
      zInitialize = "split",
      nchains = 1,
      alpha = alpha,
      beta = beta,
      verbose = FALSE,
      reorder = reorder
    )
    currentK <- length(unique(celdaClusters(modelInitial)$z)) + 1
    overallZ <- as.integer(celdaClusters(modelInitial)$z)
    ll <- .logLikelihoodcelda_C(
      counts, s, overallZ, params(modelInitial)$K,
      alpha, beta
    )
    modelInitial <- .firstModelOnCounts(
      modelInitial, ll, countChecksum, names
    )

    resList <- list(modelInitial)
    while (currentK <= maxK) {
      # Find next best split, then do a new celda_C run with that split
      tempSplit <- .singleSplitZ(countsY,
        overallZ,
        s,
        currentK,
        minCell = minCell,
        alpha = alpha,
        beta = beta
      )
      if (.noSplitFound(tempSplit$z, currentK, "K", logfile, verbose)) {
        break
      }
      tempModel <- .celda_C(countsY,
        sampleLabel = sampleLabel,
        K = as.integer(currentK),
        nchains = 1,
        zInitialize = "predefined",
        alpha = alpha,
        beta = beta,
        stopIter = 5,
        splitOnLast = FALSE,
        verbose = FALSE,
        zInit = tempSplit$z,
        reorder = reorder
      )

      # Handle rare cases where a population has no cells after running
      # the model
      if (length(unique(celdaClusters(tempModel)$z)) == currentK) {
        overallZ <- as.integer(celdaClusters(tempModel)$z)
      } else {
        overallZ <- tempSplit$z
      }

      # Need to change below line to use decompose counts to save time
      ll <- .logLikelihoodcelda_C(
        counts, s, overallZ, currentK,
        alpha, beta
      )
      tempModel <- methods::new("celda_C",
        clusters = list(z = overallZ),
        params = list(
          K = as.integer(currentK),
          alpha = alpha,
          beta = beta,
          countChecksum = countChecksum
        ),
        finalLogLik = ll,
        sampleLabel = sampleLabel,
        names = names
      )

      resList <- .addModel(resList, tempModel, "K")
      .logMessages(date(),
        ".. Current cell population",
        currentK,
        "| logLik:",
        bestLogLikelihood(tempModel),
        append = TRUE,
        verbose = verbose,
        logfile = logfile
      )
      currentK <- length(unique(overallZ)) + 1
    }

    runK <- vapply(resList, function(mod) {
      params(mod)$K
    }, integer(1))
    runParams <- data.frame(
      index = seq.int(1, length(resList)),
      K = as.integer(runK),
      stringsAsFactors = FALSE
    )
  } else {
    # Create initial model with initialK
    .logMessages(date(),
      ".. Initializing with",
      initialK,
      "populations",
      append = TRUE,
      verbose = verbose,
      logfile = logfile
    )
    modelInitial <- .celda_C(counts,
      sampleLabel = sampleLabel,
      K = as.integer(initialK),
      zInitialize = "split",
      nchains = 1,
      alpha = alpha,
      beta = beta,
      verbose = FALSE,
      reorder = reorder
    )
    currentK <- length(unique(celdaClusters(modelInitial)$z)) + 1
    overallZ <- as.integer(celdaClusters(modelInitial)$z)
    resList <- list(modelInitial)
    while (currentK <= maxK) {
      tempSplit <- .singleSplitZ(counts,
        overallZ,
        s,
        currentK,
        minCell = minCell,
        alpha = alpha,
        beta = beta
      )
      if (.noSplitFound(tempSplit$z, currentK, "K", logfile, verbose)) {
        break
      }
      tempModel <- .celda_C(counts,
        sampleLabel = sampleLabel,
        K = as.integer(currentK),
        nchains = 1,
        zInitialize = "predefined",
        alpha = alpha,
        beta = beta,
        stopIter = 5,
        splitOnLast = FALSE,
        verbose = FALSE,
        zInit = tempSplit$z,
        reorder = reorder
      )

      if (length(unique(celdaClusters(tempModel)$z)) == currentK) {
        overallZ <- as.integer(celdaClusters(tempModel)$z)
      } else {
        overallZ <- tempSplit$z
        ll <-
          .logLikelihoodcelda_C(
            counts, s, overallZ,
            currentK, alpha, beta
          )
        tempModel <- methods::new("celda_C",
          clusters = list(z = overallZ),
          params = list(
            K = as.integer(currentK),
            alpha = alpha,
            beta = beta,
            countChecksum = countChecksum
          ),
          finalLogLik = ll,
          sampleLabel = sampleLabel,
          names = names
        )
      }

      resList <- .addModel(resList, tempModel, "K")
      .logMessages(date(),
        ".. Current cell population",
        currentK,
        "| logLik:",
        bestLogLikelihood(tempModel),
        append = TRUE,
        verbose = verbose,
        logfile = logfile
      )
      currentK <- length(unique(overallZ)) + 1
    }

    runK <- vapply(resList, function(mod) {
      params(mod)$K
    }, integer(1))
    runParams <- data.frame(
      index = seq.int(1, length(resList)),
      K = as.integer(runK),
      stringsAsFactors = FALSE
    )
  }

  # Summarize paramters of different models
  logliks <- vapply(resList, function(mod) {
    bestLogLikelihood(mod)
  }, double(1))
  runParams <- data.frame(runParams,
    log_likelihood = logliks,
    stringsAsFactors = FALSE
  )

  celdaRes <- methods::new("celdaList",
    runParams = runParams,
    resList = resList,
    countChecksum = countChecksum
  )

  if (isTRUE(perplexity)) {
    .logMessages(date(),
      ".. Calculating perplexity",
      append = TRUE,
      verbose = verbose,
      logfile = logfile
    )
    celdaRes <- resamplePerplexity(counts, celdaRes,
                                   doResampling = doResampling,
                                   numResample = numResample)
  }
  endTime <- Sys.time()
  .logMessages(
    paste(rep("=", 50), collapse = ""),
    logfile = logfile,
    append = TRUE,
    verbose = verbose
  )
  .logMessages(
    "Completed recursive cell population splitting. Total time:",
    format(difftime(endTime, startTime)),
    logfile = logfile,
    append = TRUE,
    verbose = verbose
  )
  .logMessages(
    paste(rep("=", 50), collapse = ""),
    logfile = logfile,
    append = TRUE,
    verbose = verbose
  )

  return(list(
    celdaRes = celdaRes,
    tempY = tempY # temporary modules; NULL unless tempL was used
  ))
}


#' @title Recursive module splitting
#' @description Uses the \link{celda_G} model to cluster features into modules
#'  for a range of possible L's. The module labels of the previous "L-1" model
#'  are used as the initial values in the current model with L modules. The best
#'  split of an existing module is found to create the L-th module. This
#'  procedure is much faster than randomly initializing each model with a
#'  different L.
#' @param x A numeric \link{matrix} of counts or a
#'  \link[SingleCellExperiment:SingleCellExperiment-class]{SingleCellExperiment}
#'  with the matrix located in the assay slot under \code{useAssay}.
#'  Rows represent features and columns represent cells.
#'  Counts must be whole numbers of at least 0, with no NA values.
#' @param useAssay A string specifying which \link[SummarizedExperiment]{assay}
#'  slot to use if \code{x} is a
#'  \link[SingleCellExperiment]{SingleCellExperiment} object. Default "counts".
#' @param altExpName The name for the \link[SingleCellExperiment]{altExp} slot
#'  to use. Default "featureSubset".
#' @param initialL Integer. Initial number of modules. Can't be larger than the
#'  number of features. Default 10, or the number of features if that is
#'  smaller.
#' @param maxL Integer. Maximum number of modules. Splitting stops earlier if
#'  no module can be split (see \code{minFeature}). Default 100.
#' @param tempK Integer. Number of temporary cell populations to identify and
#'  use in module splitting. Only used if \code{zInit = NULL} Collapsing cells
#'  to a relatively smaller number of cell popluations will increase the
#'  speed of module clustering and tend to produce better modules. This number
#'  should be larger than the number of true cell populations expected in the
#'  dataset. Default \code{100}.
#' @param zInit Vector or factor. Collapse cells to cell populations based on
#'  labels in \code{zInit}, one per cell, and then perform module splitting.
#'  Labels can be integers, characters, or factor levels. If NULL, no
#'  collapsing will be performed unless \code{tempK} is specified.
#'  Default \code{NULL}.
#' @param useMetaCells Logical. If \code{TRUE}, the cell labels in
#'  \code{zInit} (for example meta-cells from \link{findMetaCells}) are kept
#'  fixed while the modules are split: each model is fit by \link{celda_CG}
#'  with \code{zInitialize = "fixed"}. If \code{FALSE}, \code{zInit} only
#'  initializes the cell clusters, which can still change
#'  (\code{zInitialize = "predefined"}). Requires \code{zInit} with no
#'  \code{NA} values. Models number the clusters 1 to K, and may renumber
#'  them when \code{reorder = TRUE}, so use the partition rather than the
#'  numbers to match them to \code{zInit}. Default \code{FALSE}.
#' @param sampleLabel Vector or factor. Denotes the sample label for each cell
#'  (column) in the count matrix. Can't contain NA. Unused factor
#'  levels are ignored.
#'  Default \code{NULL}.
#' @param alpha Numeric. Concentration parameter for Theta. Adds a pseudocount
#'  to each cell population in each sample. Only used if \code{zInit} is set.
#'  Default \code{1}.
#' @param beta Numeric. Concentration parameter for Phi. Adds a pseudocount
#'  to each feature module in each cell. Default 1.
#' @param delta Numeric. Concentration parameter for Psi. Adds a pseudocount
#'  to each feature in each module. Default 1.
#' @param gamma Numeric. Concentration parameter for Eta. Adds a pseudocount
#'  to the number of features in each module. Default 1.
#' @param minFeature Integer. Only attempt to split modules with more than
#'  this many features. Must be a positive integer. Default 3.
#' @param reorder Logical. Whether to reorder modules using hierarchical
#'  clustering after each model has been created. If FALSE, module numbers will
#'  correspond to the split which created the module (i.e. 'L15' was created at
#'  split 15, 'L16' was created at split 16, etc.). Default TRUE.
#' @param seed Integer. Passed to \link[withr]{with_seed}. For reproducibility,
#'  a default value of 12345 is used. If NULL, no calls to
#'  \link[withr]{with_seed} are made.
#' @param perplexity Logical. Whether to calculate perplexity for each model.
#'  If FALSE, then perplexity can be calculated later with
#'  \link{resamplePerplexity}. Default \code{TRUE}.
#' @param doResampling Boolean. If \code{TRUE}, then each cell in the counts
#' matrix will be resampled according to a multinomial distribution to introduce
#' noise before calculating perplexity. Default \code{FALSE}.
#' @param numResample Integer. The number of times to resample the counts matrix
#' for evaluating perplexity if \code{doResampling} is set to \code{TRUE}.
#' Default \code{5}.
#' @param verbose Logical. Whether to print log messages. Default TRUE.
#' @param logfile Character. Messages will be redirected to a file named
#'  "logfile". If NULL, messages will be printed to stdout.  Default NULL.
#' @return A \link[SingleCellExperiment:SingleCellExperiment-class]{SingleCellExperiment} object. Function
#'  parameter settings and celda model results are stored in the
#'  \link[S4Vectors]{metadata} \code{"celda_grid_search"} slot. The models in
#'  the list will be of class \link{celda_G} if \code{zInit = NULL} or
#'  \link{celda_CG} if \code{zInit} is set.
#' @seealso \code{recursiveSplitCell} for recursive splitting of cell
#'  populations.
#' @export
setGeneric("recursiveSplitModule",
    function(x,
        useAssay = "counts",
        altExpName = "featureSubset",
        initialL = 10,
        maxL = 100,
        tempK = 100,
        zInit = NULL,
        useMetaCells = FALSE,
        sampleLabel = NULL,
        alpha = 1,
        beta = 1,
        delta = 1,
        gamma = 1,
        minFeature = 3,
        reorder = TRUE,
        seed = 12345,
        perplexity = TRUE,
        doResampling = FALSE,
        numResample = 5,
        verbose = TRUE,
        logfile = NULL) {
    standardGeneric("recursiveSplitModule")})


#' @rdname recursiveSplitModule
#' @examples
#' data(sceCeldaCG)
#' ## Create models that range from L=3 to L=20 by recursively splitting modules
#' ## into two
#' moduleSplit <- recursiveSplitModule(sceCeldaCG, initialL = 3, maxL = 20)
#'
#' ## Example results with perplexity
#' plotGridSearchPerplexity(moduleSplit)
#'
#' ## Select model for downstream analysis
#' celdaMod <- subsetCeldaList(moduleSplit, list(L = 10))
#' @export
setMethod("recursiveSplitModule",
    signature(x = "SingleCellExperiment"),
    function(x,
        useAssay = "counts",
        altExpName = "featureSubset",
        initialL = 10,
        maxL = 100,
        tempK = 100,
        zInit = NULL,
        useMetaCells = FALSE,
        sampleLabel = NULL,
        alpha = 1,
        beta = 1,
        delta = 1,
        gamma = 1,
        minFeature = 3,
        reorder = TRUE,
        seed = 12345,
        perplexity = TRUE,
        doResampling = FALSE,
        numResample = 5,
        verbose = TRUE,
        logfile = NULL) {

        xClass <- "SingleCellExperiment"

        if (!altExpName %in% SingleCellExperiment::altExpNames(x)) {
            stop("'", altExpName, "' is not in altExpNames(x). Run ",
                 "selectFeatures(x) first.")
        }

        altExp <- SingleCellExperiment::altExp(x, altExpName)

        if (!useAssay %in% SummarizedExperiment::assayNames(altExp)) {
            stop(useAssay, " not in assayNames(altExp(x, altExpName))")
        }

        counts <- SummarizedExperiment::assay(altExp, i = useAssay)

        if (isTRUE(useMetaCells) && is.null(zInit)) {
            stop("'zInit' needs to be specified when useMetaCells is TRUE")
        }

        if (!is.null(zInit)) {
            model <- "celda_CG"
        } else {
            model <- "celda_G"
        }

        # Only the default is lowered for very small data
        if (missing(initialL)) {
          initialL <- min(initialL, nrow(counts))
        }

        celdaList <- .recursiveSplitModuleWithSeed(counts = counts,
            initialL = initialL,
            maxL = maxL,
            tempK = tempK,
            zInit = zInit,
            useMetaCells = useMetaCells,
            sampleLabel = sampleLabel,
            alpha = alpha,
            beta = beta,
            delta = delta,
            gamma = gamma,
            minFeature = minFeature,
            reorder = reorder,
            seed = seed,
            perplexity = perplexity,
            doResampling = doResampling,
            numResample = numResample,
            verbose = verbose,
            logfile = logfile)

        altExp <- .createSCERecursiveSplitModule(celdaList = celdaList,
            sce = altExp,
            xClass = xClass,
            useAssay = useAssay,
            model = model,
            initialL = initialL,
            maxL = maxL,
            tempK = tempK,
            zInit = zInit,
            useMetaCells = useMetaCells,
            sampleLabel = sampleLabel,
            alpha = alpha,
            beta = beta,
            delta = delta,
            gamma = gamma,
            minFeature = minFeature,
            reorder = reorder,
            seed = seed,
            perplexity = perplexity,
            verbose = verbose,
            logfile = logfile)
        SingleCellExperiment::altExp(x, altExpName) <- altExp
        return(x)
    }
)


#' @rdname recursiveSplitModule
#' @examples
#' data(celdaCGSim)
#' ## Create models that range from L=3 to L=20 by recursively splitting modules
#' ## into two
#' moduleSplit <- recursiveSplitModule(celdaCGSim$counts,
#'   initialL = 3, maxL = 20)
#'
#' ## Example results with perplexity
#' plotGridSearchPerplexity(moduleSplit)
#'
#' ## Select model for downstream analysis
#' celdaMod <- subsetCeldaList(moduleSplit, list(L = 10))
#' @export
setMethod("recursiveSplitModule",
    signature(x = "matrix"),
    function(x,
        useAssay = "counts",
        altExpName = "featureSubset",
        initialL = 10,
        maxL = 100,
        tempK = 100,
        zInit = NULL,
        useMetaCells = FALSE,
        sampleLabel = NULL,
        alpha = 1,
        beta = 1,
        delta = 1,
        gamma = 1,
        minFeature = 3,
        reorder = TRUE,
        seed = 12345,
        perplexity = TRUE,
        doResampling = FALSE,
        numResample = 5,
        verbose = TRUE,
        logfile = NULL) {

        ls <- list()
        ls[[useAssay]] <- x
        sce <- SingleCellExperiment::SingleCellExperiment(assays = ls)
        SingleCellExperiment::altExp(sce, altExpName) <- sce
        xClass <- "matrix"

        if (isTRUE(useMetaCells) && is.null(zInit)) {
            stop("'zInit' needs to be specified when useMetaCells is TRUE")
        }

        if (!is.null(zInit)) {
            model <- "celda_CG"
        } else {
            model <- "celda_G"
        }

        # Only the default is lowered for very small data
        if (missing(initialL)) {
          initialL <- min(initialL, nrow(x))
        }

        celdaList <- .recursiveSplitModuleWithSeed(counts = x,
            initialL = initialL,
            maxL = maxL,
            tempK = tempK,
            zInit = zInit,
            useMetaCells = useMetaCells,
            sampleLabel = sampleLabel,
            alpha = alpha,
            beta = beta,
            delta = delta,
            gamma = gamma,
            minFeature = minFeature,
            reorder = reorder,
            seed = seed,
            perplexity = perplexity,
            doResampling = doResampling,
            numResample = numResample,
            verbose = verbose,
            logfile = logfile)

        altExp <- .createSCERecursiveSplitModule(celdaList = celdaList,
            sce = SingleCellExperiment::altExp(sce, altExpName),
            xClass = xClass,
            useAssay = useAssay,
            model = model,
            initialL = initialL,
            maxL = maxL,
            tempK = tempK,
            zInit = zInit,
            useMetaCells = useMetaCells,
            sampleLabel = sampleLabel,
            alpha = alpha,
            beta = beta,
            delta = delta,
            gamma = gamma,
            minFeature = minFeature,
            reorder = reorder,
            seed = seed,
            perplexity = perplexity,
            verbose = verbose,
            logfile = logfile)
        SingleCellExperiment::altExp(sce, altExpName) <- altExp
        return(sce)
    }
)


.recursiveSplitModuleWithSeed <- function(counts,
    initialL,
    maxL,
    tempK,
    zInit,
    useMetaCells,
    sampleLabel,
    alpha,
    beta,
    delta,
    gamma,
    minFeature,
    reorder,
    seed,
    perplexity,
    doResampling,
    numResample,
    verbose,
    logfile) {

    if (is.null(seed)) {
        celdaList <- .recursiveSplitModule(
            counts = counts,
            initialL = initialL,
            maxL = maxL,
            tempK = tempK,
            zInit = zInit,
            useMetaCells = useMetaCells,
            sampleLabel = sampleLabel,
            alpha = alpha,
            beta = beta,
            delta = delta,
            gamma = gamma,
            minFeature = minFeature,
            reorder = reorder,
            perplexity = perplexity,
            verbose = verbose,
            logfile = logfile,
            doResampling = doResampling,
            numResample = numResample)
    } else {
        with_seed(seed,
            celdaList <- .recursiveSplitModule(
                counts = counts,
                initialL = initialL,
                maxL = maxL,
                tempK = tempK,
                zInit = zInit,
                useMetaCells = useMetaCells,
                sampleLabel = sampleLabel,
                alpha = alpha,
                beta = beta,
                delta = delta,
                gamma = gamma,
                minFeature = minFeature,
                reorder = reorder,
                perplexity = perplexity,
                verbose = verbose,
                logfile = logfile,
                doResampling = doResampling,
                numResample = numResample)
        )
    }

    return(celdaList)
}


.recursiveSplitModule <- function(counts,
                                 initialL = 10,
                                 maxL = 100,
                                 tempK = 100,
                                 zInit = NULL,
                                 useMetaCells = FALSE,
                                 sampleLabel = NULL,
                                 alpha = 1,
                                 beta = 1,
                                 delta = 1,
                                 gamma = 1,
                                 minFeature = 3,
                                 reorder = TRUE,
                                 perplexity = TRUE,
                                 verbose = TRUE,
                                 logfile = NULL,
                                 doResampling = FALSE,
                                 numResample = 5) {
  # A 2-way split needs at least 2 features, so minFeature must be at least 1
  if (!.isPositiveInteger(minFeature)) {
    stop("'minFeature' must be a positive integer.")
  }
  .checkClusterNumber(initialL, "initialL", nrow(counts), "features")
  .checkPositiveInteger(maxL, "maxL", allowInf = TRUE)
  if (!is.null(tempK)) {
    .checkPositiveInteger(tempK, "tempK", allowInf = TRUE)
  }

  .logMessages(paste(rep("=", 50), collapse = ""),
    logfile = logfile,
    append = FALSE,
    verbose = verbose
  )
  .logMessages("Starting recursive module splitting.",
    logfile = logfile,
    append = TRUE,
    verbose = verbose
  )
  .logMessages(paste(rep("=", 50), collapse = ""),
    logfile = logfile,
    append = TRUE,
    verbose = verbose
  )
  startTime <- Sys.time()

  .validateCounts(counts)

  counts <- .processCounts(counts)
  countChecksum <- .createCountChecksum(counts)
  names <-
    list(row = rownames(counts), column = colnames(counts))
  sampleLabel <- .processSampleLabels(sampleLabel,
    numCells = ncol(counts)
  )
  s <- as.integer(sampleLabel)

  if (!is.null(zInit)) {
    # A fixed z can't place unlabelled cells
    if (isTRUE(useMetaCells) && anyNA(zInit)) {
      stop(
        "'zInit' contains NA values; every cell needs a label when ",
        "useMetaCells is TRUE."
      )
    }
    # Labels can be any type, e.g. meta-cell names from findMetaCells()
    # Number them by label, without gaps
    zInit <- .labelsToIntegers(droplevels(as.factor(zInit)))
    zInit <- as.integer(factor(zInit))
    # With useMetaCells, z stays as given; otherwise it is only a start
    zMode <- if (isTRUE(useMetaCells)) "fixed" else "predefined"

    # Create collapsed module matrix
    K <- length(unique(zInit))
    .logMessages(
      date(),
      ".. Collapsing to",
      K,
      "cell populations",
      append = TRUE,
      verbose = verbose,
      logfile = logfile
    )
    overallZ <- .initializeCluster(
      N = K,
      len = ncol(counts),
      initial = zInit,
      initialName = "zInit"
    )
    countsZ <- .colSumByGroup(counts, overallZ, K)

    # Create initial model with initialL and predifined z labels
    .logMessages(date(),
      ".. Initializing with",
      initialL,
      "modules",
      append = TRUE,
      verbose = verbose,
      logfile = logfile
    )
    modelInitial <- .celda_CG(counts,
      sampleLabel = sampleLabel,
      L = initialL,
      K = K,
      zInitialize = zMode,
      yInitialize = "split",
      nchains = 1,
      zInit = overallZ,
      alpha = alpha,
      beta = beta,
      gamma = gamma,
      delta = delta,
      verbose = FALSE,
      reorder = reorder)
    currentL <- length(unique(celdaClusters(modelInitial)$y)) + 1
    overallY <- as.integer(celdaClusters(modelInitial)$y)

    resList <- list(modelInitial)
    while (currentL <= maxL) {
      # Allow features to cluster further with celda_CG
      tempSplit <- .singleSplitY(
        countsZ,
        overallY,
        currentL,
        minFeature = minFeature,
        beta = beta,
        delta = delta,
        gamma = gamma
      )
      if (.noSplitFound(tempSplit$y, currentL, "L", logfile, verbose)) {
        break
      }
      tempModel <- .celda_CG(
        counts,
        sampleLabel = sampleLabel,
        L = currentL,
        K = K,
        alpha = alpha,
        beta = beta,
        delta = delta,
        gamma = gamma,
        stopIter = 5,
        splitOnIter = -1,
        splitOnLast = FALSE,
        nchains = 1,
        verbose = FALSE,
        yInitialize = "predefined",
        zInitialize = zMode,
        yInit = tempSplit$y,
        zInit = overallZ,
        reorder = reorder
      )
      if (length(unique(celdaClusters(tempModel)$y)) < currentL) {
        tempModel <- .modelFromSplitY(tempModel, counts, tempSplit$y,
          reorder)
      }
      overallY <- as.integer(celdaClusters(tempModel)$y)

      ## Add new model to results list and increment L
      .logMessages(
        date(),
        ".. Created module",
        currentL,
        "| logLik:",
        bestLogLikelihood(tempModel),
        append = TRUE,
        verbose = verbose,
        logfile = logfile
      )
      resList <- .addModel(resList, tempModel, "L")
      currentL <- currentL + 1
    }

    runK <- vapply(resList, function(mod) {
      params(mod)$K
    }, integer(1))
    runL <- vapply(resList, function(mod) {
      params(mod)$L
    }, integer(1))
    runParams <- data.frame(
      index = seq.int(1, length(resList)),
      L = runL,
      K = runK,
      stringsAsFactors = FALSE
    )
  } else if (!is.null(tempK)) {
    K <- tempK
    .logMessages(
      date(),
      ".. Collapsing to",
      K,
      "temporary cell populations",
      append = TRUE,
      verbose = verbose,
      logfile = logfile
    )
    z <- .initializeSplitZ(counts,
      K = K,
      minCell = 3
    )
    countsZ <- .colSumByGroup(counts, z, length(unique(z)))

    .logMessages(
      date(),
      ".. Initializing with",
      initialL,
      "modules",
      append = TRUE,
      verbose = verbose,
      logfile = logfile
    )
    modelInitial <- .celda_G(
      countsZ,
      L = initialL,
      beta = beta,
      delta = delta,
      gamma = gamma,
      nchains = 1,
      verbose = FALSE,
      reorder = reorder
    )
    # Number the modules in use without gaps, so that none is above currentL
    overallY <- as.integer(factor(celdaClusters(modelInitial)$y))
    currentL <- max(overallY) + 1
    ll <- .logLikelihoodcelda_G(
      counts, overallY, params(modelInitial)$L, beta, delta, gamma
    )
    modelInitial <- .firstModelOnCounts(
      modelInitial, ll, countChecksum, names
    )

    ## Decomposed counts for full count matrix
    p <- .cGDecomposeCounts(counts, overallY, currentL)
    nTSByC <- p$nTSByC
    nByTS <- p$nByTS
    nGByTS <- p$nGByTS
    nByG <- p$nByG
    nG <- p$nG
    nM <- p$nM

    resList <- list(modelInitial)
    while (currentL <= maxL) {
      # Allow features to cluster further
      previousY <- overallY
      tempSplit <- .singleSplitY(
        countsZ,
        overallY,
        currentL,
        minFeature = minFeature,
        beta = beta,
        delta = delta,
        gamma = gamma
      )
      if (.noSplitFound(tempSplit$y, currentL, "L", logfile, verbose)) {
        break
      }
      tempModel <- .celda_G(
        countsZ,
        L = currentL,
        beta = beta,
        delta = delta,
        gamma = gamma,
        stopIter = 5,
        splitOnIter = -1,
        splitOnLast = FALSE,
        nchains = 1,
        verbose = FALSE,
        yInitialize = "predefined",
        yInit = tempSplit$y,
        reorder = reorder
      )
      if (length(unique(celdaClusters(tempModel)$y)) < currentL) {
        tempModel <- .modelFromSplitY(tempModel, countsZ, tempSplit$y,
          reorder)
      }
      overallY <- as.integer(celdaClusters(tempModel)$y)

      # Adjust decomposed count matrices
      p <- .cGReDecomposeCounts(counts,
        overallY,
        previousY,
        nTSByC,
        nByG,
        L = currentL
      )
      nTSByC <- p$nTSByC
      nByTS <- p$nByTS
      nGByTS <- p$nGByTS
      previousY <- overallY

      ## Create the final model object with correct info on full counts
      ## matrix
      tempModel@finalLogLik <- .cGCalcLL(
        nTSByC = nTSByC,
        nByTS = nByTS,
        nByG = nByG,
        nGByTS = nGByTS,
        nM = nM,
        nG = nG,
        L = currentL,
        beta = beta,
        delta = delta,
        gamma = gamma
      )
      tempModel@completeLogLik <- bestLogLikelihood(tempModel)
      tempModel@params$countChecksum <- countChecksum
      tempModel@names <- names

      ## Add extra row/column for next round of L
      nTSByC <- rbind(nTSByC, rep(0L, ncol(nTSByC)))
      nByTS <- c(nByTS, 0L)
      nGByTS <- c(nGByTS, 0L)

      ## Add new model to results list and increment L
      .logMessages(
        date(),
        ".. Created module",
        currentL,
        "| logLik:",
        bestLogLikelihood(tempModel),
        append = TRUE,
        verbose = verbose,
        logfile = logfile
      )
      resList <- .addModel(resList, tempModel, "L")
      currentL <- currentL + 1
    }

    runL <- vapply(resList, function(mod) {
      params(mod)$L
    }, integer(1))
    runParams <- data.frame(
      index = seq.int(1, length(resList)),
      L = runL,
      stringsAsFactors = FALSE
    )
  } else {
    .logMessages(
      date(),
      ".. Initializing with",
      initialL,
      "modules",
      append = TRUE,
      verbose = verbose,
      logfile = logfile
    )
    modelInitial <- .celda_G(
      counts,
      L = initialL,
      beta = beta,
      delta = delta,
      gamma = gamma,
      maxIter = 20,
      nchains = 1,
      verbose = FALSE,
      reorder = reorder
    )
    overallY <- as.integer(celdaClusters(modelInitial)$y)
    currentL <- length(unique(overallY)) + 1

    ## Perform splitting for y labels
    resList <- list(modelInitial)
    while (currentL <= maxL) {
      # Allow features to cluster further
      previousY <- overallY
      tempSplit <- .singleSplitY(
        counts,
        overallY,
        currentL,
        minFeature = minFeature,
        beta = beta,
        delta = delta,
        gamma = gamma
      )
      if (.noSplitFound(tempSplit$y, currentL, "L", logfile, verbose)) {
        break
      }
      tempModel <- .celda_G(
        counts,
        L = currentL,
        beta = beta,
        delta = delta,
        gamma = gamma,
        stopIter = 5,
        splitOnIter = -1,
        splitOnLast = FALSE,
        nchains = 1,
        verbose = FALSE,
        yInitialize = "predefined",
        yInit = tempSplit$y,
        reorder = reorder
      )
      if (length(unique(celdaClusters(tempModel)$y)) < currentL) {
        tempModel <- .modelFromSplitY(tempModel, counts, tempSplit$y,
          reorder)
      }
      overallY <- as.integer(celdaClusters(tempModel)$y)

      ## Add new model to results list and increment L
      .logMessages(
        date(),
        ".. Created module",
        currentL,
        "| logLik:",
        bestLogLikelihood(tempModel),
        append = TRUE,
        verbose = verbose,
        logfile = logfile
      )
      resList <- .addModel(resList, tempModel, "L")
      currentL <- currentL + 1
    }

    runL <- vapply(resList, function(mod) {
      params(mod)$L
    }, integer(1))
    runParams <- data.frame(
      index = seq.int(1, length(resList)),
      L = runL,
      stringsAsFactors = FALSE
    )
  }

  ## Summarize parameters of different models
  logliks <- vapply(resList, function(mod) {
    bestLogLikelihood(mod)
  }, double(1))
  runParams <- data.frame(runParams,
    log_likelihood = logliks,
    stringsAsFactors = FALSE
  )

  celdaRes <- methods::new(
    "celdaList",
    runParams = runParams,
    resList = resList,
    countChecksum = countChecksum
  )

  if (isTRUE(perplexity)) {
    .logMessages(
      date(),
      ".. Calculating perplexity",
      append = TRUE,
      verbose = verbose,
      logfile = logfile
    )
    celdaRes <- resamplePerplexity(counts, celdaRes,
                                   doResampling = doResampling,
                                   numResample = numResample)
  }

  endTime <- Sys.time()
  .logMessages(paste(rep("=", 50), collapse = ""),
    logfile = logfile,
    append = TRUE,
    verbose = verbose
  )
  .logMessages("Completed recursive module splitting. Total time:",
    format(difftime(endTime, startTime)),
    logfile = logfile,
    append = TRUE,
    verbose = verbose
  )
  .logMessages(paste(rep("=", 50), collapse = ""),
    logfile = logfile,
    append = TRUE,
    verbose = verbose
  )

  return(celdaRes)
}


.createSCERecursiveSplitCell <- function(celdaList,
    sce,
    xClass,
    useAssay,
    model,
    sampleLabel,
    initialK,
    maxK,
    tempL,
    yInit,
    alpha,
    beta,
    delta,
    gamma,
    minCell,
    reorder,
    seed,
    perplexity,
    logfile,
    verbose) {

    S4Vectors::metadata(sce)[["celda_grid_search"]] <- celdaList

    S4Vectors::metadata(sce)$celda_grid_search@celdaGridSearchParameters <-
        list(xClass = xClass,
            useAssay = useAssay,
            model = model,
            sampleLabel = sampleLabel,
            initialK = initialK,
            maxK = maxK,
            tempL = tempL,
            yInit = yInit,
            alpha = alpha,
            beta = beta,
            delta = delta,
            gamma = gamma,
            minCell = minCell,
            reorder = reorder,
            seed = seed,
            perplexity = perplexity,
            logfile = logfile,
            verbose = verbose)
    # Unused levels are ignored when fitting, so don't store them either
    if (is.factor(sampleLabel)) {
        sampleLabel <- droplevels(sampleLabel)
    }
    SummarizedExperiment::colData(sce)$"celda_sample_label" <- sampleLabel
    return(sce)

}


.createSCERecursiveSplitModule <- function(celdaList,
    sce,
    xClass,
    useAssay,
    model,
    initialL,
    maxL,
    tempK,
    zInit,
    useMetaCells,
    sampleLabel,
    alpha,
    beta,
    delta,
    gamma,
    minFeature,
    reorder,
    seed,
    perplexity,
    verbose,
    logfile) {

    S4Vectors::metadata(sce)[["celda_grid_search"]] <- celdaList

    S4Vectors::metadata(sce)$celda_grid_search@celdaGridSearchParameters <-
        list(xClass = xClass,
            useAssay = useAssay,
            model = model,
            sampleLabel = sampleLabel,
            initialL = initialL,
            maxL = maxL,
            tempK = tempK,
            zInit = zInit,
            useMetaCells = useMetaCells,
            alpha = alpha,
            beta = beta,
            delta = delta,
            gamma = gamma,
            minFeature = minFeature,
            reorder = reorder,
            seed = seed,
            perplexity = perplexity,
            logfile = logfile,
            verbose = verbose)
    # Unused levels are ignored when fitting, so don't store them either
    if (is.factor(sampleLabel)) {
        sampleLabel <- droplevels(sampleLabel)
    }
    SummarizedExperiment::colData(sce)$"celda_sample_label" <- sampleLabel
    return(sce)
}
