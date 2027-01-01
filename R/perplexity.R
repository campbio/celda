#' @title Calculate the perplexity of a celda model
#' @description Perplexity is a statistical measure of how well a probability
#'  model can predict new data. Lower perplexity indicates a better model.
#' @param x Can be one of
#'  \itemize{
#'  \item A \link[SingleCellExperiment:SingleCellExperiment-class]{SingleCellExperiment} object returned by
#'  \link{celda_C}, \link{celda_G} or \link{celda_CG}, with the matrix
#'  located in the \code{useAssay} assay slot.
#'  Rows represent features and columns represent cells.
#'  \item Integer counts matrix. Rows represent features and columns represent
#'  cells. This matrix should be the same as the one used to generate
#'  \code{celdaMod}.}
#' @param useAssay A string specifying which \link[SummarizedExperiment]{assay}
#'  slot to use if \code{x} is a \link[SingleCellExperiment:SingleCellExperiment-class]{SingleCellExperiment} object.
#'  Default "counts".
#' @param altExpName The name for the \link[SingleCellExperiment]{altExp} slot
#'  to use. Default "featureSubset".
#' @param celdaMod Celda model object. Only works if \code{x} is an integer
#'  counts matrix.
#' @param newCounts A new counts matrix used to calculate perplexity. If NULL,
#'  perplexity will be calculated for the matrix in \code{useAssay} slot in
#'  \code{x}. Default NULL.
#' @return Numeric. The perplexity for the provided \code{x} (and
#'  \code{celdaModel}).
#' @export
setGeneric("perplexity",
    function(x,
        celdaMod,
        useAssay = "counts",
        altExpName = "featureSubset",
        newCounts = NULL) {

        standardGeneric("perplexity")})


#' @importFrom matrixStats logSumExp
#' @examples
#' data(sceCeldaCG)
#' perplexity <- perplexity(sceCeldaCG)
#' @rdname perplexity
#' @export
setMethod("perplexity", signature(x = "SingleCellExperiment"),
    function(x,
        useAssay = "counts",
        altExpName = "featureSubset",
        newCounts = NULL) {

        altExp <- SingleCellExperiment::altExp(x, altExpName)

        counts <- SummarizedExperiment::assay(altExp, i = useAssay)
        counts <- .processCounts(counts)

        if (celdaModel(x, altExpName = altExpName) == "celda_C") {
            factorized <- factorizeMatrix(x = x,
                useAssay = useAssay,
                altExpName = altExpName,
                type = "posterior")
            s <- as.integer(.processSampleLabels(
                sampleLabel(x, altExpName = altExpName), ncol(counts)))
            p <- .perplexityCelda_C(
                counts = counts,
                factorized = factorized,
                s = s,
                newCounts = newCounts)
        } else if (celdaModel(x, altExpName = altExpName) == "celda_CG") {
            factorized <- factorizeMatrix(x = x,
                useAssay = useAssay,
                altExpName = altExpName,
                type = c("posterior", "counts"))
            s <- as.integer(.processSampleLabels(
                sampleLabel(x, altExpName = altExpName), ncol(counts)))
            p <- .perplexityCelda_CG(counts = counts,
                factorized = factorized,
                s = s,
                newCounts = newCounts)
        } else if (celdaModel(x, altExpName = altExpName) == "celda_G") {
            factorized <- factorizeMatrix(x = x,
                useAssay = useAssay,
                altExpName = altExpName,
                type = c("posterior", "counts"))
            L <- S4Vectors::metadata(altExp)$celda_parameters$L
            y <- celdaModules(x, altExpName = altExpName)
            p <- .perplexityCelda_G(counts,
                factorized,
                L = L,
                y = y,
                beta = S4Vectors::metadata(altExp)$celda_parameters$beta,
                newCounts = newCounts)
        } else {
            stop("S4Vectors::metadata(altExp(x, altExpName))$",
                "celda_parameters$model must be",
                " one of 'celda_C', 'celda_G', or 'celda_CG'")
        }
        return(p)
    })


#' @importFrom matrixStats logSumExp
#' @examples
#' data(celdaCGSim, celdaCGMod)
#' perplexity <- perplexity(celdaCGSim$counts, celdaCGMod)
#' @rdname perplexity
#' @export
setMethod("perplexity", signature(x = "ANY", celdaMod = "celda_CG"),
    function(x, celdaMod, newCounts = NULL) {
        if (!("celda_CG" %in% class(celdaMod))) {
            stop("The celdaMod provided was not of class celda_CG.")
        }

        counts <- .processCounts(x)
        compareCountMatrix(counts, celdaMod)

        if (is.null(newCounts)) {
            newCounts <- counts
        } else {
            newCounts <- .processCounts(newCounts)
        }
        if (nrow(newCounts) != nrow(counts)) {
            stop("newCounts should have the same number of rows as counts.")
        }

        factorized <- factorizeMatrix(
            x = counts,
            celdaMod = celdaMod,
            type = c("posterior", "counts")
        )

        theta <- log(factorized$posterior$sample)
        phi <- factorized$posterior$cellPopulation
        psi <- factorized$posterior$module
        s <- as.integer(.processSampleLabels(
            sampleLabel(celdaMod), ncol(counts)))
        eta <- factorized$posterior$geneDistribution
        nGByTS <- factorized$counts$geneDistribution

        etaProb <- log(eta) * nGByTS
        geneByPopProb <- log(psi %*% phi)
        innerLogProb <- .countsTimesProbs(newCounts, geneByPopProb) + theta[, s]
        # innerLogProb = (t(geneByPopProb) %*% newCounts) + theta[, s]

        log.px <- sum(apply(innerLogProb, 2, matrixStats::logSumExp))
        # + sum(etaProb)
        perplexity <- exp(- (log.px / sum(newCounts)))
        return(perplexity)
    }
)


#' @examples
#' data(celdaCSim, celdaCMod)
#' perplexity <- perplexity(celdaCSim$counts, celdaCMod)
#' @importFrom matrixStats logSumExp
#' @rdname perplexity
#' @export
setMethod(
    "perplexity", signature(x = "ANY", celdaMod = "celda_C"),
    function(x, celdaMod, newCounts = NULL) {
        if (!("celda_C" %in% class(celdaMod))) {
            stop("The celdaMod provided was not of class celda_C.")
        }

        counts <- .processCounts(x)
        compareCountMatrix(counts, celdaMod)

        if (is.null(newCounts)) {
            newCounts <- counts
        } else {
            newCounts <- .processCounts(newCounts)
        }

        if (nrow(newCounts) != nrow(counts)) {
            stop("newCounts should have the same number of rows as counts.")
        }

        factorized <- factorizeMatrix(
            x = counts,
            celdaMod = celdaMod,
            type = "posterior"
        )
        theta <- log(factorized$posterior$sample)
        phi <- log(factorized$posterior$module)
        s <- as.integer(.processSampleLabels(
            sampleLabel(celdaMod), ncol(counts)))

        # inner.log.prob = (t(phi) %*% newCounts) + theta[, s]
        inner.log.prob <- .countsTimesProbs(newCounts, phi) + theta[, s]
        logPx <- sum(apply(inner.log.prob, 2, matrixStats::logSumExp))

        perplexity <- exp(- (logPx / sum(newCounts)))
        return(perplexity)
    }
)


#' @examples
#' data(celdaGSim, celdaGMod)
#' perplexity <- perplexity(celdaGSim$counts, celdaGMod)
#' @rdname perplexity
#' @export
setMethod(
    "perplexity", signature(x = "ANY", celdaMod = "celda_G"),
    function(x, celdaMod, newCounts = NULL) {
         counts <- .processCounts(x)
         compareCountMatrix(counts, celdaMod)

        factorized <- factorizeMatrix(
            x = counts,
            celdaMod = celdaMod,
            type = c("posterior", "counts")
        )
        psi <- factorized$posterior$module
        phi <- factorized$posterior$cell
        eta <- factorized$posterior$geneDistribution
        nGByTS <- factorized$counts$geneDistribution

        if (is.null(newCounts)) {
            newCounts <- counts
        } else {
            newCounts <- .processCounts(newCounts)
        }
        if (nrow(newCounts) != nrow(counts)) {
            stop("newCounts should have the same number of rows as counts.")
        }
        
        #etaProb <- log(eta) * nGByTS
        #gene.by.cell.prob = log(psi %*% phi)
        #logPx = sum(gene.by.cell.prob * newCounts) # + sum(etaProb)
        gene.by.cell.prob <- log(psi %*% phi)
        logPx <- sum(gene.by.cell.prob * newCounts) # + sum(etaProb)

        perplexity <- exp(- (logPx / sum(newCounts)))
        return(perplexity)
    }
)


.perplexityCelda_C <- function(
    counts,
    factorized,
    s,
    newCounts) {

    if (is.null(newCounts)) {
        newCounts <- counts
    } else {
        newCounts <- .processCounts(newCounts)
    }

    if (nrow(newCounts) != nrow(counts)) {
        stop("'newCounts' should have the same number of rows as",
            " 'assay(altExp(x, altExpName), i = useAssay)'.")
    }

    theta <- log(factorized$posterior$sample)
    phi <- log(factorized$posterior$module)

    # inner.log.prob = (t(phi) %*% newCounts) + theta[, s]
    inner.log.prob <- .countsTimesProbs(newCounts, phi) + theta[, s]
    logPx <- sum(apply(inner.log.prob, 2, matrixStats::logSumExp))

    perplexity <- exp(- (logPx / sum(newCounts)))
    return(perplexity)
}


.perplexityCelda_CG <- function(
    counts,
    factorized,
    s,
    newCounts) {

    if (is.null(newCounts)) {
        newCounts <- counts
    } else {
        newCounts <- .processCounts(newCounts)
    }
    if (nrow(newCounts) != nrow(counts)) {
        stop("newCounts should have the same number of rows as",
            " 'assay(altExp(x, altExpName), i = useAssay)'.")
    }

    theta <- log(factorized$posterior$sample)
    phi <- factorized$posterior$cellPopulation
    psi <- factorized$posterior$module
    eta <- factorized$posterior$geneDistribution
    nGByTS <- factorized$counts$geneDistribution

    etaProb <- log(eta) * nGByTS
    geneByPopProb <- log(psi %*% phi)
    innerLogProb <- .countsTimesProbs(newCounts, geneByPopProb) + theta[, s]
    # innerLogProb = (t(geneByPopProb) %*% newCounts) + theta[, s]

    log.px <- sum(apply(innerLogProb, 2, matrixStats::logSumExp))
    # + sum(etaProb)
    perplexity <- exp(- (log.px / sum(newCounts)))
    return(perplexity)
}


.perplexityCelda_G <- function(counts,
    factorized,
    L,
    y,
    beta,
    newCounts) {

    psi <- factorized$posterior$module
    phi <- factorized$posterior$cell
    #eta <- factorized$posterior$geneDistribution
    #nGByTS <- factorized$counts$geneDistribution

    if (is.null(newCounts)) {
        newCounts <- counts
    } else {
        newCounts <- .processCounts(newCounts)
    }
    if (nrow(newCounts) != nrow(counts)) {
        stop("newCounts should have the same number of rows as counts.")
    }
    
    #etaProb <- log(eta) * nGByTS
    #gene.by.cell.prob <- log(psi %*% phi)

    gene.by.cell.prob <- log(psi %*% phi)
    logPx <- sum(gene.by.cell.prob * newCounts) # + sum(etaProb)
    
    perplexity <- exp(- (logPx / sum(newCounts)))
    return(perplexity)
}


#' @title Calculate and visualize perplexity of all models in a celdaList
#' @description Calculates the perplexity of each model's cluster assignments
#'  given the provided countMatrix, as well as resamplings of that count
#'  matrix, providing a distribution of perplexities and a better sense of the
#'  quality of a given K/L choice.
#' @param x A numeric \link{matrix} of counts or a
#'  \link[SingleCellExperiment:SingleCellExperiment-class]{SingleCellExperiment} returned from \link{celdaGridSearch}
#'  with the matrix located in the assay slot under \code{useAssay}.
#'  Rows represent features and columns represent cells. Must contain
#'  "celda_grid_search" slot in \code{metadata(x)} if \code{x} is a
#'  \link[SingleCellExperiment:SingleCellExperiment-class]{SingleCellExperiment} object.
#' @param useAssay A string specifying which \link[SummarizedExperiment]{assay}
#'  slot to use if \code{x} is a
#'  \link[SingleCellExperiment:SingleCellExperiment-class]{SingleCellExperiment} object. Default "counts".
#' @param altExpName The name for the \link[SingleCellExperiment]{altExp} slot
#'  to use. Default "featureSubset".
#' @param celdaList Object of class 'celdaList'. Used only if \code{x} is a
#'  matrix object.
#' @param doResampling Boolean. If \code{TRUE}, then each cell in the counts
#' matrix will be resampled according to a multinomial distribution to introduce
#' noise before calculating perplexity. Default \code{FALSE}.
#' @param numResample Integer. The number of times to resample the counts matrix
#' for evaluating perplexity if \code{doResampling} is set to \code{TRUE}.
#' Ignored when \code{doResampling} is \code{FALSE}. Default \code{5}.
#' @param seed Integer. Passed to \link[withr]{with_seed}. For reproducibility,
#'  a default value of \code{12345} is used. If \code{NULL}, no calls to
#'  \link[withr]{with_seed} are made.
#' @return A \link[SingleCellExperiment:SingleCellExperiment-class]{SingleCellExperiment} object or
#'  \code{celdaList} object with a \code{perplexity}
#'  property, detailing the perplexity of all K/L combinations that appeared in
#'  the celdaList's models.
#' @export
setGeneric("resamplePerplexity",
    function(x,
        celdaList,
        useAssay = "counts",
        altExpName = "featureSubset",
        doResampling = FALSE,
        numResample = 5,
        seed = 12345) {
    standardGeneric("resamplePerplexity")})


#' @rdname resamplePerplexity
#' @examples
#' data(sceCeldaCGGridSearch)
#' sce <- resamplePerplexity(sceCeldaCGGridSearch)
#' plotGridSearchPerplexity(sce)
#' @export
setMethod("resamplePerplexity",
    signature(x = "SingleCellExperiment"),
    function(x,
        useAssay = "counts",
        altExpName = "featureSubset",
        doResampling = FALSE,
        numResample = 5,
        seed = 12345) {

        altExp <- SingleCellExperiment::altExp(x, altExpName)

        counts <- SummarizedExperiment::assay(altExp, i = useAssay)
        celdaList <- S4Vectors::metadata(altExp)$celda_grid_search
        if (is.null(seed)) {
            res <- .resamplePerplexity(
                counts = counts,
                celdaList = celdaList,
                doResampling = doResampling,
                numResample = numResample)
        } else {
            with_seed(seed,
                res <- .resamplePerplexity(
                    counts = counts,
                    celdaList = celdaList,
                    doResampling = doResampling,
                    numResample = numResample))
        }

        S4Vectors::metadata(altExp)$celda_grid_search <- res
        SingleCellExperiment::altExp(x, altExpName) <- altExp
        return(x)
    }
)


#' @rdname resamplePerplexity
#' @examples
#' data(celdaCGSim, celdaCGGridSearchRes)
#' celdaCGGridSearchRes <- resamplePerplexity(
#'   celdaCGSim$counts,
#'   celdaCGGridSearchRes
#' )
#' plotGridSearchPerplexity(celdaCGGridSearchRes)
#' @export
setMethod("resamplePerplexity",
    signature(x = "ANY"),
    function(x,
        celdaList,
        doResampling = FALSE,
        numResample = 5,
        seed = 12345) {

        if (is.null(seed)) {
            res <- .resamplePerplexity(
                counts = x,
                celdaList = celdaList,
                doResampling = doResampling,
                numResample = numResample)
        } else {
            with_seed(seed,
                res <- .resamplePerplexity(
                    counts = x,
                    celdaList = celdaList,
                    doResampling = doResampling,
                    numResample = numResample))
        }

        return(res)
    }
)


.resamplePerplexity <- function(counts,
    celdaList,
    doResampling = FALSE,
    numResample = 5) {

    if (!methods::is(celdaList, "celdaList")) {
        stop("celdaList parameter was not of class celdaList.")
    }
    if (!isTRUE(is.logical(doResampling))) {
        stop("The 'doResampling' parameter needs to be logical (TRUE/FALSE).")
    } 
    if (isTRUE(doResampling) && !.isPositiveInteger(numResample)) {
        stop("The 'numResample' parameter needs to be an integer greater ",
        "than 0.")
    }

    if(isTRUE(doResampling)) {
        perpRes <- matrix(NA,
                          nrow = length(resList(celdaList)),
                          ncol = numResample)
        for (j in seq_len(numResample)) {
            newCounts <- .resampleCountMatrix(counts)
            for (i in seq(length(resList(celdaList)))) {
                perpRes[i, j] <- perplexity(x = counts,
                    celdaMod = resList(celdaList)[[i]],
                    newCounts = newCounts)
            }
        }
        celdaList@perplexity <- perpRes
        
    } else {
        perpRes <- matrix(NA,
                          nrow = length(resList(celdaList)),
                          ncol = 1)
        for (i in seq(length(resList(celdaList)))) {
            perpRes[i,1] <- perplexity(x = counts,
                                       celdaMod = resList(celdaList)[[i]],
                                       newCounts = counts)
        }
    }    
   
    # Add perplexity data.frame to celda list object
    celdaList@perplexity <- perpRes
    
    ## Add mean perplexity to runParams
    perpMean <- apply(perpRes, 1, mean)
    celdaList@runParams$mean_perplexity <- perpMean

    return(celdaList)
}


#' @title Visualize perplexity of a list of celda models
#' @description Visualize perplexity of every model in a celdaList, by unique
#'  K/L combinations
#' @param x Can be one of
#' \itemize{
#'  \item A \link[SingleCellExperiment:SingleCellExperiment-class]{SingleCellExperiment} object returned from
#'  \code{celdaGridSearch}, \code{recursiveSplitModule},
#'  or \code{recursiveSplitCell}. Must contain a list named
#'  \code{"celda_grid_search"} in \code{metadata(x)}.
#'  \item celdaList object.}
#' @param altExpName The name for the \link[SingleCellExperiment]{altExp} slot
#'  to use. Default "featureSubset". Only works if \code{x} is a
#'  \link[SingleCellExperiment:SingleCellExperiment-class]{SingleCellExperiment} object.
#' @param sep Numeric. Breaks in the x axis of the resulting plot.
#' @param alpha Numeric. Passed to \link[ggplot2]{geom_jitter}. Opacity of the points.
#'  Values of alpha range from 0 to 1, with lower values corresponding
#'  to more transparent colors.
#' @return A ggplot plot object showing perplexity as a function of clustering
#'  parameters.
#' @export
setGeneric("plotGridSearchPerplexity",
    function(x, altExpName = "featureSubset", sep = 5, alpha = 0.5) {
    standardGeneric("plotGridSearchPerplexity")})


#' @rdname plotGridSearchPerplexity
#' @examples
#' data(sceCeldaCGGridSearch)
#' sce <- resamplePerplexity(sceCeldaCGGridSearch)
#' plotGridSearchPerplexity(sce)
#' @export
setMethod("plotGridSearchPerplexity",
    signature(x = "SingleCellExperiment"),
    function(x, altExpName = "featureSubset", sep = 5, alpha = 0.5) {
        altExp <- SingleCellExperiment::altExp(x, altExpName)
        celdaList <- S4Vectors::metadata(altExp)$celda_grid_search
        g <- do.call(paste0(".plotGridSearchPerplexity",
            as.character(class(resList(x, altExpName = altExpName)[[1]]))),
            args = list(celdaList, sep, alpha))
        return(g)
    }
)


#' @rdname plotGridSearchPerplexity
#' @examples
#' data(celdaCGSim, celdaCGGridSearchRes)
#' ## Run various combinations of parameters with 'celdaGridSearch'
#' celdaCGGridSearchRes <- resamplePerplexity(
#'   celdaCGSim$counts,
#'   celdaCGGridSearchRes)
#' plotGridSearchPerplexity(celdaCGGridSearchRes)
#' @export
setMethod("plotGridSearchPerplexity",
    signature(x = "celdaList"),
    function(x, sep = 5, alpha = 0.5) {
        g <- do.call(paste0(".plotGridSearchPerplexity",
            as.character(class(resList(x)[[1]]))),
            args = list(x, sep, alpha))
        return(g)
    }
)


.plotGridSearchPerplexitycelda_CG <- function(celdaList, sep, alpha) {
    if (!all(c("K", "L") %in% colnames(runParams(celdaList)))) {
        stop("runParams(celdaList) needs K and L columns.")
    }
    if (length(celdaPerplexity(celdaList)) == 0) {
        stop("No perplexity measurements available. First run",
            " 'resamplePerplexity' with celdaList object.")
    }

    ix1 <- rep(seq(nrow(celdaPerplexity(celdaList))),
        each = ncol(celdaPerplexity(celdaList))
    )
    ix2 <- rep(
        seq(ncol(celdaPerplexity(celdaList))),
        nrow(celdaPerplexity(celdaList))
    )
    df <- data.frame(runParams(celdaList)[ix1, ],
        perplexity = celdaPerplexity(celdaList)[cbind(ix1, ix2)]
    )
    df$K <- as.factor(df$K)
    df$L <- as.factor(df$L)

    lMeansByK <- stats::aggregate(df$perplexity,
        by = list(df$K, df$L),
        FUN = mean
    )
    colnames(lMeansByK) <- c("K", "L", "mean_perplexity")
    lMeansByK$K <- as.factor(lMeansByK$K)
    lMeansByK$L <- as.factor(lMeansByK$L)

    if (nlevels(df$K) > 1) {
        if (nlevels(df$L) > 1) {
            plot <- ggplot2::ggplot(
                df,
                ggplot2::aes(x = .data$K, y = .data$perplexity)
            ) +
                ggplot2::geom_jitter(
                    height = 0, width = 0.1, alpha = alpha,
                    ggplot2::aes(color = .data$L)
                ) +
                ggplot2::scale_color_discrete(name = "L") +
                ggplot2::geom_path(data = lMeansByK, ggplot2::aes(
                    x = .data$K,
                    y = .data$mean_perplexity, group = .data$L, color = .data$L
                )) +
                ggplot2::ylab("Perplexity") +
                ggplot2::xlab("K") +
                ggplot2::scale_x_discrete(breaks = seq(
                    min(runParams(celdaList)$K),
                    max(runParams(celdaList)$K), sep
                )) +
                ggplot2::theme_bw() +
                ggplot2::theme(panel.grid.major = ggplot2::element_blank(),
                    panel.grid.minor = ggplot2::element_blank())
        } else {
            plot <- ggplot2::ggplot(
                df,
                ggplot2::aes(x = .data$K, y = .data$perplexity)) +
                ggplot2::geom_jitter(height = 0, width = 0.1,
                    color = "grey", alpha = alpha) +
                ggplot2::scale_color_manual(name = "L", values = "black") +
                ggplot2::geom_path(data = lMeansByK, ggplot2::aes(
                    x = .data$K,
                    y = .data$mean_perplexity, group = .data$L, color = .data$L
                )) +
                ggplot2::ylab("Perplexity") +
                ggplot2::xlab("K") +
                ggplot2::scale_x_discrete(breaks = seq(
                    min(runParams(celdaList)$K),
                    max(runParams(celdaList)$K), sep
                )) +
                ggplot2::theme_bw() +
                ggplot2::theme(panel.grid.major = ggplot2::element_blank(),
                    panel.grid.minor = ggplot2::element_blank())
        }
    } else {
        plot <- ggplot2::ggplot(
            df,
            ggplot2::aes(x = .data$L, y = .data$perplexity)) +
            ggplot2::geom_jitter(height = 0, width = 0.1,
                color = "grey", alpha = alpha) +
            ggplot2::geom_path(data = lMeansByK,
                ggplot2::aes(x = .data$L,
                    y = .data$mean_perplexity,
                    group = .data$K,
                    color = .data$K)) +
            ggplot2::scale_color_manual(name = "K", values = "black") +
            ggplot2::ylab("Perplexity") +
            ggplot2::xlab("L") +
            ggplot2::scale_x_discrete(breaks = seq(min(runParams(celdaList)$L),
                max(runParams(celdaList)$L), sep)) +
            ggplot2::theme_bw() +
            ggplot2::theme(panel.grid.major = ggplot2::element_blank(),
                panel.grid.minor = ggplot2::element_blank())
    }
    return(plot)
}


.plotGridSearchPerplexitycelda_C <- function(celdaList, sep, alpha) {
    if (!all(c("K") %in% colnames(runParams(celdaList)))) {
        stop("runParams(celdaList) needs the column K.")
    }
    if (length(celdaPerplexity(celdaList)) == 0) {
        stop(
            "No perplexity measurements available. First run",
            " 'resamplePerplexity' with celdaList object."
        )
    }

    ix1 <- rep(seq(nrow(celdaPerplexity(celdaList))),
        each = ncol(celdaPerplexity(celdaList))
    )
    ix2 <- rep(
        seq(ncol(celdaPerplexity(celdaList))),
        nrow(celdaPerplexity(celdaList))
    )
    df <- data.frame(runParams(celdaList)[ix1, ],
        perplexity = celdaPerplexity(celdaList)[cbind(ix1, ix2)]
    )
    df$K <- as.factor(df$K)

    meansByK <- stats::aggregate(df$perplexity, by = list(df$K), FUN = mean)
    colnames(meansByK) <- c("K", "mean_perplexity")
    meansByK$K <- as.factor(meansByK$K)

    plot <-
        ggplot2::ggplot(df, ggplot2::aes(x = .data$K, y = .data$perplexity)) +
        ggplot2::geom_jitter(height = 0, width = 0.1,
            color = "grey", alpha = alpha) +
        ggplot2::geom_path(
            data = meansByK,
            ggplot2::aes(x = .data$K, y = .data$mean_perplexity, group = 1)
        ) +
        ggplot2::ylab("Perplexity") +
        ggplot2::xlab("K") +
        ggplot2::scale_x_discrete(breaks = seq(
            min(runParams(celdaList)$K),
            max(runParams(celdaList)$K), sep
        )) +
        ggplot2::theme_bw() +
        ggplot2::theme(panel.grid.major = ggplot2::element_blank(),
            panel.grid.minor = ggplot2::element_blank())

    return(plot)
}


.plotGridSearchPerplexitycelda_G <- function(celdaList, sep, alpha) {
    if (!all(c("L") %in% colnames(runParams(celdaList)))) {
        stop("runParams(celdaList) needs the column L.")
    }
    if (length(celdaPerplexity(celdaList)) == 0) {
        stop(
            "No perplexity measurements available. First run",
            " 'resamplePerplexity' with celdaList object."
        )
    }

    ix1 <- rep(seq(nrow(celdaPerplexity(celdaList))),
        each = ncol(celdaPerplexity(celdaList))
    )
    ix2 <- rep(
        seq(ncol(celdaPerplexity(celdaList))),
        nrow(celdaPerplexity(celdaList))
    )
    df <- data.frame(runParams(celdaList)[ix1, ],
        perplexity = celdaPerplexity(celdaList)[cbind(ix1, ix2)]
    )
    df$L <- as.factor(df$L)

    meansByL <- stats::aggregate(df$perplexity, by = list(df$L), FUN = mean)
    colnames(meansByL) <- c("L", "mean_perplexity")
    meansByL$L <- as.factor(meansByL$L)

    plot <-
        ggplot2::ggplot(df, ggplot2::aes(x = .data$L, y = .data$perplexity)) +
        ggplot2::geom_jitter(height = 0, width = 0.1,
            color = "grey", alpha = alpha) +
        ggplot2::geom_path(
            data = meansByL,
            ggplot2::aes(x = .data$L, y = .data$mean_perplexity, group = 1)
        ) +
        ggplot2::ylab("Perplexity") +
        ggplot2::xlab("L") +
        ggplot2::scale_x_discrete(breaks = seq(
            min(runParams(celdaList)$L),
            max(runParams(celdaList)$L), sep
        )) +
        ggplot2::theme_bw() +
        ggplot2::theme(panel.grid.major = ggplot2::element_blank(),
            panel.grid.minor = ggplot2::element_blank())

    return(plot)
}


# Resample a counts matrix for evaluating perplexity
#' @importFrom Matrix colSums t
.resampleCountMatrix <- function(countMatrix) {
    colsums <- colSums(countMatrix)
    prob <- t(t(countMatrix) / colsums)
    resample <- vapply(seq(ncol(countMatrix)), function(idx) {
        stats::rmultinom(
            n = 1,
            size = colsums[idx],
            prob = prob[, idx]
        )
    }, integer(nrow(countMatrix)))
    return(resample)
}


#' @title Visualize perplexity differences of a list of celda models
#' @description Visualize perplexity differences of every model in a celdaList,
#'  by unique K/L combinations. 
#' @param x Can be one of
#' \itemize{
#'  \item A \link[SingleCellExperiment:SingleCellExperiment-class]{SingleCellExperiment} object returned from
#'  \code{celdaGridSearch}, \code{recursiveSplitModule},
#'  or \code{recursiveSplitCell}. Must contain a list named
#'  \code{"celda_grid_search"} in \code{metadata(x)}.
#'  \item celdaList object.}
#' @param altExpName The name for the \link[SingleCellExperiment]{altExp} slot
#'  to use. Default "featureSubset".
#' @param sep Numeric. Breaks in the x axis of the resulting plot.
#'  If this leaves every plotted value without a label, all of them get one.
#' @param alpha Numeric. Passed to \link[ggplot2]{geom_jitter}. Opacity of the points.
#'  Values of alpha range from 0 to 1, with lower values corresponding
#'  to more transparent colors.
#' @param plotKnees Logical. If \code{TRUE}, adds dashed vertical lines and
#'  labels marking the knee points detected on the mean perplexity curve.
#'  Default \code{FALSE}.
#' @param knees Integer vector. Which knee points to plot (e.g. \code{1:3}
#'  for the first three). Knee 1 is the sharpest bend; each later knee is
#'  found on the part of the curve after the previous one. Each value must be
#'  between 1 and 5. Default \code{1:3}.
#' @details The points are the changes in perplexity, and each line is a smooth
#'  curve through their means. For \code{celda_CG} models that differ in both K
#'  and L, there is one line for each L. A line with fewer than four points
#'  isn't smoothed. If a combination of K and L is missing, the changes to and
#'  from it are left out.
#'
#'  With \code{plotKnees = TRUE}, knee points are found on the mean
#'  perplexity of the models with the kneedle method and drawn as dashed
#'  lines with labels, on the parameter shown on the x axis: K for
#'  \code{celda_C} models, L for \code{celda_G} models, and whichever of K
#'  or L varies for \code{celda_CG} models. Knees can't be plotted for
#'  \code{celda_CG} models that differ in both K and L. A knee on the
#'  smallest K or L is dropped with a warning, since the plot starts at the
#'  second value.
#' @return A ggplot plot object showing perplexity differences as a function of
#'  clustering parameters.
#' @export
setGeneric("plotRPC",
    function(x, altExpName = "featureSubset", sep = 5, alpha = 0.5,
             plotKnees = FALSE, knees = 1:3) {
    standardGeneric("plotRPC")})


#' @rdname plotRPC
#' @examples
#' data(sceCeldaCGGridSearch)
#' sce <- resamplePerplexity(sceCeldaCGGridSearch)
#' plotRPC(sce)
#' @export
setMethod("plotRPC",
    signature(x = "SingleCellExperiment"),
    function(x, altExpName = "featureSubset", sep = 5, alpha = 0.5,
             plotKnees = FALSE, knees = 1:3) {
        altExp <- SingleCellExperiment::altExp(x, altExpName)
        model <- altExp@metadata$celda_grid_search@celdaGridSearchParameters$
            model
        celdaList <- S4Vectors::metadata(altExp)$celda_grid_search
        if (model == "celda_C") {
            g <- .plotRPCC(celdaList, sep, 
                alpha = alpha)
        } else if (model == "celda_G") {
            g <- .plotRPCG(celdaList, sep, 
                alpha = alpha)
        } else if (model == "celda_CG") {
            g <- .plotRPCCG(celdaList, sep, 
                alpha = alpha)
        } else {
            stop("S4Vectors::metadata(altExp(x, altExpName))$",
                "celda_grid_search@",
                "celdaGridSearchParameters$model must be",
                " one of 'celda_C', 'celda_G', or 'celda_CG'")
        }
        if (isTRUE(plotKnees)) {
            g <- .addRPCKnees(g, runParams(celdaList), model, knees)
        }
        return(g)
    }
)


# Mark knee points of the mean perplexity curve on an RPC plot. The knees
# are placed on the parameter the plot's x axis shows: K for celda_C, L for
# celda_G, and whichever of K or L varies for celda_CG (as in .plotRPCCG).
.addRPCKnees <- function(g, rp, model, knees) {
  if (!is.numeric(knees) || anyNA(knees) || any(knees < 1)) {
    stop("'knees' must be a vector of positive integers.")
  }
  knees <- sort(unique(as.integer(knees)))
  if (any(knees > 5)) {
    stop(
      "'knees' cannot exceed 5. Requested: ",
      paste(knees, collapse = ", "), "."
    )
  }

  by <- switch(model,
    celda_C = "K",
    celda_G = "L",
    celda_CG = {
      varyK <- length(unique(rp$K)) > 1
      varyL <- length(unique(rp$L)) > 1
      if (varyK && varyL) {
        stop(
          "'plotKnees' needs models that differ in only K or only L; ",
          "these models differ in both."
        )
      }
      if (varyK) "K" else "L"
    }
  )

  # One mean perplexity per value (several chains can share a K or L), the
  # same curve the RPC plot shows
  means <- tapply(rp$mean_perplexity, rp[[by]], mean)
  values <- as.numeric(names(means))
  perplexity <- as.numeric(means)
  pos <- vapply(knees, function(i) {
    .findKnee(values, perplexity, nPoints = i)
  }, numeric(1))

  # The RPC plot starts at the second value, since each point is a
  # difference from the previous one; knees on the first value can't be
  # shown
  shown <- sort(unique(values))[-1]
  kneeDf <- data.frame(knee = knees, pos = pos, nx = match(pos, shown))
  if (anyNA(kneeDf$nx)) {
    warning(
      "Knee point(s) ", paste(kneeDf$knee[is.na(kneeDf$nx)], collapse = ", "),
      " fall on the first ", by, ", which the RPC plot does not show."
    )
    kneeDf <- kneeDf[!is.na(kneeDf$nx), ]
  }
  if (nrow(kneeDf) == 0) {
    return(g)
  }

  labelRpc <- stats::aggregate(knee ~ nx + pos,
    data = kneeDf,
    FUN = function(k) paste(k, collapse = " & ")
  )
  labelRpc$label <- paste0(
    "knee point ", labelRpc$knee, " = ", labelRpc$pos
  )
  labelRpc$y <- -Inf
  labelRpc$vjust <- -0.5 - 1.5 * (seq_len(nrow(labelRpc)) - 1)
  labelRpc$hjust <- ifelse(labelRpc$nx > 0.7 * length(shown), 1.05, -0.05)
  g +
    ggplot2::geom_vline(
      xintercept = labelRpc$nx, linetype = "dashed", colour = "red"
    ) +
    ggplot2::geom_text(
      data = labelRpc,
      ggplot2::aes(
        x = .data$nx, y = .data$y, label = .data$label,
        vjust = .data$vjust, hjust = .data$hjust
      ),
      color = "red"
    )
}


#' @rdname plotRPC
#' @examples
#' data(celdaCGSim, celdaCGGridSearchRes)
#' ## Run various combinations of parameters with 'celdaGridSearch'
#' celdaCGGridSearchRes <- resamplePerplexity(
#'   celdaCGSim$counts,
#'   celdaCGGridSearchRes)
#' plotRPC(celdaCGGridSearchRes)
#' @export
setMethod("plotRPC",
    signature(x = "celdaList"),
    function(x, sep = 5, alpha = 0.5, plotKnees = FALSE, knees = 1:3) {
        model <- as.character(class(resList(x)[[1]]))
        g <- do.call(paste0(".plotRPC",
            unlist(strsplit(model, "_"))[[2]]),
            args = list(x, sep, alpha))
        if (isTRUE(plotKnees)) {
            g <- .addRPCKnees(g, runParams(x), model, knees)
        }
        return(g)
    }
)


# The K or L whose mean change in perplexity could be calculated
.completeRPCMeans <- function(means) {
  means <- means[stats::complete.cases(means), ]
  if (nrow(means) == 0) {
    stop(
      "No perplexity differences can be calculated, because no two ",
      "neighboring models have a perplexity. Check celdaPerplexity()."
    )
  }
  means
}


# Values of K or L to label on the x axis of an RPC plot: every 'sep' from the
# first value. That value has no change, so it isn't plotted. If no other value
# would get a label, label all of the plotted ones.
.rpcBreaks <- function(values, changes, sep) {
  allValues <- as.integer(levels(values))
  plotted <- as.integer(levels(droplevels(values[!is.na(changes)])))
  breaks <- seq(min(allValues), max(allValues), sep)
  if (any(breaks %in% plotted)) breaks else plotted
}


# Smooth one line of an RPC plot. smooth.spline() needs at least four points,
# so a shorter line goes through the means.
.smoothRPCLine <- function(means) {
  if (length(means) < 4) {
    return(means)
  }
  stats::smooth.spline(means)$y
}


.plotRPCCG <- function(celdaList, sep, alpha) {
    # fix check note
    K <- L <- perpdiffK <- meanperpdiffK <- perpdiffL <- meanperpdiffL <- NULL

    if (!all(c("K", "L") %in% colnames(runParams(celdaList)))) {
        stop("runParams(celdaList) needs K and L columns.")
    }
    if (length(celdaPerplexity(celdaList)) == 0) {
        stop("No perplexity measurements available. First run",
            " 'resamplePerplexity' with celdaList object.")
    }

    ix1 <- rep(seq(nrow(celdaPerplexity(celdaList))),
        each = ncol(celdaPerplexity(celdaList)))
    ix2 <- rep(seq(ncol(celdaPerplexity(celdaList))),
        nrow(celdaPerplexity(celdaList)))
    dt <- data.table::data.table(runParams(celdaList)[ix1, ],
        perplexity = celdaPerplexity(celdaList)[cbind(ix1, ix2)])
    dt$K <- as.factor(dt$K)
    dt$L <- as.factor(dt$L)

    if (nlevels(dt$K) > 1) {
        dt$perpdiffK <- NA_real_
        for (i in seq(nlevels(dt$L))) {
            for (j in seq(2, nlevels(dt$K))) {
                p1 <- dt[K == levels(dt$K)[j - 1] & L == levels(dt$L)[i],
                    perplexity]
                p2 <- dt[K == levels(dt$K)[j] & L == levels(dt$L)[i],
                    perplexity]
                # No change without a model for the previous K and this L
                if (length(p1) > 0) {
                    dt[K == levels(dt$K)[j] & L == levels(dt$L)[i],
                        "perpdiffK"] <- p2 - p1
                }
            }
        }

        diffMeansByK <- data.table::data.table(stats::aggregate(
            dt$perpdiffK,
            by = list(dt$K, dt$L),
            FUN = mean))
        colnames(diffMeansByK) <- c("K", "L", "meanperpdiffK")
        diffMeansByK$K <- as.factor(diffMeansByK$K)
        diffMeansByK$L <- as.factor(diffMeansByK$L)
        diffMeansByK <- .completeRPCMeans(diffMeansByK)
        # One line for each L
        diffMeansByK$spline <- stats::ave(
          diffMeansByK$meanperpdiffK, diffMeansByK$L, FUN = .smoothRPCLine
        )
        
        if (nlevels(dt$L) > 1) {
            plot <- ggplot2::ggplot(dt[!is.na(perpdiffK), ],
                ggplot2::aes(x = .data$K,
                    y = .data$perpdiffK)) +
                ggplot2::geom_jitter(height = 0, width = 0.1, alpha = alpha,
                    ggplot2::aes(color = .data$L)) +
                ggplot2::scale_color_discrete(name = "L") +
                ggplot2::geom_path(data = diffMeansByK,
                    ggplot2::aes(x = .data$K, y = .data$spline, group = .data$L,
                        color = .data$L), linewidth = 1) +
                ggplot2::ylab("Rate of perplexity change") +
                ggplot2::xlab("K") +
                ggplot2::scale_x_discrete(
                    breaks = .rpcBreaks(dt$K, dt$perpdiffK, sep)) +
                ggplot2::theme_bw() +
                ggplot2::theme(panel.grid.major = ggplot2::element_blank(),
                    panel.grid.minor = ggplot2::element_blank())
        } else {
            plot <- ggplot2::ggplot(dt[!is.na(perpdiffK), ],
                ggplot2::aes(x = .data$K,
                    y = .data$perpdiffK)) +
                ggplot2::geom_jitter(height = 0, width = 0.1,
                    color = "grey", alpha = alpha) +
                ggplot2::scale_color_manual(name = "L", values = "black") +
                ggplot2::geom_path(data = diffMeansByK,
                    ggplot2::aes(x = .data$K, y = .data$spline, group = .data$L,
                        color = .data$L), linewidth = 1) +
                ggplot2::ylab("Rate of perplexity change") +
                ggplot2::xlab("K") +
                ggplot2::scale_x_discrete(
                    breaks = .rpcBreaks(dt$K, dt$perpdiffK, sep)) +
                ggplot2::theme_bw() +
                ggplot2::theme(panel.grid.major = ggplot2::element_blank(),
                    panel.grid.minor = ggplot2::element_blank())
        }
    } else if (nlevels(dt$L) > 1) {
        for (j in seq(2, nlevels(dt$L))) {
            p1 <- dt[K == levels(dt$K) & L == levels(dt$L)[j - 1],
                perplexity]
            p2 <- dt[K == levels(dt$K) & L == levels(dt$L)[j],
                perplexity]
            dt[K == levels(dt$K) & L == levels(dt$L)[j],
                "perpdiffL"] <- p2 - p1
        }

        diffMeansByL <- data.table::data.table(stats::aggregate(dt$perpdiffL,
            by = list(dt$K, dt$L),
            FUN = mean))
        colnames(diffMeansByL) <- c("K", "L", "meanperpdiffL")
        diffMeansByL$K <- as.factor(diffMeansByL$K)
        diffMeansByL$L <- as.factor(diffMeansByL$L)
        diffMeansByL <- .completeRPCMeans(diffMeansByL)
        diffMeansByL$spline <- .smoothRPCLine(diffMeansByL$meanperpdiffL)
        
        plot <- ggplot2::ggplot(dt[!is.na(perpdiffL), ],
            ggplot2::aes(x = .data$L, y = .data$perpdiffL)) +
            ggplot2::geom_jitter(height = 0, width = 0.1,
                color = "grey", alpha = alpha) +
            ggplot2::scale_color_manual(name = "K", values = "black") +
            ggplot2::geom_path(
                data = diffMeansByL,
                ggplot2::aes(
                    x = .data$L, y = .data$spline,
                    group = .data$K, color = .data$K),
                linewidth = 1) +
            ggplot2::ylab("Rate of perplexity change") +
            ggplot2::xlab("L") +
            ggplot2::scale_x_discrete(
                breaks = .rpcBreaks(dt$L, dt$perpdiffL, sep)) +
            ggplot2::theme_bw() +
            ggplot2::theme(panel.grid.major = ggplot2::element_blank(),
                panel.grid.minor = ggplot2::element_blank())
    } else {
        stop("Only one combination of K and L is available. Perplexity",
            " differences need at least two.")
    }

    return(plot)
}


.plotRPCC <- function(celdaList, sep, alpha) {
    K <- perpdiffK <- meanperpdiffK <- NULL # fix check note
    if (!all(c("K") %in% colnames(runParams(celdaList)))) {
        stop("runParams(celdaList) needs the column K.")
    }
    if (length(celdaPerplexity(celdaList)) == 0) {
        stop(
            "No perplexity measurements available. First run",
            " 'resamplePerplexity' with celdaList object."
        )
    }

    ix1 <- rep(seq(nrow(celdaPerplexity(celdaList))),
        each = ncol(celdaPerplexity(celdaList)))
    ix2 <- rep(seq(ncol(celdaPerplexity(celdaList))),
        nrow(celdaPerplexity(celdaList)))
    dt <- data.table::data.table(runParams(celdaList)[ix1, ],
        perplexity = celdaPerplexity(celdaList)[cbind(ix1, ix2)])
    dt$K <- as.factor(dt$K)

    if (nlevels(dt$K) > 1) {
        for (i in seq(2, nlevels(dt$K))) {
            p1 <- dt[K == levels(dt$K)[i - 1], perplexity]
            p2 <- dt[K == levels(dt$K)[i], perplexity]
            dt[K == levels(dt$K)[i], "perpdiffK"] <- p2 - p1
        }

        diffMeansByK <- data.table::data.table(stats::aggregate(dt$perpdiffK,
            by = list(dt$K),
            FUN = mean))
        colnames(diffMeansByK) <- c("K", "meanperpdiffK")
        diffMeansByK$K <- as.factor(diffMeansByK$K)
        diffMeansByK <- .completeRPCMeans(diffMeansByK)
        diffMeansByK$spline <- .smoothRPCLine(diffMeansByK$meanperpdiffK)
        
        plot <- ggplot2::ggplot(dt[!is.na(perpdiffK), ],
            ggplot2::aes(x = .data$K,
                y = .data$perpdiffK)) +
            ggplot2::geom_jitter(height = 0, width = 0.1,
                color = "grey", alpha = alpha) +
            ggplot2::geom_path(data = diffMeansByK,
                ggplot2::aes(x = .data$K, y = .data$spline, group = 1),
                linewidth = 1) +
            ggplot2::ylab("Perplexity difference compared to previous K") +
            ggplot2::xlab("K") +
            ggplot2::scale_x_discrete(
                breaks = .rpcBreaks(dt$K, dt$perpdiffK, sep)) +
            ggplot2::theme_bw() +
            ggplot2::theme(panel.grid.major = ggplot2::element_blank(),
                panel.grid.minor = ggplot2::element_blank())
    } else {
        stop("Only one unique K value is available. Perplexity",
            " differences need at least two.")
    }
    return(plot)
}


.plotRPCG <- function(celdaList, sep, alpha) {
    L <- perpdiffL <- meanperpdiffL <- NULL # fix check note
    if (!all(c("L") %in% colnames(runParams(celdaList)))) {
        stop("runParams(celdaList) needs the column L.")
    }
    if (length(celdaPerplexity(celdaList)) == 0) {
        stop(
            "No perplexity measurements available. First run",
            " 'resamplePerplexity' with celdaList object."
        )
    }

    ix1 <- rep(seq(nrow(celdaPerplexity(celdaList))),
        each = ncol(celdaPerplexity(celdaList)))
    ix2 <- rep(seq(ncol(celdaPerplexity(celdaList))),
        nrow(celdaPerplexity(celdaList)))
    dt <- data.table::data.table(runParams(celdaList)[ix1, ],
        perplexity = celdaPerplexity(celdaList)[cbind(ix1, ix2)])
    dt$L <- as.factor(dt$L)

    if (nlevels(dt$L) > 1) {
        for (i in seq(2, nlevels(dt$L))) {
            p1 <- dt[L == levels(dt$L)[i - 1], perplexity]
            p2 <- dt[L == levels(dt$L)[i], perplexity]
            dt[L == levels(dt$L)[i], "perpdiffL"] <- p2 - p1
        }

        diffMeansByL <- data.table::data.table(stats::aggregate(dt$perpdiffL,
            by = list(dt$L),
            FUN = mean))
        colnames(diffMeansByL) <- c("L", "meanperpdiffL")
        diffMeansByL$L <- as.factor(diffMeansByL$L)
        diffMeansByL <- .completeRPCMeans(diffMeansByL)
        diffMeansByL$spline <- .smoothRPCLine(diffMeansByL$meanperpdiffL)
        
        plot <- ggplot2::ggplot(dt[!is.na(perpdiffL), ],
            ggplot2::aes(x = .data$L,
                y = .data$perpdiffL)) +
            ggplot2::geom_jitter(height = 0, width = 0.1,
                color = "grey", alpha = alpha) +
            ggplot2::geom_path(data = diffMeansByL,
                ggplot2::aes(x = .data$L, y = .data$spline, group = 1),
                linewidth = 1) +
            ggplot2::ylab("Perplexity difference compared to previous L") +
            ggplot2::xlab("L") +
            ggplot2::scale_x_discrete(
                breaks = .rpcBreaks(dt$L, dt$perpdiffL, sep)) +
            ggplot2::theme_bw() +
            ggplot2::theme(panel.grid.major = ggplot2::element_blank(),
                panel.grid.minor = ggplot2::element_blank())
    } else {
        stop("Only one unique L value is available. Perplexity",
            " differences need at least two.")
    }
    return(plot)
}
