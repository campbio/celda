#' @title Generate an HTML report for celda_CG
#' @name reportceldaCG
#' @description \code{reportCeldaCGRun} will run \link{recursiveSplitModule} and
#'   \link{recursiveSplitCell} to find the number of modules (\code{L}) and the
#'   number of cell populations (\code{K}). A final \link{celda_CG} model will
#'   be selected from \link{recursiveSplitCell}. After a \link{celda_CG} model
#'   has been fit, \code{reportCeldaCGPlotResults} can be used to create an HTML
#'   report for visualization and exploration of the \link{celda_CG} model
#'   results. Both reports require the packages \code{singleCellTK},
#'   \code{rmarkdown} and \code{knitr}, and \code{reportCeldaCGPlotResults}
#'   also requires \code{kableExtra}.
#' @param sce A \link[SingleCellExperiment:SingleCellExperiment-class]{SingleCellExperiment} with the matrix located in
#'   the assay slot under \code{useAssay}. Rows represent features and columns
#'   represent cells.
#' @param L Integer. Final number of feature modules. See \code{celda_CG} for
#'   more information.
#' @param K Integer. Final number of cell populations. See \code{celda_CG} for
#'   more information.
#' @param sampleLabel Vector or factor. Denotes the sample label for each cell
#'   (column) in the count matrix. Can't contain NA. Unused factor levels are
#'   ignored.
#' @param altExpName The name for the \link[SingleCellExperiment]{altExp} slot to use. Default
#'   \code{"featureSubset"}.
#' @param useAssay A string specifying which
#'   \link[SummarizedExperiment]{assay} slot to use. If \code{features} is
#'   given, \code{sce} must have this assay as well as
#'   \code{altExp(sce, altExpName)}. Default \code{"counts"}.
#' @param initialL Integer. Minimum number of modules to try. See
#'   \link{recursiveSplitModule} for more information. Defailt \code{10}.
#' @param maxL Integer. Maximum number of modules to try. See
#'   \link{recursiveSplitModule} for more information. Default \code{150}.
#' @param initialK Integer. Initial number of cell populations to try.
#' @param maxK Integer. Maximum number of cell populations to try.
#' @param minCell Integer. Minimum number of cells required for feature
#'   selection. See \link{selectFeatures} for more information. Default
#'   \code{3}.
#' @param minCount Integer. Minimum number of counts required for feature
#'   selection. See \link{selectFeatures} for more information. Default
#'   \code{3}.
#' @param maxFeatures Integer. Maximum number of features to include. If the
#'   number of features after filtering for \code{minCell} and \code{minCount}
#'   are greater than \code{maxFeatures}, then Seurat's VST function is used to
#'   select the most variable of these features. Default \code{5000}.
#' @param reducedDimName Character. Name of the reduced dimensional object to be
#'   used in 2-D scatter plots throughout the report. Default \code{celda_UMAP}.
#' @param features Character vector.  Expression of these features will be
#'   displayed on a reduced dimensional plot defined by \code{reducedDimName}.
#'   If \code{NULL}, then no plotting of features on a reduced dimensinoal plot
#'   will be performed. Default \code{NULL}.
#' @param displayName Character. The name to use for display in scatter plots
#'   and heatmaps. If \code{NULL}, then the rownames of the \code{sce} object
#'   will be used. This can also be set to the name of a column in the row data
#'   of \code{altExp(sce, altExpName)}. If \code{features} is given, the row
#'   data of \code{sce} must have this column too. Default \code{NULL}.
#' @param cellAnnot Character vector. The cell-level annotations to display on
#'   the reduced dimensional plot. These variables should be present in the
#'   column data of \code{altExp(sce, altExpName)}. Default \code{NULL}.
#' @param cellAnnotLabel Character vector. Additional cell-level annotations
#'   to display on the reduced dimensional plot. Variables will be treated
#'   as categorial and labels for each group will be placed on the plot.
#'   These variables should be present in the column data of
#'   \code{altExp(sce, altExpName)}. Default \code{NULL}.
#' @param exactMatch Boolean. Whether to only identify exact matches or to
#'   identify partial matches using \code{\link{grep}}. With partial matching,
#'   the first match of each feature is displayed. Default \code{TRUE}.
#' @param moduleFilePrefix Character. The features in each module will be
#' written to a a csv file starting with this name. If \code{NULL}, then no
#' file will be written. Default \code{"module_features"}.
#' @param output_file Character. Prefix of the html file. Default
#'   \code{"CeldaCG_ResultReport"}.
#' @param output_sce_prefix Character. The \code{sce} object with
#'   \code{celda_CG} results will be saved to an \code{.rds} file starting with
#'   this prefix. If \code{NULL}, then the object will not be saved. Default
#'   \code{celda_cg}.
#' @param output_dir Character. Path to save the html file. The folder will be
#'   created if it does not exist. Default \code{.}.
#' @param pdf Boolean. Whether to create PDF versions of each plot in addition
#'   to PNGs. If \code{TRUE}, then the plots are kept in a folder named after
#'   \code{output_file}, ending in \code{_figures}. Default \code{FALSE}.
#' @param showSetup Boolean. Whether to show the setup code at the beginning.
#'   Default \code{TRUE}.
#' @param showSession Boolean. Whether to show the session information at the
#'   end. Default \code{TRUE}.
#' @return Both functions create an .html file. \code{reportCeldaCGRun} returns
#'   the \code{sce} object with the final \link{celda_CG} model invisibly.
#'   \code{reportCeldaCGPlotResults} returns the path of the .html file.
#' @rdname reportceldaCG
#' @examples
#' data(sceCeldaCG)
#' \dontrun{
#' library(SingleCellExperiment)
#' sceCeldaCG$sum <- colSums(counts(sceCeldaCG))
#' rowData(sceCeldaCG)$rownames <- rownames(sceCeldaCG)
#' sceCeldaCG <- reportCeldaCGRun(sceCeldaCG,
#'     initialL = 5, maxL = 20, initialK = 5,
#'     maxK = 20, L = 10, K = 5)
#' reportCeldaCGPlotResults(sce = sceCeldaCG,
#'     reducedDimName = "celda_UMAP",
#'     features = c("Gene_1", "Gene_100"),
#'     displayName = "rownames",
#'     cellAnnot="sum")
#' }
NULL

#' @rdname reportceldaCG
#' @export
reportCeldaCGRun <-
  function(sce,
           L,
           K,
           sampleLabel = NULL,
           altExpName = "featureSubset",
           useAssay = "counts",
           initialL = 10,
           maxL = 150,
           initialK = 5,
           maxK = 50,
           minCell = 3,
           minCount = 3,
           maxFeatures = 5000,
           output_file = "CeldaCG_RunReport",
           output_sce_prefix = "celda_cg",
           output_dir = ".",
           pdf = FALSE,
           showSession = TRUE) {
    .requireReportPackages(c("rmarkdown", "knitr", "singleCellTK"))

    folder <- .reportFolder(output_dir)
    sceFile <- NULL
    if (!is.null(output_sce_prefix)) {
      sceFile <- file.path(folder, paste0(output_sce_prefix, ".rds"))
    }
    # The template leaves the final object here
    renderEnv <- new.env(parent = globalenv())

    rmarkdown::render(
      system.file("rmarkdown/CeldaCG_Run.Rmd", package = "celda"),
      params = list(
        sce = sce,
        L = L,
        K = K,
        sampleLabel = sampleLabel,
        altExpName = altExpName,
        useAssay = useAssay,
        initialL = initialL,
        maxL = maxL,
        initialK = initialK,
        maxK = maxK,
        minCell = minCell,
        minCount = minCount,
        maxFeatures = maxFeatures,
        sceFile = sceFile,
        pdf = isTRUE(pdf),
        figPath = .reportFigPath(folder, output_file, "CeldaCG_Run"),
        showSession = isTRUE(showSession)
      ),
      output_file = output_file,
      output_dir = folder,
      intermediates_dir = folder,
      knit_root_dir = folder,
      envir = renderEnv
    )

    if (is.null(output_sce_prefix)) {
      invisible(renderEnv$sce)
    } else {
      if (file.exists(sceFile)) {
        sce <- readRDS(sceFile)
        invisible(sce)
      } else {
        warning(
          "The file '",
          sceFile,
        "' could not be found. The SCE with celda_CG results was not reloaded."
        )
      }
    }
  }




#' @rdname reportceldaCG
#' @export
reportCeldaCGPlotResults <-
  function(sce,
           reducedDimName,
           features = NULL,
           displayName = NULL,
           altExpName = "featureSubset",
           useAssay = "counts",
           cellAnnot = NULL,
           cellAnnotLabel = NULL,
           exactMatch = TRUE,
           moduleFilePrefix = "module_features",
           output_file = "CeldaCG_ResultReport",
           output_dir = ".",
           pdf = FALSE,
           showSetup = TRUE,
           showSession = TRUE) {
    .requireReportPackages(
      c("rmarkdown", "knitr", "singleCellTK", "kableExtra")
    )

    folder <- .reportFolder(output_dir)
    moduleFileName <- NULL
    if (!is.null(moduleFilePrefix)) {
      moduleFileName <-
        file.path(folder, paste0(moduleFilePrefix, ".csv"))
    }

    rmarkdown::render(
      system.file("rmarkdown/CeldaCG_PlotResults.Rmd", package = "celda"),
      params = list(
        sce = sce,
        altExpName = altExpName,
        useAssay = useAssay,
        reducedDimName = reducedDimName,
        features = features,
        displayName = displayName,
        cellAnnot = cellAnnot,
        cellAnnotLabel = cellAnnotLabel,
        exactMatch = isTRUE(exactMatch),
        moduleFileName = moduleFileName,
        pdf = isTRUE(pdf),
        figPath = .reportFigPath(folder, output_file, "CeldaCG_PlotResults"),
        showSetup = isTRUE(showSetup),
        showSession = isTRUE(showSession)
      ),
      output_file = output_file,
      output_dir = folder,
      intermediates_dir = folder,
      knit_root_dir = folder
    )
  }


# Stop before rendering when a package that the report uses is missing.
.requireReportPackages <- function(packages) {
  installed <- vapply(packages, requireNamespace, logical(1), quietly = TRUE)
  if (!all(installed)) {
    missing <- paste0("'", packages[!installed], "'", collapse = ", ")
    stop("This report needs packages that are not installed: ", missing,
         ". Install them with BiocManager::install(c(", missing, ")).",
         call. = FALSE)
  }
  invisible(TRUE)
}


# Create the output folder if needed, and return its absolute path.
.reportFolder <- function(folder) {
  if (!dir.exists(folder)) {
    dir.create(folder, recursive = TRUE)
  }
  normalizePath(folder, mustWork = TRUE)
}


# Folder in which a report keeps its figures when PDFs are requested. It has
# the name of the report file without .html. Without a name, render() uses the
# one of the template.
.reportFigPath <- function(folder, reportFile, template) {
  if (is.null(reportFile)) {
    reportFile <- template
  }
  name <- sub("[.]html?$", "", basename(reportFile), ignore.case = TRUE)
  file.path(folder, paste0(name, "_figures"), "")
}
