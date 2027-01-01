# Report functions
library(celda)
context("Testing the HTML reports")

data(sceCeldaCG, envir = environment())

test_that("The reports name missing packages before rendering (#516)", {
  skip_if_not_installed("rmarkdown")
  requirePackage <- base::requireNamespace
  local_mocked_bindings(
    requireNamespace = function(package, ...) {
      !package %in% c("singleCellTK", "kableExtra") &&
        requirePackage(package, ...)
    },
    .package = "base"
  )
  local_mocked_bindings(
    render = function(...) stop("rendering started"),
    .package = "rmarkdown"
  )
  folder <- withr::local_tempdir()

  expect_error(
    reportCeldaCGPlotResults(sceCeldaCG, "celda_UMAP", output_dir = folder),
    "not installed: 'singleCellTK', 'kableExtra'. Install them with",
    fixed = TRUE
  )
  # The run report has no kableExtra tables
  expect_error(
    reportCeldaCGRun(sceCeldaCG, L = 10, K = 5, output_dir = folder),
    "BiocManager::install(c('singleCellTK'))",
    fixed = TRUE
  )
})


# Path to a report template
.template <- function(name) {
  system.file("rmarkdown", name, package = "celda")
}

# Lines of R code in a template
.templateCode <- function(name, documentation = 0) {
  code <- withr::local_tempfile(fileext = ".R")
  # Values for the chunk options
  options <- list2env(list(
    showSetup = FALSE,
    showSession = FALSE,
    params = list(showSetup = FALSE)
  ))
  knitr::purl(
    .template(name),
    output = code,
    quiet = TRUE,
    documentation = documentation,
    envir = options
  )
  readLines(code)
}

# Calls to exported celda functions in the code of a template
.celdaCalls <- function(name) {

  calls <- list()
  findCalls <- function(x) {
    if (!is.call(x)) {
      return(invisible(NULL))
    }
    exports <- getNamespaceExports("celda")
    if (is.name(x[[1]]) && as.character(x[[1]]) %in% exports) {
      calls[[length(calls) + 1]] <<- x
    }
    lapply(as.list(x), findCalls)
  }
  lapply(parse(text = .templateCode(name)), findCalls)
  calls
}

test_that("The templates pass their settings to every celda function (#469)", {
  skip_if_not_installed("knitr")
  settings <- c("altExpName", "useAssay", "reducedDimName", "exactMatch")

  for (name in c("CeldaCG_PlotResults.Rmd", "CeldaCG_Run.Rmd")) {
    calls <- .celdaCalls(name)
    expect_gt(length(calls), 5)
    for (call in calls) {
      # Plots of coordinates given as vectors have no such settings
      if ("dim1" %in% names(call)) next
      fun <- as.character(call[[1]])
      accepted <- names(formals(getExportedValue("celda", fun)))
      for (setting in intersect(settings, accepted)) {
        expect_identical(
          call[[setting]],
          as.name(setting),
          info = paste0(name, ": ", setting, " in ", fun, "()")
        )
      }
    }
  }
})

test_that("The templates read exactly the parameters in their header (#469)", {
  skip_if_not_installed("rmarkdown")
  for (name in c("CeldaCG_PlotResults.Rmd", "CeldaCG_Run.Rmd")) {
    text <- paste(readLines(.template(name)), collapse = "\n")
    used <- regmatches(text, gregexpr("(?<=params\\$)\\w+", text, perl = TRUE))
    header <- rmarkdown::yaml_front_matter(.template(name))$params
    expect_setequal(used[[1]], names(header))
  }
})

# The templates attach packages. Detach them again at the end of the test.
.localSearch <- function(env = parent.frame()) {
  attached <- search()
  withr::defer({
    for (package in setdiff(search(), attached)) {
      detach(package, character.only = TRUE)
    }
  }, envir = env)
}

test_that("The results report needs the assay in 'sce' for features (#469)", {
  skip_if_not_installed("knitr")
  .localSearch()
  chunkOptions <- knitr::opts_chunk$get()
  withr::defer(knitr::opts_chunk$restore(chunkOptions))

  # Code of the first chunk, which checks the parameters
  code <- .templateCode("CeldaCG_PlotResults.Rmd", documentation = 1)
  chunks <- grep("^## ----", code)
  setup <- parse(text = code[seq(chunks[1], chunks[2] - 1)])
  runSetup <- function(...) {
    params <- utils::modifyList(
      list(
        sce = sceCeldaCG,
        altExpName = "featureSubset",
        useAssay = "counts",
        features = "Gene_1"
      ),
      list(...)
    )
    env <- list2env(list(params = params), parent = globalenv())
    suppressWarnings(suppressMessages(eval(setup, env)))
  }

  # An assay that only the altExp has
  sce <- sceCeldaCG
  altExp <- SingleCellExperiment::altExp(sce)
  SummarizedExperiment::assay(altExp, "other") <-
    SummarizedExperiment::assay(altExp, "counts")
  SingleCellExperiment::altExp(sce) <- altExp

  expect_error(
    runSetup(sce = sce, useAssay = "other"),
    "The assay 'other' was not found in 'sce'",
    fixed = TRUE
  )
  expect_no_error(runSetup(sce = sce, useAssay = "other", features = NULL))
  expect_no_error(runSetup())
})

# Rendering needs packages that may be missing
.skipIfNoRender <- function(packages = NULL, env = parent.frame()) {
  for (package in c("rmarkdown", "knitr", "singleCellTK", packages)) {
    testthat::skip_if_not_installed(package)
  }
  testthat::skip_if_not(rmarkdown::pandoc_available(), "pandoc not available")
  .localSearch(env)
}

# Evaluate without the progress output of rmarkdown::render()
.quietly <- function(expr) {
  utils::capture.output(res <- suppressMessages(expr))
  res
}

# A small object in which no name is a default of the celda functions
.namedSce <- function() {
  sim <- simulateCells(
    "celda_CG", S = 2, K = 3, L = 4, G = 60, CRange = c(30, 40)
  )
  counts <- SummarizedExperiment::assay(sim, "counts")
  sce <- SingleCellExperiment::SingleCellExperiment(list(raw = counts))
  SummarizedExperiment::rowData(sce)$symbol <- sub("Gene", "Sym", rownames(sce))
  sce$batch <- rep(c("a", "b"), length.out = ncol(sce))
  sce
}

test_that("The results report renders with names that aren't defaults (#469)", {
  .skipIfNoRender("kableExtra")
  folder <- withr::local_tempdir()
  sce <- .namedSce()
  sce <- selectFeatures(sce, 1, 1, useAssay = "raw", altExpName = "subset")
  sce <- celda_CG(
    sce,
    useAssay = "raw",
    altExpName = "subset",
    K = 3,
    L = 4,
    maxIter = 2,
    nchains = 1,
    verbose = FALSE
  )
  altExp <- SingleCellExperiment::altExp(sce, "subset")
  embedding <- matrix(seq_len(2 * ncol(sce)), ncol = 2)
  dimnames(embedding) <- list(colnames(sce), c("D1", "D2"))
  SingleCellExperiment::reducedDim(altExp, "other") <- embedding
  SingleCellExperiment::altExp(sce, "subset") <- altExp

  expect_no_error(.quietly(reportCeldaCGPlotResults(
    sce,
    reducedDimName = "other",
    features = "ym_1$",
    displayName = "symbol",
    altExpName = "subset",
    useAssay = "raw",
    exactMatch = FALSE,
    cellAnnotLabel = "batch",
    output_dir = folder
  )))
  expect_true(file.exists(file.path(folder, "CeldaCG_ResultReport.html")))
})

test_that("The run report renders with names that aren't defaults (#469)", {
  .skipIfNoRender()
  folder <- withr::local_tempdir()
  sce <- .namedSce()
  res <- sce

  expect_no_error(res <- .quietly(reportCeldaCGRun(
    sce,
    L = 4,
    K = 3,
    sampleLabel = sce$batch,
    altExpName = "subset",
    useAssay = "raw",
    initialL = 3,
    maxL = 8,
    initialK = 2,
    maxK = 7,
    output_dir = folder
  )))
  expect_identical(SingleCellExperiment::altExpNames(res), "subset")
  fitted <- SummarizedExperiment::colData(
    SingleCellExperiment::altExp(res, "subset")
  )
  expect_identical(as.character(fitted$celda_sample_label), sce$batch)
})
