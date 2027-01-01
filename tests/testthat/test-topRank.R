# topRank
library(celda)
library(SingleCellExperiment)
context("Testing topRank")

ranked <- matrix(c(3, 2, 1,
                   0, 0, 0,
                   1, 5, 2),
                 nrow = 3,
                 dimnames = list(paste0("g", 1:3), paste0("c", 1:3)))

test_that("topRank keeps names when a column has no values (#513)", {
  top <- topRank(ranked, n = 2)
  expect_identical(top$index, list(c1 = 1:2, c2 = NA_integer_, c3 = 2:3))
  expect_identical(top$names, list(c1 = c("g1", "g2"),
                                   c2 = NA_character_,
                                   c3 = c("g2", "g3")))
})

test_that("topRank always returns lists (#513)", {
  top <- topRank(ranked[, c(1, 3)], n = 1)
  expect_identical(top$index, list(c1 = 1L, c3 = 2L))
  expect_identical(top$names, list(c1 = "g1", c3 = "g2"))

  # Ranking rows, and a matrix without names
  top <- topRank(ranked, n = 1, margin = 1)
  expect_identical(top$index, list(g1 = 1L, g2 = 3L, g3 = 3L))
  expect_identical(top$names, list(g1 = "c1", g2 = "c3", g3 = "c3"))
  expect_identical(topRank(unname(ranked[, c(1, 3)]), n = 2),
                   list(index = list(1:2, 2:3), names = NULL))
})

# 'sce' with the features of module 2 moved to module 1. Module 2 is still a
# factor level, so it is an empty module.
.emptySecondModule <- function(sce) {
  modules <- celdaModules(sce)
  modules[modules == 2] <- 1
  rowData(altExp(sce))$celda_feature_module <- modules
  rowData(altExp(sce))$symbol <- paste0("symbol", rownames(altExp(sce)))
  sce
}

test_that("celdaHeatmap and featureModuleTable allow an empty module (#513)", {
  data(sceCeldaCG, sceCeldaG, envir = environment())
  for (sce in list(sceCeldaCG, sceCeldaG)) {
    sce <- .emptySecondModule(sce)
    features <- NULL
    plotWith <- function(counts, y, ...) {
      # The empty module adds no row
      expect_false(anyNA(rownames(counts)))
      expect_false(anyNA(y))
      features <<- split(rownames(counts), y)
    }
    expect_no_error(with_mocked_bindings(
      celdaHeatmap(sce, nfeatures = 3),
      plotHeatmap = plotWith, .package = "celda"
    ))
    shown <- NULL
    expect_no_error(shown <- celdaHeatmap(sce, nfeatures = 3))
    expect_s3_class(shown, "gtable")
    modules <- celdaModules(sce)
    # Every other module still has its own features
    expect_setequal(names(features), setdiff(levels(modules), "2"))
    for (module in names(features)) {
      expect_true(all(
        features[[module]] %in% rownames(altExp(sce))[modules == module]
      ))
    }

    for (displayName in list(NULL, "symbol")) {
      table <- NULL
      expect_no_error(
        table <- featureModuleTable(sce, displayName = displayName)
      )
      expected <- rownames(altExp(sce))
      if (!is.null(displayName)) {
        expected <- paste0("symbol", expected)
      }
      expect_true(all(table[, 2] == ""))
      expect_setequal(setdiff(table[, 3], ""), expected[modules == 3])
    }
  }
})

test_that("featureModuleTable writes commas to a .csv file (#575)", {
  data(sceCeldaCG, envir = environment())
  altExp <- SingleCellExperiment::altExp(sceCeldaCG)
  names <- paste0("a,", rownames(altExp), ' "x"')
  SummarizedExperiment::rowData(altExp)$symbol <- names
  SingleCellExperiment::altExp(sceCeldaCG) <- altExp
  table <- featureModuleTable(sceCeldaCG, displayName = "symbol")
  folder <- withr::local_tempdir()
  for (name in c("modules.csv", "modules.CSV")) {
    file <- file.path(folder, name)
    featureModuleTable(sceCeldaCG, displayName = "symbol", outputFile = file)
    shown <- NULL
    expect_no_error(shown <- as.matrix(utils::read.csv(file)))
    expect_equal(shown, table, ignore_attr = "dimnames")
  }
  # Other files are separated by tabs, as before
  file <- file.path(folder, "modules.txt")
  featureModuleTable(sceCeldaCG, outputFile = file)
  expected <- featureModuleTable(sceCeldaCG)
  expect_identical(
    readLines(file),
    c(paste(colnames(expected), collapse = "\t"),
      apply(expected, 1, paste, collapse = "\t"))
  )
})
