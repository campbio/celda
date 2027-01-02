# Gene set enrichment, without using the Enrichr website
library(celda)
context("Testing geneSetEnrich")

data(sceCeldaCG, envir = environment())
data(celdaCGSim, envir = environment())
data(celdaCGMod, envir = environment())

enrichrAddress <- "https://maayanlab.cloud/Enrichr/"

# Start without enrichR attached and with its options unset, apart from the
# address, and undo what attaching it changes at the end
.localEnrichR <- function(address = NULL, env = parent.frame()) {
  withr::local_options(
    enrichR.base.address = address,
    enrichR.live = NULL,
    enrichR.quiet = NULL,
    .local_envir = env
  )
  detachEnrichR <- function() {
    if ("package:enrichR" %in% search()) {
      detach("package:enrichR", character.only = TRUE)
    }
  }
  detachEnrichR()
  withr::defer(detachEnrichR(), envir = env)
}

# A replacement for enrichR::enrichr() with one term below the FDR cutoff. Its
# name has the address that enrichr() would use.
.fakeEnrichr <- function(genes, databases, ...) {
  address <- getOption("enrichR.base.address", "no address")
  lapply(databases, function(database) {
    data.frame(
      Term = paste(c("low", "high"), database, address),
      Adjusted.P.value = c(0.01, 0.5)
    )
  })
}

test_that("geneSetEnrich doesn't attach enrichR or change options (#515)", {
  .localEnrichR()
  local_mocked_bindings(enrichr = .fakeEnrichr, .package = "enrichR")
  attached <- search()

  res <- geneSetEnrich(sceCeldaCG, databases = c("A", "B"))
  expect_identical(search(), attached)
  expect_null(getOption("enrichR.base.address"))
  expect_null(getOption("enrichR.live"))
  expect_null(getOption("enrichR.quiet"))
  expect_length(res, 10)
  expect_identical(res[[1]], paste("low", c("A", "B"), enrichrAddress))
})

test_that("geneSetEnrich for a matrix works without enrichR attached (#515)", {
  .localEnrichR()
  local_mocked_bindings(enrichr = .fakeEnrichr, .package = "enrichR")

  res <- geneSetEnrich(celdaCGSim$counts, celdaCGMod, databases = "A")
  expect_length(res, params(celdaCGMod)$L)
  expect_identical(res[[1]], paste("low A", enrichrAddress))
})

test_that("geneSetEnrich keeps an Enrichr site chosen by the user (#515)", {
  site <- "https://maayanlab.cloud/FlyEnrichr/"
  .localEnrichR(site)
  local_mocked_bindings(enrichr = .fakeEnrichr, .package = "enrichR")

  res <- geneSetEnrich(sceCeldaCG, databases = "A")
  expect_identical(res[[1]], paste("low A", site))
  res <- geneSetEnrich(celdaCGSim$counts, celdaCGMod, databases = "A")
  expect_identical(res[[1]], paste("low A", site))
})

test_that("geneSetEnrich gives a clear error without databases (#515)", {
  .localEnrichR()
  local_mocked_bindings(enrichr = .fakeEnrichr, .package = "enrichR")

  expect_error(
    geneSetEnrich(sceCeldaCG),
    "^argument \"databases\" is missing, with no default$"
  )
  expect_error(
    geneSetEnrich(celdaCGSim$counts, celdaCGMod, databases = NULL),
    "'databases' must name at least one Enrichr database.",
    fixed = TRUE
  )
})

test_that("geneSetEnrich gives a clear error for a bad reply (#515)", {
  .localEnrichR()
  local_mocked_bindings(
    enrichr = function(...) stop("line 9 did not have 2 elements"),
    .package = "enrichR"
  )

  expect_error(
    geneSetEnrich(sceCeldaCG, databases = "A"),
    "The Enrichr query for module 1 failed: line 9 did not have 2 elements",
    fixed = TRUE
  )
})

# .fakeEnrichr() that stops without genes and doesn't know the database "typo"
.strictEnrichr <- function(genes, databases, ...) {
  if (length(genes) < 1) {
    stop("No genes have been given")
  }
  tables <- .fakeEnrichr(genes, databases)
  tables[databases == "typo"] <- list(
    data.frame(Term = logical(0), Adjusted.P.value = logical(0))
  )
  tables
}

test_that("geneSetEnrich skips a module without genes (#574)", {
  .localEnrichR()
  local_mocked_bindings(enrichr = .strictEnrichr, .package = "enrichR")
  altExp <- SingleCellExperiment::altExp(sceCeldaCG)
  rowData <- SummarizedExperiment::rowData(altExp)
  modules <- as.integer(as.character(rowData$celda_feature_module))
  modules[modules == 2] <- 1L
  SummarizedExperiment::rowData(altExp)$celda_feature_module <-
    factor(modules, levels = 1:10)
  SingleCellExperiment::altExp(sceCeldaCG) <- altExp

  res <- NULL
  expect_no_error(res <- geneSetEnrich(sceCeldaCG, databases = "A"))
  expect_length(res, 10)
  expect_identical(res[[2]], character(0))
  expect_identical(res[[3]], paste("low A", enrichrAddress))
})

test_that("geneSetEnrich warns about a database without terms (#574)", {
  .localEnrichR()
  local_mocked_bindings(enrichr = .strictEnrichr, .package = "enrichR")
  expect_warning(
    res <- geneSetEnrich(sceCeldaCG, databases = c("A", "typo")),
    "Enrichr returned no terms for any module from: 'typo'.",
    fixed = TRUE
  )
  expect_identical(res[[1]], paste("low A", enrichrAddress))
  # A repeated name is given once
  typos <- c("typo", "typo")
  expect_warning(
    res <- geneSetEnrich(celdaCGSim$counts, celdaCGMod, databases = typos),
    paste("from: 'typo'. Check the names in 'databases' with listEnrichrDbs(),",
          "after loading enrichR with library(enrichR)"),
    fixed = TRUE
  )
  expect_identical(res[[1]], character(0))
  expect_no_warning(geneSetEnrich(sceCeldaCG, databases = "A"))
  # Terms above the FDR cutoff aren't a problem with the name
  expect_no_warning(geneSetEnrich(sceCeldaCG, databases = "A", fdr = 0))

  # Terms for one module are enough
  firstGene <- rownames(sceCeldaCG)[celdaModules(sceCeldaCG) == 1][1]
  local_mocked_bindings(
    enrichr = function(genes, databases, ...) {
      known <- if (firstGene %in% genes) "A" else "typo"
      .strictEnrichr(genes, rep(known, length(databases)))
    },
    .package = "enrichR"
  )
  expect_no_warning(res <- geneSetEnrich(sceCeldaCG, databases = "B"))
  expect_identical(lengths(res), c(1L, rep(0L, 9)))
})
