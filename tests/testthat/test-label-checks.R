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

# Each log-likelihood function stops on the label 'bad'
expectLabelErrors <- function(counts, bad) {
  problem <- if (is.na(bad)) "is NA" else "is not a whole number from 1 to"
  clusterMessage <- paste("A cell cluster label", problem)
  moduleMessage <- paste("A feature module label", problem)
  s <- rep(1, 4)
  z <- c(1, 2, 1, 2)
  badZ <- c(1, 2, bad, 2)
  badY <- c(1, 2, bad)
  expect_error(.logLikelihoodcelda_C(counts, s, badZ, 2, 1, 1),
    regexp = clusterMessage
  )
  expect_error(.logLikelihoodcelda_G(counts, badY, 2, 1, 1, 1),
    regexp = moduleMessage
  )
  expect_error(
    .logLikelihoodcelda_CG(counts, s, z, badY, 2, 2, 1, 1, 1, 1),
    regexp = moduleMessage
  )
}

test_that("labels that are NA or not whole numbers from 1 stop (#473)", {
  for (bad in list(NA, 0, -1, 1.5)) {
    expectLabelErrors(countForms(tinyCounts)$integer, bad)
  }
  for (bad in list(NA, 0, -1)) {
    expectLabelErrors(countForms(tinyCounts)$sparse, bad)
  }
  # The sparse code cut 1.5 to 1, so this gave a result
  expect_error(
    .logLikelihoodcelda_C(
      countForms(tinyCounts)$sparse, rep(1, 4), c(1, 2, 1.5, 2), 2, 1, 1
    ),
    regexp = "A cell cluster label is not a whole number from 1 to K."
  )
})

# 'sce' with the counts in the given form and some NA labels
withNaLabels <- function(sce, form, rows = FALSE) {
  results <- altExp(sce)
  counts(results) <- countForms(counts(results))[[form]]
  altExp(sce) <- results
  if (rows) {
    celdaModules(sce)[1:5] <- NA
  } else {
    celdaClusters(sce)[1:5] <- NA
  }
  sce
}
labelUsers <- list(
  factorizeMatrix = factorizeMatrix, perplexity = perplexity,
  clusterProbability = clusterProbability, logLikelihood = logLikelihood,
  celdaHeatmap = celdaHeatmap
)

test_that("functions for fitted objects name an NA label (#473)", {
  data(sceCeldaCG, package = "celda", envir = environment())
  for (form in c("integer", "sparse")) {
    for (fun in labelUsers) {
      expect_error(fun(withNaLabels(sceCeldaCG, form)),
        regexp = "A cell cluster label is NA"
      )
      expect_error(fun(withNaLabels(sceCeldaCG, form, rows = TRUE)),
        regexp = "A feature module label is NA"
      )
    }
  }
})

test_that("functions for model objects name an NA label (#473)", {
  data(celdaCGMod, celdaCGSim, package = "celda", envir = environment())
  # Keep integer counts, so that they match the checksum in the model
  noZ <- celdaCGMod
  noZ@clusters$z[1:3] <- NA
  noY <- celdaCGMod
  noY@clusters$y[1:3] <- NA
  for (fun in labelUsers[c("factorizeMatrix", "perplexity", "logLikelihood")]) {
    expect_error(fun(celdaCGSim$counts, noZ),
      regexp = "A cell cluster label is NA"
    )
    expect_error(fun(celdaCGSim$counts, noY),
      regexp = "A feature module label is NA"
    )
  }
})

# Before the fix these ended the R session, so they couldn't fail here
test_that("bad labels don't crash R (#473)", {
  for (bad in list(NA, 0, -1, 1.5)) {
    expectLabelErrors(countForms(tinyCounts)$double, bad)
  }
  expectLabelErrors(countForms(tinyCounts)$sparse, 1.5)
  data(sceCeldaCG, package = "celda", envir = environment())
  for (fun in labelUsers) {
    expect_error(fun(withNaLabels(sceCeldaCG, "double")),
      regexp = "A cell cluster label is NA"
    )
  }
})
