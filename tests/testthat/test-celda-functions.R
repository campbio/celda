# library(celda)
# context("Testing miscellaneous celda functions")
#
# data(celdaCGGridSearchRes)
# celdaCGSim <- simulateCells("celda_CG", K = 5, L = 10)
# modelCG <- celda_CG(
#     counts = celdaCGSim$counts,
#     sampleLabel = celdaCGSim$sampleLabel,
#     K = celdaCGSim$K,
#     L = celdaCGSim$L,
#     algorithm = "EM",
#     verbose = FALSE,
#     nchains = 1)
#
# factorized <- factorizeMatrix(celdaMod = modelCG, counts = celdaCGSim$counts)
#
# test_that(desc = "Testing compareCountMatrix with numeric matrix input", {
#     # Case from GitHub issue #137
#     counts <- celdaCGSim$counts
#     storage.mode(counts) <- "numeric"
#     expect_true(compareCountMatrix(counts, modelCG, errorOnMismatch = TRUE))
# })
#
# test_that(desc = "Testing appendCeldaList", {
#     expect_error(
#         appendCeldaList(celdaCGGridSearchRes, matrix(0)),
#         "Both parameters to appendCeldaList must be of class celdaList."
#     )
#     modifiedEgList <- celdaCGGridSearchRes
#     modifiedEgList@countChecksum <- "abcd12345"
#     expect_warning(
#         appendCeldaList(celdaCGGridSearchRes, modifiedEgList),
#         paste0("Provided lists have different countChecksums and may have",
#         " been generated from different count matrices. Using checksum",
#         " from first list..."))
#     expect_equal(length(celdaCGGridSearchRes@resList) * 2,
#         length(appendCeldaList(celdaCGGridSearchRes,
#             celdaCGGridSearchRes)@resList))
# })


# miscellaneous fxns
# functions used internally
test_that(desc = "Invoking error from distinctColors function", {
  expect_error(distinctColors(n = 3, hues = "xx"),
               paste0("Only color names listed in the 'color' function can be",
                      " used in 'hues'"))
})

test_that(desc = "Invoking error from sample labels function", {
  expect_error(.processSampleLabels("Sample_1", 5),
               paste0("'sampleLabel' must be the same length as the number",
                      " of columns in the 'counts' matrix."))
})

test_that(desc = "Invoking error from .logMessages function", {
  expect_error(.logMessages(date(), logfile = 5))
})

test_that(desc = paste0("miscellaneous distance fxns that are not directly",
                        " used within celda, but will be tested"), {
                          x <- data.frame(x = seq(2, 4), y = seq(1, 3))
                          expect_equal(class(.hellingerDist(x)), "dist")
                          expect_equal(class(.spearmanDist(x)), "dist")
                        })

test_that("retrieveFeatureIndex never matches an NA feature", {
  counts <- matrix(1:6, nrow = 3, dimnames = list(c("A", NA, "C"), NULL))
  expect_warning(
    idx <- retrieveFeatureIndex(c("A", NA), counts),
    regexp = "not present in 'x': NA"
  )
  expect_equal(idx, c(1L, NA))
  # Only the "not present" warning, not one about NA matching every row
  warnings <- capture_warnings(
    idx <- retrieveFeatureIndex(c("A", NA), counts, exactMatch = FALSE)
  )
  expect_length(warnings, 1)
  expect_match(warnings, "not present in 'x': NA")
  expect_equal(idx, c(1L, NA))
})

test_that("retrieveFeatureIndex needs 'by' to be a single string", {
  counts <- matrix(1:6, nrow = 3, dimnames = list(c("A", "B", "C"), NULL))
  expect_error(retrieveFeatureIndex("A", counts, by = c("rownames", "x")),
    regexp = "'by' must be a single character string"
  )
  expect_error(retrieveFeatureIndex("A", counts, by = NA),
    regexp = "'by' must be a single character string"
  )
})

# GitHub issue #488: sample labels with unused factor levels
test_that(".processSampleLabels drops unused levels and keeps their order", {
  label <- factor(c("C", "B", "C"), levels = c("A", "C", "B", "D"))
  expect_identical(
    .processSampleLabels(label, 3),
    factor(c("C", "B", "C"), levels = c("C", "B"))
  )
})

test_that(".processSampleLabels stops on NA labels", {
  expect_error(.processSampleLabels(c("A", NA, "B"), 3),
    regexp = "'sampleLabel' contains NA values"
  )
  expect_error(.processSampleLabels(factor(c("A", NA, "B")), 3),
    regexp = "'sampleLabel' contains NA values"
  )
  # addNA() makes NA a level, which anyNA() doesn't see in a factor
  expect_error(.processSampleLabels(addNA(factor(c("A", NA, "B"))), 3),
    regexp = "'sampleLabel' contains NA values"
  )
})

# GitHub issue #540: negative, NA and infinite counts
test_that(".validateCounts stops on NA, negative and infinite counts", {
  valid <- matrix(as.numeric(1:12), nrow = 3)
  bad <- list(
    list(value = NA, regexp = "'x' must not contain NA counts"),
    list(value = NaN, regexp = "'x' must not contain NA counts"),
    list(value = -1, regexp = "'x' must not contain negative counts"),
    # Makes the column sum zero, which must not hide the negative count
    list(value = -16, regexp = "'x' must not contain negative counts"),
    list(value = -Inf, regexp = "'x' must not contain negative counts"),
    list(value = Inf, regexp = "'x' must not contain infinite counts")
  )
  for (case in bad) {
    dense <- valid
    dense[2, 3] <- case$value
    expect_error(.validateCounts(dense), regexp = case$regexp)
    sparse <- as(dense, "CsparseMatrix")
    expect_error(.validateCounts(sparse), regexp = case$regexp)
  }
  integerNA <- matrix(1:12, nrow = 3)
  integerNA[2, 3] <- NA
  expect_error(.validateCounts(integerNA),
    regexp = "'x' must not contain NA counts"
  )
  expect_no_error(.validateCounts(valid))
  expect_no_error(.validateCounts(as(valid, "CsparseMatrix")))
})
