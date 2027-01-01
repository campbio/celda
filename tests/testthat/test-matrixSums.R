library(celda)
context("Testing error checking in C-level matrix sum functions")

## Test internal error checking
mat <- matrix(seq(5), ncol = 10, nrow = 10)
label1 <- rep(seq(2), each = 5)
label2 <- as.factor(seq(100))
label3 <- as.factor(label1)
label4 <- label3
label4[seq(2)] <- 2
label5 <- as.factor(rep(seq(5), each = 2))

test_that(desc = "Testing .rowSumByGroup", {
    expect_error(.Call("_rowSumByGroup", mat, label1))
    expect_error(.Call("_rowSumByGroup", mat, label2))
    res <- .Call("_rowSumByGroup", mat, label3)
    expect_true(all(res == rowsum(mat, label3)))
    res <- .rowSumByGroup(mat, label3, 2)
    expect_true(all(res == rowsum(mat, label3)))
})

test_that(desc = "Testing .rowSumByGroupChange", {
    res <- rowsum(mat, label3)
    expect_error(.Call("_rowSumByGroupChange", mat, res, label4, label1))
    expect_error(.Call("_rowSumByGroupChange", mat, res, label4, label2))
    expect_error(.Call("_rowSumByGroupChange", mat[-1, ], res, label4, label3))
    expect_error(.Call("_rowSumByGroupChange", mat[, -1], res, label4, label3))
    expect_error(.Call("_rowSumByGroupChange", mat, res, label4, label5))
    res2 <- .Call("_rowSumByGroupChange", mat, res, label4, label3)
    expect_true(all(res2 == rowsum(mat, label4)))
    res <- rowsum(mat, label3)
    res2 <- .rowSumByGroupChange(mat, res, label4, label3, 2)
    expect_true(all(res2 == rowsum(mat, label4)))
})

test_that(desc = "Testing .colSumByGroup", {
    expect_error(.Call("_colSumByGroup", mat, label1))
    expect_error(.Call("_colSumByGroup", mat, label2))
    res <- .Call("_colSumByGroup", mat, label3)
    expect_true(all(res == t(rowsum(t(mat), label3))))
    res <- .colSumByGroup(mat, label3, 2)
    expect_true(all(res == t(rowsum(t(mat), label3))))
})

test_that(desc = "Testing .colSumByGroupChange", {
    res <- t(rowsum(t(mat), label3))
    expect_error(.Call("_colSumByGroupChange", mat, res, label4, label1))
    expect_error(.Call("_colSumByGroupChange", mat, res, label4, label2))
    expect_error(.Call("_colSumByGroupChange", mat[, -1], res, label4, label3))
    expect_error(.Call("_colSumByGroupChange", mat, res, label4, label5))
    expect_error(.Call("_colSumByGroupChange", mat[-1, ], res, label4, label3))
    res2 <- .Call("_colSumByGroupChange", mat, res, label4, label3)
    expect_true(all(res2 == t(rowsum(t(mat), label4))))
    res <- t(rowsum(t(mat), label3))
    res2 <- .colSumByGroupChange(mat, res, label4, label3, 2)
    expect_true(all(res2 == t(rowsum(t(mat), label4))))
})

storage.mode(mat) <- "numeric"
test_that(desc = "Testing .rowSumByGroupNumeric", {
    expect_error(.Call("_rowSumByGroup_numeric", mat, label1))
    expect_error(.Call("_rowSumByGroup_numeric", mat, label2))
    res <- .Call("_rowSumByGroup_numeric", mat, label3)
    expect_true(all(res == rowsum(mat, label3)))
    res <- .rowSumByGroupNumeric(mat, label3, 2)
    expect_true(all(res == rowsum(mat, label3)))
})

test_that(desc = "Testing .colSumByGroupNumeric", {
    expect_error(.Call("_colSumByGroup_numeric", mat, label1))
    expect_error(.Call("_colSumByGroup_numeric", mat, label2))
    res <- .Call("_colSumByGroup_numeric", mat, label3)
    expect_true(all(res == t(rowsum(t(mat), label3))))
    res <- .colSumByGroupNumeric(mat, label3, 2)
    expect_true(all(res == t(rowsum(t(mat), label3))))
})

# GitHub issue #489: the change functions overwrote their input matrix
test_that("SumByGroupChange functions don't modify the previous sums", {
  counts <- matrix(seq_len(60), nrow = 6, ncol = 10)
  matrices <- list(
    integer = counts,
    numeric = counts + 0,
    sparse = methods::as(counts + 0, "CsparseMatrix")
  )
  oldRow <- c(1L, 1L, 2L, 2L, 3L, 3L)
  newRow <- c(2L, 1L, 2L, 3L, 3L, 1L)
  oldCol <- rep(seq_len(5), times = 2)
  newCol <- rev(oldCol)

  for (type in names(matrices)) {
    x <- matrices[[type]]

    previous <- .rowSumByGroup(x, oldRow, 3)
    res <- .rowSumByGroupChange(x, previous, newRow, oldRow, 3)
    expect_equal(res, .rowSumByGroup(x, newRow, 3), info = type)
    expect_equal(previous, .rowSumByGroup(x, oldRow, 3), info = type)

    previous <- .colSumByGroup(x, oldCol, 5)
    res <- .colSumByGroupChange(x, previous, newCol, oldCol, 5)
    expect_equal(res, .colSumByGroup(x, newCol, 5), info = type)
    expect_equal(previous, .colSumByGroup(x, oldCol, 5), info = type)
  }
})

# GitHub issue #473: labels are used as indices. Before the fix, most of these
# calls ended the R session, so they couldn't fail here.
test_that("the dense sum functions stop on labels outside the levels", {
  naMessage <- "must not be NA"
  rangeMessage <- "must be from 1 to the number of levels"
  # A factor made by hand can have codes that aren't in its levels
  withCode <- function(codes, code) {
    codes[2] <- code
    structure(codes, levels = c("1", "2"), class = "factor")
  }
  # Older decontX versions have functions with the same names, which R finds
  # first once another test has loaded decontX
  callC <- function(name, ...) .Call(name, ..., PACKAGE = "celda")
  rows <- c(1L, 2L, 1L)
  cols <- c(1L, 2L, 1L, 2L)
  for (type in c("integer", "double")) {
    counts <- matrix(1:12, nrow = 3, ncol = 4)
    storage.mode(counts) <- type
    suffix <- if (type == "double") "_numeric" else ""
    for (code in c(NA, 0L, -1L, 3L, 99999999L)) {
      message <- if (is.na(code)) naMessage else rangeMessage
      for (by in c("row", "col")) {
        codes <- if (by == "row") rows else cols
        good <- withCode(codes, 2L)
        bad <- withCode(codes, code)
        sumBy <- paste0("_", by, "SumByGroup", suffix)
        change <- paste0("_", by, "SumByGroupChange", suffix)
        sums <- callC(sumBy, counts, good)
        expect_error(callC(sumBy, counts, bad), regexp = message)
        expect_error(callC(change, counts, sums, bad, good), regexp = message)
        expect_error(callC(change, counts, sums, good, bad), regexp = message)
      }
    }
  }
})

# GitHub issue #550: K and L can be above the number of columns and rows
test_that("the sparse sum functions only check what they index", {
  sparse <- methods::as(matrix(as.numeric(1:6), nrow = 3), "CsparseMatrix")
  expect_no_error(wide <- colSumByGroupSparse(sparse, 1:2, 4))
  expect_equal(wide, cbind(as.matrix(sparse), 0, 0), check.attributes = FALSE)
  expect_no_error(long <- rowSumByGroupSparse(sparse, 1:3, 5))
  expect_equal(long, rbind(as.matrix(sparse), 0, 0), check.attributes = FALSE)
  # Without cells or features there are no labels to check
  expect_identical(
    colSumByGroupSparse(sparse[, 0], integer(0), 2), matrix(0, 3, 2)
  )
  expect_identical(
    rowSumByGroupSparse(sparse[0, ], integer(0), 2), matrix(0, 2, 2)
  )
  for (bad in c(NA, 0L)) {
    expect_error(colSumByGroupSparse(sparse, 1:2, bad),
      regexp = "'K' must be at least 1."
    )
    expect_error(rowSumByGroupSparse(sparse, 1:3, bad),
      regexp = "'L' must be at least 1."
    )
  }
  for (bad in c(NA, 0L, 3L)) {
    expect_error(colSumByGroupSparse(sparse, c(1L, bad), 2),
      regexp = "'group' need to be between 1 and 'K'"
    )
    expect_error(rowSumByGroupSparse(sparse, c(1L, 2L, bad), 2),
      regexp = "'group' need to be between 1 and 'L'"
    )
  }
})

# Before the fix, a matrix that was too narrow was written outside its memory,
# which can end the R session.
test_that("the sparse change functions check the previous sums", {
  sparse <- methods::as(matrix(as.numeric(1:6), nrow = 3), "CsparseMatrix")
  for (columns in c(1, 3)) {
    expect_error(
      colSumByGroupChangeSparse(sparse, matrix(0, 3, columns), 2:1, 1:2, 2),
      regexp = "'px' must have 'K' columns."
    )
  }
  for (rows in c(1, 3)) {
    expect_error(
      rowSumByGroupChangeSparse(
        sparse, matrix(0, rows, 2), c(1L, 2L, 2L), c(2L, 1L, 1L), 2
      ),
      regexp = "'px' must have 'L' rows."
    )
  }
  expect_error(
    rowSumByGroupChangeSparse(sparse, matrix(0, 2, 1), 1:3, 1:3, 3),
    regexp = "'px' and 'counts' must have the same number of columns."
  )
})

# test_that(desc = "Testing fastNormProp Rcpp funtion",{
#   res <- fastNormProp(mat, 0)
#   res2 <- prop.table(mat, 2)
#   expect_true(all(res == res2))
# })
#
# test_that(desc = "Testing fastNormPropLog Rcpp funtion",{
#   res <- fastNormPropLog(mat, 0)
#   res2 <- log(prop.table(mat, 2))
#   expect_true(all(res == res2))
# })
#
# test_that(desc = "Testing fastNormPropSqrt Rcpp funtion",{
#   res <- fastNormPropSqrt(mat, 0)
#   res2 <- sqrt(prop.table(mat, 2))
#   expect_true(all(res == res2))
# })
