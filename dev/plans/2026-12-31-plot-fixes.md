# Plot fixes and `topRank()` (#500-#505, #513)

Checked against `campbio/devel` e7d24a02 (1.31.11), and again against
d6faeae3 (1.31.15) before starting. Line numbers are from the first of these.
All seven bugs reproduce. Part of the bug-fix wave tracked in #546.

## Approved decisions (2026-12-30)

- These are separate from the `altExpName` fixes (#497-#499), which are
  already merged (#565).
- #505: deprecate `silent` instead of making it draw.
- #513: `topRank()` gives `NA` for a column with no values above the
  threshold, in both `index` and `names`.
- No port to RELEASE_3_24 now. The release is updated once, when all the bugs
  are fixed.

## #500 celdaProbabilityMap(level = "sample") with one sample
- **Reproduced:** yes, one-sample celda_CG: `object 'g2' not found`.
- **Root cause / fix:** `R/celdaProbabilityMap.R:348` returns `g1 + g2`;
  return `g1`, as the celda_C branch does (`:224`).
- **Docs:** `@return` promises two heatmaps; say one is returned for a single
  sample.
- **Test:** set `sceCeldaCG` to one sample; expect a `Heatmap` with a K x 1
  matrix.
- **Plots change:** no (it failed before).

## #501 plotDimReduceModule panel order
- **Reproduced:** yes. `c("3","1","2")` gives L2, L3, L1. `c("99","1")` stops
  with `subscript out of bounds`; so does a repeated module, `c("1","1","2")`
  (not in the issue).
- **Extent:** each panel shows the right data under the right label. Only the
  order is wrong.
- **Root cause:** swapped `match()` arguments, `R/plot_dr.R:857-858`.
- **Fix:** replace `:852-858` with

  ```r
  modules <- unique(as.character(modules))
  modules <- modules[modules %in% rownames(matrix)]
  if (length(modules) < 1) {
    stop("All modules selected do not exist in the model.")
  }
  matrix <- matrix[modules, , drop = FALSE]
  ```

  `as.character()` is needed: the article and report pass numbers, which would
  otherwise index by position. Unknown modules are still dropped silently when
  others exist, as now.
- **Test** (in `test-plot_dr.R`, calling `.plotDimReduceModule()` with a small
  handmade matrix): facet levels for character and numeric `c(3, 1, 2)`, for
  `c("99", "1")` and `c("1", "1", "2")`, and the error for `"99"`.
- **Plots change:** panel order, when three or more modules are given out of
  order. Ascending requests (vignette, article, report) look the same.

## #502 NaN for a constant module
- **Reproduced:** yes, all 425 cells of an empty module are NaN and drawn in
  the NA colour (`grey50`). There is no "Removed rows" warning, contrary to
  the issue.
- **Root cause:** `R/plot_dr.R:843` divides by a row maximum of 0.
- **Fix:** after subtracting the minimum, divide only when
  `isTRUE(rowMax > 0)`, so the row stays 0 (and a NaN can't stop the plot). Don't use `scales::rescale()`: it maps a
  constant row to 0.5.
- **Merge order with #493:** #493 may drop trailing empty modules from
  `factorizeMatrix()`. This fix acts on whatever rows arrive and doesn't
  assume a row for an empty module. The test passes a handmade matrix with a
  zero row to `.plotDimReduceModule()`, so it passes before and after #493.
  Don't test through a fitted model with an empty module: whether that module
  has a panel depends on #493.
- **Test:** a zero row and a constant non-zero row give all 0 and no NA; the
  other rows span 0 to 1.
- **Plots change:** constant modules go from dark grey to the low colour.

## #503 moduleLabel vector
- **Reproduced:** yes, `the condition has length > 1`.
- **Root cause / fix:** `R/moduleHeatmap.R:222`; use
  `identical(moduleLabel, "auto")`. One label for several modules (used by the
  report) still works, and a wrong length still stops with
  `Invalid 'moduleLabel' length`.
- **Test:** mock `.plotModuleHeatmap()` and check it receives "A" then "B";
  check the length error.
- **Plots change:** no.

## #504 normalizedCounts
- **Reproduced:** yes. Dense: `the condition has length > 1`. Sparse:
  `argument is not interpretable as logical`.
- **Root cause:** `R/moduleHeatmap.R:237`.
- **Fix:** keep the documented default `NA`, also accept `NULL`, and test
  `is.null(x) || (is.null(dim(x)) && length(x) == 1 && is.na(x))`. Stop when the row and column
  names are not identical to those of `altExp(x, altExpName)`. The matrix is
  indexed by position (`:402`), so a matrix from the main experiment, or a
  reordered one, would silently plot the wrong features. The docs already
  require matching names, and the argument never worked, so the check can't
  break existing code.
- **Docs:** `@param normalizedCounts` says "Integer matrix"; make it a numeric
  matrix, dense or sparse, and say `NA` or `NULL` normalizes the counts.
- **Test:** dense, sparse and `NULL` input give the same heatmap matrix as the
  default; a matrix with rows or columns reordered stops with an error naming
  `normalizedCounts`.
- **Plots change:** no.

## #505 silent
- **Reproduced:** yes. `silent = FALSE` draws nothing (the only page is a blank
  one that grid opens while measuring text).
- **Root cause:** `R/plotHeatmap.R:316` hard-codes `TRUE`; `semiPheatmap()`
  never reads `silent`. Commit 1d563e1f (2020) removed the drawing code on
  purpose ("remove blank page") and made the functions return the gtable.
- **Recommendation: deprecate `silent`; don't make it draw.** The documented
  way to draw is now `plot(celdaHeatmap(sce))`. The vignette
  (`vignettes/celda.Rmd:144`) and singleCellTK's Shiny app
  (`inst/shiny/server.R:4332`) both do this. If the default `FALSE` drew,
  each would draw twice (one extra page when I simulated it).
  Assigning `p <- plotHeatmap(...)` would also start drawing. #325 plans to
  replace `plotHeatmap()` with ComplexHeatmap, which has no such argument.
- **Fix:**
  - `plotHeatmap()`: `silent = NULL`; if not `NULL`, call
    `.Deprecated(msg = "The 'silent' argument is deprecated and has no effect. Use plot() to draw the returned heatmap.")`.
  - `plotMarkerHeatmap()` (`R/findMarkersTree.R:2762`): default `FALSE` to
    `NULL`, plus its `@param` (`:2735`). **Required:** it always forwards
    `silent`, so otherwise every call would warn.
  - `semiPheatmap()` (internal): remove the unused argument and its `@param`.
  - Docs: mark `@param silent` deprecated in both exported functions. Correct
    `@return` in `plotHeatmap()`, `celdaHeatmap()`, `plotMarkerHeatmap()` and
    `semiPheatmap()` to "a gtable; draw it with `plot()`". Use `plot()` in the
    examples of the three exported functions, which currently draw nothing.
  - Next release: `.Defunct()`, then remove.
- **Test:** `plotHeatmap()`, `celdaHeatmap()` and `plotMarkerHeatmap()` with
  `silent` set give a `deprecatedWarning`; `plotHeatmap()`, `celdaHeatmap()` and
  `plotMarkerHeatmap()` without it give none.
- **Plots change:** no.

## #513 topRank
- **Reproduced:** yes. An all-zero column makes `names` `NULL` for every
  column; `n = 1` makes `index` a named integer vector, not a list.
- **Root cause:** `R/topRank.R:64` gates on all columns; `apply()` (`:48`)
  simplifies when each result has length one.
- **Fix:** `apply(..., simplify = FALSE)` (needs R 4.1; celda needs 4.6),
  drop the matrix-to-list step, use `NA_integer_` for an empty column, and
  build names with `lapply(topIx, function(ix) namesToParse[ix])`. Empty
  columns keep `NA` in `index`, as now, and get `NA` in `names`.
- **Callers:**

  | Caller | Relies on current shape? |
  |---|---|
  | `moduleHeatmap.R:248, 252` | Uses `index[[module]]`; no change. An explicitly requested empty module now gives one blank row instead of a blank row for every gene. With sparse counts it stops with an error, before and after. |
  | `celda_functions.R:609` (`featureModuleTable`) | Uses `names`; now fails with an empty module (`vector size cannot be infinite`). Fixed by this change: the column is blank. |
  | `celda_heatmap.R:108, 123` | Unlists both; now fails with an empty module (`Length of y must match...`), and would still fail on the `NA`. Needs `ix <- ix[!is.na(ix)]` and names taken from `ix`. |
  | singleCellTK | Doesn't call it. |

- **Test** (new `test-topRank.R`): names and index with one all-zero column;
  `n = 1` gives lists; `celdaHeatmap()` and `featureModuleTable()` (also with
  `displayName`) work with an empty module for celda_CG and celda_G, made by keeping an unused middle factor level (valid before and
  after #493).
- **Results change:** no for columns with values. Output is identical to the
  old code on `sampleCells` with `n = 5`.

## Files

- Code: `R/celdaProbabilityMap.R`, `R/plot_dr.R`, `R/moduleHeatmap.R`,
  `R/plotHeatmap.R`, `R/semi_pheatmap.R`, `R/topRank.R`,
  `R/celda_heatmap.R` (#513, #505 docs) and `R/findMarkersTree.R` (#505: one
  default, the roxygen and the example).
- Tests, generated `man/`, `NEWS.md` and the `DESCRIPTION` version (1.31.16).
- No vignette or article uses the broken paths, so none change.
- Calls that stop with an error today are wrapped in `expect_no_error()`, so
  that each test fails on an assertion.

## Risks

- #513: code that relied on `n = 1` returning a vector now gets a list.
- #505: code that passes `silent` gets a warning.

## Found along the way, not fixed here

- `moduleHeatmap()` fails for every celda_G model (#556).
- `plotDimReduceFeature(zscore = TRUE)` gives NaN for a feature with no
  variance (#557).

## Added after code review

- #504: a sparse matrix with `scaleRow = NULL` stopped in
  `ComplexHeatmap::Heatmap()`, also without `normalizedCounts`. The selected
  rows and columns are now made dense in `.plotModuleHeatmap()`.
- #501 and #513: stronger tests, for numeric `modules` that don't match row
  positions and for `celdaHeatmap()` with an empty module.
