# UMAP, module heatmap and feature plot follow-ups (#551, #556, #557)

Checked against `campbio/devel` feef76ea (1.31.17). All three bugs reproduce;
#568 and #569 didn't fix them. Part of the bug-fix work tracked in #546.

**Status: approved 2027-01-01**, with every recommendation. Antigravity
reviewed this spec on 2026-12-31. Changed after checking each point:
`plotHeatmap()` also gets the rounding fix, `midpoint = NULL` ignores missing
values, the heatmap color changes are stated in full, and the color bar is also
left out when all cluster labels are missing. The code reviews added three more:
logical input, heatmaps in which every row is constant, and infinite values.

## Approved decisions (2027-01-01)

1. **`moduleHeatmap()` for celda_G (#556):** no color bar above the heatmap,
   unless the object has cell clusters in use. The cells are already ordered by
   module probability, which celda_G has, and the plot reads well without the
   bar. Not chosen: stopping with an error, as the function accepts celda_G on
   purpose.
2. **Color of a feature with the same value in every cell (#557):** the middle
   color, as a z-score of 0. `moduleHeatmap()` already draws such features this
   way. Not chosen: the low color, which here means "below average", and dark
   grey, which reads as missing data.
3. **`plotHeatmap()` is fixed under #557 too.** It divides by the same standard
   deviation of 0, and then stops. `celdaHeatmap(sceCeldaCG, cellIx = )` with
   only the cells of cluster 5 fails this way. This changes the color of
   constant rows in some heatmaps that work today (table under #557).
4. **#551 is a candidate for the RELEASE_3_24 update**, listed in #546. It is a
   common crash, and in one case a wrong UMAP. Nothing is ported now.

## #551 celdaUmap and celdaTsne with sparse counts, celda_C

- **Reproduced:** yes, with sparse celda_C counts in both `celdaUmap()` and
  `celdaTsne()`, with and without `maxCells`. celda_G and celda_CG work.
- **Root cause:** `R/celda_C.R:905`. `normalizeCounts()` returns a Matrix
  object for sparse input, and it goes to `uwot::umap()` and `Rtsne::Rtsne()`
  as it is. celda_G and celda_CG pass the module counts, a normal matrix.
  What happens depends on the data:

  | Normalized counts | `celdaUmap()` | `celdaTsne()` |
  |---|---|---|
  | Many non-zero values (`dgeMatrix`) | "Unknown input data format" | "Input X is not a matrix" |
  | Mostly zeros (`dgCMatrix`) | "Sparse matrices are only supported as distance matrices" | "Input X is not a matrix" |
  | Mostly zeros, as many features as cells | **Can run and give a wrong UMAP** | "Input X is not a matrix" |

  The last row isn't in the issue. uwot reads a square sparse matrix as
  distances between cells. With 260 cells, 260 features and `nNeighbors = 15`,
  44% of each cell's 10 nearest cells were in its own cluster, which is what
  chance gives. With dense counts it was 100%. With too few non-zero values
  per cell it stops instead.
- **Fix:** `normalizeCounts(as.matrix(counts[, cellIx]), ...)`. Sparse counts
  then take the same path as dense ones.
- **Memory:** the prepared matrix is now dense, which both packages need. For
  2,000 features and 10,000 cells with 10% non-zero values, the peak was 922 MB
  (731 MB before, for a matrix that couldn't be used).
- **DelayedArray:** no change. `celda_C()`, `celda_G()` and `celda_CG()` stop
  with a clear error for an SCE with these counts, and so do `celdaUmap()` and
  `celdaTsne()`.
- **Test** (new `test-dimReduction.R`): mock `uwot::umap()` and
  `Rtsne::Rtsne()` to record their input. For the three models, both functions,
  and with and without `maxCells`, sparse counts give a normal matrix that is
  identical to the one from dense counts. Today this fails for celda_C. A second
  test runs `celdaUmap()` on sparse celda_C for real and checks only for one row
  per cell.
- **Results change:** not for dense counts, nor for celda_G and celda_CG: the
  prepared matrix is identical for all four `normalize` options and three
  transformations. Sparse celda_C works, and the wrong UMAP above is corrected.

## #556 moduleHeatmap for celda_G

- **Reproduced:** yes, for one, two and all modules and any `topCells`.
- **Root cause:** `R/moduleHeatmap.R:434`. `celdaClusters()` is `NULL`, so the
  code asks for 0 colors. (The issue says line 415.) An object that also has
  cell clusters, for example set with `celdaClusters<-`, works today.
- **Fix:** make the annotation once, before the two `Heatmap()` calls, and only
  when `.usedLabels(z)` isn't empty. Otherwise `top_annotation = NULL`. The
  check is on the clusters, not the model, so objects that work today keep
  their color bar. It also covers clusters that are all `NA`, which stop with
  the same error.
- **Cell order and `topCells`:** no change needed. Each heatmap orders the cells
  by the probability of its own module, for celda_G as for celda_CG. I checked
  this for two modules of each, and that `topCells = 10` takes the 10 lowest
  and 10 highest. `col` only sets the expression colors.
- **Docs:** in the help page,
  - say that celda_G and celda_CG results are supported, and that the cluster
    bar and its three arguments (`showTopAnnotationLegend`,
    `showTopAnnotationName`, `topAnnotationHeight`) need cell clusters;
  - remove "A numeric matrix of counts" from `x`, as there is no such method;
  - correct `@return`: one module gives a `Heatmap`, also with
    `returnAsList = TRUE`; several give a multi-panel figure or a list;
  - remove a stray sentence from `topAnnotationHeight`.

  `vignettes/celda.Rmd:157` says that several modules are all ordered by the
  first one. Change it to say that each heatmap uses its own module.
- **Test** (`test-moduleHeatmap.R`): `sceCeldaG` with modules 1 and 2 gives two
  plots; with `topCells = 10` the cells are the lowest and highest 10, in order;
  there is no annotation; after adding cell clusters there is one, but not when
  they are all `NA`. Calls that
  stop today are in `expect_no_error()`, so the test fails on an assertion.
- **Plots change:** no for celda_CG. The matrices, cluster colors and labels are
  identical for 10 modules and three `topCells` values.

## #557 Features with the same value in every cell

- **Reproduced:** yes, and there are two more effects than in the issue:

  | Case | Now |
  |---|---|
  | All 0, or another value that is exact in binary, such as 5 | NaN, dark grey |
  | Other values, such as 0.1 or `log1p(1.7)` | **About 1 or -1 in every cell**, drawn as high or low expression |
  | `midpoint = NULL` with one such feature, or any missing value | **Every panel is grey**, also those of other features |

  All 0 is the common case: the function reads the main experiment, which still
  has the genes that `selectFeatures()` removed.
- **Root cause:** `R/plot_dr.R:603`. `scale()` divides by a standard deviation
  of 0, or of about 1e-16 when rounding keeps the mean from being exact. The
  NaN then goes into the mean that `midpoint = NULL` uses.
- **Fix:** a small helper, `.zscoreRows()`, in `R/celda_functions.R`. It uses
  `scale()`, then sets a feature to 0 when its smallest and largest values are
  equal (`matrixStats::rowRanges(x, na.rm = TRUE)`, already imported). Only
  cells with a value are set, so missing values stay missing and grey, also in
  a feature that is otherwise constant. Replacing every NaN with 0 would hide
  them, and would miss the rounding case.
- **`midpoint = NULL`:** add `na.rm = TRUE` to the mean in
  `.plotDimReduceGrid()` (`R/plot_dr.R:216`), as real missing values still reach
  it. `plotDimReduceGrid()` uses the same line.
- **Trimming:** it comes after scaling, so 0 stays 0 with the default and any
  `trim` that includes 0.
- **`plotHeatmap()` (decision 3):** `R/plotHeatmap.R:239`. NaN stops the feature
  clustering with "NA/NaN/Inf in foreign function call". Use `.zscoreRows()`
  when `scaleRow` is `base::scale`, the default. Other functions still go
  through `apply()`, and NaN that they give for a constant row is set to 0. Such
  a row isn't always 0 after them, so their rounding case stays. A row that
  varies but becomes NaN, because it has an infinite value, stays NaN as now. Make the counts a
  normal matrix first. `celdaHeatmap()` passes a Matrix object for sparse
  counts, and its `is.na()` result can't be used to index the scaled matrix.
- **All rows constant:** every value is then 0, and the breaks would all be the
  same ("'breaks' are not unique"). Heatmaps of only zeros stop this way now,
  and the fix above would add others. When the lowest and highest value are
  equal, widen the range by 1 on both sides. Other breaks don't change.
- **Logical input**, such as `counts > 0`, still works, so `.zscoreRows()` makes
  it numeric first.

  Color of a constant row, without feature clustering:

  | Color scheme | All 0, now | 0.1, now | Both, after |
  |---|---|---|---|
  | Default | no fill (white page) | light blue | white |
  | `"sequential"` | no fill (white page) | pale blue | medium blue |
  | Custom, such as purple-black-yellow | no fill (white page) | dark purple | black |

  With feature clustering, all 0 stops now. A row of 0.1 is drawn in the colors
  above, and the fix can also move it in the tree.
- **Other plots checked:** `moduleHeatmap()` sets every NaN and `NA` to 0
  already (not the rounding case, which needs equal non-zero normalized values),
  `plotDimReduceModule()` was fixed in #502, and `plotCeldaViolin()` doesn't
  scale. For `celdaProbabilityMap()` see the end.
- **Test:**
  - `test-plot_dr.R`: a feature of zeros and one of 0.1 give 0 in every cell,
    also with a missing value, which stays missing; a varying feature is
    unchanged. With `midpoint = NULL` and a constant feature or a missing value,
    the varying feature still has more than one color.
  - `test-plotHeatmap.R`: rows of 0 and 0.1 reach `semiPheatmap()` as 0, for
    dense and `dgCMatrix` input; a missing value stays missing; other `scaleRow`
    functions aren't changed. `celdaHeatmap()` runs on the cells of cluster 5.
    Heatmaps of only constant rows are drawn for both color schemes, and breaks
    change only when the range is empty. A row with an infinite value stays NaN,
    for the default and another `scaleRow`.
  - Both files: logical input, dense and sparse.
- **Docs:** say in `zscore` and `scaleRow` what happens to such features.
- **Plots change:** only for these features, and with `midpoint = NULL` when one
  of them or a missing value is plotted. For the 96 features of `sceCeldaCG` the
  plot data are identical. Ordinary heatmaps are too: values, row and column
  names, breaks and drawn colors, for dense, `dgCMatrix` and `dgeMatrix` input,
  with the default, a custom and no `scaleRow`, and with or without labels and
  names. So is what `celdaHeatmap()` passes on for the three bundled objects.

## Prototype

A prototype of all three fixes passes the draft tests, which all fail on an
assertion on the current code. It also passes the existing tests for
`moduleHeatmap`, `plot`, `labels`, `celdaProbabilityMap`, `findMarkersTree`,
`celda_G`, `factorize` and `celda-functions`. The full suite hasn't been run. I
looked at the plots before and after.

## Size, version and files

- About 50 added and 30 removed code lines in `R/celda_C.R`,
  `R/celda_functions.R`, `R/moduleHeatmap.R`, `R/plot_dr.R` and
  `R/plotHeatmap.R`, plus tests, help pages, one vignette sentence and NEWS. No
  new exports or dependencies.
- One commit per issue. NEWS entries for #551, #556 and #557; the one for #551
  mentions the wrong UMAP.
- Version: the next one after whatever is merged (1.31.18 if this is first).

## Overlap with the other PRs

- **`findMarkersTree` rules:** #563 is also about `plotMarkerHeatmap()`, which
  calls `plotHeatmap()`. This PR changes only the scaling step there.
  `.removeZeroVariance()` in `R/findMarkersTree.R` works around the same error
  and is left alone.
- **Label and argument checks:** may also edit `R/celda_C.R` and
  `R/celda_functions.R`, in other places.
- **Grid search:** #555 edits another part of `vignettes/celda.Rmd`.
- **Reports:** no shared files.

## Found along the way, not fixed here

- `plotDimReduceGrid()` stops for an SCE with sparse counts ("cannot coerce
  class dgCMatrix to a data.frame", `R/plot_dr.R:204`). Its matrix method works.
- `celdaUmap()` and `celdaTsne()` stop with one module (`modules = 1`), as the
  matrix becomes a vector. Keeping it a matrix isn't enough: counts are divided
  by the total of the chosen modules, so one module is 1 in every cell.
- The error for an unknown module in the same functions lists the numbers
  without spaces: "between 1 and 12345678910".
- `celdaProbabilityMap(level = "sample")` shows a grey row for an empty cluster
  of a celda_CG model. `level = "cellPopulation"` leaves empty ones out.
- `plotCeldaViolin()` with celda_G and `plotDimReduceModule()` with celda_C stop
  with unclear errors.
- `moduleHeatmap()` ignores `byrow` and `top`.
