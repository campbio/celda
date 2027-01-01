# Report, enrichR, plot and UMAP edge cases (#573 to #582)

Checked against `campbio/devel` e3f9d72f (1.31.22). All ten issues reproduce.
Part of wave 3 in #546, as the second of three stacked PRs.

**Status: approved 2027-01-01**, with every recommendation. Antigravity reviewed
this spec on the same day. Changed after checking each point: the shares in #578 are scaled without dividing
by their sum twice, the sentence on `sep` in #582 and the message for a model with
one module in #577 are corrected, a database named twice is reported once in #574,
and the effect on singleCellTK is stated.

## Approved decisions (2027-01-01)

1. **#573, which features to rank:** run the VST step on all features as now,
   then choose only from those that passed the filter. *Recommended*, because a
   report changes only if a feature that failed was brought back. Not
   recommended: running VST on the passing features alone. That also changes
   the variance trend, and so the features of other reports (9 of 200 in the
   example below). It also stops for an object with an earlier Seurat result
   from singleCellTK ("replacement has 450 rows, data has 298").
2. **#574, unknown database:** warn when a database gives no terms for any
   module. *Recommended.* It needs no extra request, and also finds row names
   that aren't gene symbols, which give the same empty tables. Not recommended:
   stopping after a check against `listEnrichrDbs()`. It finds a typo before the
   first query, but adds a request that can fail for other reasons.
3. **#575, where to fix it:** in `featureModuleTable()`, which then writes
   commas to any file ending in `.csv`. *Recommended*, as its own users have the
   same problem. Scripts that read such a file with tabs need a change. Not
   recommended: naming the report's file `.tsv`, which breaks the same scripts
   and contradicts the help page ("a csv file").
4. **#577, one module:** stop with a clear error. *Recommended*, see the issue.
5. **#578, cluster without cells:** leave its row out of both heatmaps, as
   celda_C models and `level = "cellPopulation"` already do. *Recommended.* Not
   recommended: a row in the middle color, which means "average abundance".
6. **#581, missing K and L:** leave out the change to and from the missing
   model. *Recommended*, as missing perplexity values are treated the same way.
   Not recommended: comparing with the next K that exists. A change over two
   steps is about twice as large, next to one-step changes of the other L.

## #573 reportCeldaCGRun brings back features that failed the filter

- **Reproduced:** yes, with singleCellTK 2.22.0 and Seurat 5.5.1. For 450
  simulated features, 298 pass `minCount` and `minCell`. With
  `maxFeatures = 200`, 69 of the 200 features in the final model had failed.
- **Root cause:** `CeldaCG_Run.Rmd`, chunk `feature_select`. The order `o` is
  over all rows of `temp.sce`, which is the whole object.
- **Fix:** keep only the rows of `o` whose names are in
  `altExp(sce, altExpName)`, then take the first `maxFeatures`. Matching by name
  is safe, as this step already stops for missing or duplicate row names. Say in
  `@param maxFeatures` that the most variable of the features that passed are
  selected, and correct `maxFeature` there.
- **Test** (`test-reports.R`): run the code of this chunk with stand-ins for the
  two singleCellTK functions, in which the failed features are the most
  variable. It expects the three most variable features that passed. This needs
  no singleCellTK, so it runs in CI. Today: wrong features.
- **Results change:** yes, for reports with more than `maxFeatures` features
  left, if one that failed was among the most variable. Otherwise no.
- **NEWS:** "`reportCeldaCGRun()` no longer brings back features that failed
  `minCount` and `minCell` when it selects the `maxFeatures` most variable ones.
  This changes the results of such reports (#573)."
- **Release port:** candidate (wrong results).

## #574 geneSetEnrich with an empty module or an unknown database

- **Reproduced:** yes, with `enrichr()` mocked: "The Enrichr query for module 2
  failed: No genes have been given", and empty results without a message. One
  real query, with five row names of `sceCeldaCG`, shows that Enrichr gives an
  unknown database the same empty table as a known one without matching genes.
- **Root cause:** `.enrichModules()` queries every module, and doesn't look at
  tables without rows.
- **Fix:** in `.enrichModules()`, return `character(0)` for a module without
  genes, without a query. Record which databases gave a row for any module, and
  warn at the end about the others:
  `Enrichr returned no terms for any module from: 'typo'. Check the names in
  'databases' with listEnrichrDbs(), after loading enrichR with
  library(enrichR), and that the row names of 'x' are gene symbols.`
  (Changed after code review: `enrichR::listEnrichrDbs()` fails unless enrichR is
  attached.)
  A database given twice is named once. There is no warning if terms came back
  but none is below `fdr`. Every element becomes a character vector; it is
  `logical(0)` today if all tables are empty.
- **Docs:** both cases in `@return`.
- **Tests** (`test-geneSetEnrich.R`, no network): an empty module gives
  `character(0)` and the others keep their terms. An unknown database gives the
  warning, for both methods, and the terms of the other database are kept. No
  warning for a known one, also with `fdr = 0`. Today: the error, and no
  warning.
- **Results change:** no, apart from `logical(0)`.
- **NEWS:** "`geneSetEnrich()` now returns an empty result for a module without
  genes. It stopped. It now warns when a database returns no terms for any
  module, for example because its name has a typo (#574)."
- **Release port:** no.

## #575 module_features.csv is separated by tabs

- **Reproduced:** yes, `read.csv()` gives one column.
- **Root cause:** `featureModuleTable()` always uses `sep = "\t"`.
- **Fix:** if `outputFile` ends in `.csv`, in any case, write commas and quote
  the values, as display names can have commas. Other files don't change.
- **Docs:** the two formats in `@param outputFile`. The pbmc3k article writes
  `modules.txt`, so it stays as it is.
- **Test** (`test-topRank.R`, next to the other `featureModuleTable()` test):
  `read.csv()` gives back the table for `.csv` and `.CSV`, with names that have
  commas and quotes. A `.txt` file has the same lines as now. Today: the `.csv`
  part fails.
- **Results change:** the file format only, also for `featureModuleTable()`.
- **NEWS:** "`featureModuleTable()` now writes commas to an `outputFile` ending
  in `.csv`. It wrote tabs, also in the `module_features.csv` file of
  `reportCeldaCGPlotResults()`. Scripts that read such files with tabs need a
  change; other file names still give tabs (#575)."
- **Release port:** no.

## #576 plotDimReduceGrid with sparse counts

- **Reproduced:** yes. The method for a matrix works, as it uses `as.matrix()`.
- **Root cause:** `.plotDimReduceGrid()` calls `as.data.frame()` on the sparse
  matrix.
- **Fix:** `as.data.frame(as.matrix(matrix))` there. The function has no
  argument to choose features, and it plots every row, so there is nothing to
  select first.
- **Test** (`test-plot_dr.R`): dense and sparse counts give the same plot data.
  Today: the sparse call fails `expect_no_error()`.
- **Plots change:** no. The plot data are identical for dense input, with and
  without row names.
- **NEWS:** "`plotDimReduceGrid()` now works for a SingleCellExperiment with
  sparse counts (#576)."
- **Release port:** no.

## #577 celdaUmap and celdaTsne with one module

- **Reproduced:** yes, for celda_G and celda_CG, with and without `maxCells`.
  The message for an unknown module is as in the issue.
- **Root cause:** `fm$counts$cell[modulesToUse, cellIx]` becomes a vector.
- **`drop = FALSE` alone is worse than the error.** The counts are divided by
  the total of the chosen modules, so one module is 1 in every cell with counts.
  - `celdaTsne()` then **ended the R session** ("caught bus error") for
    `sceCeldaG`, in `Rtsne()`. With more cells it can return a plot without
    meaning.
  - `celdaUmap()` returns a UMAP of cells that are all the same.
  - Six of the ten modules of `sceCeldaCG` stop with "Division by 0", as some
    cells have no counts for them.
- **Fix:** one helper, `.modulesToUse(modules, L)` in `R/celda_G.R`, replaces the
  same check in `.prepareCountsForDimReductionCeldaG()` and `...CeldaCG()`:
  - unknown module: `'modules' must be a vector of numbers between 1 and 10.`
  - fewer than two different modules: `celdaUmap() and celdaTsne() need at least
    two feature modules. 'modules' selects 1 of the 10 in the model.` This covers
    `modules = c(1, 1)`, `integer(0)` and a model with L = 1.

  Add `drop = FALSE` too, so that one cell or module always stays a matrix.
- **Docs:** "at least two" in `@param modules` of both functions.
- **Test** (`test-dimReduction.R`): `uwot::umap()` and `Rtsne::Rtsne()` are
  mocked to stop, so a failing test can't end the session. Checks both messages
  for both models and functions, a model with one module, and that two modules
  still reach the other package. Today: other messages.
- **Results change:** no. UMAP and t-SNE are identical for all modules, and for
  some of them with and without `maxCells`.
- **NEWS:** "`celdaUmap()` and `celdaTsne()` now stop with a clear error when
  fewer than two modules are selected, and the error for an unknown module shows
  the highest number (#577)."
- **Release port:** no.

## #578 Grey row in celdaProbabilityMap(level = "sample")

- **Reproduced:** yes, for celda_CG. celda_C leaves empty clusters out.
- **Root cause:** `.celdaProbabilityMapCG()` uses `zInclude` only for
  `level = "cellPopulation"`. Apart from that, `base::scale()` divides by a
  standard deviation of 0. So a cluster with the same share of every sample is
  grey too, also for celda_C. Through rounding, it can instead get 0.82 or -0.82
  in every sample, drawn as high or low. This is the same as in #557.
- **Fix:** select `zInclude` for `level = "sample"` too (decision 5). In the
  three places that scale, use `.zscoreRows(sqrt(samp))`, or `pop`, instead of
  `normalizeCounts(..., scaleFun = base::scale)`. `.zscoreRows()` is the helper
  from #557, which sets such rows to 0. The values are already shares, and
  dividing by their sum again can make equal shares differ by rounding: in 647 of
  5,000 simulated tables, the row was then still 0.71 and -0.71 instead of 0.
- **Tests** (`test-celdaProbabilityMap.R`): with an empty cluster, both heatmaps
  have the rows of the other four and no missing value. For celda_C and celda_CG,
  a cluster with 2 of 10 cells in both samples gets 0, in a case in which dividing
  twice doesn't work. Today: both fail.
- **Plots change:** only for these rows. For the bundled models, both heatmaps are
  the same for both levels, up to rounding (differences below 1e-14).
  `level = "cellPopulation"` with a single cell population in use stops today
  ("length of 'dimnames' [2] not equal to array extent"). It now works, with a
  white relative heatmap.
  Arguments for each row, such as `row_labels` passed on to `Heatmap()`, now need
  the length without the empty clusters for a celda_CG model with
  `level = "sample"`, as they already do elsewhere.
- **NEWS:** "`celdaProbabilityMap(level = "sample")` now leaves out clusters
  without cells, which had a grey row. A row with the same value everywhere now
  has the middle color (#578)."
- **Release port:** no.

## #579 Unclear errors of plotCeldaViolin and plotDimReduceModule

- **Reproduced:** yes, for the SingleCellExperiment and the matrix methods.
- **Root cause:** the clusters or the module probabilities are `NULL`.
- **Fix:** check for `NULL` once for both methods, in `.plotCeldaViolin()` and
  `.plotDimReduceModule()`:
  - `plotCeldaViolin() needs cell clusters, which this model doesn't have. Use a
    celda_C or celda_CG model.`
  - `plotDimReduceModule() needs feature modules, which this model doesn't have.
    Use a celda_G or celda_CG model.`

  The check is on the clusters, not the model, because a celda_G object with
  clusters set by `celdaClusters<-` works today.
- **Docs:** `@param celdaMod` of `plotCeldaViolin()` names celda_G and celda_CG.
  Correct it to celda_C and celda_CG.
- **Test** (`test-plot_dr.R`): both messages for both methods, and a celda_G
  object with clusters still works. Today: other messages.
- **Plots change:** no.
- **NEWS:** "`plotCeldaViolin()` for a celda_G model and `plotDimReduceModule()`
  for a celda_C model now say what the model lacks (#579)."
- **Release port:** no.

## #580 moduleHeatmap ignores byrow and top

- **Reproduced:** yes, `byrow = FALSE` and `top = "My title"` change nothing.
- **Root cause:** fixed values in the call to `gridExtra::marrangeGrob()`.
- **Fix:** `byrow = byrow` and `top = top`.
- **Docs:** `byrow` has the default `TRUE`; `NA` in `top` gives no title; both
  are used only for a multi-panel figure.
- **Test** (`test-moduleHeatmap.R`): the panel positions for both values of
  `byrow`, and a title only when `top` is given. Today: no effect.
- **Plots change:** only if one of the two was given. The default layout is
  identical.
- **NEWS:** "`moduleHeatmap()` now uses `byrow` and `top`, which were ignored
  (#580)."
- **Release port:** no.

## #581 plotRPC with a missing combination of K and L

- **Reproduced:** yes, if the missing K isn't the last one of its L.
- **Root cause:** `.plotRPCCG()` assigns `p2 - p1`, which has length 0 when the
  previous K has no model for that L.
- **Fix:** start with `perpdiffK` as `NA`, and assign only when `p1` has a value.
  The code after it already leaves out `NA`. The branch for a single K needs no
  change, as every L in it has a model.
- **Docs:** one sentence in `@details`. In the error for grids without any
  change, replace "too many perplexity values are missing" with "no two
  neighboring models have a perplexity".
- **Test** (`test-recursiveSplit.R`): with the first, a middle or the last K
  missing for one L, the other changes are as in the full grid. Two models
  without neighbors give the error above. Today: the first two fail.
- **Plots change:** no for plots that work today. The line of an L goes straight
  across its gap, and the smoothing doesn't know about the gap. Both are already
  so for missing perplexity values.
- **NEWS:** "`plotRPC()` now works when a celda_CG grid lacks a combination of K
  and L, and leaves out the changes to and from it (#581)."
- **Release port:** no.

## #582 plotGridSearchPerplexity labels only the first value

- **Reproduced:** yes, for all three models. It also happens when the values are
  uneven, such as K = 3, 5 and 20 with `sep = 5`. The fix in the issue, comparing
  the range with `sep`, would miss that.
- **Root cause:** `seq(min, max, sep)` has no second value in the grid.
- **Fix:** the rule of `plotRPC()`: if no value after the first would get a
  label, label all. Take it out of `.rpcBreaks()` into a helper, `.sepBreaks()`,
  for the five `scale_x_discrete()` calls. `.rpcBreaks()` calls it too, and gives
  the same result as now.
- **Docs:** in `@param sep`, "If this would label only the first value, all of
  them get a label." The sentence of `plotRPC()` doesn't fit, as its first value
  isn't plotted.
- **Test** (`test-recursiveSplit.R`, which has the fixture for such grids): the
  labels for K = 3 to 6 with `sep = 10`, for 3, 5 and 20, and for 3 to 12, which
  stay 3 and 8. Each for all five kinds of plots. Today: the first two fail.
- **Plots change:** yes, more axis labels in small grids, also with the default
  `sep = 5`. The example of the help page gets 4, 5 and 6 instead of only 4.
- **NEWS:** "`plotGridSearchPerplexity()` now labels every K or L if `sep` would
  label only the first one (#582)."
- **Release port:** no.

## Prototype

A prototype of all ten fixes, in a copy outside the repository, passes the draft
tests and the rest of the eight test files they are in. Each new test fails on an
assertion on the current code. I also ran the run report with Seurat before and
after (69 and 0 failed features), and looked at the changed plots. The full suite
hasn't been run. kableExtra isn't installed here, so the two tests that render the
results report were skipped.

## Files, size and version

- `inst/rmarkdown/CeldaCG_Run.Rmd` (chunk `feature_select`)
- `R/reports.R` (help page only)
- `R/geneSetEnrich.R` (`.enrichModules()`)
- `R/celda_functions.R` (`featureModuleTable()`)
- `R/celda_G.R` (`.prepareCountsForDimReductionCeldaG()`, new `.modulesToUse()`)
- `R/celda_CG.R` (`.prepareCountsForDimReductionCeldaCG()`)
- `R/celdaUMAP.R`, `R/celdatSNE.R` (help pages only)
- `R/celdaProbabilityMap.R` (`.celdaProbabilityMapC()`,
  `.celdaProbabilityMapCG()`)
- `R/plot_dr.R` (`.plotDimReduceGrid()`, `.plotDimReduceModule()`,
  `.plotCeldaViolin()`)
- `R/moduleHeatmap.R` (the `marrangeGrob()` call)
- `R/perplexity.R` (`.plotRPCCG()`, `.completeRPCMeans()`, `.rpcBreaks()`, new
  `.sepBreaks()`, the three `.plotGridSearchPerplexity*()` functions)
- Eight test files, `NEWS.md`, `DESCRIPTION` (version) and generated `man/`

About 100 added and 80 removed code lines. One commit and one test per issue.
No new exports or dependencies. Version: 1.31.24, if the first PR of the stack is
1.31.23.

## Overlap with the other PRs

- **Model code (first in the stack):** it also edits `R/celda_G.R`,
  `R/celda_CG.R` and `R/celda_functions.R`, in other functions. #528 may add
  tests at the end of `test-recursiveSplit.R`, as this PR does.
- **`findMarkersTree` (after this one):** no shared code.
- All three edit `NEWS.md` and the version.

## Effect on singleCellTK

Its code (2.22.0) doesn't use `featureModuleTable()`, `geneSetEnrich()` or the
reports. Its Shiny app calls `plotGridSearchPerplexity()`, `plotRPC()`,
`celdaProbabilityMap()`, `moduleHeatmap()`, `plotDimReduceModule()`,
`celdaUmap()` and `celdaTsne()`, and no argument changes. Small grids get more
labels there too.

## Found along the way, not fixed here

- `celdaUmap()` and `celdaTsne()` use the wrong modules when `modules` is a
  factor: `factor(3:4)` gives the UMAP of modules 1 and 2, without a message.
  Text such as `"1"` stops with "subscript out of bounds".
- The same functions stop with "Division by 0" when a cell has no counts in the
  selected modules, also for two or more modules.
- `plotRPC()` stops when neighboring K or L have different numbers of models
  ("Supplied 2 items to be assigned to 1 items"), for all three models.
- `geneSetEnrich()` for a celda_C object stops with "invalid 'length' argument".
- `celdaUmap()` and `celdaTsne()` still run for two modules of which only one has
  genes. Every cell then has the same values, as with one module.
