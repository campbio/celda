# Label numbers shift when a middle level is missing (#549)

Checked against `campbio/devel` bb34e812 (1.31.16). Part of the bug-fix work
tracked in #546.

## The bug

Cluster and module labels are stored as factors. Most functions turn them into
numbers with `as.integer()`, which gives the position of the level, not the
label. With levels 1, 2, 4, 5, label 4 becomes 3.

A middle level goes missing when a cluster or module becomes empty and its
level is then dropped:

- `droplevels()`, or `celdaModules(sce) <- value` with values that aren't a
  factor (the setter calls `as.factor()`);
- `recodeClusterZ()` and `recodeClusterY()`, which drop unused levels
  themselves. So subsetting an object and then recoding is enough.

Models are normally numbered without gaps after fitting, by the reordering
step. That step is skipped with `reorder = FALSE` in the `recursiveSplit`
functions and when K or L is 2 or less, so there an empty cluster can leave a
gap too.

## Reproduced

`sceCeldaCG` with module 3 merged into 2 and cluster 2 merged into 1, then
the unused levels dropped, against the same object with the levels kept:

| Function | With the level dropped |
|---|---|
| `splitModule(module = 4)` | **Splits module 5**, and renumbers modules 4 to 10 as 3 to 9. No error. |
| `moduleHeatmap(featureModule = 4)` | Plots the features of module 5 under the title "Module 4" |
| `plotDimReduceModule(modules = "4")` | Shows module 5 |
| `factorizeMatrix()`, `clusterProbability()`, `featureModuleTable()`, `celdaProbabilityMap()` | Right values under the wrong names: label 4 is in `L3` |
| `featureModuleLookup()` | Returns 3 for features of module 4 |
| `celdaHeatmap()`, `plotCeldaViolin()` | Clusters and modules shown with the wrong numbers |
| `recodeClusterZ()`, `recodeClusterY()` | Recode the wrong clusters or modules |
| `celdaUmap()`, `celdaTsne()` with celda_CG | Module columns in another order, so the coordinates differ |
| `celdaUmap(maxCells = )` with celda_C | Stops with "invalid first argument" |
| `factorizeMatrix(counts, model)` | Same wrong names, for model objects |
| `perplexity(counts, model)` | Slightly different value (45.58498, not 45.5857) |

Not affected: `perplexity()` on an SCE, `logLikelihood()` and `reorderCelda()`
on an SCE.

Three related problems:

- `moduleHeatmap()` gives a cluster a transparent color when a lower cluster
  number is unused, also with the levels kept: it asks for as many colors as
  there are clusters in use, then picks them by label number.
- `reorderCelda()` for model objects doesn't number the clusters without gaps
  when a level is unused (1, 3, 4, 5 instead of 1 to 4), so the order doesn't
  follow the similarity.
- `plotDimReduceCluster(specificClusters = 3)` highlights cluster 4 when level
  2 is there but unused: the colors are chosen by level, but ggplot2 gives them
  to the clusters in use, in order.

## Fix

One internal helper, `.labelsToIntegers(labels, n = NULL)` in
`R/celda_functions.R`:

- If every level is a whole number from 1 up, each label keeps its own value.
  Levels such as "Inf" don't count as whole numbers.
- Otherwise (names such as "T cell") labels are numbered by level position, as
  now.
- With `n` (the K or L of the model), a label above `n` stops with a clear
  error.

Use it instead of `as.integer()`/`as.numeric()` wherever stored labels are
read:

- `R/factorizeMatrix.R` (SCE and model methods), `R/clusterProbability.R`,
  `R/loglikelihood.R`
- `R/celda_functions.R`: `recodeClusterZ()`, `recodeClusterY()` and the two
  model versions. They also keep unused levels instead of dropping them, in
  number order, also when `from` and `to` are text.
- `R/splitModule.R`, `R/featureModuleLookup.R`, `R/celda_heatmap.R`,
  `R/plot_dr.R` (`plotCeldaViolin()`), `R/celdaProbabilityMap.R`,
  `R/findMarkersTree.R` (`celda` input)
- `R/moduleHeatmap.R`: default modules are a factor, which would index by
  position. Each cluster in use gets a color, in order, as in
  `celdaHeatmap()` and `plotCeldaViolin()`.
- `R/celda_C.R`, `R/celda_CG.R`, `R/celda_G.R`: only the code that prepares
  counts for UMAP and t-SNE.
- `R/plot_dr.R`: `plotDimReduceCluster()` uses the same color rule. Needed
  here because recoding now keeps unused levels.
- `R/reorderCelda.R`: `factor()` instead of `as.factor()`, so that numbering
  is always without gaps. For celda_CG, clusters and modules are both numbered
  again before the first `factorizeMatrix()` call, which checks both.
- `inst/rmarkdown/CeldaCG_PlotResults.Rmd`: goes through the module labels in
  use. Otherwise its probability plots, now chosen by label, would be paired
  with the heatmaps of other modules.

These have to change together: `moduleHeatmap()`, for example, takes module 4
from `factorizeMatrix()` by position today.

The fitting code (`R/recursiveSplit.R`, `R/split_clusters.R`,
`R/initialize_clusters.R`) isn't changed, so fits can't change.

**Why not restore the levels in the setters instead?** That wouldn't fix
objects that are already saved, labels changed through `rowData()` or
`colData()`, or model objects.

## Tests

New `tests/testthat/test-labels.R`:

- `.labelsToIntegers()`: complete, missing first, middle and last levels,
  levels in text order ("1", "10", "2"), names, integers, `NA`, and a label
  above `n`, also above the largest integer; duplicate numbers ("1", "01"),
  zero, negative, decimal and infinite levels, `NULL`.
- For celda_CG, celda_C and celda_G: each function in the table gives the same
  result with the level dropped as with it kept.
- `splitModule(module = 4)` changes only features of module 4.
- `recodeClusterY()` on an object with an unused level: every label ends up
  where the mapping says, and the names in `factorizeMatrix()` match.
- `recodeClusterZ()`, the two model versions, unused levels kept, and level
  order with text in `from` and `to`.
- A label above K or L stops with the clear error in the functions users call,
  for SCE and model objects.
- `celdaUmap()` and `celdaTsne()` input for all three models, also with
  `maxCells`.
- `findMarkersTree()` with `celda` input, and `moduleHeatmap()` with the default
  modules.
- `moduleHeatmap()` colors: none is transparent.
- `plotDimReduceCluster(specificClusters = )` with an unused level.
- `factorizeMatrix()` and `reorderCelda()` for a model with a missing or unused
  level.

A prototype gives the right result for each case above, and passes the existing
suite (1,021 tests). For the three bundled SCE objects and the three bundled
models, whose labels are complete, 15 and 6 function results per object are the
same as before.

## Results change

Yes, but only for objects with a missing lower level (wrong names, splits or
plots before), cluster colors in `moduleHeatmap()` when a cluster is unused, and
the level set after `recodeClusterZ()`/`recodeClusterY()`, which keeps unused
levels. The highlighted cluster in `plotDimReduceCluster()` changes when a level
is unused. An object with a label above its K or L now stops in
`factorizeMatrix()`, `perplexity()` and other functions that use the model
parameters (decision 1). `reorderCelda()` still numbers such labels again.
Labels that are complete but whose levels are in text order ("1", "10", "2") now
get their own number too. Fits don't change, nor do results for objects with
complete labels in number order.

## Size and version

About 150 changed code lines in 16 files, one PR, version 1.31.17, a NEWS entry
for #549. No new exports, no vignette changes.

## Approved decisions (2026-12-31)

1. A label above the K or L of the model stops with a clear error. K and L are
   not raised to match, as that would hide that the model and labels disagree.
2. #549 is a candidate for the RELEASE_3_24 update, listed in #546. Nothing is
   ported now.

## Left for another PR

`.initializeCluster()` numbers `zInit` and `yInit` by level position, so labels
whose levels are in text order get other numbers as starting values. The groups
stay the same. To be filed as its own issue, since it is in the fitting code.

## Antigravity review (2026-12-31)

Antigravity reviewed this spec and the prototype. Each point was checked by
running it. Added from the review: the color fix in `plotDimReduceCluster()`,
the K and L check for model objects, the level order after recoding with text,
infinite and very large labels, more tests, and four corrected statements. The
`.initializeCluster()` point is left for another PR, as above.

## Changes after the code reviews

`/code-review` and a check against this spec led to three changes: the report
template is fixed here (it was planned for #469), all plots use one color rule,
and `reorderCelda()` numbers both label sets again first. The `recodeClusterZ()`
and `recodeClusterY()` help now describes `from` and `to` by label.

Antigravity's code review added the K and L check in `logLikelihood()`, level
positions for labels too large for an integer when K or L isn't given, and tests
for `reorderCelda()` on an SCE and `logLikelihood()`.
