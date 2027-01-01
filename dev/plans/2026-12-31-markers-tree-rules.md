# findMarkersTree rules and branch points (#466, #468, #511, #559, #560, #563)

Checked against `campbio/devel` feef76ea (1.31.17). Part of the bug-fix work
tracked in #546. Status: Approved 2027-01-01, with every recommendation.

Five of the six issues reproduce. #466 doesn't, but checking it turned up a
wrong `class` column in the same rows. #511 is wider than reported: some branch
points mix two nodes of the tree.

**Trees, dendrograms, predictions, performance and feature-level `rules` don't
change.** In a prototype they were identical to the current ones for 712 random
trees. What changes is `branchPoints` and the gene-level tables.

Antigravity reviewed this spec. Added from the review: `is.null(counts)` (#560),
the sort that keeps NA (#559), `drop = FALSE` in `.getGeneAUC()` (#559), no
`hasArg()` in `.createBranchPoints()` (#511), the exact test changes (decision 5)
and the one-column guard (#563). The decisions are the same.

## Decisions

### 1. #466: leave the top-level down rows out of gene-level rules?

The issue says predictions may differ without them. They can't: a class with an
up rule is matched on that rule alone (`.predictClass()`, line 2191). In 152
random gene-level trees, `getDecisions()` gave the same labels with gene-level
as with feature-level rules, for the training cells and for altered ones.

So this is only about what the table shows. Example, `M1` of three
metaclusters, two genes per feature:

| Option | `tree$rules[["M1(1)"]]` |
|---|---|
| A. Leave out (now) | `f1 +1 f1a`, `f1 +1 f1b` |
| B. Keep | `f1 +1 f1a`, `f1 +1 f1b`, `f2 -1 f2a`, `f2 -1 f2b` |
| C. Leave out, and also return the feature-level rules as a new element | as A, plus `f1 +1`, `f2 -1` |

With the bundled celda_CG model and five metaclusters, a cluster has 9 to 36
rows with A and 100 with B.

**Decided: A**, with the help page saying so, and a test that
`getDecisions()` matches. The rows were left out on purpose, two existing tests
expect it, and B mostly adds the markers of other metaclusters.

### 2. #466: correct the `class` column of gene-level rules?

Found while checking #466. `class` is "the label the rules are for", but the
top-level gene rows of a metacluster with several clusters have the metacluster
there. Cluster 3 in metacluster `M34`:

| `level` | `feature` | `class` without genes | `class` with genes, now | after |
|---|---|---|---|---|
| 1 | f1 | 3 | **M34** | 3 |
| 2 | f3 | 3 | 3 | 3 |

**Decided: yes.** The metacluster is already in its own column.

### 3. #468: drop `level_1` when it repeats `top_level`?

Three metaclusters with one cluster each:

| | `names(tree$branchPoints)` |
|---|---|
| Now | `"level_1"`, `"top_level"` |
| After | `"top_level"` |

`level_1` differs only in also having the down rows, which are in `tree$rules`
without genes. Both heatmaps show the same 49 genes for the bundled model.

**Decided: drop it.** Nothing reads it: `plotDendro()` uses `top_level`,
`plotMarkerHeatmap()` uses the name it's given, and no vignette, article or test
uses `level_1` of such a tree. singleCellTK (572a6009) and decontX don't use
these functions. Code that asks for it gets the "Invalid branch point" error.
Trees without metaclusters keep their `level_1`. The alternative was to keep and
document it.

### 4. #511: one branch point for each node of the tree?

Branch points are told apart by marker name and statistic, not by node. When two
nodes on a level share a marker, they are mixed. Six clusters, where `s` splits
1-3 from 4-6, and `x` then marks both cluster 1 and cluster 4:

| | Level 2 branch points |
|---|---|
| Now | `level_2`: clusters 1-6 together |
| After | `level_2_one-off_B`: clusters 1-3; `level_2_one-off_A`: clusters 4-6 |

The heatmap mixes both nodes, and the gene AUC of `x` is computed over both
(up to 0.03 off in the random trees). In other cases a rule is in two branch
points, and its gene rows are listed twice.

It isn't rare: branch points changed in 127 of 356 random trees, 116 of them
because nodes were mixed. Those trees had only 5 to 14 features, so real data
should have fewer.

**Effect on existing code:** saved trees keep their own branch points, so their
names still work in both plots. After building a tree again, a script that uses
`level_2` can get the "Invalid branch point" error, and a name ending in a letter
can mean another split, without an error. NEWS says to check
`names(tree$branchPoints)`.

**Decided: yes.** The issue asks for this for balanced splits; one-off splits
have the same fault. Two smaller changes come with it:
- **Forced markers** of a balanced split stay with their split. Now they are
  separate only if the level has other nodes: `level_3_split_B` (split) and
  `level_3_split_A` (its forced marker) become one `level_3_split_A`. The
  letters of other splits on that level can move. The heatmap of that branch
  point shows only the split's own marker, not the forced one.
  The alternative was a table for each forced marker, but that isn't a node of
  the tree.
- **Dots in metacluster names** are kept: `CD4_T_level_1` becomes
  `CD4.T_level_1`. The current code replaces the last dot of every name.

### 5. #559: add gene-level output for trees without metaclusters, or document it?

Bundled model, `autoMetaclusters = FALSE`, with genes:

| | Now | After |
|---|---|---|
| `rules[["1"]]` | 10 rows, one per module | 100 rows, with `gene` and `geneAUC` |
| `plotMarkerHeatmap("level_1")` | all 100 genes | the top 10 per cluster's markers, 49 genes |
| `featureLabels` for the heatmap | must be given | taken from the tree |

**Decided: add it.** The same call with metaclusters falls back to such a tree
when no metacluster has a marker, or only one is found. So whether the `gene`
column is there depends on the data. `topFeatures` also starts to work.

Costs:
- Time and size: 20 clusters, 50 modules, 5,000 genes and 4,000 cells took 17 s
  instead of 8 s, and 11 MB instead of 0.5 MB. Leaving out `counts` or
  `featureLabels` avoids it, except with `celda` and `seurat`.
- `featureLabels` and `counts` that don't fit the features or cells now stop, and
  so do `counts` without row names, also with `celda`. They were ignored for
  these trees.
- **Two existing tests change** (approved), because they compare a call with gene
  input to one without. No assertion is removed or weakened:
  - "sums only the genes of each Seurat PC": the `expected` tree is built with
    `counts = counts` and `featureLabels = rep(c("PC_1", "PC_2", "PC_3", NA),
    c(4, 1, 4, 11))`. Every assertion stays as written.
  - "works with only one metacluster": a second tree, `flatWithGenes`, is built
    like `flat` plus the `counts` and `featureLabels` of the `explicit` call.
    Line 1328 becomes `expect_identical(explicit, flatWithGenes)`. `flat` and
    `expect_identical(auto, flat)` (line 1321) stay as they are.

  The changed comparisons pass on the current code and on the prototype.

These rules keep all their down rows, as in metacluster subtrees.

## #560 NULL arguments, and `celda` with `seurat` (first commit)

- **Reproduced.** `metaclusters = NULL` stops with "missing value where
  TRUE/FALSE needed". With both inputs, the celda model gives the features and
  the Seurat object the UMAP. With the bundled model and an unrelated 60-cell
  Seurat object, five metaclusters became two, without a message.
- **Also:** `counts = NULL` with `featureLabels` given returns rules with **no
  rows**, without a message. `featureLabels = NULL`, `celda = NULL` and
  `seurat = NULL` give unclear errors.
- **Root cause:** `hasArg()` is TRUE for an argument given as `NULL`, and `celda`
  and `seurat` are never checked together.
- **Fix:** make `NULL` the default of these five arguments and test with
  `is.null()`, also in `.celdaTreeInput()` (739), where `missing(counts)` would no
  longer work. Stop with "Give either 'celda' or 'seurat', not both."
- **Test:** calls with `NULL` are identical to calls without the argument; both
  inputs stop; `celda` without `counts`, or with `NULL`, asks for the counts.
- **Output changes:** none for calls that worked. Calls with both inputs stop.

## #511 Branch point names and nodes

- **Reproduced** with 32 nodes on a level: six are named `level_6_one-off_NA`.
  Balanced splits have the same problem. The issue's example is wrong: branch
  points are named within each metacluster, so many metaclusters can't cause it.
  It needs 27 nodes on one level of one tree, so at least 54 clusters.
- **Root cause:** `LETTERS[n:1]` (939, 943), and grouping by statistic (904) and
  by marker name (924-928). The first check (886-891) has the same fault.
- **Fix:** in `.createBranchPoints()`:
  - `.ruleNodes()` finds the node of each row: classes are in the same node if
    they followed the same rules in the same direction at every earlier level.
    `rules` needs no new column. Forced markers need no special case: skipping
    them gave the same nodes on all 280 levels of 81 trees that have them.
  - `.branchPointLetters(n)` continues after Z with AA, AB and so on. Up to 26
    the letters and their order are as now.
  - Names are built with `paste0()`, and the dead assignment (920) goes.
  - `hasArg(metaclusters)` (851) goes too, as `largeMetaclusters` is enough. That
    was its last use, so `make docs` also drops it from `NAMESPACE`.
- **Test:** the six-cluster example gives clusters 1-3 and 4-6; 32 nodes give
  32 names without NA; "CD4.T" keeps its dot.
- **Output changes:** decision 4.

## #468 `level_1`

- **Reproduced.** Without a metacluster of several clusters,
  `.createBranchPoints()` treats the tree as one without metaclusters (872).
- **Fix:** call it only when there are such metaclusters. Gene AUCs are then no
  longer computed twice.
- **Test:** the names are `"top_level"` only.
- **Output changes:** decision 3.

## #466 Gene-level rules

- **Not reproduced**, see decision 1. The wrong `class` is.
- **Root cause:** rule rows are replaced by rows of the `top_level` table, whose
  `class` is the metacluster (598).
- **Fix:** move the gene-level step into a helper, `.addGeneRows()`, which keeps
  the rule's own class. #559 uses it too.
- **Test:** each table has one class, its own; fails now. `getDecisions()` on
  gene-level rules matches `tree$prediction`; passes now and guards decision 1.
- **Output changes:** decision 2.

## #559 Trees without metaclusters

- **Reproduced**, also for the two fallbacks.
- **Fix:** `.findMarkersTreeFlat()` takes `featureLabels` and `counts` and calls
  `.addGeneRows()`. It relies on #511, as a gene's AUC needs one node per table.
- Two changes in `.getGeneAUC()`, or calls that work today would stop:
  - A node that no feature can split has no up class ("'response' must have two
    levels"). Its `geneAUC` is NA, and `sort(na.last = TRUE)` (1016) keeps its
    rows, which the default would drop.
  - `drop = FALSE` (985, 988) for a counts matrix with one row, which already stops
    with metaclusters ("incorrect number of dimensions").
- **Added after the code review**, as calls that work on devel stopped or gave
  wrong output:
  - `.addGeneRows()` stops if `counts` has no row names, or if the sizes of
    `featureLabels`, `counts` and `features` don't match. Without row names there
    were no rules. A data frame is converted.
  - One-off heatmaps choose the top genes by `geneAUC`, as the top level does.
    The genes of the first marker came first, and could fill every place.
  - `plotMarkerHeatmap()` uses the gene rows if every marker has a gene in `counts`,
    and takes the labels from these rows, by gene name. Otherwise, for example for
    a module matrix, it works as for a tree without genes. A balanced split is
    first reduced to its own marker, so its forced marker needn't be in `counts`.
  - Factor labels keep their order and colors in the heatmap, without unused levels.
  - Without metaclusters, the clusters in the heatmap keep the order they had.
    Gene rows are sorted by marker, which changed it.
  - Known limit: if `counts` has other names for some genes of a marker, only the
    genes found by name are shown, as in a subset of the genes.
- **Test:** rules and branch points have the gene columns, and match the rules
  without genes once these are removed; a node that can't be split keeps all its
  gene rows, with NA; one-row counts work with and without metaclusters; input
  that doesn't fit stops; the best genes of two markers are shown; module, partial,
  reordered and renamed matrices give the right rows and labels, also if a module
  has a gene's name; list and factor labels; the order of the clusters.
- **Output changes:** decision 5. Heatmaps of one-off branch points in metacluster
  subtrees can also change, if a cluster has several markers and more than
  `topFeatures` genes.

## #563 `plotMarkerHeatmap()` with one gene

- **Reproduced** for one-off and balanced splits, and for
  `plotHeatmap(featureIx = 1)`.
- **Root cause:** `semiPheatmap()` clusters the rows even if there is only one
  (`.clusterMat()` in `R/semi_pheatmap.R` stops).
- **Fix:** cluster rows only if `nrow(mat) > 1`, which fixes every caller, and
  columns only if `ncol(mat) > 1`. `plotMarkerHeatmap()` always has two or more
  cells, so the second only helps `plotHeatmap()` with one cell and
  `scaleRow = NULL`. With the default scaling, one cell still stops earlier. Also
  add `drop = FALSE` in `.removeZeroVariance()` (3174), for one-row counts.
- **Test:** each one-gene branch point of a tree, and `plotHeatmap()` with one
  feature or one cell, give a gtable. I also looked at the plot.
- **Plots change:** none that worked.

## Checks done

- With the two test changes in decision 5, the prototype passes the
  `findMarkersTree`, heatmap and label tests.
- Draft tests for every issue pass on the prototype and fail on an assertion on
  the current code. Calls that stop today are in `expect_no_error()`.
- Not tested on real data.

## The PR

- **Commits:** #560, #511, #468, #466, #559, #563, one test each. #559 needs #511.
- **Files:** `R/findMarkersTree.R`, `R/semi_pheatmap.R` (two lines),
  `test-findMarkersTree.R`, `test-plotHeatmap.R`, generated `man/` and `NAMESPACE`,
  `NEWS.md`, `DESCRIPTION`. About 145 lines added and 180 removed in `R/`.
- **Version:** the next one after whatever is merged (1.31.18 if first).
- **Help page:** the `NULL` defaults; `celda` or `seurat`, not both;
  `gene` and `geneAUC` no longer need metaclusters; which down rows are left out;
  how branch points are named. `getDecisions()`: gene-level rules work too.
- No vignette or article uses these functions.
- **Release port:** devel only.

**Draft NEWS**
- `findMarkersTree()` now gives one branch point for each node of the tree. Nodes
  on the same level that shared a marker were mixed, which also changed their gene
  AUCs. Some branch point names change, so check `names(tree$branchPoints)` after
  building a tree again. Names no longer become NA after 26 branch points, and keep
  dots in metacluster names. A forced marker of a balanced split is now in that
  split's branch point (#511).
- `findMarkersTree()` no longer returns a `level_1` branch point that repeats
  `top_level` (#468).
- The `class` column of gene-level rules is now always the cluster (#466).
- `findMarkersTree()` now also gives gene-level rules without metaclusters.
  `plotMarkerHeatmap()` then shows only the `topFeatures` genes (#559).
- `findMarkersTree()` now stops when `featureLabels` or `counts` don't fit the
  features or cells. They were ignored without metaclusters (#559).
- `plotMarkerHeatmap()` now chooses the genes of a cluster with several markers by
  AUC, and accepts other matrices for gene-level trees (#559).
- `findMarkersTree()` now treats `NULL` arguments as not given, and stops when both
  `celda` and `seurat` are given (#560).
- `plotMarkerHeatmap()` and `plotHeatmap()` now work with one gene (#563).

## Overlap with other PRs

- **Plot and UMAP follow-ups** may change the scaling in `plotHeatmap()`. This PR
  changes `semiPheatmap()`, so there is no conflict.
- **#467, #558, #562, #510, #512** change the same file later. #512 should come
  last.

## Left out, possible new issues

- `features` and `class` are ignored without a message when `celda` or `seurat` is
  given, for example your own `class` with a Seurat object.
- A metacluster whose clusters can't be separated by any feature stops with
  "argument is of length zero" while the dendrogram is built.
- `plotMarkerHeatmap()` leaves out a marker that is constant within its own
  cluster, even if it is high only there. If it's the only gene, the call stops
  with "number of rows of matrices must match".
- An empty `metaclusters = list()` gives an unclear error. It fits in #562.
