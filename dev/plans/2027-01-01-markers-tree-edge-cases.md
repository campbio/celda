# findMarkersTree edge cases (#467, #558, #562, #583, #584, #585, #586, #590)

Checked against `campbio/devel` e3f9d72f (1.31.22). Part of the bug-fix work
tracked in #546. Status: approved on 2027-01-01, with every recommendation.

All eight issues reproduce. #584 and #586 share a cause: a split that separates
nothing. It also makes `plotDendro()` fail for trees without metaclusters, and
#584's fix covers that. #590 is wider than reported: repeated cell names give a
wrong tree without a message.

Antigravity reviewed this spec; see the end. No recommendation changed.

**What changes for calls that work today**, from a prototype compared on 240
simulated data sets, each with and without metaclusters (415 trees built by both):

| | Changes |
|---|---|
| Every cluster can be separated (345 trees) | Nothing in rules, dendrogram or branch points. The predictions of 6 cells in 4 trees (#467). |
| Some clusters can't be separated (70 trees) | Dendrogram; fewer empty rules in 60 of them (#586). Predictions stay the same. |
| Two or more noise clusters, overlapping metaclusters, repeated cell names, markers constant in their cluster | See #558, #562, #590, #585. |

Line numbers are in `R/findMarkersTree.R` at the base commit.

## Decisions

### 1. #467: which side does a value equal to the cut-off belong to?

Where the cut-offs come from:

| Metric | Cut-off | Can a cell of the node equal it? |
|---|---|---|
| Balanced split (1679) | halfway between two neighboring values | No, apart from rounding |
| Modified F1 (1527) | between two neighboring values | No, apart from rounding |
| Pairwise AUC (1426) | the largest of the cut-offs between the marked cluster and each other one | Yes, a cell of a *third* cluster |

So ties are much rarer than the issue suggests. In 3,888 splits of simulated
counts, no cell of the node had the cut-off's value. Ties do occur in prediction,
mostly for cells that are already in the wrong branch.

| Option | Trees | Predictions |
|---|---|---|
| **A. Predict with `>`, as in the split** | Same | 14 cells in 9 of 1,445 trees changed. 4 became right, none became wrong. |
| B. Split with `>=`, as in the prediction | Can change | Not measured |

**Recommended: A.** The tree is built with `>`, so this makes prediction follow it.
In the pairwise AUC case the tied cell is never of the marked cluster, so "down" is
also the right answer. With B it would count as having the marker.

### 2. #558: what happens to clusters that dbscan calls noise?

The issue says this wasn't seen in a real run. It is now: with real UMAP and
dbscan, clusters of 2 to 6 cells were noise in 51 of 270 simulated data sets. Four
of these had two such clusters, which were put together in "M0". A single noise
cluster already gets its own metacluster, named "M0".

Balanced accuracy for those four data sets:

| Data set | Now: together | A. Own metacluster | B. Nearest one |
|---|---|---|---|
| 1 | 0.64 | **0.83** | 0.55 |
| 2 | 0.86 | 0.86 | **0.90** |
| 3 | 0.77 | **0.86** | 0.77 |
| 4 | **0.81** | **0.81** | 0.78 |

**Recommended: A.** It was never worse than now. "Nearest" relies on distances
between groups in a UMAP, which mean little: in half of the cases it wasn't the
nearest metacluster in the features themselves. Noise clusters without a marker are
still merged by the top-level step, as for any metacluster. Four data sets are few,
so this rests more on the reasoning than on the numbers.

Names: noise clusters are numbered after the others (M1, M2, then M3, M4). "M0" goes
away, also for a single noise cluster. If every cluster is noise, no metacluster
was found and the tree is built without metaclusters, as now.

### 3. #562: what to do with `metaclusters` lists that don't fit?

| Case | Example, four clusters | Now | Recommended |
|---|---|---|---|
| a. Named like a cluster that isn't listed | `list("3" = 1:2)` | Cluster 3 joins silently | **Stop** and name it |
| b. A cluster in two metaclusters | `list(A = 1:2, B = 2:4)` | Stays in the first, or an unclear error | **Stop** and name it |
| c. Empty list, or only empty elements | `list()`, `list(A = NULL)` | Unclear error | **Same as `NULL`** |
| d. A cluster twice in one metacluster | `list(A = c(1, 1), B = 2:4)` | Unclear error | **Count it once** |

- **a:** renaming it instead would give the user a name they didn't choose.
- **b changes an existing test.** "a cluster listed in two metaclusters stays in the
  first one" was added in #567 to keep the behavior until #562 was decided. It
  would expect the error instead. **Approved.**
- **c:** #560 made `NULL` mean "not given". The alternative is an error. An empty element
  next to others is ignored, as now.

### 4. #583: stop or warn, and for which arguments?

**Recommended: stop,** as for `celda` with `seurat` (#560). With a warning, the user
still gets a tree for other clusters than the ones they gave.

Two more arguments are ignored in the same lines: `featureLabels` with either
object, and `counts` with `seurat`. **Recommended: include them.** Otherwise
somebody's own gene labels are still ignored silently. Scripts that pass one of
these without need will now stop.

### 5. #584: keep inseparable clusters together, or stop?

**Recommended: keep them together,** as trees without metaclusters do. Stopping would
lose the whole tree because of two clusters. Their cells are predicted as
"MISSING", also as in those trees.

### 6. #586: end the branch only with `reuseFeatures = TRUE`, or always?

A split separates nothing when the metric finds no cut-off for any feature. With
`reuseFeatures = TRUE` the same split is repeated forever. With `FALSE` it is
repeated with every remaining feature. Example with six more features, rules of
cluster 1:

| | Levels with a real split | Levels that separate nothing |
|---|---|---|
| Now, `FALSE` | 1, 2 | 3, 4, 5, 6, 7 |
| After, both | 1, 2 | 3 |

**Recommended: always.** The extra levels hold only rules with an `NA` cut-off.
Removing them changed no prediction, and no real split came after an empty one in
any of the 415 trees. One empty level stays, because #559 decided to keep such nodes
and a test covers it. The alternative, only for `TRUE`, changes no result but keeps
these levels.

**One loss, found in the review:** with pairwise AUC, a real split can follow an empty
one. After a one-off split, the next level tries only the balanced metric, which can miss
a cut-off between tied values ("Left out", 2). The level after that tries one-off
markers again and can find it. I could reproduce this with made-up data: 6 of 100 cell
orders. The rule after the empty level is then no longer listed. It was never of use: the
cells were already predicted as "MISSING" at the empty level, and the tree couldn't be
plotted. Fixing the missed cut-off brings the split back at the right level.

### 7. #585: check the variance over all shown cells, or not at all?

Since #557, `plotHeatmap()` draws a constant row in the middle color, so the check
is no longer needed.

| Option | Marker constant in its own cluster | Only gene is constant in all shown cells |
|---|---|---|
| **A. Remove the check** | Shown | Plotted |
| B. Check all shown cells | Shown | Still stops |

**Recommended: A.** B would still fail for the branch points that #584 makes
possible. With A, genes without counts in the shown cells also get a row when all
rows of a marker are plotted, as the help page says. The 8 heatmaps I compared, of
the bundled model and a sparse simulation, have the same genes as now.

## #467 Ties with the cut-off

- **Reproduced** with pairwise AUC: a cell of cluster 3 has the value 2, the cut-off
  for cluster 1. It is "down" in the tree, but its prediction is "MISSING".
- **Root cause:** `featValues > splitVal` (1734, 2040) and `sample >= cutoff` (2179).
- **Fix:** `>` in `.predictClass()`. The help page for `cutoff` becomes: above
  `cutoff` for direction 1, or not above it for direction -1.
- **Test:** the example above. The cut-off is 2 and the cell is predicted as "3".
  Also `getDecisions()` with both directions.
- **Changes:** predictions and performance, for tied cells only.

## #558 Noise clusters

- **Reproduced**, mocked and in real runs.
- **Root cause:** `mapping` (270-281) treats dbscan's 0 as a metacluster.
- **Fix:** a helper, `.separateNoise(mapping)`, called before the list is made (283).
- **Test:** `dbscan()` mocked with clusters 3 and 4 as noise gives M1 to M4. With
  only noise, the tree equals the one without metaclusters (passes now, a guard). Also one
  noise cluster, and dbscan numbers with a gap.
- **Changes:** trees with two or more noise clusters. For one, only its name, and
  possibly the order.

## #562 `metaclusters` lists

- **Reproduced**, all cases.
- **Root cause:** the labels of unlisted clusters and of metaclusters share one vector
  (308-311), and nothing checks the list beyond unknown clusters (300).
- **Fix:** a helper, `.checkMetaclusters(metaclusters, class)`, after that check.
  `unique()` on each element (297). A list without any cluster becomes `NULL` at the
  start. `rev()` and its comment (305-309) go. Messages:
  - "'metaclusters' has metaclusters with the name of a cluster that isn't listed: 3.
    Rename them, or list the cluster."
  - "Each cluster can be in only one of the 'metaclusters'. Listed more than once: 2."
- **Test:** one for each case, also with `autoMetaclusters = TRUE` for the empty list,
  and a cluster listed as a number and as text.
- **Changes:** a and b stop where some calls gave a tree. c and d work.

## #583 Ignored arguments

- **Reproduced** for `celda` and `seurat`.
- **Root cause:** lines 190-194 and 188 overwrite the arguments.
- **Fix:** check before that, with `missing()` and `is.null()`, so `NULL` still counts as
  not given. Message: "'features' and 'class' can't be combined with 'celda', which
  provides them."
- **Test:** each argument with each object stops, and names the argument; `NULL` works. Three
  arguments are listed with commas.
- **Changes:** these calls stop.

## #584 Clusters that no feature separates

- **Reproduced.** Also, for trees without metaclusters, `plotDendro()` stops with
  "replacement has length zero": in all 70 such trees of the comparison. The issue's
  own example avoids this, as its features run out.
- **Root cause:** in `.convertToDendrogram()` (2228), a split without an "up" group
  puts every class in branch 2, and branch 1 is an empty node. `dendrapply()` and
  `plotDendro()` fail on it.
- **Fix:** leave such splits out of the dendrogram, so their clusters are leaves of the
  same node. If no split is left, a helper, `.singleNodeDendrogram()`, returns one
  node with all leaves, in the order of the clusters.
- **Test:** the issue's example gives a tree with the four leaves, and `plotDendro()`
  works; `plotDendro()` also works for a tree without metaclusters, and for one where
  nothing can be separated. The heatmap of `M3_level_1` works, with and without genes.
- **Changes:** dendrograms of such trees, which couldn't be plotted. All 133 of these
  trees in the comparison can be plotted now.

## #586 Endless loop

- **Reproduced** with a time limit, also with metaclusters.
- **Root cause:** `.generateTreeList()` (1092) splits group 2 again, even if it holds all
  the classes the split started with.
- **Fix:** split a group again only if the other group isn't empty. Every further split
  then has fewer classes, so the loop ends.
- **Test:** the issue's example within `.withTimeLimit()`, which the test file already has,
  inside `expect_no_error()`. Cluster 1 has three levels. Fails now with "reached elapsed
  time limit". Also a metacluster's subtree, and one empty level with `FALSE`.
- **Changes:** decision 6.
- **Known limits:** the loss in decision 6. Also, if two values differ only by rounding, the cut-off can equal the
  larger one and the split separates nothing, though another feature might. The branch
  now ends there. It didn't happen in the 415 trees.

## #585 Constant markers in the heatmap

- **Reproduced** at the top level and for one-off splits, and the error with one gene.
- **Root cause:** `.removeZeroVariance()` gets only the marked cluster's cells (2974, 2991,
  3129, 3141).
- **Fix:** remove the function and its six calls.
- **Test:** f1 is a row of the heatmap, for one-off, balanced and top-level branch points
  and with genes; a tree with only f1 gives a heatmap.
- **Changes:** heatmaps gain the rows that were left out. Clustering can then also
  order the rows differently.
- **Depends on** `plotHeatmap()` drawing constant rows (#557). It is on `devel`;
  the plot PR of this wave must keep it.

## #590 Cell names

- **Reproduced.** Also:
  - A tree that starts with a one-off split ends after it without a message: accuracy
    0.5 instead of 1. The issue suspected this.
  - **Repeated cell names** give a wrong tree without a message: 0.5 instead of 1
    with every name used four times, and 0.975 with 5 of 80 repeated. This can happen
    when samples are combined.
- **Root cause:** the cells of a branch are looked up by name (1122-1138, 1210, 1745-1746).
- **Fix:** look them up by class. `.wrapBranchHybrid()` gets the classes of the branch,
  which the split already has, and the `group1` and `group2` cell names go. No
  names are made up, so `prediction` has names only if `features` has them.
- **Test:** unnamed and repeated names give the same rules as unique names, for one-off and
  balanced splits and with metaclusters. `prediction` has no names without cell names.
- **Changes:** trees with repeated names. None with unique names.
- **Not covered:** `plotHeatmap()`, and so `plotMarkerHeatmap()`, stops for a matrix with
  repeated cell names ("duplicate 'row.names' are not allowed").

## The PR

- **Commits:** #590, #586, #584, #585, #467, #558, #562, #583, with a test each. The
  heatmaps of #584's branch points need #585.
- **Files:** `R/findMarkersTree.R` (about 95 lines added, 90 removed),
  `tests/testthat/test-findMarkersTree.R`, `NEWS.md`, `DESCRIPTION` (version only), and
  `man/findMarkersTree.Rd` by `make docs`. `NAMESPACE` loses the import of `complete.cases`,
  which only `.removeZeroVariance()` used.
- **Functions changed:** `findMarkersTree()`, `plotMarkerHeatmap()`,
  `.generateTreeList()`, `.wrapBranchHybrid()`, `.getSplit()`, `.predictClass()`,
  `.convertToDendrogram()`. **New:** `.separateNoise()`, `.checkMetaclusters()`,
  `.singleNodeDendrogram()`. **Removed:** `.removeZeroVariance()`.
- **Help page:** the `cutoff` rule; what can't be combined with `celda` and `seurat`;
  rules for `metaclusters`; what happens to clusters that can't be separated.
- No vignette, article, singleCellTK or decontX code uses these functions.
- **Release port: none.** #590 (repeated names) is a wrong result and #586 never ends, so
  both could qualify, but this file differs from RELEASE_3_24 by about 900 lines and the
  earlier tree PRs are devel only.

**Draft NEWS**
- `findMarkersTree()` no longer needs cell names. Without them it stopped or returned
  an incomplete tree. With repeated cell names it mixed up cells, so trees change for
  such data (#590).
- `findMarkersTree()` with `reuseFeatures = TRUE` no longer runs forever when no feature
  separates some clusters. Trees with such clusters no longer repeat empty rules for
  every remaining feature (#586).
- `findMarkersTree()` now keeps the clusters of a metacluster together when no feature
  separates them, instead of stopping. `plotDendro()` now works for trees with such
  clusters (#584).
- `plotMarkerHeatmap()` no longer leaves out markers that are constant within their own
  cluster (#585).
- `findMarkersTree()` now predicts a cell whose value equals a cut-off as the tree was
  built, as not above it. A few predictions can change (#467).
- `findMarkersTree()` now gives each cluster that dbscan labels as noise its own
  metacluster. They were put together in one named "M0", so trees can change (#558).
- `findMarkersTree()` now stops when a cluster is in two `metaclusters`, or when a
  metacluster has the name of a cluster that isn't listed. An empty list is treated
  as not given (#562).
- `findMarkersTree()` now stops when `features`, `class` or `featureLabels` is given with
  `celda` or `seurat`, or `counts` with `seurat`. They were ignored (#583).

## Checks done

- The prototype passes `test-findMarkersTree.R` except the test in decision 3b, and
  `test-labels.R`. I haven't run the whole suite, `check-full` or lint.
- Draft tests for every issue fail on an assertion now and pass on the prototype.
- `seurat` is tested only with the small test object. Nothing was run on real data.

## Left out, possible new issues

1. **A branch with one feature left is never split**, as `.wrapBranchHybrid()` needs more
   than one (1223). Four clusters and three markers: accuracy 0.5, and 1 after adding
   a constant feature. With one feature, `reuseFeatures = TRUE` stops with "argument is of
   length zero" (1214).
2. **The tree can depend on the order of the cells.** With tied values, a cut-off is only
   considered where the sorted cells happen to change class (1455, 1559). For a marker
   with accuracy 0.95, 17 of 200 cell orders gave no split at all.
3. **Modified F1 cut-offs aren't halfway** between the two values (1527): 9.67 for values 0
   and 10 with 15 high cells. This doesn't matter for training cells.
4. **`metaclusters` without names are ignored** (`list(1:2, 3:4)`), and a repeated name stops
   with an unclear error. It would fit in `.checkMetaclusters()` if you want it in #562.
5. **Features without row names, or as a sparse matrix,** stop with unclear errors.
6. **`plotDendro(addSensPrec = TRUE)` can show the values under the wrong cluster**
   (2708). They are pasted in the order of the cells, not of the leaves. In one tree
   cluster 3's sensitivity of 0.85 was shown under cluster 2.
7. **`plotHeatmap()` stops with repeated cell names,** see #590.

## Antigravity review of the spec

It found the root causes right and agreed with every recommendation. I checked each
point against the code, and ran 1, 2, 3 and 5.

| # | Point | Outcome |
|---|---|---|
| 1 | `list(A = integer(0))` still stops with the unclear error | Confirmed, added to decision 3c |
| 2 | With pairwise AUC, a real split can follow an empty one | Confirmed, added to decision 6 |
| 3 | `plotMarkerHeatmap()` fails with repeated cell names | Confirmed, and the same in `plotHeatmap()` alone. Listed under "Left out" |
| 4 | The prototype still has `rev()` | Noted for the code |
| 5 | `.singleNodeDendrogram()` put cluster 10 before 2 | Confirmed, fixed in the prototype |
| 6 | Check both groups in #586; wording for three arguments | Accepted |
| 7 | More tests | Accepted, added to each issue |
| 8 | Lines missing in #590's root cause; #557 is already merged | Accepted, clarified |

## Code reviews

| Review | Finding | Outcome |
|---|---|---|
| Antigravity, and a fresh agent with the spec | An empty metacluster named like an unlisted cluster stopped | Confirmed, fixed with a test |
| Fresh agent | NEWS didn't say that a single noise cluster is renamed too | Added |
| Antigravity | A test comment named the wrong feature | Fixed |
| Antigravity | `getDecisions()` isn't in NEWS | Not added: it isn't exported |
| `/code-review` | With pairwise AUC, a real split after an empty one is lost | Not changed: accepted in decision 6 |

Added to the plan while coding: a small helper, `.checkNoneGiven()`, for #583's message,
and #584 is committed before #586, as the test of #586 needs it.
