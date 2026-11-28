# findMarkersTree: rule cut-offs, gene-row duplicates, forced-marker minimum (#463, #464, #439)

One PR for three findMarkersTree output problems found while reviewing
#462. All three change `tree$rules`, so they are reviewed together. The
message and BiocCheck cleanup (#436, #422) is a separate PR.

## A. Rules keep their cut-offs (#463)

**Problem.** `findMarkersTree()` computes predictions while each rule still
has its cut value (`value`), then drops the column as "confusing". Without
it, `getDecisions(tree$rules, features)`, which is documented to take the
output's `rules`, fails ("replacement has 0 rows"). Users also can't apply
the rules themselves, as they have the feature and direction but not the
cut.

**Change.**
1. In `.mapClass2features()`, the rules column is named `cutoff` rather
   than `value`. (The split lists keep `value` internally; only the rules
   data frame changes.)
2. `.predictClass()` compares each cell with `ruleClass$cutoff`.
3. Remove both "Remove confusing 'value' column" blocks (the flat path in
   `.findMarkersTreeFlat()` and the metacluster path).
4. Roxygen `@return`: document `cutoff` ("the feature value that splits
   the classes: a cell follows the rule if its value is at least `cutoff`
   for direction 1, or below it for direction -1"). The gene-level columns
   are unchanged.
5. `getDecisions()` stays unexported; its Rd page already says it takes
   the `rules` element, which is now true.

Output change: every rules table gains a `cutoff` column, after
`direction`. Branch-point tables carry it too, as they are built from
the rules.

## B. No repeated gene rows at the top level (#464)

**Problem.** With `featureLabels` and `counts`, each rule's gene rows are
looked up in all branch-point tables combined. Level-1 rules can match two
tables:
- with no metacluster of more than one cluster, `.createBranchPoints()`
  builds `level_1` from every level-1 rule, and `top_level` holds the same
  rows, so each gene row is repeated;
- I also expect (to be confirmed by a test) that a metacluster with several
  clusters has its top-level rules once per cluster in `top_level`, since
  each cluster's rules table starts with them. Its gene rows would then
  repeat once per cluster.

**Change.** For a level-1 rule, look up gene rows only in `top_level`, and
remove duplicated rows from `top_level` before gene AUCs are computed. The
existing step that keeps only up rows of `top_level` in the returned
`branchPoints` stays where it is, after the gene lookup, since the rules
still need the down rows.

## C. Forced markers need a minimum statistic (#439)

**Problem.** `.addAlternativeSplitClass()` adds a forced marker whenever the
best unused feature singles out the class, with no minimum on its
statistic. A noise feature (stat 0.55 in the #439 fixture) can be shown as
a marker in the rules and dendrogram. Since #462 such markers no longer
affect predictions, but they still mislead.

**Change.** (Revised during implementation; see below.) A new argument,
`altSplitThreshold` (default 0.6, last in the signature so positional
calls still work), sets the smallest statistic a forced marker must have.
`.addAlternativeSplit()` and `.addAlternativeSplitClass()` take it; both
callers (flat tree and metacluster subtrees) pass it. After the existing
ambiguity check, if the best statistic is below it, no split is added and
a message says so: "No rule to separate 3 from 1, 2 reaches
altSplitThreshold (0.6). No alternative split added." The statistic is
the one shown in the rule's `stat` column. A value that is not a single
number in [0, 1] stops with an error naming the argument.

Why not `threshold`, as first approved: the forced-marker statistic is the
same harmonic mean as the modified-F1 one-off statistic, over the same
classes at the same node, so any feature reaching `threshold` would already
be a real one-off marker. Reusing `threshold` would leave `altSplit` with
almost nothing to add; two existing tests failed for this reason.

Why 0.6: forced-marker statistics measured on the test fixtures are 0.94
(near-marker), 0.70 and 0.67 (weak, overlapping markers), and 0.55 for
the noise feature reported in #439. 0.6 rejects the noise and keeps the
partial markers, and no existing test changes.

Docs: new `@param altSplitThreshold`; `@param altSplit` says a forced
marker is added only when its statistic reaches it.

Output change: forced markers with a statistic below 0.6 disappear from
`rules`, `branchPoints` and the dendrogram. Predictions and performance
don't change, as forced markers are not used for prediction (#462).

## Tests (written first, each failing on its assertion)

In `tests/testthat/test-findMarkersTree.R`:
1. #463: `getDecisions(tree$rules, features)` on a real tree returns the
   same labels as `tree$prediction` (flat tree, and a metacluster tree);
   rules have a `cutoff` column.
2. #464: the #464 fixture (three single-cluster metaclusters, two genes per
   feature) gives each rule's gene rows once: no duplicated rows in any
   `tree$rules` table. Same check on a tree with a multi-cluster
   metacluster.
3. #439: `.overlapFixture()`, where the forced marker on w has a
   statistic of about 0.70. At the default it is added; with
   `altSplitThreshold = 0.7` it is not, with the message. An invalid
   `altSplitThreshold` stops with an error.

Existing tests:
- "getDecisions skips rules marked as alternative" builds rules by hand
  with a `value` column. Its fixture's column becomes `cutoff`; the
  assertions stay as they are.
- "forced markers are not used for prediction" and "adds an alternative
  split to its own class" pass unchanged with the 0.6 default.

## Other

- NEWS: three entries under the development version.
- DESCRIPTION: 1.29.14 → 1.29.15.
- `make docs` for the Rd changes.
- No vignette or article calls `findMarkersTree()`; nothing to render.
- singleCellTK: a code search finds no use of `findMarkersTree`,
  `getDecisions` or rule columns.
- Checks: `make test`, `make coverage`; before the PR, `make check-full`
  and `make bioccheck`.
- Release port: none proposed. findMarkersTree has changed a lot in devel
  since 3.23 (#450 and others), so these fixes don't apply cleanly there.
