# findMarkersTree inputs and plotMarkerHeatmap (#470, #506-#509, #548)

Status: approved on 2026-12-30, with the decisions below. Base `devel` at
e7d24a02 (1.31.11). Checked with Seurat 5.5.1, SeuratObject 5.4.0, R 4.6.1.

A prototype was compared with the current code before approval:
- 70 integer-label trees (the test file's fixtures plus a 12-class one:
  flat, automatic and explicit metaclusters, with and without genes) are
  `identical()` to today's.
- All 144 expectations in the existing test file pass.
- Every draft test fails on current code and passes on the prototype.

## Approved decisions

1. celda_C models are rejected with a clear message.
2. Split Seurat v5 layers stop with an error that points to `JoinLayers()`.
3. The single metacluster crash is fixed in this PR, as #548.
4. Devel only; nothing is ported to RELEASE_3_24 now.
5. Filed separately and not fixed here: noise clusters grouped as "M0", no
   gene-level output for trees without metaclusters, and the unclear errors
   for NULL arguments (#558-#560).

The `silent` argument of `plotMarkerHeatmap()` isn't touched here, as the
plots PR changes it.

All line numbers are in `R/findMarkersTree.R` at the base commit.

## #506 Wrong genes summed for each PC

**Reproduced: yes** (Seurat object with a v3 `Assay`, 200 genes, 50 in the
PCA). For PC_3, 16 genes were summed and 4 of them were labelled PC_3; for
PC_5, 52 and 13. Training accuracy on three clearly separated clusters was
0.77; with the right genes it is 0.97. No error or warning.

Gene-level rows are wrong too. With shuffled loadings, a metacluster tree
listed 50 PC and gene pairs, and in 40 of them the gene doesn't belong to that
PC. `.getGeneAUC()` (888) matches the short `featureLabels` to
`rownames(counts)` by position.

**Root cause.** `featureLabels` (174) has one entry per gene in the PCA
loadings, but `counts[featureLabels==pc,]` (180) indexes all genes, so the
logical index is recycled.

The issue's two side claims:
- One-gene PC fails without `drop = FALSE`: true only when the recycled index
  selects one row, e.g. when every gene is in the PCA ("'x' must be an array
  of at least two dimensions").
- Ties give a gene several labels: true from the code (`which(x == max(x))`).

**Fix.** A helper, `.seuratTreeInput(seurat)`, returns `counts`, `class`,
`featureLabels` and `features`:
- One PC per gene: the highest loading, first PC on ties
  (`max.col(ties.method = "first")`).
- `featureLabels` is matched by gene name to the rows of `counts`, so it has
  one entry per gene in the assay and is NA for genes without a loading.
  Gene-level output and `plotMarkerHeatmap()` both need that length.
- Sum the labelled genes per PC with `rowsum()`, with PCs in the order of the
  loadings, then divide by column totals. Only the labelled genes are made
  dense; `counts` stays sparse.
  A cell with a total of 0 gets zeros; dividing by 0 would stop with "NA
  feature values".
- Stop clearly if no PCA gene is in the assay.

Not changed: genes are assigned by signed, not absolute, loading.

**Test.** v3 object, 20 genes, 9 with loadings, one PC with one gene. The tree
from `seurat =` has the same `rules` and `prediction` as a tree from PC sums
computed by hand. Fails now on both comparisons (18 of 60 predictions differ).
Also: shuffled loadings give the same tree; each gene row belongs to its PC;
`plotMarkerHeatmap()` works on the tree (its labels contain NA); a cell with no
counts in the PCA genes doesn't stop the run.

**Results change: yes**, for every `seurat =` call that ran before.

## #470 Seurat v5 objects

**Reproduced: yes.** `findMarkersTree(seurat = s)` with an `Assay5` object
stops with 'no slot of name "data" for this object of class "Assay5"', with
one layer or two, for both `autoMetaclusters` settings.

**Root cause.** Slot access at 168, 174, 234 and 235.

**Fix.** Use the accessors that Seurat re-exports, so DESCRIPTION doesn't
change:
- `Seurat::GetAssayData(seurat, assay = "RNA", layer = "data")`, which works
  for `Assay` and `Assay5`.
- `Seurat::Loadings(seurat, reduction = "pca")`
- `Seurat::Embeddings(seurat, reduction = "umap")`
- `Seurat::RunUMAP(..., verbose = FALSE)` instead of `suppressMessages()`
  (part of #422). The embedding is identical.

Clear errors for:
- no "RNA" assay, or no "pca" reduction;
- a v5 object without a `data` layer: `GetAssayData()` only warns and returns
  a 0 x 0 matrix, so suppress that warning and tell the user to run
  `NormalizeData()`;
- several `data` layers: tell the user to run `JoinLayers()`. Joining them in
  celda needs `SeuratObject::JoinLayers()`, which Seurat doesn't re-export.

**Test.** The same fixture as `Assay5` gives the same tree as the v3 object;
the automatic path runs; two layers, no `data` layer and no PCA each give their
clear error. Fails now with the slot error.

**Results change:** error before, works after.

**Fixture.** Built with `Seurat::CreateDimReducObject()` and hand-made loadings
(no `RunPCA()`), 20 genes x 60 cells, `skip_if_not_installed("Seurat",
"5.0.0")`, assay class set with
`withr::local_options(Seurat.object.assay.version = )`.

#506 and #470 are separate commits, #506 first, in the same PR.

## #507 `celda =` input

**Reproduced: yes, with one correction.**
1. celda_C: "argument is of length zero" for both `autoMetaclusters` settings.
   `factorizeMatrix()` has no `cell` element for celda_C (158).
2. celda_CG: "incorrect number of dimensions" with automatic or explicit
   metaclusters, but only when the model's labels are factors. That is the
   case for models fitted now and those from `resList()`. The bundled
   `celdaCGMod` has integer labels and works, so a test that uses it as is
   would miss the bug.
3. **Not reproduced: the issue is wrong about `hasArg()`.** For a function's own
   arguments `methods::hasArg(x)` evaluates `!missing(x)`, which becomes TRUE
   once the function assigns `x`. So the check at 606 already passes for `celda =`
   and `seurat =`, and metacluster trees from `celdaCGMod` have `gene` and
   `geneAUC` today. No change to the gating is needed.
4. The issue suggests `celdaModules()`; that has no method for model objects.
   `celdaClusters(celda)$y` is the right accessor.

**Fix.**
- A helper, `.celdaTreeInput(celda, counts)`, uses `celdaClusters()` and
  `factorizeMatrix(..., type = "proportion")`. Factor labels are handled by
  the #508 fix.
- Module labels are `paste0("L", as.integer(y))`, because `factorizeMatrix()`
  names its modules by integer code.
- celda_C: reject. The check is `methods::is(celda, "celda_CG")`,
  so celda_G models and SingleCellExperiment objects also get the message. It
  points to `features`/`class`, with `celdaClusters()` for the labels. It comes
  before the check for `counts`, which SingleCellExperiment users would omit.
- Trees without metaclusters never get gene-level output on any path, because
  `.findMarkersTreeFlat()` returns first. Not changed here.

**Test.** `celdaCGMod` with its labels turned into factors gives the same tree
as with integers, with automatic and explicit metaclusters and without
metaclusters; celda_C and SingleCellExperiment input stop with the message. These
fail now, except the case without metaclusters. An assertion that metacluster
trees have `gene` and `geneAUC` passes now and guards point 3.

**Results change:** none for calls that worked; calls that failed now work.

## #508 Character and factor labels

**Reproduced: yes, narrower than the issue says.**

| Labels | Automatic | Explicit metaclusters | None |
|---|---|---|---|
| integer | works | works | works |
| character digits ("1") | works | works | works |
| character names ("NK") | "'names' attribute [1]..." | works | works |
| factor of digits | "incorrect number of dimensions" | same error | works |
| factor of names | "'names' attribute [1]..." | "incorrect number of dimensions" | works |

**Root cause.** `sort(as.integer(unique(class)))` (256, 274) and assigning new
labels into a factor (288-290).

**Same code, not in the issue:**
- **Metacluster named like a cluster** (290). Each pass matches against the
  vector it is relabelling. `list("2" = 1, "9" = 2, "Z" = 3:4)` puts cluster 1
  in "9" instead of "2", without an error. With names as labels this is easy
  to hit, for example clusters called "M1" with automatic metaclusters, so it
  has to be fixed here.
- **Unused factor levels** without metaclusters: "missing value where
  TRUE/FALSE needed".

**Fix.** The issue's suggestion, `as.character()` at the start, isn't safe
alone: with 10 or more integer labels it changes the order of `rules` and
`classLabels` levels (1, 10, 11, 2). Instead:
- A helper, `.orderedClass(class)`, returns a factor without unused levels.
  Levels are in numeric order if all are numbers, else in the factor's own
  order, else sorted as `as.factor()` does today. For integers this equals
  `as.factor(class)`.
- Loop over `levels(class)` at 256 and 274.
- `metaclusterLabels <- as.character(class)`, and match with
  `class %in% metaclusters[[i]]`.
- Convert each `metaclusters` element with `as.character()`, so factors and
  numbers both match, and do the same for the merged clusters in
  `.mergeMetaclusters()` (1772).

**Test.** With automatic and explicit metaclusters: character and factor
versions of the labels give a tree identical to the integer one, and named
labels give the same metaclusters. Also: labels 1, 2, 10, 11 as character keep
numeric order; the same labels as a factor with unordered and unused levels match
the integer tree with explicit metaclusters; a metacluster named like a cluster
keeps its own cells, also for clusters "M1" to "M4" with automatic metaclusters.
The factor, named and collision cases fail now; digits as character pass, except
for the order. `expect_no_warning()` catches an "NAs introduced" warning.

**Results change:**
- Integer labels: none, except for the wrong relabelling above.
- 10 or more digit labels given as character, or as a factor in another order:
  the order of `rules`, `classLabels` levels and branch-point rows becomes
  numeric. In my comparisons of integer and character labels, predictions,
  each cluster's rules and the dendrogram were the same.

**dbscan noise as "M0": not in this PR.** Confirmed by mocking `dbscan()`:
unrelated clusters whose cells are mostly noise are put together in "M0".
Fixing it changes trees for integer labels, which this PR must not do.

## #509 `plotMarkerHeatmap()` without `featureLabels`

**Reproduced: yes**, 'argument "featureLabels" is missing, with no default',
for flat trees and for `top_level` and subtree branch points.

**Root cause.** `featureLabels == rownames(counts)` (2794).

**Fix.** Use `<-`, and reduce the two nested checks (2785-2796) to one: take
the tree's labels if present; otherwise, if none are given (or NULL), use
`rownames(counts)` when all markers are there, else stop with the existing
message.

**Test.** Works without `featureLabels` on a flat tree, on `top_level` and on a
subtree branch point, and with `featureLabels = NULL`. These fail now. The
existing error stays for unknown features.

**Results change:** none for calls that worked.

## #548 Only one metacluster

**Reproduced: yes**, with three classes of 20 cells and one feature each:
- The automatic step finds one metacluster when the classes overlap in the
  UMAP ("Identified 1 metaclusters").
- One explicit metacluster that holds every cluster, `list(A = 1:3)`, also
  when the clusters are well separated, and with gene-level input.

Both stop with "contrasts can be applied only to factors with 2 or more
levels". The same data gives a tree with `autoMetaclusters = FALSE`. A
`class` with a single cluster stops with the same error on all three paths.

**Root cause.** The top-level tree separates metaclusters from each other,
and `model.matrix()` needs at least two of them.

**Fix.**
- `.buildTopLevelTree()` returns NULL, with a message, when
  `metaclusterLabels` has one distinct value. The caller then builds the
  tree without metaclusters, as it already does when no metacluster has a
  marker. The message for that case moves into `.buildTopLevelTree()` too, so
  each reason gets its own. This runs after `metaclusters` is validated.
- The labels are counted, not the `metaclusters` list: `list(A = 1:2)` with
  a third, unlisted cluster gives two labels and works today.
- `class` with one cluster stops with a clear error.

**Test.** Automatic and explicit: the result is identical to the tree with
`autoMetaclusters = FALSE`, with the message. The partial list still gives a
metacluster tree. One cluster gives the clear error on all three paths.

**Results change:** none for calls that worked.

## The PR

**Files:** `R/findMarkersTree.R`, `tests/testthat/test-findMarkersTree.R`,
`man/findMarkersTree.Rd` and `man/plotMarkerHeatmap.Rd` (by `make docs`),
`NEWS.md`, `DESCRIPTION` (version only, 1.31.15). Six commits, one per issue,
in the order #508, #507, #506, #470, #509, #548, because #507 and #506 rely on the label
handling in #508.

**Docs.**
- `@param class`: integer, character or factor, and how they are ordered.
- `@param celda`: celda_CG only.
- `@param seurat`: normalized "RNA" assay, "pca" reduction, joined layers.
- `@return`: add `branchPoints`, and `gene`, `geneAUC` and `featureLabels` when
  they are present; it now says "six elements".
- `plotMarkerHeatmap`: `featureLabels` isn't needed when features are genes.
- No vignette or article uses these functions.

**Draft NEWS**
- `findMarkersTree()` with `seurat` now sums only the genes assigned to each
  PC. It summed mostly unrelated genes when the PCA used only some of the genes
  in the assay, which is the default, and listed wrong genes in gene-level rules.
  Results change for Seurat input (#506).
- `findMarkersTree()` now accepts Seurat v5 objects. Objects with split layers
  need `JoinLayers()` first (#470).
- `findMarkersTree()` with `celda` now works with metaclusters for celda_CG
  models whose labels are factors. celda_C models, which didn't work, now give a
  clear error (#507).
- `findMarkersTree()` now accepts character and factor `class` labels with
  metaclusters, and ignores unused factor levels. Labels that are all numbers
  are listed in numeric order. A metacluster with the same name as a cluster no
  longer takes the wrong cells (#508).
- `plotMarkerHeatmap()` no longer needs `featureLabels` when the tree's
  features are genes (#509).
- `findMarkersTree()` no longer stops when there is only one metacluster, found
  automatically or given. It builds the tree without metaclusters. A `class`
  with a single cluster now gives a clear error (#548).

**Release port: devel only.** #506 is a wrong result, so it meets the porting
rule, but in the release it is reached only with v3 `Assay` objects; default v5
objects stop with an error. The file differs from RELEASE_3_24 by about 900
lines, so a port would be written by hand. #509 alone is a one-line change
that would be easy to port.

**Related packages.** singleCellTK (local clone at 572a6009) and decontX don't
call `findMarkersTree()`, `plotMarkerHeatmap()`, `plotDendro()` or
`getDecisions()`.

**Interactions with issues left out**
- #466: `celda =` and `seurat =` metacluster trees always have gene-level rules,
  so once these calls work, more users can meet it.
- #468, #511: `level_1` and branch-point names don't change.
- #467: no change to cut-offs.
- #510, #512: same file; do them after this PR.
- #505: `plotMarkerHeatmap(silent = )` depends on the plots PR.
- #492-494: `.celdaTreeInput()` calls `factorizeMatrix()`, so rebase on that PR
  if it merges first, as #546 plans.

**Risks**
- Seurat makes the tests slower to start; they skip without it.
- `GetAssayData(layer = )` is the Seurat 5 interface. I haven't tested Seurat 4,
  and DESCRIPTION sets no minimum version.
- `RunUMAP()` sets the global random seed and ignores `seed`, as today.

## Implementation notes

- **Integer labels.** The comparison was repeated on the final code: 81 of
  81 trees are `identical()` to those from the base commit. They are the 70
  from the prototype, 8 from the new four-class fixture, and 3 from the
  bundled `celdaCGMod` (flat, automatic and explicit).
- **NA factor level.** Labels are converted before the check for NA, so NA
  as a factor level (`addNA()`) also gives "NA class values".
- **Factor labels in celda_CG models** (#507) are fixed by the #508 commit
  alone. Their test is in the #507 commit and fails on the base commit.
- **A cell without counts in the PCA genes** didn't fail before, because the
  wrong rows were summed. That test guards the new code.
- **One-gene branch points.** The heatmap test for a Seurat tree covers only
  `top_level`. `plotMarkerHeatmap()` stops with "only one row/column for the
  matrix" for a branch point with a single gene. That was already so for any
  tree and isn't changed here.

- **Unlisted cluster with a metacluster's name.** `metaclusters` can leave
  clusters out; each keeps its own label. If a metacluster has the same name,
  for example `list("3" = 1:2)` with an unlisted cluster 3, that cluster joins
  it. This is as before and isn't changed here, as those calls give a tree
  today, with integer labels too, and the choice between an error and
  another name is the maintainer's.

## Antigravity review of the code

| # | Point | Outcome |
|---|---|---|
| 1 | An unlisted cluster joins a metacluster with its name | Confirmed, and the same on the base commit. Not changed, see above. The NEWS entry now claims only what changed. |
| 2 | A PCA without loadings gives an `is.na(NULL)` warning before the error | Not reproduced: R 4.6.1 gives only the clear error. Added a test. |
| 3 | An NA in the data layer stops with a subscript error | Not reproduced: assigning one value allows NA in the index, so the call stops with "NA feature values". |
| 4 | The order of a factor's names isn't tested; an unexpected warning doesn't fail `expect_no_error()` | Accepted, both tested. |
| 5 | The version skips 1.31.12 to 1.31.14 | Intended: other PRs use them. |

## Why these decisions

- **celda_C.** It has no modules, so support would mean scoring every gene as
  a feature: 2.5 s for 1,000 genes x 1,000 cells without metaclusters, growing
  with both. It would also need a choice of normalization. The current code
  can't work for it, and users can already pass their own matrix as `features`
  with `celdaClusters()` as `class`.
- **Split layers.** Joining them needs SeuratObject in Suggests, a dependency
  change that needs an ADR. The user's fix is one `JoinLayers()` call.

## Antigravity review of the spec

Reviewed by `agy-celda-tree`, which found the root causes accurate. Its 17
points, checked against the code (it reviewed the first draft and prototype):

| # | Point | Outcome |
|---|---|---|
| 1 | Root causes are right | Noted. It didn't catch that the issue is wrong about `hasArg()`; I found that while checking its points, and corrected #507. |
| 2 | Check the Seurat version, or declare a minimum | Rejected. It would add a Seurat 4 branch I can't test here, or change DESCRIPTION. Listed as a risk. |
| 3 | Use `as.integer()` for module labels | Accepted; `factorizeMatrix()` does the same. |
| 4 | Prototype lacks the Seurat checks; hide Seurat's own warning; handle NULL in `plotMarkerHeatmap()` | Accepted, now in the prototype. |
| 5 | Check the model class before `counts` | Accepted. |
| 6 | Keep `counts` sparse; order PCs as in the loadings; avoid reading loadings twice | First two accepted. Third rejected: it's a cheap accessor call. |
| 7 | NULL arguments, and `celda` with `seurat` | Not in this PR: none of the five issues cover it. Filed separately. |
| 8 | Clear error for a single cluster | Accepted, in #548. |
| 9 | `as.character()` in `.mergeMetaclusters()` | Accepted. |
| 10 | Tests for the error paths, ties, order and empty cells | Accepted, including a missing RNA assay, no shared genes, ties, and celda_G. |
| 11 | No `suppressWarnings()` in tests | Accepted for #508. Kept for one Seurat call, which gives a once-per-session warning about its UMAP default. |
| 12 | More label cases | Accepted: factor of names, 10 or more labels with metaclusters, "M1" to "M4". |
| 13 | Heatmap tests for subtrees, NULL and Seurat trees | Accepted. |
| 14 | Mistake in the draft fixture's embedding | Accepted, fixed. |
| 15 | Where to check for one metacluster; confirm scope | Accepted, in #548. |
| 16 | #509 would be easy to port | Accepted, noted under the release port. |
| 17 | `@return` is out of date; NEWS omits new gene-level output for `seurat` | First accepted. Second rejected: that output already existed, with wrong genes. |

## Code review follow-up

`/code-review` found three problems in the first version, all fixed with a
test:
- A v5 object without a data layer but with `scale.data` was analysed on its
  scaled values, because Seurat searches for layer names by pattern. v5 assays
  are now asked for `"^data($|\\.)"`, which finds only `data` and its split
  layers (#470).
- A cluster listed in two metaclusters stopped the run. It stays in the first
  one again, as before this PR (#508).
- Large round cluster numbers such as 100000 didn't match the labels, because
  `as.character()` gives "1e+05". Numbers are now also compared by value
  (#508).
