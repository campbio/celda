# Spec: factorizeMatrix, clusterProbability and perplexity fixes (#492, #493, #494, #542)

Base: `campbio/devel` at e7d24a02 (1.31.11). Branch:
`fix/factorize-perplexity`, version 1.31.12. Tracking issue: #546.
Approved by the maintainer on 2026-12-30; see Decisions. Line numbers refer
to the base.

The fix was tried first on a separate copy of the package (the "prototype"
below). The draft tests were run on both the current code and that copy, and
the existing test suite on the copy: everything passes except one expectation
in `test-celda_C.R` that #494 has to change (decision 3).

## Summary

| Issue | Reproduced | Fix |
|---|---|---|
| #492 | yes | `colSums()` instead of base `.colSums()` |
| #493 | yes, and wider than reported | leave zero columns as zero in one shared helper; keep K and L |
| #494 | yes | check `numResample` only when resampling, with `.isPositiveInteger()` |
| #542 | yes, for celda_C and celda_CG, and in `clusterProbability()` too | take sample names and codes from the labels, with unused levels dropped |

No result changes for objects that work today, except the sample column
names described under #542.

## #492 clusterProbability on sparse celda_G results

**Reproduced.** `celda_G(m, L = 5, nchains = 1, maxIter = 3)` then
`clusterProbability(fit)`: `'x' must be numeric or complex`. It also fails
when `m` is an ordinary integer or numeric matrix, because `celda_G()`
stores the counts of a matrix input as a `dgCMatrix`. It works when the SCE
has a dense assay, like the shipped `sceCeldaG`, which is why the example
passes. celda_C and celda_CG work on sparse counts.

**Root cause.** `R/clusterProbability.R:224-227` calls base `.colSums()`,
which needs a base matrix.

**Fix.** `lgbeta <- lgamma(seq(0, max(colSums(counts))) + beta)`, as
`R/celda_G.R:330-331` does. `Matrix::colSums` is already imported.

**Test** (`test-clusterProbability.R`, new): fit celda_G, store the counts
as a `dgCMatrix`, and expect no error, one row per feature, L columns, rows
that sum to 1, and the same values as for the dense counts. Fails now with
the error above.

**Results change:** no.

## #493 factorizeMatrix with an empty module or cluster

**Reproduced**, for integer and sparse input, and for an empty module at the
end or in the middle of the range:

| Case | counts | proportion | posterior |
|---|---|---|---|
| celda_G or celda_CG, empty module | ok | ok | Division by 0 |
| celda_C or celda_CG, empty cluster | ok | ok | ok |
| only one module or cluster has members | ok | `'x' must be an array of at least two dimensions` | module: Division by 0; cluster: ok |
| module with members but only zero counts (after subsetting cells) | ok | Division by 0 | ok |
| celdaModel path, empty module in the middle | ok | ok | Division by 0 |

So the title is wrong about clusters: an empty *cluster* alone doesn't fail,
because beta is added to every row. `reorderCelda()` and `perplexity()` on
the SCE fail in the first case.

The third row is easy to reach: `factorizeMatrix(sce[, celdaClusters(sce) == 2])`.

**Root cause.**
- Posterior: delta is added only to features that belong to a module, so an
  empty module's column sums to 0, and `fastNormProp()` stops
  (`R/factorizeMatrix.R:281-283` for CG, `:525-527` for G).
- Proportion: `mat[, uniqueZ]` drops to a vector when only one group has
  members (`:257`, `:263`, `:384`, `:509`; no `drop = FALSE`). The index is
  also based on membership, not on the column sum, so a module with only
  zero counts still divides by 0.

**The issue's first suggestion is not enough.** Using `max(y)`/`max(z)` on
the SCE path:
- doesn't fix an empty module in the middle (the model path, which does
  this, fails there too);
- drops trailing columns from `counts` and `proportion`, which work today,
  so the dimensions would depend on which groups happen to be empty, and
  code that looks up module or cluster L or K by number would go out of
  bounds.

**Fix.** Keep K and L, and guard the columns. Add to `R/factorizeMatrix.R`:

```r
# Normalize each column to proportions. Columns that sum to zero, such as
# those of an empty module or cell population, stay zero.
.normalizeNonEmpty <- function(mat) {
  ix <- colSums(mat) > 0
  mat[, ix] <- normalizeCounts(mat[, ix, drop = FALSE],
    normalize = "proportion")
  return(mat)
}
```

Use it for the four `proportion` blocks (replacing the
`uniqueZ`/`uniqueY` code) and for `gs` in the two `posterior` blocks. The SCE
and celdaModel paths share these helpers, so both are fixed.

### Contract of factorizeMatrix() after this PR (for the plots PR)

1. **Dimensions.** SCE path: always the stored L module and K cluster
   columns or rows, named `L1..L<L>` and `K1..K<K>`, in all three types,
   whichever groups are empty. This is unchanged for `counts` and
   `proportion`. celdaModel path: `max(y)` and `max(z)`, as now, so trailing
   empty groups are left out and middle ones are kept.
2. **Position.** Column j is integer code j of the stored label factor. It
   is label j as long as the factor has every level from 1 up. See
   follow-up 1 for the exception.
3. **Empty module.** All-zero column in `module` for `counts`, `proportions`
   and `posterior`. Zero row in `cell` (G, CG) and `cellPopulation` (CG) for
   `counts` and `proportions`. In `posterior`, a small positive row (beta
   only) in `cell` for G and `cellPopulation` for CG; celda_CG has no
   posterior `cell` matrix. `geneDistribution` is 1 in `counts`, for the
   pseudogene, not 0.
4. **Empty cluster.** All-zero column in `module` (C) or `cellPopulation`
   (CG), and zero row in `sample`, for `counts` and `proportions`. In
   `posterior`, the column is uniform (1/number of rows) and the `sample`
   row comes from alpha only. Unchanged.
5. **Errors.** No NaN, NA or error because a group is empty, with one
   exception this PR doesn't change (#550): on sparse counts, fewer cells than K, or
   fewer features than L, still stops with "'K' cannot be bigger than the
   number of columns in 'counts'" (decision 5).
6. **Samples.** One `sample` column per sample that has cells, in factor
   level order, named from the current labels.

Consequence for callers: to find empty modules, use
`colSums(fm$counts$module) == 0` or `tabulate()`, not the dimensions.

**Callers checked with an empty module on the prototype**

| Caller | Before | After |
|---|---|---|
| `reorderCelda()` G, CG | Division by 0 | works; labels become 1..4, L stays 5 |
| `perplexity()` G, CG | Division by 0 | finite value |
| `clusterProbability()` CG | ok | ok, finite, L columns, rows sum to 1 |
| `moduleHeatmap()`, `celdaProbabilityMap()` CG | ok | ok |
| `celdaHeatmap()` CG | `argument is of length zero` | same: `topRank()` returns NULL names (#513) |
| `featureModuleTable()` CG | `vector size cannot be infinite` | same, also #513 |

The last two belong to the plots PR. The zero columns are what `topRank()`
already gets today, so #513 can be fixed independently of this PR.

**Tests** (`test-factorizeMatrix.R`, new):
- G and CG, module L and module 2 emptied: no error, L column names in all
  types, zero column, other posterior columns sum to 1.
- C and CG with an empty cluster: K columns, zero in `counts` and
  `proportions`, uniform in `posterior`. This passes now; it pins the
  contract.
- C and CG subset to one cluster, and G and CG with one module in use: only
  that column sums to 1.
- G and CG with a module that has only zero counts: zero `proportions`
  column, `posterior` column sums to 1.
- celdaModel with module 2 empty: zero posterior column.
- `reorderCelda()` and `perplexity()` run with an empty module.

All except the empty-cluster test fail now, on `expect_no_error()`, with the
errors above.

**Results change:** no. `factorizeMatrix()` and `perplexity()` were
`identical()` before and after for three new fits and the three shipped SCE
objects. Only calls that stopped with an error now return.

## #494 numResample check

**Reproduced** with a small grid search:

| numResample | doResampling = TRUE | doResampling = FALSE |
|---|---|---|
| 0 | `subscript out of bounds` | stops with the validation message |
| -1 | `invalid 'ncol' value (< 0)` | stops with the validation message |
| 2.5 | runs, with 2 resamples | runs |
| `c(2, 3)` | `'length = 2' in coercion to 'logical(1)'` | same error |
| `NA_real_` | `invalid 'ncol' value (too large or NA)` | `missing value where TRUE/FALSE needed` |

**Root cause.** `R/perplexity.R:460` has the condition inverted
(`!isTRUE(doResampling) & ...`), and `:469` uses `seq(numResample)`.

**Fix.** `if (isTRUE(doResampling) && !.isPositiveInteger(numResample))`,
with the same message, and `seq_len(numResample)`. `.isPositiveInteger()`
already exists (`R/findMetaCells.R:375`) and covers length, NA, type and
whole numbers. `Inf` passes it, and still stops with R's
`invalid 'ncol' value`; not worth changing a shared helper here.

Add "Ignored when \code{doResampling} is \code{FALSE}." to
`@param numResample`.

**Test** (`test-perplexity.R`, new): the validation message for 0, -1, 2.5,
`c(2, 3)`, `NA` and `"2"` when resampling; no error for
`doResampling = FALSE` with 0 or `"2"`; one column for `numResample = 1`; the
message also for the SCE method. Fails now.

**An existing test must change.** `tests/testthat/test-celda_C.R:95-96`
expects an error for `numResample = "2"` with the default
`doResampling = FALSE`, which is the inverted behavior. Add
`doResampling = TRUE` to that call (decision 3).

**Results change:** no for valid input. `numResample = 2.5` now stops
instead of running twice.

## #542 a fitted SCE after a sample is removed

**Reproduced** for celda_C and celda_CG, dropping the first, middle or last
of three samples, or keeping only the last: `length of 'dimnames' [2] not
equal to array extent` from `factorizeMatrix()` and `perplexity()`.

The issue misses three effects of the same cause:
1. `clusterProbability()` stops with `subscript out of bounds` when a sample
   other than the last is removed.
2. For celda_CG, `celdaUmap()`, `moduleHeatmap()` and
   `celdaProbabilityMap()` fail on the subset with the `dimnames` error.
   `celdaProbabilityMap()` also fails for celda_C.
3. **Wrong names without an error.** After changing labels with
   `sampleLabel(sce) <- value`, `factorizeMatrix()` still uses the names from
   the fit. Renaming A, B, C to Z, Y, X gives columns `A B C` where the data
   are in the order `X Y Z`, so the column holding old sample C (now X) is
   named "A".

Labels stored as character (by assigning the `colData` column directly) also
fail, because `as.integer()` gives NA.

**Root cause.** Names come from `metadata(altExp)$celda_parameters$sampleLevels`
(`R/factorizeMatrix.R:65`, `:90`; `R/celda_CG.R:975`), but counts per sample
come from the labels. The codes are `as.integer(sampleLabel)` with unused
levels kept (`R/factorizeMatrix.R:208`, `:359`; `R/perplexity.R:58`, `:69`;
`R/clusterProbability.R:52`, `:68`), while the matrices have one column per
sample present. Fixing the names alone, as the issue's first half suggests,
would leave `theta[, s]` in `perplexity()` out of bounds.

**Fix.** Use `.processSampleLabels(labels, ncol(counts))`, which #488 made
drop unused levels:
- `.factorizeMatrixC()` and `.factorizeMatrixCG()`: process the labels, take
  `s` and the column names (`levels(sampleLabel)`) from them, and remove the
  `sNames` argument and its five callers' code. One caller is
  `.prepareCountsForDimReductionCeldaCG()` in `R/celda_CG.R` (`:975`,
  `:1007`), so that file loses two lines. This also fixes `celdaUmap()` and
  `celdaTsne()`.
- `perplexity()` (SCE method) and `clusterProbability()`: compute `s` the
  same way.
- `perplexity()` for celda_C and celda_CG model objects (`R/perplexity.R:129`,
  `:179`): the same, so that `s` always matches the columns from
  `factorizeMatrix()`. A model whose labels have unused levels already fails
  here with `subscript out of bounds`. `celda_C()` and `celda_CG()` can't
  create one since #488, but the class allows it.

`logLikelihood()` only counts the samples present; a subset gives the same
value as refreshed labels, so it needs no change. `sampleLevels` in the
metadata stays as a record of the fit; nothing reads it for results any more
(`splitModule()` copies it into an internal model object only).

For the shipped objects, the stored names, the factor levels and the model
names are the same, so nothing changes for them.

**Perplexity is correct, not just error-free.** On the prototype, for C
and CG and five subsets (first, middle, last sample removed; last only;
shuffled cells), `perplexity(subset)` matches both a calculation written
independently in base R and the value the current code gives when the labels
and metadata are refreshed by hand, to 12 digits. For example, celda_C with
the first sample removed gives 59.6334428119 all three ways.

**Meaning.** K, L, the priors and the cluster labels are those of the fit;
counts per sample and per cluster are recomputed from the remaining cells.
So perplexity of a subset is that of the existing clustering on those cells.

**Tests.**
- `test-factorizeMatrix.R`: for `sceCeldaC` and `sceCeldaCG`, drop samples 1,
  2 and 5; names and counts must equal a `table()` of clusters by sample.
  Rename the samples in reverse order; names and counts must follow the
  labels.
  `celdaUmap()` runs on a celda_CG subset, which covers `R/celda_CG.R`.
- `test-perplexity.R`: celda_C subset equals a direct calculation in the
  test; celda_CG subset equals the refreshed object; model objects with
  an unused level give the same value as without it.
- `test-clusterProbability.R`: C and CG subsets equal the refreshed object.

All fail now with the errors above.

**Results change:** the sample column names are corrected for objects
relabeled with `sampleLabel<-`. Nothing else.

## The PR

**Files**
- `R/clusterProbability.R`, `R/factorizeMatrix.R`, `R/perplexity.R`
- `R/celda_CG.R`: two lines removed. Not in the planned list; no other
  Wave 1 PR should need these lines.
- `tests/testthat/test-clusterProbability.R`, `test-factorizeMatrix.R`,
  `test-perplexity.R` (new, so they don't conflict with other PRs)
- `tests/testthat/test-celda_C.R:95` (decision 3)
- `vignettes/celda.Rmd:253` (decision 4)
- `man/factorizeMatrix.Rd`, `man/resamplePerplexity.Rd` through `make docs`
- `NEWS.md`, `DESCRIPTION` (1.31.12)

About 100 changed non-test lines. One commit per issue, in the order #492,
#542, #493, #494, so #492 and #542 can be cherry-picked on their own.

**Docs.** Add a `@details` to `factorizeMatrix()`: an empty module or
cluster keeps its row or column, an empty module's `module` column is zero,
and sample columns cover the samples that have cells. No article needs a
change (`celda_pbmc3k.Rmd` only calls `factorizeMatrix(sce)`).

**Draft NEWS**
```
* `clusterProbability()` now works for `celda_G()` results with sparse
  counts, which include every fit on a plain matrix. It stopped with "'x'
  must be numeric or complex" (#492).
* `factorizeMatrix()` no longer stops with "Division by 0" when a module is
  empty, or with "'x' must be an array of at least two dimensions" when only
  one module or cell population has members. An empty module has a column of
  zeros. `perplexity()` and `reorderCelda()` had the same problem (#493).
* `resamplePerplexity()` now checks `numResample` when `doResampling = TRUE`,
  and ignores it otherwise. It did the opposite (#494).
* `factorizeMatrix()`, `perplexity()` and `clusterProbability()` now work
  after all cells of a sample are removed from a fitted
  SingleCellExperiment, and so do `celdaProbabilityMap()` and, for
  `celda_CG()` results, `moduleHeatmap()`, `celdaUmap()` and `celdaTsne()`.
  The sample names in
  `factorizeMatrix()` now follow the current sample labels. After labels
  were changed with `sampleLabel()`, it could show the wrong names (#542).
```

**Related packages.** `.processSampleLabels()` and the changed functions
aren't among the helpers copied to decontX. A GitHub code search found no use
of `factorizeMatrix` in singleCellTK; the searches for `clusterProbability`
and `resamplePerplexity` hit a rate limit, so those are unchecked. No
exported signature changes.

**Risks**
- `.processSampleLabels()` stops on NA labels with a clear message. NA labels
  in an SCE were not usable before either.
- If the `celda_sample_label` column has been deleted, the labels are NULL
  and all cells count as one sample. celda always writes the column.
- `celdaProbabilityMap(level = "sample")` still fails for celda_CG when only
  one sample is left. That is #500, in the plots PR.
- `make check-full`, `bioccheck`, `coverage` and `docs` have not been run.

## Decisions (approved 2026-12-30)

1. **#493: keep K and L.** Empty modules are zero columns. This changes
   nothing that works now, handles middle and trailing empty groups the same
   way, and keeps numbers usable as indices. The dimensions can still differ
   from the celdaModel path, so the issue's proposed test ("dimensions match
   the celdaModel path") is not used.
2. **Accept the small perplexity difference between the two paths.** With a
   trailing empty module, the SCE path reserves beta for it and the model
   path doesn't: 59.633 against 59.389 on a toy celda_G fit with about 240
   counts per cell. The gap shrinks as counts per cell grow. celda_C and an
   empty trailing cluster already behave this way. Grid search perplexity
   uses only the model path, so comparisons across K and L aren't mixed.
3. **Change the existing `numResample = "2"` test.** It asserts the inverted
   check (see #494). Add `doResampling = TRUE` to the call at
   `test-celda_C.R:95`, which keeps what it tests.
4. **Fix the vignette call here,** with #494. `vignettes/celda.Rmd:253` (an
   `eval = FALSE` chunk) has `resamplePerplexity(cgs, celdaList = cgs,
   resample = 2)`, which stops with `unused argument (resample = 2)`. It
   becomes `resamplePerplexity(cgs, doResampling = TRUE, numResample = 2)`.
5. **The sparse "fewer cells than K" stop is #550, not this PR.**
   `src/matrixSumsSparse.cpp:23` and `:58` stop when K is larger than the
   number of cells or L than the number of features. The dense code has no
   such check. The same check is what stops a sparse fit with K larger than
   the number of cells, so removing it needs a check in the models first.
6. **No release port now.** The release is updated once, when all the bugs
   are fixed.

The "No perplexity measurements" message in `R/perplexity.R` is #554, a
later PR.

## Found on the way, not in this PR

1. **Labels with a missing middle level.** If the label factor has levels 1,
   2, 4, 5, `as.integer()` turns 4 into 3, so features of module 4 are in
   column `L3`. This can happen after `droplevels()` or
   `celdaModules(sce) <- value`; subsetting keeps the levels. The same
   conversion is used throughout the package, so changing it only in
   `factorizeMatrix()` would make it disagree with the plots. Suggest a new
   issue.
2. **`celdaUmap()` on a celda_C fit with sparse counts** stops with
   `Unknown input data format`, also without subsetting. Suggest a new issue
   if there isn't one.

## Antigravity review

Reviewed by `agy-celda-factorize`. It agreed with all four root causes, the
fixes and contract items 1, 2, 4 and 6, and confirmed that the draft tests
fail on the current code and pass on the prototype. Each point was checked
against the code:

| # | Point | Result |
|---|---|---|
| 1 | #494 breaks `test-celda_C.R:95-96` | **Accepted.** Confirmed by running the suite on the copy; it's the only failure. Decision 3. |
| 2 | celdaModel `perplexity()` methods (`:129`, `:179`) keep unused levels | **Accepted**, fix and test added. It fails the same way today, so this PR doesn't cause it. |
| 3 | Sparse counts still stop when cells < K or features < L | **Accepted as a finding, not as a fix here.** Confirmed. Contract item 5 now says so. Decision 5. |
| 4 | Tests miss `celdaUmap()`, a single module, zero-count modules and empty clusters | **Accepted**, all four added. |
| 5 | celda_CG has no posterior `cell` matrix | **Accepted**, contract item 3 reworded. |
| 6 | `celdaProbabilityMap(level = "sample")` fails for one sample | **Accepted.** Already #500; noted under Risks. |
| 7a | Two line numbers off by one | **Accepted**, corrected. |
| 7b | Helper should use 2-space indentation | **Accepted**, matches `.lintr`. |
| 7c | Also use the helper for `proportions$cell` | **Rejected.** A cell with no counts isn't an empty group, and the models reject such cells. Returning zeros would hide bad input. |
| 7d | Check counts after renaming; test the SCE method and `"2"` | **Accepted**, added. |
