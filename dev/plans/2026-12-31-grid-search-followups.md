# Grid search follow-ups (#552-#555, #561, #572)

Checked against `campbio/devel` feef76ea (1.31.17). Part of the bug-fix work
tracked in #546. Follows `2026-12-30-grid-search-lists.md` and keeps its
decisions. Approved 2027-01-01, with every recommendation; #572 was added then.
Prototyped in a scratch clone first.
Antigravity reviewed the spec: it corrected where `NA` is recorded and the
error texts, and added the order of the checks and a limit for combined lists
(#553, #554).

| Issue | Reproduced | Root cause |
|---|---|---|
| #552 | Yes, zero models and no message | `selectBestModel()` reads only the column `logLikelihood` |
| #553 | Yes | `celdaGridSearch()` overwrites the value. Five other settings are ignored the same way |
| #554 | Yes | `is.null()` on a 0 x 0 matrix |
| #555 | Partly | The call was already corrected with #494 (PR #564). The text is still wrong |
| #561 | Yes, also for `zInitialize` and `yInitialize` | `expand.grid()` makes text into factors |
| #572 | Yes, wrong lines in `plotRPC()` | One spline is fitted across all values of L |

## Approved decisions (2027-01-01)

1. **#552: support `recursiveSplit*` results** by reading either column name.
   This also works on objects that are already saved, and on two such lists
   combined with `appendCeldaList()`, where there is a real choice to make.
   Rejected: stopping, which takes away something the help page promises, and
   renaming the column, which breaks code that reads `log_likelihood`,
   including two existing tests, and would need this fix anyway for saved
   objects.
2. **#553: use `maxIter` from `paramsTest`**, like `stopIter`, rather than stop.
3. **Stop on the other settings that are ignored**, rather than warn. These
   calls run today and will stop:
   - `verbose`, `logfile`, `countChecksum` or `counts` in `paramsTest`
     (ignored with no message), or `nchains` (ignored with a warning);
   - `zInit` or `yInit` in `paramsTest`, unless the initialization is
     `"predefined"` (ignored, one fit for each cell or feature);
   - a name given twice in `paramsTest` (the second is ignored);
   - `maxIter` or `verbose` in `paramsFixed` together with `maxIter = NULL` or
     `verbose = NULL` in the call. These two do take effect today, but only
     with `NULL`.

   Everything else the new checks stop already stops today.
4. **Run the vignette example**, in a smaller form. It adds about 7 seconds to
   the vignette; the full version would add 22.
5. **Release port:** #552 and #553 are candidates in #546, since they return
   wrong results with no message. For #553, only the use of `maxIter`, not the
   new errors. Nothing is ported now.
6. **Fix #572 in this PR**, in its own commit.

## #552: selectBestModel on recursiveSplit results

**Now.** `recursiveSplitModule()` with L = 2 to 5, then `selectBestModel()`:
0 of 4 models, on the SingleCellExperiment and on the `celdaList`.
`plotGridSearchPerplexity()` on the result stops with "subscript out of
bounds".

**Why.** `.bestRunRows()` (`R/celdaGridSearch.R:678`) sets `logLikelihood` to
`NULL` for the R CMD check note. Without a column of that name,
`which.max(NULL)` selects nothing. `log_likelihood` is then also treated as a
parameter to group by.

**Every reader of the columns**

| Code | Uses |
|---|---|
| `celdaGridSearch()` (`:408`) | Writes `logLikelihood` |
| `recursiveSplitCell()`, `recursiveSplitModule()` (`R/recursiveSplit.R:975`, `:1808`) | Write `log_likelihood` |
| `.bestRunRows()` | The only reader |
| `subsetCeldaList()` | Any column the user names; works with both |
| `resamplePerplexity()`, `plotGridSearchPerplexity()`, `plotRPC()`, `findMetaCells()` | Neither: only K, L and the perplexity |
| `appendCeldaList()` | Needs the same columns in both lists, so a grid search and a `recursiveSplit*` list can't be mixed |
| singleCellTK | Neither; doesn't call `selectBestModel()` |

**Change.** `.bestRunRows()` uses whichever of the two columns is there, and
leaves it out of the grouping. With neither, it stops and names them.

These results have one model for each K or L, so `selectBestModel()` returns
all of them. It doesn't choose K or L, and shouldn't: log likelihoods aren't a
fair comparison between different K or L (in the test data they fall as K
rises). The help page will say so and point to `subsetCeldaList()`.

**Combined lists with different settings** (added after the code review). Two
lists fitted with, for example, another `beta` can be combined, and their log
likelihoods aren't comparable. For grid searches `appendCeldaList()` warns when
`paramsFixed` differs. It now gives the same warning for the settings that
`recursiveSplit*` records, if the model uses them: `alpha`, `beta`, `delta`,
`gamma` and `sampleLabel`, and `yInit` or `zInit` when both lists have the same
L or K.
- Labels are compared as groups, so other names, types or unused levels don't
  matter.
- There is no warning for settings that only affect the search or the numbering
  (`initialK`, `maxK`, `tempL`, `minCell`, `reorder`, `seed` and so on).
- Grid search lists get no new warnings, as they don't record these settings.
- Starting labels don't make log likelihoods incomparable, but they are
  included, as they are for `zInit` in `paramsFixed`.
- Until #528 is fixed, some `recursiveSplitModule()` fits ignore the priors, so
  the warning can name a prior that had no effect.

**Saved objects.** Results of `recursiveSplit*` saved by any version work
without changes. A saved result of `selectBestModel()` on them has no models
left; it has to be run again on the original object.

**Test.** For `recursiveSplitModule()`, and `recursiveSplitCell()` with and
without `yInit`: all models are kept, on both classes. In two combined lists,
the better model for each K is selected. Without either column it stops. Today:
8 of 11 expectations fail. For the warning: each kind of setting, a list that
was already combined, and the settings that don't matter. 5 of 6 fail without
it.

**Results change:** yes, only where nothing was returned before.

## #553: settings that are ignored

**Now.** With `maxIter = c(1, 8)` in `paramsTest`, every pair of runs is the
same fit, and uses the function's own `maxIter`.

**Why.** `:379` sets `chainParams$maxIter` after the values from `paramsTest`
were copied. Lines `:378` to `:383` do the same to the other settings.

I replaced each model by a function that returns its arguments, and tried every
argument in both lists:

| Setting | In `paramsTest` | In `paramsFixed` |
|---|---|---|
| `maxIter` | Ignored | Stops: "matched by multiple actual arguments" |
| `verbose`, `logfile`, `countChecksum`, `counts` | Ignored | The same error |
| `nchains` | Ignored with a warning | The same error |
| `zInit`, `yInit` | One fit for each cell or feature (57 identical fits for 57 cells). With `"predefined"`, an unclear error | Works |
| `sampleLabel` | Stops with a clear message | Works |
| `algorithm`, `zInitialize`, `yInitialize` | Stops (#561) | Works |
| All others | Works | Works |

`zInit` and `yInit` were meant to stop like `sampleLabel`, but the check
(`:278`) uses their old names, `z.init` and `y.init`. Two more cases: a name
given twice in `paramsTest` uses the first value for every run, and a name in
both lists gives the "multiple actual arguments" error.

**Change**
1. Use `maxIter` from `paramsTest` when it is there.
2. A helper, `.checkGridSettings()`, replaces the two checks at `:278-291`. It
   stops for, in this order:
   - `zInit`, `yInit` and `sampleLabel` in `paramsTest`. The current wording
     stays, and the message adds which setting to move to `paramsFixed`. This
     comes first because `test-celda_C.R:56` gives `sampleLabel` in both lists
     and expects this message;
   - the five settings `celdaGridSearch()` sets itself, in either list, and
     `maxIter` in `paramsFixed`. The message says that they are set from its
     own arguments (`x`, `maxIter`, `nchains`, `verbose`, `logfilePrefix`), as
     `countChecksum` has no argument of its own;
   - a name given more than once.
3. Record the right `maxIter` for a selected model. `.modelSettings()` (#496)
   takes it from the recorded argument, which would now be wrong. When
   `maxIter` is in `paramsTest`, the two `celdaGridSearch()` methods (`:139`,
   `:197`) record `NA`, which already means "differs between the models" in
   combined lists, and `.modelSettings()` then reads the model's row.
   - `NA` must not be set in `.createSCEceldaGridSearch()`. `celdatosce()`
     calls it too (`R/celdatosce.R:186`), and would replace the argument
     recorded by an older version, which is what those models really used.
   - Limit: when such an older search is combined with one that recorded
     another `maxIter`, or `NA`, its models show the `maxIter` of their row,
     which wasn't used.

**Tests.** The number of iterations of each model equals `maxIter` in its row;
the recorded value is right for a new search, an older one, and an older list
converted with `celdatosce()` (this fails if `NA` is set in the shared
function). Each setting above stops with its message. Today: 2 of 4 and 16 of
17 expectations fail.

**Results change:** yes, for searches with `maxIter` in `paramsTest`. The
`maxIter` column of searches that are already saved stays wrong; they have to
be run again. This goes in NEWS.

## #554: "No perplexity measurements available"

**Now.** Without perplexity, `celda_C` and `celda_CG` give "no rows to
aggregate" (`plotGridSearchPerplexity()`), or "Only one unique K value is
available" and "Only one combination of K and L is available" (`plotRPC()`),
which is misleading. `celda_G` is right.

**Change.** `length(...) == 0` instead of `is.null()` at `R/perplexity.R:573`,
`:672`, `:971` and `:1096`, as `celda_G` does.

**Test.** Both functions, three models, both classes. Today 8 of 12
expectations fail; the other four are `celda_G`.

**Plots change:** no, only the error message.

## #555: vignette example

**Now.** PR #564 already removed the arguments that don't exist, and the chunk
runs (22 seconds). Still wrong: the text says "lowest log likelihoods". The
example also resamples the perplexity, which isn't needed here, and selects K
and L before the best chain, so `selectBestModel()` never shows what the text
describes.

**Change.** Correct the text, and run this chunk:

```r
# Keep both chains for each value of K
cgsAll <- celdaGridSearch(simsce,
    paramsTest = list(K = seq(4, 6), L = 10),
    cores = 1,
    model = "celda_CG",
    nchains = 2,
    maxIter = 100,
    verbose = FALSE,
    bestOnly = FALSE)
runParams(cgsAll)

# Select the best chain for each value of K
cgsBest <- selectBestModel(cgsAll)
runParams(cgsBest)

# Select the final model
sce <- subsetCeldaList(cgsBest, params = list(K = 5, L = 10))
```

Run as written: 7 seconds. `sce` has the same clusters and modules as the
object it replaces, so the chunks after it don't change.

**Test.** The chunk is now run in `R CMD check`, so a wrong argument would
stop the build. Rendered with `make article FILTER=celda`. There is no
separate unit test for the text.

## #561: text settings in paramsTest

**Now.** `algorithm`, `zInitialize` or `yInitialize` in `paramsTest` stops with
"'arg' must be NULL or a character vector", with one core and with two.

**Change.** `expand.grid(..., stringsAsFactors = FALSE)` at `:301`.

**Checked by hand.** For `algorithm`, for `maxIter`, and for `algorithm`,
`zInitialize` and `maxIter` together: runs with `cores = 1` and `cores = 2` are
identical, each model is identical to a direct call with the values in its row,
and the settings recorded for a selected model (#496) are right.

**Test.** `celda_C` with two algorithms and two initializations, and `celda_G`
with two initializations: each log likelihood and each recorded setting equals
that of a direct call. One core only, because workers load the installed celda
(#533). Today all 4 expectations that run fail.

**Results change:** no, these calls stopped before.

## #572: plotRPC lines for several values of L

**Now.** For a `celda_CG` grid over several K and L, the lines don't follow the
points. In the bundled grid search the change at K = 6 is about -0.003 for each
L, but the lines show -1.06, -0.81 and -0.55. With a made-up curve that is the
same for each L (K = 2 to 12), they are up to 3.0 away. The points are right.

**Why.** `.plotRPCCG()` fits one `smooth.spline()` to the mean changes of all L
joined together (`R/perplexity.R:1005`), so the end of one L is smoothed into
the start of the next.

`smooth.spline()` also needs at least four points, so with fewer than five
values of K or L (and only one of them varying) `plotRPC()` stops with "need at
least four unique 'x' values" or "'tol' must be strictly positive and finite".

**Change.** A helper, `.smoothRPCLine(means)`, returns the spline, or the means
themselves when there are fewer than four. All three model functions use it;
`.plotRPCCG()` calls it once for each L, with `stats::ave()`. The limit is the
number of points, not of different values, as #572 says: a line with repeated
values can be smoothed, and has to stay as it is.

A second helper, `.completeRPCMeans()`, drops the K or L without a change, as
now, and stops when none are left. `smooth.spline()` stopped there before, with
the unclear `'tol'` message. Without this check the plot would now be blank.

`plotRPC()` labels every `sep`-th value from the first one, which isn't plotted,
so a small grid such as K = 2 to 6 had no x axis labels. A third helper,
`.rpcBreaks()`, labels every plotted value when none would get a label (added
after the code review).

**Checked with the prototype**, comparing the line data with the current code:

| Case | Result |
|---|---|
| `celda_C`, `celda_G`, `celda_CG` with only K or only L varying, five values or more; also uneven K, several chains, a missing perplexity | Identical |
| The same with two to four values | Now plotted, through the means |
| Several L: bundled grid, made-up curve, made-up curve with the last K missing for one L, one perplexity missing | The lines follow the points |
| `plotKnees = TRUE` | Knees use `mean_perplexity`, not the line, so they don't change. Grids with several K and L still stop with the same message |
| The last K missing for one L, or the first K for the first L | Plotted before and after, now with the right lines |
| Any other K missing for one L | Stops before and after, see Left out |
| No change can be calculated, because too many perplexity values are missing | Now stops with a clear message |

The plots of the bundled grid and the made-up curve were rendered before and
after, and looked at. `plotRPC()` has no `n` argument (the singleCellTK article
passes one, and stops with "unused argument", before and after).

**Tests.** In `test-recursiveSplit.R`, with the other `plotRPC()` tests: for the
made-up curve, each L has the same line as a grid with that L alone; for the
bundled grid, the lines equal the means; two to four values of K or L give a
plot for all three models; with five values or more the line is still that of
`smooth.spline()`; all three models stop when no change can be calculated; small
grids have labels, and other plots keep theirs.

**Plots change:** yes.
- The lines for `celda_CG` grids with several K and L.
- The x axis labels of plots that had none, usually because the largest K or L
  is less than `sep` above the smallest. In 203 combinations of model, range
  and `sep`, every plot that had a label keeps the same ones.

No vignette or article plot changes. The `plotRPC()` examples show the bundled
grid (K = 4 to 6), which gets the right lines and the labels 5 and 6.

## Ordinary grid searches stay the same

Ten searches, run with both versions: all three models, matrix and
SingleCellExperiment input, `paramsFixed`, `bestOnly` on and off, several
numeric settings at once, `seed = NULL`, and two with `cores = 2`. Also
`selectBestModel()` on five of them and on the two bundled grid searches, and
`subsetCeldaList()`. All 18 whole objects are identical, including run
parameters, models, perplexity and recorded settings.

## The PR

- **R:** `R/celdaGridSearch.R`, `R/misc.R` and `R/perplexity.R`, plus help text.
- **Tests:** five new tests in `test-celdaGridSearch.R` and one for #572 in
  `test-recursiveSplit.R`. All fail on assertions today and pass with the
  prototype. No existing test changes, and
  the nearby test files pass (652 expectations).
- **Docs:** `paramsTest` (what can be varied, and that `maxIter` there replaces
  the argument), `paramsFixed` and `maxIter` in `celdaGridSearch()`; what
  `selectBestModel()` does with `recursiveSplit*` results; `make docs`.
- **Vignettes:** `vignettes/celda.Rmd`. No article or report uses
  `celdaGridSearch()`.
- **Also:** `NEWS.md`, and the next free version in `DESCRIPTION` at merge.
- **Commits:** #552, #553, #561, #554, #572, #555.

### Draft NEWS (the final text is in `NEWS.md`)

* `selectBestModel()` now works on `recursiveSplitCell()` and
  `recursiveSplitModule()` results. It returned no models, with no message
  (#552).
* `celdaGridSearch()` now uses `maxIter` from `paramsTest`. It was ignored, so
  the `maxIter` column in `runParams()` of earlier results doesn't show what
  was used; run those searches again. Settings that can't be used in
  `paramsTest` or `paramsFixed`, such as `verbose` and `nchains`, now stop with
  a clear error (#553).
* `celdaGridSearch()` now accepts text settings such as `algorithm` in
  `paramsTest` (#561).
* `plotGridSearchPerplexity()` and `plotRPC()` now say that perplexity is
  missing for `celda_C` and `celda_CG` results (#554).
* `plotRPC()` now draws the right lines for `celda_CG` grid searches with
  several values of both K and L. One curve was fitted across all values of L,
  so the lines didn't follow the points; the plots of such grids change. It
  also works with fewer than five values of K or L, where it stopped with an
  error (#572).
* The vignette now shows how to select the best chain of a grid search (#555).

## Overlap with the other PRs

- **Label and argument checks (#519).** `maxIter = 0` in `paramsTest` was
  ignored and now reaches the model, which stops with "object 'llBest' not
  found" until #519 gives a clear message. `celdaGridSearch()` passes the
  model's message on, so it needs no check of its own. Either can merge first.
- **Others:** only `NEWS.md` and `DESCRIPTION`, as far as the issues show.
- **singleCellTK:** no effect, apart from the clearer perplexity message. Its
  app calls `plotRPC(sep = 10)`, so small ranges now get x axis labels.

## Left out

Possible new issue: `plotRPC()` stops with an unclear data.table error ("RHS of
assignment to existing column") when a `celda_CG` grid lacks a combination that
comes before another K of the same L, except the first K of the first L. Lists
combined with `appendCeldaList()` can have such gaps.

Too small for an issue: an empty or `NULL` value in `paramsTest` stops with an
unclear error about the `resList` slot, and so does a factor, with the #561
message.
