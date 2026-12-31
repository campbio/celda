# Spec: grid search and celdaList fixes (#495, #496, #514, #547)

Base: `devel` at e7d24a02 (1.31.11). Branch: `fix/grid-search-lists`.
Approved by the maintainer on 2026-12-30; see Approved decisions. Part of the
bug-fix plan in #546. The fix was prototyped before approval to check this spec
(see Verification).

| Issue | Reproduced | What is left to fix |
|---|---|---|
| #514 | Yes, returns the wrong model | All of it, plus objects already saved with repeated indexes |
| #495 | Partly | `nchain`, the log file name, the dead `foreach` backend. The worker leak is already fixed by #534 |
| #496 | Yes | All of it. One claim is wrong: `logfile` is recorded as `"Celda"`, not `NULL` |
| #547 | Yes, plots the wrong perplexity | All of it. Found while writing this spec |

## #514: appendCeldaList can lead to the wrong model

**Reproduced.** Two `celda_C` grid searches, K = 3, `maxIter = 1`,
`nchains = 1`, random starts, seeds 3 and 5:

```
  index chain K seed logLikelihood
1     1     1 3    3     -307747.0   (list1)
2     1     1 3    5     -302451.7   (list2, best)
```

- `selectBestModel(appended)` returned list1's model (-307747.0), with no
  message.
- `subsetCeldaList(appended, list(seed = 5))` also returned list1's model.
- `selectBestModel(appended, asList = TRUE)` returned a row that says
  -302451.7 next to a model whose value is -307747.0.
- `celdatosce(appended)` stores `model = NULL`. `selectBestModel()` and
  `subsetCeldaList()` on the result then stop with "argument is of length
  zero".
- One list with perplexity and one without: "numbers of columns of arguments
  do not match". `celda_C` and `celda_G`: "names do not match previous names".
- Both lists with perplexity: the matrix is reset to 0 x 0 with no message,
  `mean_perplexity` stays, and `plotGridSearchPerplexity()` stops with "no
  rows to aggregate".
- A `celda_C` list and a `celda_CG` list with a fixed L append without an
  error, because both have only a K column.

**Root cause**
- `R/misc.R:57`: `rbind()` keeps both `index` columns.
- `R/celdaGridSearch.R:530`, `:580`, `:654`, `:687`: `match()` on `index`
  returns the first match.
- `R/misc.R:55-61`: `celdaGridSearchParameters` isn't set, and perplexity is
  always replaced by an empty matrix.
- `R/celdatosce.R:173`: the model type is read only from that list.

**Who reaches this.** `appendCeldaList()` takes `celdaList` objects only.
`celdaGridSearch()` has returned a SingleCellExperiment since 2020, so users
get a `celdaList` from old results or from
`metadata(altExp(sce))$celda_grid_search`. singleCellTK doesn't call
`appendCeldaList()`, `selectBestModel()` or `celdaGridSearch()`; it does call
`subsetCeldaList()` on `recursiveSplit*` results.

**Fix**
1. `appendCeldaList()` numbers `index` 1..n after the `rbind()`. Nested
   appends stay unique.
2. The two selector functions pick models by row position and stop matching on
   `index`. This also corrects appended objects saved by older versions, which
   renumbering alone would not.
   - `.bestRunRows(runParams)`: the row with the best log likelihood per
     parameter combination (`dt[, .I[which.max(logLikelihood)], by = group]`).
   - `.subsetCeldaListRows(celdaList, ix)`: subsets `runParams` and `resList`
     together. It replaces the same code in four methods.
   - `selectBestModel()` still resets row names, as now.
3. Combine `celdaGridSearchParameters`: keep a setting that is identical in
   both lists, otherwise record `NA` (it no longer describes every model).
   `paramsTest` becomes the union. This matters for #496, which reads
   `paramsFixed`. If either list has no recorded settings (it was combined by
   an older version), record only `model`.
4. `celdatosce()` takes the model type from `class(resList(x)[[1]])`, so
   lists combined by older versions convert too.
5. Perplexity: if the count checksums match and both lists have one row per
   model with the same number of columns, `rbind()` the matrices. Otherwise
   drop the matrix and `mean_perplexity`, with a message that says to run
   `resamplePerplexity()`. Means from different numbers of resamplings aren't
   comparable.
6. Stop if the model types differ. Stop if the `runParams` columns differ
   (ignoring `mean_perplexity`), and name the columns. These checks run before
   any warning or message.
7. Warn if both lists record `paramsFixed` and any entry differs, and name the
   entries. The order of the entries doesn't matter. `runParams()` doesn't
   show fixed values, so `selectBestModel()` would compare, for example, L = 4
   with L = 5 as if they were the same setting.

**What renumbering affects**

| Reads `index` | Effect |
|---|---|
| `subsetCeldaList(params = list(index = ))` | Can now reach list2's models. list1's numbers change only if list1 was already a subset (for example 2, 5 becomes 1, 2) |
| `selectBestModel()` | None, `index` is excluded from the grouping |
| `resamplePerplexity()`, `plotGridSearchPerplexity()`, `plotRPC()` | None, they work by position |
| `celdatosce()` | None, it copies the list |
| Bundled `celdaCGGridSearchRes`, `sceCeldaCGGridSearch` | None, already 1 to 9 |
| Log file names | A renumbered `index` no longer matches the one in the file name. Chain, K/L and seed still do |

Lists saved before May 2020 don't have the `celdaGridSearchParameters` slot.
Their settings count as unknown, so they can still be appended. Found in code
review, after the first version of this fix stopped on them.

Rejected: offsetting list2's index by `max(list1$index)`. It keeps list1's
numbers, but stays wrong if list1 already has repeats.

**Regression tests** (`test-celdaGridSearch.R`)
- **Best model in list2.** Fit four seeds, check that the fits differ, and
  append the worst and the best. Check that `index` is 1:2, and that
  `selectBestModel()` returns list2's log likelihood and labels, directly and
  after `celdatosce()`. Append a third list: `index` is 1:3, no warning. Fails
  now: `index` is 1, 1 and the model is list1's.
- **Lists saved by older versions.** Build one with `index` 1, 1 and no
  settings. Check `selectBestModel()` (also with `asList = TRUE`) and
  `subsetCeldaList(seed = )`, on the list and after `celdatosce()`. Unknown
  settings stay `NULL`. Fails now: list1's model, then an error.
- **Perplexity and checks.** Perplexity is combined and can be plotted. It is
  dropped with a message when only one list has it, the number of
  resamplings differs, or the checksums differ. Errors for different columns
  and model types; a warning for different `paramsFixed`, but not for a
  different order. Fails now: the matrix is empty.
- Compare log likelihoods and labels, not whole model objects: testthat
  errors while printing a difference between two S4 models, so the test
  wouldn't fail on its assertion.

**Results change:** yes, only for appended lists, where the returned model
was wrong.

## #495: partial matching, cluster, log file name

**Reproduced**
- With `warnPartialMatchArgs = TRUE`: "partial argument match of 'nchain' to
  'nchains'", once per run.
- Worker leak: **not reproduced, already fixed**. With `cores = 2` and
  `paramsFixed = list(algorithm = "bad")`, `showConnections()` has 0 rows
  before and after. The `on.exit()` at `:352` came with #534.
- **Still wrong after #534:** the stopped cluster stays registered with
  `foreach`. `getDoParName()` is "doParallelSNOW" and the user's next
  `%dopar%` stops with "invalid connection". This happens after successful
  runs too.
- Log names: `Celda_index-1_chain-1_K-3_seed-12345_Seed-NULL_log.txt`.

**Root cause**
- `R/celdaGridSearch.R:374`: `chainParams$nchain`.
- `:352-353`: registered, never replaced.
- `:384-385`: `chainParams$seed` is never set. The chain's seed comes from
  `allSeeds` (`:295`, used at `:393`) and is already in the name, because
  `runParams` has a `seed` column (`:309`). Refitting each chain with
  `runParams$seed` gave the same log likelihood in all four runs, so that
  column is the seed used.

**Fix**
1. `chainParams$nchains <- 1`.
2. In the same `on.exit()`, call `foreach::registerDoSEQ()` before
   `stopCluster()`, so it runs even if stopping fails. foreach is already imported.
3. Remove the `"_Seed-", ifelse(...)` part. The issue suggests putting the
   chain seed there, but that would print it twice. Names stay unique across
   chains and parameters because `index` is in them. With `seed = NULL` the
   name has `seed-NULL`.

`paramsFixed = list(nchains = 2)` stops with an error before and after. Only
the wording changes ("matched by multiple actual arguments").

**Regression tests**
- `withr::local_options(warnPartialMatchArgs = TRUE)`, then `expect_no_warning`
  for "partial argument match". Fails now.
- A failing run with `cores = 2`: `getDoParName()` is "doSEQ" (fails now), and
  the `showConnections()` count is unchanged (passes now; guards #534, which
  has no such test). The run fails whether or not celda is installed for the
  workers, so the test doesn't depend on that.
- `verbose = TRUE`, `nchains = 2`, K = 3:4, logs in a temporary folder:
  exactly the four expected names. Fails now.

**Results change:** no. Log file names change.

## #496: settings recorded as NULL

**Reproduced.** `celda_CG` with `paramsTest = list(K = 3, L = 4, stopIter =
1:2)` and `paramsFixed = list(algorithm = "Gibbs", zInitialize =
"predefined", zInit = z, splitOnLast = FALSE)`, then `subsetCeldaList()`:
all eight settings are `NULL`.

**Correction to the issue:** `logfile` is recorded as `"Celda"`.
`cgsparam$logfile` partially matches `logfilePrefix`. No file has that name.

**Root cause.** `.createSCEceldaGridSearch()` (`R/celdaGridSearch.R:717-730`)
stores the call's own arguments. `.subsetCeldaListSCE()` (`:735-792`) reads
settings that were never in that list.

**Options**

| | Store at grid-search time | Recover when a model is selected (recommended) |
|---|---|---|
| Objects saved by older versions | Stay `NULL` | Filled in |
| Settings varied in `paramsTest` | Needs a value per row | Read from the model's row |
| `celdatosce()` | Must copy the new fields | Already copies `paramsFixed` and `paramsTest` |
| If a default changes later | Correct | Old objects would show the new default |

The last row is the only drawback. The `celda_CG` defaults match those of May
2020, when the SingleCellExperiment form was added.

**Fix.** A helper `.modelSettings(celdaList, ix)` used by
`.subsetCeldaListSCE()`. For `algorithm`, `stopIter`, `splitOnIter`,
`splitOnLast`, `zInitialize`, `yInitialize`, `zInit` and `yInit`, where the
model has them, take the value from the model's `runParams` row, then
`paramsFixed`, then `formals()`. Pass the three choice arguments through
`match.arg()`, as the models do, so `"G"` is recorded as `"Gibbs"`. Read
`logfile` with `[["logfile"]]`, so it is `NULL`.

If the search's arguments were never recorded (no `maxIter`, as in lists
combined by older versions), the settings stay `NULL`. The defaults might not
be what was used.

`recursiveSplitCell()` and `recursiveSplitModule()` results also go through
this function. They choose these settings internally, so the defaults would be
wrong for them. The helper leaves them as they are (`NULL`), and recognizes
grid searches by the `chain` column in `runParams`.

**Regression tests**
- The case above for `celda_C`, checking each value. Fails now: `NULL`, and
  `logfile` is "Celda".
- For `celda_C`, `celda_G` and `celda_CG`, the settings equal those recorded
  by calling the model function directly. Fails now.
- `recursiveSplitModule()` then `subsetCeldaList()`: the settings are still
  `NULL`. Passes now; it guards against filling in wrong defaults.

**Results change:** no. Only the recorded settings.

## #547: perplexity rows kept after selecting models

**Reproduced.** `subsetCeldaList()` and `selectBestModel()` subset `runParams`
and `resList` but not `perplexity` (`R/celdaGridSearch.R:537-540`, `:584-585`,
`:658-661`, `:691-692`). With K = 3:4, three chains, `bestOnly = FALSE`, then
`selectBestModel()`, `plotGridSearchPerplexity()` plotted 29.22324 for K = 4;
its perplexity is 29.21411. Four rows with no K were added. The vignette
describes this workflow.

**Fix.** `.subsetCeldaListRows()`, added for #514, also subsets the perplexity
matrix when it has one row per model.

**Regression test.** Three chains for each K with 3 resamplings, on the
SingleCellExperiment and the `celdaList`: after `selectBestModel()` and
`subsetCeldaList()`, the row means of the perplexity matrix equal
`mean_perplexity`, and the plot has one point per model and resampling. Fails
now.

**Results change:** yes, the perplexity plots after selecting models.

## Found along the way, not in this PR

Filed as #552 to #555:

1. `selectBestModel()` on `recursiveSplit*` results returns zero models, with
   no error, though its help page lists them as input. Their column is
   `log_likelihood`, not `logLikelihood`.
2. `paramsTest = list(maxIter = ...)` is ignored (`R/celdaGridSearch.R:373`
   overwrites it).
3. `vignettes/celda.Rmd`, `best_only_cgs` chunk (`eval = FALSE`): it passes
   arguments the method doesn't have, and the text says "lowest" log
   likelihoods, not highest.
4. `plotGridSearchPerplexity()` and `plotRPC()` never give their "No perplexity
   measurements available" message for `celda_C` and `celda_CG`, because they
   test `is.null()` on a matrix (`R/perplexity.R:569`, `:668`, `:967`, `:1092`).
   Another PR of the same wave changes that file, so this one doesn't.

## The PR

- **R:** `R/celdaGridSearch.R`, `R/misc.R`, `R/celdatosce.R` (one line).
  About 210 lines added and 65 removed in the prototype.
- **Tests:** `tests/testthat/test-celdaGridSearch.R`. The commented-out
  `appendCeldaList` tests in `test-celda-functions.R` stay as they are.
- **Docs:** `appendCeldaList()` help (new numbering, perplexity, errors),
  `logfilePrefix` in `celdaGridSearch()`; `make docs` regenerates `man/`.
- **Vignettes and articles:** none need changes for these fixes.
- **Also:** `NEWS.md`, `DESCRIPTION` version bump (next z at merge time).
- **Commits:** #514 first, so it can be cherry-picked, then #547, #495, #496.

### Draft NEWS

* `selectBestModel()` and `subsetCeldaList()` could return the wrong model
  from a list made with `appendCeldaList()`, because the `index` values in
  `runParams()` repeated. They now return the right one, also for lists saved
  by older versions. `appendCeldaList()` now numbers the models from 1, keeps
  the search settings so that `celdatosce()` works on the result, and keeps
  perplexity when both lists have it. It stops with a clear error when the
  lists hold different model types or `runParams()` columns, and warns when
  their `paramsFixed` differ (#514).
* `plotGridSearchPerplexity()` and `plotRPC()` now show the right perplexity
  after `selectBestModel()` or `subsetCeldaList()`, which kept the values of
  all the models (#547).
* `celdaGridSearch()` with more than one core no longer leaves a closed
  cluster registered with foreach, which made a later `%dopar%` loop fail.
  Log file names no longer end in `_Seed-NULL`; the chain's seed was already
  in the name (#495).
* `subsetCeldaList()` and `selectBestModel()` on `celdaGridSearch()` results
  now record the algorithm, stopping, splitting and initialization settings
  of the selected model in `celda_parameters`. They were `NULL` (#496).

### Release port

None now. The release is updated once, when all the bugs are fixed. #514 and
#547 then qualify, since they return wrong results (1.30.3 has the same code);
#495 and #496 are devel only.

### Risks
- Code that reads log files by the old name breaks. None in celda or
  singleCellTK.
- `registerDoSEQ()` replaces a backend the user registered earlier. That
  backend is already replaced at `:353`, and foreach has no exported way to
  read and restore it.
- Appending lists of different model types used to work and now stops.
- `mean_perplexity` is dropped in some appends where it was kept before.

### Approved decisions
1. The perplexity row fix (#547) is included, with its own commit and test.
2. Different `paramsFixed` when appending: warn, not stop, since the lists can
   still be useful together.
3. No port to `RELEASE_3_24` now.
4. #496: recover the settings when a model is selected, rather than store them.

## Verification of the prototype

- Draft tests: 10. On `devel` 9 failed (the tenth is the
  `recursiveSplitModule()` guard); all passed with the prototype.
- Perplexity row fix: checked on both classes, with 3 resamplings.
- Existing tests for grid search, `celda_C`, `celda_G`, `recursiveSplit`,
  `findMetaCells` and `celda-functions` passed with the prototype.
- For lists that weren't appended, 8 `selectBestModel()`, `subsetCeldaList()`
  and `celdaGridSearch()` calls gave identical `runParams`, models and
  perplexity in both versions.

## Antigravity review of the spec

One round. The prototype was revised afterwards. It confirmed the root causes and line
numbers, the row-position approach, and that no reader of `index` was missed.

| # | Point | Decision |
|---|---|---|
| 1 | Lists combined by older versions have no settings, so the #496 helper would record defaults that may be wrong; a nested append also gave a false warning | **Accepted.** Confirmed in the code. Settings stay `NULL`, and only `model` is kept when merging |
| 2 | `plotRPC()` on a SingleCellExperiment reads the stored model name (`R/perplexity.R:829`), which is `NULL` for an old appended list that was already converted | **Rejected for this PR.** True, but rerunning the fixed `celdatosce()` solves it, and another PR in this wave changes that file |
| 3 | The draft test compared whole S4 models, against the spec's own advice | **Accepted.** Tests compare log likelihoods and labels |
| 4 | Warnings and the perplexity message came before the errors | **Accepted.** Errors are checked first |
| 5 | The `paramsFixed` warning depended on the order of the entries | **Accepted.** Compared by name; the warning names the entries |
| 6 | `is.null()` on the perplexity matrix hides the "No perplexity" message | **Accepted as a finding, not in this PR.** Listed above, item 4 |
| 7 | `registerDoSEQ()` is skipped if `stopCluster()` fails | **Accepted.** Order swapped |
| 8a | `algorithm = "G"` is recorded as "G" | **Accepted.** Uses `match.arg()` |
| 8b | An unexpected model class gives an unclear error | **Rejected.** The class comes from the fitted model, so it is always one of the three |
| 8c | Guard against a perplexity matrix with 0 columns | **Rejected.** `resamplePerplexity()` doesn't produce one |
| 8d | `celdatosce()` fails on an empty `resList`, and drops the seed | **Rejected.** `compareCountMatrix()` already fails first on an empty list. The dropped seed predates this and isn't part of these issues; `runParams()` has the seeds |
| 9 | Gaps in the tests | **Mostly accepted.** Added `celda_G`, `celda_CG`, `recursiveSplitModule()`, older lists on both classes, `asList = TRUE`, different resamplings and checksums, and perplexity on both classes. Not added: `plotRPC()`, which reads the same matrix as `plotGridSearchPerplexity()` |
