# Model inputs and dense sums (#471, #474, #528, #587, #588, #589)

**Status:** Approved 2027-01-01, with every recommendation.

Checked against `campbio/devel` e3f9d72f (1.31.22). Part of the bug-fix work
tracked in #546. Every fix was prototyped in a scratch clone. Antigravity
reviewed this spec; what changed is listed at the end.

| Issue | Reproduced | Root cause | Results change |
|---|---|---|---|
| #528 | Yes | The priors, `sampleLabel` and `reorder` aren't passed to most of the fits | Yes, see below |
| #587 | Yes, and wider than reported | `unique()` counts NA as a label | No; such calls now stop |
| #588 | Yes | Nothing calls the function | No |
| #589 | Yes, but only in a build without optimization | Positions are computed as `int` | No |
| #471 | Yes, seven copies | The check is written out in each method | No |
| #474 | Yes | `tryCatch()` also catches the function's own error | No |

## Decisions (2027-01-01, all approved as recommended)

1. **#587: NA in `zInit` or `yInit`.**
   - A. Stop for any NA (recommended).
   - B. Support NA as "choose this label for me".

   A matches #473 and `sampleLabel`. The NA cells don't get a fitted start
   today, but a random label, and in two functions NA also adds a cluster.
   Users who don't know the label of a cell can leave out `zInit`, or leave
   out the cell. With A, `recursiveSplitModule(zInit = )` and
   `recursiveSplitCell(yInit = )` stop for input that always ran before.
2. **#528: the 2-way fits in `.singleSplitY()`.** `recursiveSplitModule()` uses
   them to propose each split. They use the default priors too. The issue
   doesn't list them.
   - A. Pass the priors there as well (recommended). Only
     `recursiveSplitModule()` calls this function, and its results with other
     priors change anyway.
   - B. Leave them, and change only the fits in the issue.

   The same omission in `recursiveSplitCell()`, `celda_C()`, `celda_G()`,
   `celda_CG()` and `splitModule()` is left for a new issue (see "To file"),
   as it changes the results of other functions.

   Found in the code review, after the approval: with a small `beta`, A can stop
   the splitting before `maxL`. See #528 below. The maintainer confirmed on
   2027-01-01 that it should stop early then.
3. **#528: `reorder` in the first model.** The issue asks for it. It changes
   results with the default priors, but only for `reorder = FALSE`.
   - A. Pass it (recommended). The help page says that modules aren't reordered
     with `FALSE`, and the `zInit` branch already does this.
   - B. Leave it.
4. **#588: delete `src/perplexity.c`.** The function is all that is in it. The
   standards ask for your permission to delete a file. Recommended: yes.
5. **#474: change an existing test.** "celdaModel says to run a celda model
   first" in `test-celda_CG.R` expects a message, followed by any error. With
   the fix, the same text is the error. Recommended: change
   `expect_message(expect_error(...))` to `expect_no_message(expect_error())`
   with the same text for the error. That is stricter than now.
6. **Release port.** Recommended: add #528 to the candidates in #546, as it
   gives wrong results without a message. Not the others: #587 only concerns
   invalid input and builds on #570, #589 had no effect in the optimized
   builds tried and needs a dense matrix of 8 GB or more, and the rest is cleanup
   or wording.
7. **One PR for all six.** The standards keep fixes that change results apart
   from cleanup, and #546 first listed #528 on its own. They are combined here to
   have fewer PRs in this wave. Recommended: keep them together. #528 has its own
   commit, so it can still be ported or reverted alone.

## #528: priors in recursiveSplitModule

**Now.** With `alpha = 2, beta = 3, delta = 4, gamma = 5`, 60 features, 91 cells
and L from 3 to 6:

| Branch | Priors in the models | Stored log-likelihood |
|---|---|---|
| `tempK` (default) | 1, 1, 1 in all | Uses the user's priors, so it differs from `logLikelihood()`: -135492.2 and -135268.1 for L = 3 |
| `tempK = NULL` | 1, 1, 1 in all | Fits the stored priors of 1 |
| `zInit` | The user's in the first model, 1 in the others | The same. The first model has two samples, the others one |

Perplexity is computed with the priors stored in the model, so it is affected
too.

**Change**, all in `R/recursiveSplit.R`:
- `zInit` loop (`:1572`): pass `sampleLabel`, `alpha`, `beta`, `delta`, `gamma`.
- `tempK` first model (`:1646`) and `tempK = NULL` first model (`:1774`): pass
  `beta`, `delta`, `gamma` and `reorder`.
- `tempK` loop (`:1687`) and `tempK = NULL` loop (`:1801`): pass `beta`, `delta`
  and `gamma`.
- `.singleSplitY()` (`:151`): pass `beta`, `delta` and `gamma` (decision 2).

`.modelFromSplitY()` takes the priors from the model, so it needs no change. The
temporary cell populations for `tempK` (`:1631`) keep the default priors: this is
a celda_C fit, where `beta` is the pseudocount for a feature in a population.
The `beta` of this function is for a module in a cell. The help page says that
`alpha` is only used with `zInit`.

**Test.**
- For each branch with the priors above: every model has them in `params()`,
  `bestLogLikelihood(model)` equals `logLikelihood(counts, model)`, and with
  `zInit` every model has both samples.
- `.singleSplitY()` with a wrapped `.celda_G()`: there is at least one fit, and
  every fit has the priors.
- `reorder = FALSE`: `.reorderCeldaG()` is never called for more than two
  modules, with and without `tempK`. `initialL` is 4, as two modules are never
  reordered.

**Results change:** yes, for `recursiveSplitModule()` with
- `alpha`, `beta`, `delta` or `gamma` other than 1,
- `zInit` with more than one sample in `sampleLabel` (with one sample, only its
  name changes: the later models had "Sample_1" instead of the given name), or
- `reorder = FALSE`, also without `zInit` and with the default priors.

In a test with 120 features, the log-likelihood for L = 6 with the priors above
goes from -403176.6 to -403133.3 (`tempK`); for `tempK = NULL` and `zInit` the
old values used other priors, so they can't be compared. With
`reorder = FALSE` it goes from -402811.4 to -402812.3, as the modules are split
in another order. Everything else is identical (see "Unchanged results").

**Fewer models with a small `beta`** (found in the code review). With
`sceCeldaCG`, `initialL = 3`, `maxL = 20` and a `beta` of 0.01 or 0.1, the models
now end at L = 10; before, and with option B of decision 2, they end at 20. With
0.3 they still reach 20. The 2-way fits use this `beta` too, and give one module,
so there is no split to propose. The log says so, but nothing is shown with
`verbose = FALSE`. No better model is lost in these runs: the highest
log-likelihood is at L = 9 or 10 both with A and with B, and has the same value.
NEWS and the help for `maxL` mention this, and a test covers it.

**NEWS.** `recursiveSplitModule()` now uses `alpha`, `beta`, `delta` and `gamma`
in all of its models. Most were fitted with the default of 1, and the stored
log-likelihood could differ from the one from `logLikelihood()`. With `zInit`,
all models now use `sampleLabel`, and with `reorder = FALSE` the first model is
no longer reordered. With a small `beta`, such as 0.1, splitting can now stop
before `maxL`, when no module can be split further. Results change for calls with other priors, with `zInit`
and several samples, or with `reorder = FALSE` (#528).

## #587: NA in starting labels

**Now.**

| Call | Result |
|---|---|
| `celda_C()`, `celda_G()`, `celda_CG()`, NA in addition to all labels | Stops: "must have 91 labels and use each whole number" |
| The same, NA in place of exactly one label | Runs. The NA cells get random labels |
| `celda_CG(zInitialize = "fixed")`, NA in place of one label | Runs, with random labels that are then never updated |
| `recursiveSplitModule(zInit = )`, any NA | **Always runs, with one cluster too many**: 4 labels and 3 NA give K = 5 |
| The same with `useMetaCells = TRUE` | Stops, but not when NA is a factor level, as from `addNA()` |
| NaN | As NA |
| `recursiveSplitCell(yInit = )`, any NA | **Always runs, with one module too many** |

**Why.** `.initializeCluster()` compares `length(unique(initial))` with K, and
`unique()` keeps NA. `sort(unique())` in the next check drops it. The
`recursiveSplit*` functions set K or L to `length(unique())` themselves, so the
comparison can't fail there. The labels are then drawn from all K, not only the
missing one, so NA cells are also added to the other clusters.

**Change.**
- `.checkNoNALabels(labels, name)` in `R/celda_functions.R`: "'zInit' contains
  NA values." This is the wording already used for `sampleLabel`. It checks
  `anyNA(labels) || anyNA(as.character(labels))`. The second finds NA that is a
  factor level, as in `.processSampleLabels()`. The first finds NaN, which
  `as.character()` turns into the text "NaN".
- It uses `call. = FALSE`, so the error doesn't name the internal helper.
- Called first in `.initializeCluster()` when starting labels are given. That
  covers the three models and `recursiveSplitCell()`.
- Called in `.recursiveSplitModule()` in place of the check for `useMetaCells`
  only. It has to run before the labels are numbered, which would turn an NA
  level into a number. The existing test for this message still passes.
- Labels that aren't used, such as `zInit` with `zInitialize = "split"`, are
  still ignored.
- Help: "Can't contain NA." for `zInit` and `yInit` in `celda_C()`, `celda_G()`,
  `celda_CG()` and both `recursiveSplit*` functions. Under
  `useMetaCells`, "Requires `zInit` with no `NA` values" becomes "Requires
  `zInit`".

`findMetaCells()` gives every cell a label, so its output isn't affected.

**Test.** NA in place of one label, which runs today: in `celda_C()` as number,
NaN and factor, in `celda_G()`, and in `celda_CG()` for `yInit` and for `zInit`
with "predefined" and "fixed". NA in addition to the labels, as number, NaN and
factor level: in `recursiveSplitModule()` with and without `useMetaCells`, and in
`recursiveSplitCell()`.

**Results change:** no, except that these calls stop.

**NEWS.** `zInit` and `yInit` can no longer contain NA. Such cells and features
got random labels when NA stood for exactly one label. In
`recursiveSplitModule()` and `recursiveSplitCell()`, any NA also added a cluster
or module (#587).

## #588: the unused _perplexityG

**Now.** `.perplexityGLogPx()` in `R/matrixSums.R` is the only caller, and
nothing calls it: not celda, its tests, vignettes or reports. A GitHub code
search of the campbio repositories finds it only in celda.

**Change.** Delete `src/perplexity.c` and the wrapper, and run `make docs`. In
the prototype that removed one line from `NAMESPACE` and two from
`src/RcppExports.cpp`, and nothing else. `AGENTS.md` lists the file under
Layout; that entry goes too.

**Test.** No new test, as there is no behavior to check. A search for the name,
the full test suite and `make check-full` show that nothing needs it.

**Results change:** no. **NEWS:** none, as it is internal.

## #589: 32-bit positions in the dense sums

**Now.** All eight functions in `src/matrixSums.c` compute positions as `int`.
Above 2^31 - 1 values these overflow, which C leaves undefined. What happens
then depends on the compiler.

This can be run without the memory. The matrix has 65,536 rows and 32,770
columns (2^31 + 131,072 values), stored as a private mapping of an empty sparse
file, so only pages that are written use memory. Peak memory was below 70 MB
with clang, and each run took from 0.1 to 33 seconds:

| Build (arm64) | Now | With the fix |
|---|---|---|
| Apple clang and GCC 14.2, `-O2` (the default) | All eight correct | All eight correct |
| Apple clang, `-O1` | All eight correct | Not run |
| Apple clang and GCC 14.2, `-O0` | **All eight crash R** or, in one run, give wrong sums | All eight correct |

So the fault is real, but these compilers hide it in an optimized build, where
they use 64-bit positions. Nothing guarantees that, and x86-64 wasn't tried, so
the fix is still worth making.

**Change.** In the eight functions, `i`, `j`, `nr`, `nc`, `nl`, `g_ix` and
`pg_ix` become `R_xlen_t`. That also covers positions in the result, and the
size given to `Memzero()`, which was `nl * nc` as `int`. `checkLabels()` keeps
`int`, as a dimension always fits.

**Cost.** None measured: for 2,000 features by 5,000 cells, the medians of old
and new differ by at most 0.1 ms, of 0.07 to 4 ms.

**Test.** No test in the package: none can fail on an assertion in a normal
build, and the mapping needs its own C code. The results for normal sizes are
covered by `test-matrixSums.R`. The run above will be repeated on the final code.

**Results change:** no. **NEWS.** The sums of dense matrices no longer depend on
the compiler for more than 2^31 - 1 values, where they could be wrong or end the
R session (#589).

**The same pattern elsewhere**, not changed here:
- `cG_CalcGibbsProbY()` in `src/cG_calcGibbsProbY.cpp`, `col * L + i`. This is
  used, but only overflows for L times cells above 2^31, such as 100 modules by
  21 million cells.
- `cG_CalcGibbsProbY_ori()` in the same file and `nonzero()` in
  `src/matrixNorm.cpp`. Both would overflow as above, but nothing calls them.
- The other C++ code is fine: `matrixSumsSparse.cpp` and the rest of
  `matrixNorm.cpp` index through Rcpp, which uses 64-bit positions, and
  `eigenMatMultInt.cpp` through Eigen.

## #471: one altExpName check

**Now.** Seven copies, the same ones as in the issue. None was added since. Six
name `x`; `celdaModel()` names `sce`.

**Change.** `.checkAltExpName(x, altExpName, name = "x")` in
`R/celda_functions.R`, called in all seven places. The message text stays. It
uses `call. = FALSE`, so the error doesn't name the internal helper.

| File | Lines now |
|---|---|
| `R/accessors.R` | 388-391 (`celdaModel()`, rewritten for #474) |
| `R/celda_C.R` | 132-135 |
| `R/celda_CG.R` | 156-159 |
| `R/celda_G.R` | 117-120 |
| `R/celdaGridSearch.R` | 119-122 |
| `R/recursiveSplit.R` | 330-333 and 1192-1195 |
| `R/celda_functions.R` | New helper, before `.checkRunSettings()` (`:213`) |

Other functions with `altExpName`, such as the accessors and plots, have no such
check and stay as they are.

**Test.** All seven functions give the message for a missing name. Today only
`celda_CG()` is tested. This passes before the change too, as the behavior stays
the same.

**Results change:** no. **NEWS:** none.

## #474: celdaModel() and an unknown model

**Now.** For an unknown model, the message "must exist. Run a celda model" comes
before the right error, "must be one of". For a missing model, the message is
right, but the error is "argument is of length zero".

**Change.** Without `tryCatch()`: stop with the "must exist" text when the model
is `NULL`, and with the "must be one of" text unless
`isTRUE(model %in% c("celda_C", "celda_G", "celda_CG"))`. With `isTRUE()`, NA, an
empty value and several values get that text too. So
the helpful text is now the error itself, and not a message that
`suppressMessages()` hides. All functions that call `celdaModel()` get this.

**Test.** An unknown model gives the "must be one of" error and no message: fails
today on the message. For the missing model, see decision 5.

**Results change:** no.

**NEWS.** `celdaModel()`, and functions that use it, now give one clear error
when the object has no celda model or an unknown one (#474).

## Unchanged results

27 results are identical between `devel` and the prototype, for integer, double
and sparse counts: `recursiveSplitModule()` with the default priors (four
branches and settings, and `useMetaCells`), `recursiveSplitCell()` (default,
`tempL`, and `yInit` with other priors) and `celda_CG()` with other priors. Labels,
parameters, log-likelihoods, names and perplexity were compared.

The new tests fail on an assertion on `devel` and pass with the prototype, except
the one for #471. The existing tests pass in 12 related files, with only the
change in decision 5. The full suite hasn't been run.

## Docs, version and commits

- Help text as listed under #587, then `make docs`.
- No vignette or article uses the affected calls. The report template
  `CeldaCG_Run.Rmd` uses `reorder = FALSE` only in `recursiveSplitCell()`, which
  isn't changed.
- New tests in `tests/testthat/test-model-inputs.R`.
- Version 1.31.23. One commit per issue, so that #528, which changes results,
  stays apart from the cleanup.
- Size: about 270 changed lines without tests, NEWS and help. Of these, 80 are
  in `src/matrixSums.c` and 63 are the deleted file.

## Overlap and related packages

- **PR 2** and **PR 3** of this wave edit other functions. Shared files are
  `NEWS.md`, `DESCRIPTION` and, if they add helpers, `R/celda_functions.R`.
- **singleCellTK** calls both `recursiveSplit*` functions with the default priors
  and `reorder`, and `yInit = celdaModules()`, so nothing changes.
- **decontX** uses none of the changed functions.

## To file

- **Split searches ignore the priors** in `.singleSplitZ()`
  (`recursiveSplitCell()`), in the five fits in `R/split_clusters.R` (`celda_C()`,
  `celda_G()`, `celda_CG()`), and in `splitModule()`. The proposed splits are
  scored with the user's priors, but found with the default ones. Changes
  results with other priors. #528 says that `recursiveSplitCell()` passes all its
  parameters; that isn't right for the split search.
- **Integer sums can overflow.** `.rowSumByGroup()` and the other integer
  functions add counts as `int`: two counts of 2^31 - 1 give -2, without a
  message. It needs more than 2^31 counts in one sum, so very deep or very large
  integer data.
- **Unused compiled functions:** `nonzero()`, `fastNormPropSqrt()`,
  `cG_CalcGibbsProbY_ori()`, `cG_CalcGibbsProbY_fastRow()` and
  `cG_calcGibbsProbY_Simple()`. Two have the fault in #589. Remove them, or fix
  them together with `cG_CalcGibbsProbY()`.

## Changes after the Antigravity review of this spec

Eight findings, each checked against the code, and by running it where possible.
- **Added:** NaN in starting labels, which the first check let through; tests
  with NA in place of one label in `celda_CG()`, for `zInit` and `yInit`; the
  sample name in the result changes of #528; decision 7; "Requires `zInit`" stays
  in the help; no message in the changed test for #474; and a better reason for
  not porting #589, after also running it with GCC.
- **Already covered:** the guards for the #528 tests, and values of length 0 or 2
  for the model in #474. Both are now written down above.
- **Not done:** `reorder = FALSE` in `.singleSplitY()`. It changes nothing, as two
  modules are never reordered.

It agreed with decisions 1 to 6, but would put #528 in its own PR (decision 7).

## Changes after the code reviews

- A separate reviewer found that a small `beta` now ends the splitting early, and
  that the NA error named the internal helper.
- Antigravity asked for more test cases: NaN and NA levels in
  `recursiveSplitCell()`, and other invalid values in `celdaModel()`.
- `/code-review` had no important findings.
