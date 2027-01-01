# Label and argument checks (#472, #473, #519, #529, #550, #570)

**Status:** Approved 2027-01-01, with every recommendation.

Checked against `campbio/devel` feef76ea (1.31.17). Part of the bug-fix work
tracked in #546. The fix was prototyped in a scratch clone first. Antigravity
reviewed this spec; what changed is listed at the end.

| Issue | Reproduced | Root cause |
|---|---|---|
| #472 | Yes | The check is written out five times, in four functions |
| #473 | Yes, and worse than reported: **R can crash** | Labels aren't checked for NA or values below 1. Two C functions then write outside their matrix |
| #519 | Yes | `llBest` is only set inside the loop, and the settings aren't checked |
| #529 | Only with a mocked fit | `overallY` can have a label above `currentL` |
| #550 | Yes | Limits in the sparse C++ code that the dense code doesn't have |
| #570 | Yes, and one case stops with an error | `as.integer(as.factor())` gives the position of the level |

## Decisions (2027-01-01)

1. **Settings that aren't whole numbers.** Calls with `maxIter = 2.5`,
   `maxIter = "5"`, `K = 2.5`, `nchains = 0`, `maxK = 0`,
   `findMetaCells(tempL = 2.5)` or `splitModule(n = 2.5)` run today.
   - A. Stop for all of them (recommended).
   - B. Stop only for values that already fail today.

   **Decided: A.**

   The help pages say "Integer", and some of these do something else than
   asked. `nchains = 0` runs 2 chains and `-1` runs 3. `K = 2.5` fits 2
   clusters but computes the log-likelihood with 2.5: it stores -164422.9,
   where `logLikelihood()` gives -164602.8. `Inf` stays allowed for
   `maxIter`, `stopIter`, `maxK`, `maxL` and `tempK`, where it works today and
   means no limit.
2. **K above the number of cells, or L above the number of features.** With
   dense counts and the default "split" start, this runs today and returns
   fewer clusters than K. With sparse counts, or a "random" start, it stops.
   - A. Stop for both (recommended; it is what #550 asks for).
   - B. Let both run.

   **Decided: A.**

   A also covers `initialK` and `initialL`. `tempL` and `tempK` get no upper
   limit: the default `tempK = 100` has to work with fewer cells.
3. **The defaults `initialL = 10` and `initialK = 5` with fewer features or
   cells than that.** With dense counts this runs today; with sparse counts it
   stops.
   - A. Lower the default to the number of features or cells, and stop only for
     a value the user gave (recommended).
   - B. Stop, naming the argument.

   **Decided: A.**

   With B, a call stops because of a value the user never set. A costs about 20
   lines, in the four `recursiveSplit*` methods, and makes sparse counts work
   too. The first model is then listed with L = 8 for 8 features, not L = 10
   with 8 modules. B is simpler, and so few features are rare.
4. **Starting labels with unused numbers**, such as 1, 2, 4 for `zInit` or
   `yInit`. They stop today with a message about `'initial'` and `'len'`,
   which aren't arguments of the function that was called.
   - A. Keep stopping, with a message that names `zInit` or `yInit`
     (recommended).
   - B. Number them again without gaps.

   **Decided: A.**

   With B, `celda_C(K = 4)` would have to invent a fourth cluster.
   `recursiveSplitModule(zInit = )` already numbers any labels again, and keeps
   doing so.
5. **Release port.** Add the crash in #473 to the candidates in #546, as the
   label check and the checks in `src/matrixSums.c` only. Nothing is ported now.
   **Decided: yes.**

## #473: NA labels and labels below 1

**Now.** With one NA cluster label, by type of counts:

| Counts | `factorizeMatrix()`, `perplexity()`, `clusterProbability()`, `celdaHeatmap()` |
|---|---|
| Dense, stored as double | **R crashes (segmentation fault)** |
| Dense, integer | "Labels in group and pgroup must not be NA." |
| Sparse | "The entries in 'group' need to be between 1 and 'K'" |

`logLikelihood()` stops with "missing value where TRUE/FALSE needed" for all
three. `celdaHeatmap()` is for celda_G and celda_CG; for celda_C it doesn't use
this code. Model objects stop with similar unclear messages.

The crash was reproduced with `sceCeldaCG`: dense counts stored as double, and
`celdaClusters(sce)[1:5]` set to NA. `simulateCells()` also gives such counts.

**Why.** `.rowSumByGroupNumeric()` and `.colSumByGroupNumeric()` turn the
labels into a factor with levels 1 to K, so any other label becomes NA. The
integer C functions stop on NA. `_rowSumByGroup_numeric` and
`_colSumByGroup_numeric` don't: they use NA, the lowest integer, as an index
and write there.

None of the eight C functions stops on a factor made by hand with codes outside
its levels: depending on the run, one bad code crashed R in six to all eight of
them. No code in celda makes such a factor.

Labels 0, -1 and 1.5 reach this code only through internal calls. Sparse counts
with the cluster label 1.5 give no error at all: it is cut to 1. With the module
label 1.5 they crash R, as the counts per module are always summed by the double
version. For a SingleCellExperiment or model, `.labelsToIntegers()` (#549) numbers such labels
by level position first, so labels 0 to K - 1 keep working.

**Change.**
- `.checkLabels(labels, n, type)` in `R/celda_functions.R`: labels must be
  whole numbers from 1 to K or L. Three messages: NA, above K or L, and not a
  whole number from 1. NA is checked first, and before `n` is used: for model
  objects, `factorizeMatrix()` takes K from `max(z)`, which is then NA too. The
  message for labels above K or L keeps its exact
  wording, which existing tests check.
- It is called in `.cCDecomposeCounts()`, `.cGDecomposeCounts()` and
  `.cCGDecomposeCounts()`. Every fit, `factorizeMatrix()`, `perplexity()`,
  `clusterProbability()` and the log-likelihood go through one of these. It
  runs a few times per fit, not in each iteration.
- All eight functions in `src/matrixSums.c` check that every label is from 1 to
  the number of levels, through one small helper that replaces the six copies of
  the NA check. So these functions are safe with any labels, also for callers
  that skip the R check.

**Cost.** None that can be measured. For 2,000 features by 5,000 cells
(K = 20, L = 100), the sums take 1.8 to 4.3 ms and the change functions 0.09 to
2.4 ms, before and after. The largest difference in the medians is 0.07 ms, for
sparse counts by feature (2.35 and 2.42 ms), within the variation between runs.

**Test.** NA, 0, -1 and 1.5 for the three `.logLikelihoodcelda_*()` functions,
with integer and sparse counts: fails today on the message, or for sparse 1.5
because there is no error. An NA label in a SingleCellExperiment and in a model
object. The double versions, and the C functions called directly with a bad
code, can't fail on an assertion today, because they end the R session. I ran
them in separate R processes: after the change, each gives the error.

**Output changes:** no.

## #472: one label check

**Change.** Remove the copies in the three `.logLikelihoodcelda_*()` functions
(`R/loglikelihood.R:254`, `:287`, `:291`, `:318`) and the one in
`.cGDecomposeCounts()` (`R/celda_G.R:714`), now that the decompose functions
call `.checkLabels()`. No caller relies on the log-likelihood functions
stopping first: only the sample labels are processed in between.

**Test.** `.cCDecomposeCounts()` and `.cCGDecomposeCounts()` give the message
for a label above K. Today they give "Labels in group and pgroup must not be
NA." The existing test "every label check names the cluster or module count"
passes unchanged.

**Output changes:** no.

## #519: run settings

**Now.**

| Setting | Result today |
|---|---|
| `maxIter = 0`; `stopIter = -1` | "object 'llBest' not found" |
| `maxIter` or `stopIter` NA | "missing value where TRUE/FALSE needed" |
| `maxIter` or `stopIter` with two values | "the condition has length > 1" |
| `nchains = 0`, `-1`, `1.5`, `c(1, 2)` | Runs 2, 3, 1 and 2 chains |
| `celdaGridSearch(nchains = 0)` | "invalid 'times' argument" |
| `K` or `L` 0, NA or `"3"` | Various unrelated errors |
| `initialK`, `initialL`, `tempK`, `tempL` 0, -1 or NA; `maxK`, `maxL` NA | Various unrelated errors |

**Change.**
- `.checkPositiveInteger(value, name, allowZero, allowInf)` in
  `R/celda_functions.R`, built on `.isPositiveInteger()`, which accepts `Inf`.
  Only the five arguments in decision 1 set `allowInf`. `.isPositiveInteger()`
  itself stays as it is: `minCell = Inf`, `minFeature = Inf` and
  `findMetaCells(maxK = Inf)` work today. `initK` and `numResample` already fail
  with `Inf`; `initK` gets the clear message. The message is the one already
  used for `minCell`: "'maxIter' must be a positive integer." `stopIter = 0`
  stays allowed; it runs one iteration.
- `.celda_C()`, `.celda_G()` and `.celda_CG()` check `maxIter`, `stopIter` and
  `nchains`. `celda_C()` sets `stopIter` to 1 for EM, its default, and ignores
  the value given. It is checked after that, so such calls keep working.
- `celdaGridSearch()` checks `maxIter` and `nchains` before it starts.
- `recursiveSplitCell()` and `recursiveSplitModule()` have no `maxIter`,
  `stopIter` or `nchains`. They check `initialK`, `maxK`, `tempL`, `initialL`,
  `maxL` and `tempK`, so that the message names the argument the user gave.
  `maxK` below `initialK` still returns the first model only.
- `findMetaCells()` checks `tempL`, and `splitModule()` checks `n`, before they
  start. Otherwise `tempL = 2.5` would stop after the log of an earlier run was
  deleted, and `n = 2.5` with a message about an `L` that `splitModule()`
  doesn't have. Neither accepts `Inf`, which already fails today.

Starting from the initial values instead, the other option in the issue, would
return a model that was never fitted.

**Test.** 0, -1, NA, 2.5 and two values for each setting, in all three models,
both `recursiveSplit*` functions and the grid search, and for `tempL` in
`findMetaCells()` and `n` in `splitModule()`; `stopIter = 0` works. For
`stopIter`, `celda_C()` is tested with `algorithm = "Gibbs"`, and a separate
test checks that EM still ignores it. `Inf` is accepted for the five arguments
and stops for the others. Today: other errors, or no error.

**Output changes:** no, except for the calls in decision 1.

## #550: fewer cells than K, or fewer features than L

**Now.** With 3 cells or 3 features of a K = 4, L = 5 fit, `factorizeMatrix()`,
`logLikelihood()`, `perplexity()` and `clusterProbability()` work for dense
counts and stop for sparse ones.

**Change.**
- `.checkClusterNumber()`: K must be a positive integer, at most the number of
  cells; L the same for features. "'K' (5) is larger than the number of cells
  (3)." Called in the three model functions, and for `initialK` and `initialL`.
- `celdaGridSearch()` checks every K and L in `paramsTest` and `paramsFixed` in
  the same way before it starts (`.checkGridClusterNumbers()`). With only the
  check in the models, a value that is too large would stop the search partway
  and lose the models already fitted. Factors and text get the message that K or
  L must be a positive integer.
- The defaults of `initialK` and `initialL` are lowered as in decision 3.
  Wrappers with their own default, such as `reportCeldaCGRun()`, pass it on and
  so stop for data with fewer features or cells. That report doesn't work for
  such data today either: with 8 features, or 4 cells, it stops one step later,
  when it plots the change in perplexity, as there is only one model.
- Then remove the four limits in `src/matrixSumsSparse.cpp` (`:23`, `:58`,
  `:113`, `:170`; the issue lists two).
- `findMetaCells()` passes `min(initK, nCells)`. A sample with fewer cells than
  `initK` (possible when `minCellMeta` is below `initK`) works today with dense
  counts and stops with sparse ones. Both now work, and the labels for dense
  counts are the same as before. The log shows the lowered value.
- `.initializeSplitY()` uses at most as many first modules as there are
  features, as `.initializeSplitZ()` does for cells. Otherwise `tempL = 150`
  with 10 features would stop with a message about an `L` of 13 that the user
  never gave. It stops today too.

**What protects the compiled code afterwards.** The removed limits never did:
K above the number of cells only makes the result wider.
- All four sparse functions check that every label is from 1 to K or L. NA, 0
  and a label above K were tried directly: each stops. The check becomes a loop
  that also stops for K or L below 1 or NA. Without cells, the current one stops
  with "missing argument to min" (Rcpp 1.1.2), where dense counts work.
- The two sparse "Change" functions don't check that the previous sums have
  exactly K columns or L rows. A matrix that is too narrow crashes R today. No
  caller passes one, but the check is added in place of the removed limit, as
  the dense functions have. One wrong message there ("rows" for columns) is
  corrected.
- The dense functions are covered under #473.
- The module Gibbs step reads its lookup tables by number of features and by
  counts. Both are as large as before.

No C++ function changes its arguments, so `src/RcppExports.cpp` and
`R/RcppExports.R` stay the same.

**Test.** `factorizeMatrix()` and `logLikelihood()` on 3 cells and on 3
features: the same for sparse and dense counts. K above the cells and L above
the features stop with the message for both, and K equal to the number of cells
works. A grid search with a K or L that is too large, a factor or text stops
before its first run. `findMetaCells()` with a 3-cell sample and sparse counts,
with the lowered value in the log; `initK = Inf` stops. A previous-sums
matrix that is too narrow: this one also crashes today, so it gets the same
treatment as in #473.

**Output changes:** no, except for the calls in decisions 2 and 3.

## #529: two empty modules in the first model

**Now.** With `.celda_G()` mocked so that modules 3 and 5 of 8 are empty, the
default `tempK` branch stops with "A feature module label is greater than the
number of feature modules, L." The issue is right about the code.

It should almost never happen in a real run. The first model is always
reordered, which numbers the modules without gaps. That is skipped only when L
is 2 or less, where two modules can't be empty, or when all features end up in
one module. In 150 small random fits, no module was empty.

**Change.** Number the labels without gaps before decomposing
(`R/recursiveSplit.R:1612`), as `.singleSplitY()` does. The first model keeps
its own labels and L, and is replaced in the results by the next model with the
same or a lower L, as for one empty module.

**Test.** The mock above, with L listed once for each value. It also passes
with all features in one module.

**Output changes:** no.

## #570: starting labels numbered by level position

**Now.** As in the issue. Labels given as text are affected too, as they become
a factor with levels in text order, and so are factors with levels in any other
order than increasing. Also, a factor whose lowest level is unused (levels 0
to 12, labels 1 to 12) gives labels 2 to 13, and `celda_G()` stops.

**Change.**
- `.initializeCluster()`: `match(initial, seq(N))`. The line before already
  checks that all labels are numbers from 1 to N, so this reads the same value
  that was checked. `.labelsToIntegers()` would go back to level positions when
  there is an unused level 0.
- `recursiveSplitModule(zInit = )` numbers labels the same way before this
  step, so it drops unused levels, uses `.labelsToIntegers()`, and then closes
  gaps. Without the first step, an unused level 0 would bring back level
  positions. Names, such as those from `findMetaCells()`, are numbered as now.
- The error names `zInit` or `yInit`: "'yInit' must have 100 labels and use
  each whole number from 1 to 5."

**Test.** Text-order levels and an unused level 0 in `.initializeCluster()`;
`celda_G()` gives the same result for `yInit` as numbers, as text, and as
factors with levels in text order or decreasing order; `zInit` in text order,
also with an unused level 0; the error for a gap and for a wrong length.

**Output changes:** yes, for starting labels given as text, and for factors
whose levels aren't in increasing order, such as text order. The random steps
then meet the modules in another order, so the fit can differ. In
the test data the final log-likelihood goes from -332740.1 to -332736.8, which
is now the same as with numeric labels.

## Normal fits stay identical

81 results compared between `devel` and the prototype, for integer, double and
sparse counts, with the new compiled code: `celda_C()` and `celda_CG()` with EM
and Gibbs, `celda_G()`, all types of starting labels, every branch of both
`recursiveSplit*` functions, `splitModule()`, `celdaGridSearch()` and
`findMetaCells()`. Labels, log-likelihoods, perplexity, `factorizeMatrix()` and
`clusterProbability()` are all identical.

The existing tests in 16 related test files pass unchanged with the prototype.
The full suite hasn't been run.

## singleCellTK and decontX

singleCellTK calls `recursiveSplitModule()` and `recursiveSplitCell()` from its
Shiny app, with whole numbers from number fields and `yInit = celdaModules()`.
These keep working, unless there are fewer cells or features than the starting K
or L, which the app always passes. An empty field now gives a clear message. An
empty module in `yInit` stops today too. decontX doesn't use any of the changed
functions.

## Docs, NEWS and version

- `@param` text: `K` and `L` (at most the number of cells or features),
  `maxIter` and `nchains` (at least 1), `stopIter` (at least 0), `zInit` and
  `yInit` (one label for each cell or feature, using every number from 1 to K
  or L), `initialK`, `initialL`, and `initK` in `findMetaCells()`.
- NEWS: one entry each for #473, #519, #550 and #570. #472 is internal, and
  #529 gets half a line.
- Version: the next after whatever is merged (1.31.18 if this is first).
- No vignette or article uses the affected calls.
- Size: about 380 changed code lines (added and removed) in 12 files, plus tests
  and help text.

## Overlap with the other PRs

- **Grid search follow-ups (#553)** also edits the top of `.celdaGridSearch()`,
  and lets `paramsTest` set `maxIter`. That fits: the models check the value
  for each run. Two lines here, easy to merge in either order.
- **#528** (wave 3) edits the `.celda_G()` and `.celda_CG()` calls in
  `recursiveSplitModule()`, next to the #529 change.
- The other wave 2 groups don't touch these functions.

## Left out

- NA in `zInit` or `yInit`. It works today in one case: when the other labels
  use all numbers but one, the cells with NA get random labels. Possible new
  issue, as it isn't documented.
- `splitOnIter`, `alpha`, `beta`, `delta`, `gamma`, and the settings of
  `celdaTsne()` and `celdaUmap()`.
- `_perplexityG` in `src/perplexity.c` isn't used anywhere. Possible cleanup
  issue. It also accepts a label of 0.
- The C code computes positions with 32-bit integers, which would overflow for
  results with more than 2^31 values. Not a label fault.

## Changes after the code reviews

Added: the check of every K and L before a grid search, `tempL` in
`findMetaCells()` and `n` in `splitModule()` at the start, the lowered `initK` in
the log, and starting labels given as text, which also change results.

## Changes after the Antigravity review of this spec

Seven findings, each checked by running it. Added: range checks in all eight C
functions, a label loop and a check of K and L in the sparse code, `Inf` only
where it means no limit, dropping unused levels in `zInit`, and clearer tests
for `stopIter`, NA in model objects and sparse 1.5. Not confirmed: that the
sparse code accepts a negative K without cells today (Rcpp 1.1.2 stops). Also
new: decision 3, and a correction to decision 2, as sparse counts with too large
an `initialK` or `initialL` already stop.
