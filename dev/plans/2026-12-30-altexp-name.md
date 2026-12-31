# Functions that ignore `altExpName` (#497, #498, #499)

Checked against `campbio/devel` e7d24a02 (1.31.11). All three bugs reproduce.
Part of the bug-fix wave tracked in #546.

## Approved decisions (2026-12-30)

- These three share one root cause and give wrong results without an error, so
  they get their own PR. The plot fixes (#500-#505, #513) edit two of the same
  files and follow in a second PR after this one merges.
- No port to RELEASE_3_24 now. The release is updated once, when all the bugs
  are fixed.
- No shared `altExpName` check here (#471), and no changes to the report
  templates (#469).

## #497 `reorderCelda()` ignores `altExpName`

- **Reproduced:** yes, for C, G and CG.
  - No `featureSubset`: `reorderCelda(x, altExpName = "custom")` stops with
    `'featureSubset' not in 'altExpNames(<SingleCellExperiment>)'`.
  - `featureSubset` holds a model with fewer labels: no error, wrong labels.
    354 of 409 cells (C), 78 of 94 features (G), and 425 of 425 cells and 72
    of 96 features (CG) differ from the default-name result.
  - `featureSubset` holds a model with more labels: `subscript out of bounds`.
- **Extent:** the call only renumbers labels. Which cells or features are
  grouped together is not affected; the numbering, and so the similarity
  ordering, is wrong. If both models use the same label set, the result is
  correct by luck.
- **Root cause:** `R/reorderCelda.R:142, 178, 229, 248` call
  `celdaClusters(sce)` / `celdaModules(sce)` without `altExpName`.
- **Fix:** pass `altExpName` in those four calls.
- **Tests** (new `tests/testthat/test-reorderCelda.R`): for each bundled
  object (`sceCeldaC`, `sceCeldaG`, `sceCeldaCG`), reverse the labels with
  `recodeClusterZ/Y`, move the results to altExp `"custom"`, and compare
  `reorderCelda(altExpName = "custom")` with the default-name result, (a) with
  no `featureSubset`, (b) with a `featureSubset` relabelled to three clusters
  or modules. Also assert, separately for clusters and modules, that
  reordering changes the labels, so the comparison means something. (a) errors
  now, (b) fails on the labels.
- **Results change:** yes, for a non-default `altExpName` when a
  `featureSubset` altExp with a different label set exists.

## #498 `moduleHeatmap()` lists modules from `featureSubset`

- **Reproduced:** yes, with celda_CG. No `featureSubset`: same error as above.
  Smaller model there: 3 heatmaps for a 10-module model, with no warning.
  Larger model: `subscript out of bounds`.
- **Root cause:** `R/moduleHeatmap.R:213`.
- **Fix:** `celdaModules(x, altExpName = altExpName)`.
- **Tests** (new `test-moduleHeatmap.R`): both cases, `returnAsList = TRUE`,
  expect 10 plots. Now: error, and length 3. Use celda_CG only: celda_G fails
  for a separate reason.
- **Plots change:** yes, in the two-model case.

## #499 `celdaProbabilityMap()` ignores `altExpName` for celda_C

- **Reproduced:** yes. No `featureSubset`: error. Smaller model there:
  `subscript out of bounds`. Same size or larger: draws the other model's
  probabilities silently (K1 in Sample_1 shown as 0.193, correct value 0.232).
- **Root cause:** `R/celdaProbabilityMap.R:177-178`; `zInclude` (`:173`) comes
  from `altExpName`, `factorizeMatrix()` from the default.
- **Fix:** add `altExpName = altExpName`.
- **Tests** (new `test-celdaProbabilityMap.R`): both cases; compare the first
  heatmap's `matrix` with `factorizeMatrix()` of the right model. For the
  silent case, `featureSubset` has the same K with labels reversed.
- **Plots change:** yes, in the two-model case.

## Other calls that drop `altExpName` (listed, not in this PR)

Every call in `R/` to a function with an `altExpName` argument was scanned.

- `R/`: no others. `findMetaCells.R:301` omits it, but on an internal object
  whose altExp is always `"featureSubset"`.
- `inst/rmarkdown/CeldaCG_PlotResults.Rmd:79, 80, 116, 176, 184, 323` (176,
  184 and 323 also drop `useAssay`) and
  `CeldaCG_Run.Rmd:150, 151, 174, 175, 189, 192, 209, 212` (175 also drops
  `useAssay`). #469 covers only the marker plot, so the later reports PR
  should take these in.

## Files

- `R/reorderCelda.R`, `R/moduleHeatmap.R`, `R/celdaProbabilityMap.R`, about 7
  changed code lines.
- Three new test files. Calls that stop with an error today are wrapped in
  `expect_no_error()`, so each test fails on an assertion.
- `NEWS.md`; version 1.31.13 in `DESCRIPTION`.
- No changes to docs, data, vignettes or articles. No example there uses the
  broken paths.

## Effect on users

Users with two models in one object may see different numbering or plots; that
is the fix. Nothing changes with the default `altExpName`.

## Checks

`make test` on the branch; `make coverage`, `make check-full` and
`make bioccheck` before the PR.
