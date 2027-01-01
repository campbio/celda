# Reports and enrichR (#469, #515, #516, #541, #571)

Checked against `campbio/devel` feef76ea (1.31.17); line numbers are from
there. All four issues are confirmed: #469 by rendering both reports on a small
simulated dataset, #515 and #516 by running the code, #541 by reading. Part of
the bug-fix wave tracked in #546. Antigravity reviewed the spec: its nine
findings held, and the fixes, tests and docs below were revised. A separate
render environment is used only in the run report, where it is needed.

## Approved decisions (2027-01-01)

Status: Approved 2027-01-01, with every recommendation.

1. **kableExtra goes into Suggests, with ADR 0005 in this PR.** The tables'
   scroll box and stripes come from kableExtra, not knitr, which is already in
   Suggests. The standards ask for a dependency's ADR to be in its own PR; this
   is an approved exception. It is one Suggests line, and #516 edits the same
   functions as #469.
2. **Three more report settings that don't work are fixed here** (#571), in
   their own commit: `pdf`, `output_sce_prefix = NULL`, and a relative
   `output_dir`. They have other causes than #469.
3. **The `geneSetEnrich()` example runs its query with `@examplesIf
   interactive()`**, so an Enrichr outage can't fail `make check-full`. The
   `celda_G()` part still runs, and the new tests cover the function without
   network. `\donttest{}` wouldn't help, as `check-full` runs it.

## #469 Reports ignore their settings
- **Reproduced:** yes, changing one setting at a time:

  | Setting | Results report today |
  |---|---|
  | `altExpName = "sub"` | stops in setup: `'featureSubset' not in 'altExpNames'` |
  | `useAssay = "raw"` | stops: `'counts' not in names(assays())` |
  | `reducedDimName = "myUMAP"` | stops in the marker section, looking for `celda_UMAP` |
  | `exactMatch = FALSE` | stops in the marker section: no matching items |

  The run report with `altExpName = "sub"` stops in chunk `cell_split`.
- **Worse, no error when the default also exists:** with a second assay, the
  marker plots and probability map were the same whichever `useAssay` was
  given. In the same way, a second model in `featureSubset` is used instead of
  the one asked for.
- **Root cause:** the calls don't pass the report's settings on, so the
  functions use their defaults.
  - `CeldaCG_PlotResults.Rmd`: `:80`, `:82`, `:118`, `:178`, `:186`,
    `:297-306`, `:325`.
  - `CeldaCG_Run.Rmd`: `:150`, `:151`, `:174`, `:175`, `:189`, `:192`,
    `:209`, `:212`.
  - `CeldaCG_Run.Rmd:48` reads `params$sampleName`, which doesn't exist, and
    `CeldaCG_PlotResults.Rmd:32` uses `showSetup` without `params$`. Both work
    only because `render()` finds the function's own argument.
- **Fix:** pass `altExpName`, `useAssay`, `reducedDimName` and `exactMatch`
  wherever the function has that argument. Read `params$sampleLabel` and
  `params$showSetup`. Write out `reducedDimName` at `:151`, which is shortened
  to `reducedDim` (works today).
- **Docs:** `exactMatch` is documented as default `FALSE`; it is `TRUE`. The
  report says partial matching may show additional features, but only the first
  match of each marker is shown. `cellAnnot` and `cellAnnotLabel` must be in
  the colData of `altExp(sce, altExpName)`, not of `sce`. `displayName` must be
  in the rowData of that altExp and, with `features`, also in that of `sce`;
  the docs say either one is enough, and the report stops.
- **Tests** (new `test-reports.R`):
  - Read the code of both templates with `knitr::purl()`, and check that each
    call to a celda function passes the four settings it has arguments for.
    Calls that get coordinates (`dim1`) are skipped. This needs no
    singleCellTK, so it runs in CI. Today: 22 failed expectations.
  - Each template reads exactly the `params$` names in its header. Also runs in
    CI. Today: fails for both (`sampleName`/`sampleLabel`, `showSetup`).
  - Render both reports with only non-default names (`sub`, `raw`, `myUMAP`)
    and partial matching, in `expect_no_error()`. About 11 seconds. Skipped
    without singleCellTK, kableExtra or pandoc, so skipped in CI until #531
    is done. Today: both fail.
- **Output changes:** none with default settings. All 11 images in the results
  report are identical before and after, and the run report gives the same
  labels. Plots change where a setting was silently ignored.

## #515 geneSetEnrich attaches enrichR
- **Reproduced:** yes. The SingleCellExperiment method adds `package:enrichR`
  to `search()`. The matrix method stops with
  `Must specify at least one of url or handle`.
- **Root cause:** enrichR 3.4 sets its options only in `.onAttach`.
  `enrichr()` reads three of them: `enrichR.base.address`, `enrichR.live` and
  `enrichR.quiet`. Attaching also contacts six websites.
- **Fix:** one helper, `.enrichModules(modules, databases, fdr)`, for both
  methods. It sets the three options with `withr::local_options()`, keeping an
  address already chosen with `setEnrichrSite()`, and replaces
  `capture.output()` with `enrichR.quiet = TRUE`. An error from `enrichr()`
  becomes `The Enrichr query for module 1 failed: <reason>`.
- **Checked against the website:** the matrix method returns terms without
  enrichR attached.
- **Not chosen:** attaching enrichR only during the call
  (`withr::local_package()`). It avoids writing the address in celda, but still
  contacts six websites and resets the user's options.
- **Docs:** `listEnrichrDbs()` also needs the options, so say in `@param
  databases` to run `library(enrichR)` first. Example: see decision 3.
- **Tests** (new `test-geneSetEnrich.R`, `enrichR::enrichr` mocked, no
  network), with the options unset first:
  - SCE method: `search()` and the options are unchanged. Today: fails on
    both.
  - matrix method, in its own test: `enrichr()` sees the address. Today: it
    would see `NULL`.
  - A chosen address is kept, for both methods. Today: attaching resets it in
    the SCE method, if enrichR wasn't attached yet.
  - A malformed reply gives the new message. Today: the raw `read.table()`
    error.
- **Output changes:** results no. Scripts that relied on `geneSetEnrich()`
  attaching enrichR now need `library(enrichR)`; NEWS says so.

## #516 Report packages are not checked
- **Reproduced:** yes, with `requireNamespace()` mocked: both functions go
  straight to `rmarkdown::render()`.
- **Packages used:** singleCellTK, knitr and rmarkdown (both reports, in
  Suggests); kableExtra (results report, **undeclared**); ggplot2, gridExtra,
  grid and SingleCellExperiment (Imports or Depends). The run report's
  variable-feature step needs Seurat, which singleCellTK imports.
- **Fix:** add kableExtra to Suggests (ADR 0005). Add
  `.requireReportPackages(packages)` to `R/reports.R`, called first in both
  functions. It lists every missing package in one message, in the style of
  `.requireDecontX()`:
  `This report needs packages that are not installed: 'singleCellTK',
  'kableExtra'. Install them with
  BiocManager::install(c('singleCellTK', 'kableExtra')).`
  The run report doesn't ask for kableExtra.
- **Docs:** name the needed packages in the description.
- **Test:** mock `requireNamespace()` (in base) and `rmarkdown::render()`;
  expect the message from both functions. Today: both reach `render()`.
- **Output changes:** no. The scroll box and stripes are in the rendered HTML.

## #541 pbmc3k article uses kableExtra
- **Confirmed by reading:** `celda_pbmc3k.Rmd:305` loads it, and it's the only
  package the article loads that DESCRIPTION doesn't list.
- **Fix:** the Suggests entry from #516; `devtools::install_dev_deps()` then
  installs it. The article doesn't change. `Config/Needs/website` isn't needed
  (celda has none).
- **CI:** the pkgdown job only checks the reference index and never renders
  articles, so CI didn't catch this and still wouldn't.
- **Test:** none, as articles aren't in the built package. Check by running
  `make article FILTER=celda_pbmc3k`. Its commit is the DESCRIPTION line and
  the ADR, before the #516 commit.
- **Output changes:** no.

## #571 pdf, output_sce_prefix = NULL and a relative output_dir
- **`pdf`:** both templates use `ifelse()` with a vector, which returns one
  value, so no PDFs are made (the run report also has the two cases swapped).
  With that fixed, `render()` deletes the PDFs with its temporary figures. Use
  `if`/`else`, and with `pdf = TRUE` set `fig.path` to
  `<output_dir>/<output_file>_figures/`, without the `.html` of `output_file`.
  The path must be absolute, and is a new `figPath` parameter in
  both headers (`render()` stops on undeclared ones).
- **`output_sce_prefix = NULL`:** writes a hidden file named `.rds` and returns
  `NULL`. Use `sceFile <- NULL`, leave out the sentence about the file
  (`CeldaCG_Run.Rmd:224`), and return the fitted object. For that, the run
  report renders in `renderEnv <- new.env(parent = globalenv())` and returns
  `renderEnv$sce`. The results report returns only a path, so it doesn't need
  this. Document `NULL`, and the returned object in `@return`.
- **Relative `output_dir`:** a subfolder such as `"reports"` stops with `cannot
  change working directory`; the default `"."` works. In both functions, after the package check, create the folder if
  it doesn't exist, then use `normalizePath(mustWork = TRUE)`. Without creating
  it first, `normalizePath()` returns the relative path unchanged.
- **Tests:** one run-report render (5 seconds) with `NULL`, `pdf = TRUE` and a
  relative folder that doesn't exist: no `.rds` file, PDFs kept, and a fitted
  celda_CG model returned. With `render()` mocked, for both functions: an
  existing relative folder arrives as an absolute path, and `rep.html` gives
  `rep_figures/`. Today: all fail.

## Files

- Code: `R/reports.R`, `R/geneSetEnrich.R`, both templates in
  `inst/rmarkdown/`.
- `DESCRIPTION` (Suggests, version), `dev/adr/0005-*.md` and the ADR index,
  generated `man/`, two new test files.
- `NEWS.md`: one entry per issue except #541. Version: the next one after
  whatever is merged (1.31.18 or later).

## Risks

- **kableExtra must be installed for `make check` and `make check-full`**
  (they require all Suggests): `install.packages("kableExtra")` on each
  developer's machine. CI installs Suggests by itself; not yet tried on
  R-devel.
- The Enrichr address is now also written in celda. If it moves, celda needs an
  update, unless enrichR sets its options in `.onLoad` (worth asking upstream).

## Overlap with the other PRs

- No change to `R/plot_dr.R` or `R/moduleHeatmap.R`. Every PR edits `NEWS.md`
  and the version.
- #557 (`plotDimReduceFeature()` NaN) changes what the marker section shows for
  a feature with no variance, not how it is called.
- Release port: #469 is a candidate, since it can silently show the wrong
  model. Nothing is ported now.

## Found along the way, not fixed here

- The run report's variable-feature step (`CeldaCG_Run.Rmd:101-116`) chooses
  from all features, so some that fail `minCell` and `minCount` come back (21 of
  100 in a simulated example). Fixing it changes results.
- `geneSetEnrich()` stops when a module has no genes, and gives empty results
  without a message for an unknown database.
- `module_features.csv` is tab-separated.

## Added after code review

- #469: with `features`, the results report needs the assay in `sce` too, as
  `plotDimReduceFeature()` reads it there. It silently plotted `counts` before.
  The setup chunk now stops with a message that names the assay, and `@param
  useAssay` says so.
- #571: `output_file = NULL` still works; the figure folder then has the name
  of the template. Other dots in the name are kept (`results_v1.1_figures`),
  as `render()` keeps them in the file name too.
- #515: a missing or `NULL` `databases` is reported as such, not as a failed
  query.
