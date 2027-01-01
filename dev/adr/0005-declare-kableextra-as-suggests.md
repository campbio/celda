# 5. Declare kableExtra as a Suggests dependency

Status: Accepted

Approved by the maintainer (2027-01-01).

## Context

The celda_CG results report (`reportCeldaCGPlotResults()`) and the pbmc3k
article show the features of each module in a table with many columns and rows.
`kableExtra::kable_styling()` and `kableExtra::scroll_box()` give it striped
rows and a scrollable box. kableExtra was never declared in `DESCRIPTION`, so
the report stopped partway on a machine without it (#516), and
`devtools::install_dev_deps()` didn't install it for the article (#541).

`knitr::kable()` alone, already available through Suggests, has neither
feature. The maintainer wants to keep both.

## Decision

Declare **kableExtra** in `Suggests` (not Imports: only the results report and
one article use it). `reportCeldaCGPlotResults()` checks for it before
rendering, together with the other packages that the report needs.

## Consequences

- The report and the article keep their tables, and a missing package gives a
  clear message.
- `make check` and `make check-full` require kableExtra to be installed, as
  they do every package in Suggests.
- CI installs kableExtra and its dependencies (such as svglite), but a standard
  `install("celda")` doesn't.
