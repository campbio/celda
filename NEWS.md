# celda (development version)
* `findMarkersTree()` now predicts a cell whose value equals a cut-off as the
  tree was built, as not above the cut-off. A few predictions can change
  (#467).
* `findMarkersTree()` now gives each cluster that dbscan labels as noise its
  own metacluster, numbered after the others. They were put together in one
  named "M0", so trees can change for such data. The name "M0" is no longer
  used, also for a single noise cluster (#558).
* `findMarkersTree()` now stops when a cluster is in two `metaclusters`, or when
  a metacluster has the name of a cluster that isn't listed. Some of these
  calls gave a tree before, with the cluster in the first metacluster or in the
  one with its name. A list without clusters now counts as not given (#562).
* `findMarkersTree()` now stops when `features`, `class` or `featureLabels` is
  given together with `celda` or `seurat`, or `counts` together with `seurat`.
  They were ignored without a message (#583).
* `findMarkersTree()` now keeps the clusters of a metacluster together when no
  feature separates them, instead of stopping. `plotDendro()` now works for
  trees with such clusters (#584).
* `plotMarkerHeatmap()` no longer leaves out markers that are constant within
  their own cluster (#585).
* `findMarkersTree()` with `reuseFeatures = TRUE` no longer runs forever when no
  feature separates some clusters. Without it, trees with such clusters no
  longer repeat empty rules for every remaining feature (#586).
* `findMarkersTree()` no longer needs cell names. Without them it stopped or
  returned an incomplete tree. It also mixed up cells with the same name, so
  trees change for data with repeated cell names (#590).
* `reportCeldaCGRun()` no longer brings back features that failed `minCount`
  and `minCell` when it selects the `maxFeatures` most variable ones. This
  changes the results of such reports (#573).
* `geneSetEnrich()` now returns an empty result for a module without genes. It
  stopped. It now warns when a database returns no terms for any module, for
  example because its name has a typo (#574).
* `featureModuleTable()` now writes commas to an `outputFile` ending in `.csv`.
  It wrote tabs, also in the `module_features.csv` file of
  `reportCeldaCGPlotResults()`. Scripts that read such files with tabs need a
  change; other file names still give tabs (#575).
* `plotDimReduceGrid()` now works for a SingleCellExperiment with sparse counts
  (#576).
* `celdaUmap()` and `celdaTsne()` now stop with a clear error when fewer than
  two modules are selected, and the error for an unknown module shows the
  highest number (#577).
* `celdaProbabilityMap(level = "sample")` now leaves out clusters without
  cells, which had a grey row. A row with the same value everywhere now has the
  middle color (#578).
* `plotCeldaViolin()` for a celda_G model and `plotDimReduceModule()` for a
  celda_C model now say what the model lacks (#579).
* `moduleHeatmap()` now uses `byrow` and `top`, which were ignored (#580).
* `plotRPC()` now works when a celda_CG grid lacks a combination of K and L, and
  leaves out the changes to and from it (#581).
* `plotGridSearchPerplexity()` now labels every K or L if `sep` would label only
  the first one (#582).
* `recursiveSplitModule()` now uses `alpha`, `beta`, `delta` and `gamma` in all
  of its models. Most were fitted with the default of 1, and the stored
  log-likelihood could differ from the one from `logLikelihood()`. With `zInit`,
  all models now use `sampleLabel`, and with `reorder = FALSE` the first model is
  no longer reordered. With a small `beta`, such as 0.1, splitting can now stop
  before `maxL`, when no module can be split further. Results change for calls
  with other priors, with `zInit` and several samples, or with
  `reorder = FALSE` (#528).
* `zInit` and `yInit` can no longer contain NA. Such cells and features got
  random labels when NA stood for exactly one label. In `recursiveSplitModule()`
  and `recursiveSplitCell()`, any NA also added a cluster or module (#587).
* `celdaModel()`, and functions that use it, now give one clear error when the
  object has no celda model or an unknown one (#474).
* The sums of dense matrices no longer depend on the compiler for more than
  2^31 - 1 values, where they could be wrong or end the R session (#589).
* `plotMarkerHeatmap()` now works for a branch point with one gene, and
  `plotHeatmap()` with one feature (#563).
* `findMarkersTree()` now also gives gene-level rules and branch points for
  trees without metaclusters, when `featureLabels` and `counts`, `celda` or
  `seurat` are given. `plotMarkerHeatmap()` then needs no `featureLabels` for
  these trees, and shows only the top `topFeatures` genes (#559).
* `findMarkersTree()` now stops with a clear error when `counts` has no row
  names, or when `featureLabels` or `counts` don't fit the features or cells.
  This was ignored for trees without metaclusters. With metaclusters, it could
  give rules without rows or with missing genes. `counts` can now be a data
  frame (#559).
* `plotMarkerHeatmap()` now chooses the `topFeatures` genes of a cluster with
  several markers by their AUC, also below the top level. It took those of the
  first marker first, so these heatmaps can change for trees with gene-level
  rules. For such trees it now takes the labels of the genes from the tree, so
  genes in another order get the right labels, and some of the genes are
  enough. It also accepts a matrix of the features, such as modules (#559).
* The `class` column of gene-level rules from `findMarkersTree()` is now always
  the cluster. For the top-level rules of a metacluster with several clusters,
  it was the metacluster (#466).
* `findMarkersTree()` no longer returns a `level_1` branch point that repeats
  `top_level` when every metacluster has one cluster (#468).
* `findMarkersTree()` now gives one branch point for each node of the tree.
  Nodes on the same level that shared a marker were mixed, which also changed
  their gene AUCs. Some branch point names change, so check
  `names(tree$branchPoints)` after building a tree again. Names no longer
  become NA after 26 branch points, and keep dots in metacluster names. A
  marker forced by `altSplit` on a balanced split is now in the branch point of
  that split, whose heatmap shows only the split's own marker (#511).
* `findMarkersTree()` now treats arguments given as `NULL` as not given. With
  `counts = NULL`, it returned rules without rows. It stops when both `celda`
  and `seurat` are given, which mixed the two inputs (#560).
* `geneSetEnrich()` no longer attaches the enrichR package, and now also works
  for a matrix when enrichR isn't attached. Scripts that use enrichR functions
  afterwards need `library(enrichR)`. A failed Enrichr query now gives a clear
  error (#515).
* `reportCeldaCGRun()` and `reportCeldaCGPlotResults()` now use `altExpName`,
  `useAssay`, `reducedDimName` and `exactMatch` everywhere. Some plots used the
  default names instead, so the reports stopped or could show another assay or
  model. To plot `features`, `reportCeldaCGPlotResults()` now needs `useAssay`
  in `sce` itself too, and stops with a clear error without it. It plotted
  `counts` instead (#469).
* `reportCeldaCGRun()` and `reportCeldaCGPlotResults()` now stop before
  rendering when a package they need isn't installed, and name it. The results
  report needs kableExtra, which is now in Suggests (#516).
* In the same functions, `pdf = TRUE` now creates PDFs, in a folder next to the
  report, and `output_dir` can be a relative path or a folder that doesn't
  exist yet. `reportCeldaCGRun()` with `output_sce_prefix = NULL` now returns
  the object without saving it (#571).
* A missing (NA) cluster or module label now gives a clear error. Before,
  `factorizeMatrix()`, `perplexity()`, `clusterProbability()` and
  `celdaHeatmap()` could end the R session for dense counts stored as doubles,
  and gave unclear errors otherwise (#473).
* `celda_C()`, `celda_G()`, `celda_CG()`, `celdaGridSearch()`,
  `recursiveSplitCell()`, `recursiveSplitModule()`, `findMetaCells()` and
  `splitModule()` now stop with a clear error when `K`, `L`, `maxIter`,
  `nchains` or a similar setting isn't a positive integer. `maxIter = 0`
  stopped with "object 'llBest' not found". Some such values ran before, and
  now stop too: `nchains = 0` ran two chains, `K = 2.5` stored a wrong
  log-likelihood, and `findMetaCells(tempL = 2.5)` and `splitModule(n = 2.5)`
  used 2 (#519). `recursiveSplitModule()` no longer stops when several modules
  of its first model are empty (#529).
* `factorizeMatrix()`, `logLikelihood()` and others now also work for sparse
  counts with fewer cells than K or fewer features than L. Fitting a model with
  `K` above the number of cells, or `L` above the number of features, now stops
  for dense counts too, and `celdaGridSearch()` checks this for all its runs
  before it starts. The defaults of `initialK` and `initialL` are lowered
  for smaller data, and `findMetaCells()` does the same with `initK` for small
  samples (#550).
* `zInit` and `yInit` given as text or as a factor are now read by label. They
  were numbered in the order of the levels, which for text is "1", "10", "2",
  so the fit could differ from the one for the same labels as numbers. Results
  can change for labels given as text, and for factors whose levels aren't in
  increasing order. The errors for starting labels now name the argument
  (#570).
* `plotRPC()` now draws the right lines for `celda_CG` grid searches with
  several values of both K and L. One curve was fitted across all values of L,
  so the lines didn't follow the points. The lines in the plots of such grids
  change. It also works with fewer than five values of K or L, where it stopped
  with an error, and labels the x axis of small grids, where `sep` left out
  every label (#572).
* `selectBestModel()` now works on `recursiveSplitCell()` and
  `recursiveSplitModule()` results. It returned no models, with no message.
  `appendCeldaList()` now warns when two such lists were run with different
  priors or labels, as it does for different `paramsFixed` (#552).
* `celdaGridSearch()` now uses `maxIter` from `paramsTest`. It was ignored, so
  the `maxIter` column in `runParams()` of earlier results doesn't show what
  was used; run those searches again. Settings that can't be used in
  `paramsTest` or `paramsFixed`, such as `verbose` and `nchains`, and settings
  that are given twice, now stop with a clear error (#553).
* `celdaGridSearch()` now accepts text settings such as `algorithm` in
  `paramsTest` (#561).
* `plotGridSearchPerplexity()` and `plotRPC()` now say that perplexity is
  missing for `celda_C` and `celda_CG` results (#554).
* The vignette now shows how to select the best chain of a grid search (#555).
* `celdaUmap()` and `celdaTsne()` now work for `celda_C()` results on sparse
  counts. They stopped with an error, but when there were as many features as
  cells, `celdaUmap()` could also give a wrong UMAP. Run it again for such
  objects (#551).
* `moduleHeatmap()` now works for `celda_G()` results without cell clusters,
  which gave an error. The color bar above the heatmap is shown only when the
  object has cell clusters (#556).
* `plotDimReduceFeature()` now shows a feature with the same value in every cell
  in the middle color. It was shown as missing, or, for some values, as high or
  low expression. With `midpoint = NULL`, such a feature or a missing value no
  longer turns every panel grey (#557).
* `plotHeatmap()` and `celdaHeatmap()` no longer stop when a feature has the
  same value in every cell that is shown, also when all features do. Such
  features now get the middle color, which changes some heatmaps that worked
  before (#557).
* Cluster and module labels now keep their number when a lower one is missing,
  for example after `droplevels()`, or after subsetting and recoding. Label 4
  was read as 3 when label 3 was missing, so `splitModule()` split the wrong
  module, `moduleHeatmap()` and `plotDimReduceModule()` showed the wrong one,
  and `factorizeMatrix()`, `clusterProbability()`, `celdaHeatmap()`,
  `plotCeldaViolin()` and others used the wrong names. The same happened when
  the levels were in text order ("1", "10", "2"). Objects with complete labels
  in number order aren't affected (#549).
* `recodeClusterZ()` and `recodeClusterY()` now keep unused levels, and recode
  the right labels when one is missing (#549).
* Functions that use the model parameters now stop with a clear error when a
  label is above K or L. Before, they read it by its level, or added clusters
  or modules. `reorderCelda()` still numbers such labels again (#549).
* `moduleHeatmap()` and `plotDimReduceCluster()` now give each cluster its own
  color when a cluster is unused. `specificClusters` could highlight the wrong
  cluster (#549).
* `reorderCelda()` for model objects now numbers the clusters and modules
  without gaps when a level is unused (#549).
* The celda_CG results report now shows every module when one is missing
  (#549).
* `topRank()` now returns names for every column that has values above the
  threshold. One column without such values, such as an empty module, removed
  the names of all columns, and `celdaHeatmap()` and `featureModuleTable()`
  stopped with an error. The results are now always lists, also with `n = 1`
  (#513).
* `moduleHeatmap()` now accepts `normalizedCounts`, which always gave an
  error. It stops if the feature or cell names don't match those of
  `altExp(x, altExpName)`. Sparse counts now also work with `scaleRow = NULL`
  (#504).
* `moduleHeatmap()` now accepts one `moduleLabel` for each module, as
  documented (#503).
* `plotDimReduceModule()` now shows the modules in the order given in
  `modules`, and no longer stops when some of them are unknown or repeated
  (#501).
* `plotDimReduceModule()` with `rescale = TRUE` now shows a module with the
  same probability in every cell in the low color. It was shown as missing
  (#502).
* `celdaProbabilityMap()` with `level = "sample"` now works for `celda_CG()`
  results with only one sample (#500).
* The `silent` argument of `plotHeatmap()`, `celdaHeatmap()` and
  `plotMarkerHeatmap()` is deprecated, as it had no effect. Use `plot()` to
  draw the heatmap they return (#505).
* `findMarkersTree()` with `seurat` now sums only the genes assigned to each
  PC. When the PCA used only some of the genes in the assay, which is the
  default, it summed mostly unrelated genes, and gene-level rules listed
  genes of other PCs. A gene tied between PCs now belongs to the first one.
  Results change for Seurat input (#506).
* `findMarkersTree()` now accepts Seurat v5 objects. Objects with split layers
  need `JoinLayers()` first (#470).
* `findMarkersTree()` with `celda` now works with metaclusters for celda_CG
  models whose labels are factors, as in all newly fitted models. celda_C
  models, which never worked, now give a clear error (#507).
* `findMarkersTree()` now accepts character and factor `class` labels with
  metaclusters, and ignores unused factor levels. Labels that are all numbers
  are listed in numeric order. When `metaclusters` uses names that are also
  cluster labels, each cluster now goes to the metacluster that lists it
  (#508).
* `findMarkersTree()` no longer stops when there is only one metacluster,
  found automatically or given. It builds the tree without metaclusters. A
  `class` with a single cluster now gives a clear error (#548).
* `plotMarkerHeatmap()` no longer needs `featureLabels` when the tree's
  features are rows of the counts matrix, such as genes (#509).
* `selectBestModel()` and `subsetCeldaList()` could return the wrong model
  from a list made with `appendCeldaList()`, because the `index` values in
  `runParams()` repeated. They now return the right one, also for lists saved
  by older versions. `appendCeldaList()` now numbers the models from 1, keeps
  the search settings so that `celdatosce()` works on the result, and keeps
  perplexity when both lists have it from the same counts and number of
  resamplings. It stops with a clear error when the lists hold different
  model types or `runParams()` columns, and warns when their `paramsFixed`
  differ (#514).
* `plotGridSearchPerplexity()` and `plotRPC()` now show the right perplexity
  after `selectBestModel()` or `subsetCeldaList()`, which kept the values of
  all the models. For results saved after selecting models with an older
  version, run `resamplePerplexity()` again (#547).
* `celdaGridSearch()` with more than one core no longer leaves a closed
  cluster registered with foreach, which made a later `%dopar%` loop fail.
  Log file names no longer end in `_Seed-NULL`; the chain's seed was already
  in the name (#495).
* `subsetCeldaList()` and `selectBestModel()` on `celdaGridSearch()` results
  now record the algorithm, stopping, splitting and initialization settings
  of the selected model in `celda_parameters`. They were `NULL` (#496).
* `reorderCelda()` with an `altExpName` other than "featureSubset" no longer
  stops with an error, or numbers the clusters and modules in the wrong
  order when "featureSubset" holds another model (#497). Which cells and
  features are grouped together was not affected.
* `moduleHeatmap()` now plots the modules of the model in `altExpName`. It
  took the list of modules from "featureSubset", and stopped with an error
  when that altExp didn't exist (#498).
* `celdaProbabilityMap()` for `celda_C()` results now uses the model in
  `altExpName`. It could show the probabilities of the model in
  "featureSubset", and stopped with an error when that altExp didn't exist
  (#499).
* `clusterProbability()` now works for `celda_G()` results with sparse
  counts, which include every fit on a plain matrix. It stopped with "'x'
  must be numeric or complex" (#492).
* `factorizeMatrix()`, `perplexity()` and `clusterProbability()` now work
  after all cells of a sample are removed from a fitted
  SingleCellExperiment, and so do `celdaProbabilityMap()` and, for
  `celda_CG()` results, `moduleHeatmap()`, `celdaUmap()` and `celdaTsne()`.
  The sample names in `factorizeMatrix()` now follow the current sample
  labels. After labels were changed with `sampleLabel()`, it could show the
  wrong names (#542).
* `factorizeMatrix()` no longer stops with "Division by 0" when a module is
  empty, or with "'x' must be an array of at least two dimensions" when only
  one module or cell population has members. An empty module has a column of
  zeros. `perplexity()` and `reorderCelda()` had the same problem (#493).
* `resamplePerplexity()` now checks `numResample` when `doResampling = TRUE`,
  and ignores it otherwise. It did the opposite. A value that isn't a whole
  number, such as 2.5, now gives an error (#494).
* `celda_C()` no longer stops with an error when it tries a split and every
  cell population has fewer than three cells. `celda_CG()` no longer fails,
  which could abort the R session, when every module has fewer than three
  features (#490).
* `celda_G()` and `celda_CG()` no longer stop with "subscript out of bounds"
  when most modules are too small to split, for example with almost as many
  modules as features (#491).
* `celda_C()`, `celda_CG()`, `recursiveSplitCell()`,
  `recursiveSplitModule()` with `zInit`, and `celdaGridSearch()` no
  longer stop with an error when `sampleLabel` is a factor with unused
  levels, for example after subsetting a SingleCellExperiment.
  `findMetaCells()` no longer reports samples that have no cells (#488).
  An NA in `sampleLabel` now gives a clear error. This includes
  `recursiveSplitModule()` without `zInit`, which accepted NA before
  because it doesn't use the labels.
* The celda models, `celdaGridSearch()`, `recursiveSplitCell()`,
  `recursiveSplitModule()` and `splitModule()` now stop with a clear
  error when the counts contain negative, NA or infinite values. The
  models could finish without an error on negative counts (#540).
* `celda_C()`, `celda_G()`, `celda_CG()`, `celdaGridSearch()`,
  `recursiveSplitCell()`, `recursiveSplitModule()` and `splitModule()`
  now stop when the counts aren't whole numbers, and so does
  `findMetaCells()` for each sample it splits. The module sampling step
  in `celda_G()` and `celda_CG()` truncated fractional counts, such as
  decontX output, without a warning (#484). Round such counts with
  `round()` first. Results with integer counts don't change.
* `celdaGridSearch()` with `cores = 1` (the default) now runs the chains
  in the current R session. It started a separate R process, which used
  the installed version of celda and failed if celda wasn't installed
  there (#533). With a `seed` and the default random number generator,
  results don't change. If you've set another kind with `RNGkind()`, the
  chains now use it, and with `seed = NULL` they now use the session's
  random number stream.
* `recursiveSplitCell()` without `yInit` now starts each model with K + 1
  cell populations from the split it proposes. It started from random
  labels instead, which made the log-likelihood and perplexity curves
  across K noisy (#483). With `tempL`, the first model's log-likelihood is
  now computed for its own K rather than K + 1 (#487). Results change for
  `recursiveSplitCell()` without `yInit` and for `findMetaCells()`.
* `recursiveSplitModule()` with `tempK` (the default) now computes the
  first model's log-likelihood on the full counts, like the later
  models. It was computed on the counts collapsed to `tempK` cell
  populations, so the first `log_likelihood` in `runParams()` was on a
  different scale (#524). The first model from `recursiveSplitModule()`
  with `tempK` and from `recursiveSplitCell()` with `tempL` now has the
  feature and cell names of the counts; it had none (#525). Cell
  populations and modules don't change.
* `recursiveSplitCell()` and `recursiveSplitModule()` now stop, with a log
  message, when no cell population or module can be split, so they can
  return fewer models than `maxK` or `maxL`. Before,
  `recursiveSplitCell()` restarted from random labels, which could repeat
  a K in the results, and `recursiveSplitModule()` and
  `recursiveSplitCell()` with `yInit` stopped with an error. A split also
  no longer merges into an existing population or module when the initial
  model has an empty one. `recursiveSplitModule()` carries on when a
  module empties during fitting, instead of stopping with an error, and
  each K or L is listed once even when the initial model has an empty
  population or module. `findMetaCells()` warns that the selected K is
  at `maxK` only when splitting reached `maxK`.
* `minCell` in `recursiveSplitCell()` and `minFeature` in
  `recursiveSplitModule()` now take effect; 3 was always used (#485).
  Only populations with more than `minCell` cells, or modules with more
  than `minFeature` features, are split; the docs said "at least". Both
  must now be positive integers. Results with the default of 3 don't
  change.
* `recursiveSplitCell()` and `recursiveSplitModule()` now write every
  progress message to `logfile` when it is set. Some went to the console
  (#486).
* `celda_G()` and `celda_CG()` now return the chain with the highest
  log-likelihood when `nchains > 1`. They returned the last chain instead
  (#482). The same fix applies inside module initialization
  (`yInitialize = "split"`, the default) and module splitting, which run
  several chains internally. Results change for `celda_G()` and
  `celda_CG()` with default settings at any `nchains`, and for
  `celdaGridSearch()` with celda_G or celda_CG models,
  `recursiveSplitModule()`, `findMetaCells()`, `reportCeldaCGRun()`, and
  `recursiveSplitCell()` when `tempL` or `yInit` is set.
* celda installs again with RcppEigen 0.5.0 or later, whose Eigen no longer
  has `MappedSparseMatrix`. The compiled sparse-matrix sums now use
  `Eigen::Map<Eigen::SparseMatrix<double> >`; results don't change.
* New `findMetaCells()` groups the cells of each sample into meta-cells:
  small sets of similar cells found with `recursiveSplitCell()` and a
  kneedle choice of K, with meta-cells smaller than `minCellMeta` merged into
  their nearest neighbour. Results are returned in the input's cell order;
  a sample with fewer than `minCellMeta` cells becomes one meta-cell.
  Based on work by Nageen Zahra (#429).
* `celda_CG()` gains `zInitialize = "fixed"`, which keeps the cell clusters
  at `zInit` and fits only the feature modules.
* `recursiveSplitModule()` gains `useMetaCells`, which keeps `zInit` fixed
  while modules are split, so meta-cells from `findMetaCells()` can be used
  directly. `zInit` can now hold character or factor labels.
* `plotRPC()` gains `plotKnees` and `knees` to mark knee points of the mean
  perplexity curve. For `celda_CG` results they are placed on whichever of K
  or L varies.
* `retrieveFeatureIndex()` no longer matches a feature that is `NA` to a row
  named `NA`, or, with `exactMatch = FALSE`, warns that it matched multiple
  items; such features are reported as not present. A `by` that is not a
  single string now stops with a clear error (#428).
* `plotDimReduceFeature()` no longer puts labels from `headers` or
  `displayName` on the wrong panels when one of the `features` is not
  found (#433).
* `plotDimReduceFeature()` now labels the panels with `headers` when both
  `headers` and `displayName` are given, instead of silently ignoring
  `headers`. `displayName` is still used to look up `features`, and
  `headers` of the wrong length now stop with an error in this case too.
  As elsewhere, `headers` are dropped with a warning when
  `exactMatch = FALSE`. The error and warning about `headers` are reworded
  to be clearer (#434).
* `findMarkersTree()` no longer fails with "subscript out of bounds" when
  more than one cluster or metacluster has no positive marker, as can happen
  at a low `threshold` once the top-level tree has used up the features. An
  alternative split is now tried for each such class, and only added if it
  picks out that class. With metaclusters, the threshold is no longer
  lowered once no unused feature could become a marker that way:
  metaclusters still without a positive marker are merged and separated in
  their own subtree, with a warning, instead of the threshold being lowered
  indefinitely. Merged metacluster names (joined with "+") are now matched
  correctly when the dendrogram is built. The documented default of
  `reuseFeatures` is corrected to `FALSE` (#410).
* `findMarkersTree()` keeps only one-off splits that mark exactly one
  cluster. Splits that marked no cluster, or whose cut also took in half or
  more of another cluster's cells, were kept before and threw off how
  features were grouped by cluster: markers could be attributed to the wrong
  cluster, and an empty node could make `findMarkersTree()` or
  `plotDendro()` fail with "argument is of length zero" or "replacement has
  length zero". Markers can change for trees that had such splits (#440).
* With metaclusters, `findMarkersTree()` now merges the metaclusters of a
  balanced split at the top level and separates them in their own subtree,
  as intended. Before, the merged tree was checked against the tree before
  the merge, so the merge was always rejected and the threshold was lowered
  instead, which could leave a metacluster without a positive marker (#442).
  When a merge was accepted, single-cluster metaclusters were not found in
  the metacluster list, so the merged metacluster got no subtree of its own
  and its clusters were never separated (#441). Merged metaclusters are now
  named without the "(cluster)" of single-cluster metaclusters, for example
  "M1+M2", as for metaclusters merged for lack of markers. Trees, markers,
  and performance can change for metacluster runs that had a balanced split
  at the top level.
* With metaclusters, `findMarkersTree()` no longer lowers the top-level
  threshold indefinitely when `reuseFeatures = TRUE`, or when merging the
  metaclusters of a top-level balanced split can't give them a positive
  marker. In both settings the threshold is lowered only while an unused
  feature could still become a marker, then metaclusters without one are
  merged, with a warning, as with `reuseFeatures = FALSE` (#438, #455).
  Metaclusters that share the marker of a top-level balanced split now count
  as having no marker of their own. A balanced split of a single metacluster
  against several, or of every metacluster, is no longer merged (#455).
* `findMarkersTree()` keeps metacluster names that contain parentheses, such
  as "T (CD4)", in `metaclusterLabels`, `classLabels`, the `metacluster` and
  `class` columns of `rules` and `branchPoints`, and `plotDendro()`. Before,
  everything from the first "(" was treated as the added "(cluster)" (#455).
  Each metacluster's subtree in the dendrogram now gets only its own
  clusters: with 10 or more metaclusters, `M1` also took those of `M10`,
  `M11` and so on (#444). A metacluster whose subtree has only one feature
  left no longer fails with "$ operator is invalid for atomic vectors". When
  no feature is left, because all are the metacluster's top-level markers,
  the error now says so and suggests `reuseFeatures = TRUE`.
* `findMarkersTree()` with `oneoffMetric = "pairwise AUC"` no longer warns
  that pROC's `coords(transpose = TRUE)` is deprecated (#447), and
  `plotDendro()` no longer warns that ggplot2's `label.size` argument of
  `geom_label()` is deprecated (#445). Results and plots are unchanged.
  celda now requires ggplot2 4.0.0 or later and pROC 1.16.0 or later.
* With metaclusters, `findMarkersTree()` now honours `altSplit = FALSE` in
  the top-level tree, as it already did without metaclusters and in each
  metacluster's subtree. Before, the top-level tree always got alternative
  splits. A metacluster solely defined by the absence of markers can now get
  a marker only by the threshold being lowered. Otherwise it is reported as
  having none, or merged with other metaclusters without one. Markers can
  change for runs with `altSplit = FALSE` and metaclusters, including the
  default `autoMetaclusters = TRUE` (#443).
* With metaclusters, `findMarkersTree()` predicts far fewer cells as
  "MISSING". The top-level tree now keeps only metaclusters with a one-off
  marker at `threshold`, and the threshold is no longer lowered. A
  metacluster without one is identified by the absence of the other
  metaclusters' markers, and is no longer given a forced marker, which
  could take in cells of another metacluster and miss many of its own. Two
  or more without one are merged and separated in their own subtree, as
  before. Both are now reported with a message instead of a warning. If no
  metacluster has a marker, the tree is built without metaclusters, with a
  message. This replaces the lowering of the top-level threshold and the
  merging of balanced splits described above (#410, #438, #442, #443,
  #455). On the data from #410, accuracy with the default settings rises
  from 0.46 to 0.56. With `featureLabels` and `counts`, a metacluster
  without a marker keeps its top-level rules, and the run no longer fails
  with "missing value where TRUE/FALSE needed" (#450).
* Markers forced by `altSplit` are still shown in the rules and the
  dendrogram, but are no longer used for prediction: their clusters are
  predicted by the absence of the other markers, as with
  `altSplit = FALSE`. The rules gain a column, `alternative`, which is
  `TRUE` for such rules. Predictions and performance can change for any
  tree with a forced marker (#450).
* `findMarkersTree()` rules now keep each split's cut value in a new
  column, `cutoff`: a cell follows a rule if its value is at least
  `cutoff` for direction 1, or below it for direction -1. The internal
  `getDecisions()` no longer fails on the output's rules (#463).
* With metaclusters, `featureLabels` and `counts`, `findMarkersTree()` no
  longer repeats the gene rows of top-level rules, which appeared twice when
  every metacluster had one cluster, and once per cluster for a metacluster
  with several (#464).
* `findMarkersTree()` gains `altSplitThreshold` (default 0.6), the smallest
  statistic a marker forced by `altSplit` must have. Before, any feature
  that singled out the cluster could be forced, noise included. Forced
  markers below it are no longer shown in the rules, branch points or
  dendrogram; predictions don't change (#439).
* Error messages no longer use "!", and several are clearer: for
  example, a missing `altExpName` error now quotes the name and says to run
  `selectFeatures()` first. Code or tests that match the old wording need
  updating (#436).
* `celdaGridSearch()`'s example uses `\donttest{}` rather than `\dontrun{}`,
  and `availableModels` has an example (#422).

# celda v1.30.0 (2026-11-23)
* Bioconductor 3.24 release, with the same code as 1.29.3. The changes
  listed above under the development version are not in this release.

# celda v1.29.3 (2026-10-09)
* The `decontX` vignette is now a short pointer to the decontX package's
  vignette, which has the full, maintained DecontX tutorial; celda no longer
  keeps its own copy. The duplicate pkgdown article (`decontX_pbmc4k`) was
  removed, and the site's DecontX menu entry now links to the decontX vignette
  on Bioconductor.

# celda v1.29.2 (2026-10-09)
* Fixed the `decontX` vignette, which failed to build on Bioconductor devel
  with "'groupClusters' not found in 'z': 6". It hard-coded cluster numbers
  from decontX's heuristic clustering, which differ between decontX versions
  and platforms. The vignette now maps each cell type to the cluster where its
  marker genes are detected most often, as the decontX package's own vignette
  does.

# celda v1.29.1 (2026-09-25)
* Replaced deprecated `ggplot2::aes_string()` (and `size` for line geoms) with
  tidy-eval `aes()` / `linewidth` in the dimension-reduction, violin, and
  perplexity plotting functions, silencing ggplot2 deprecation warnings
  (#418).
* Migrated the DecontX implementation to the standalone `decontX` Bioconductor
  package. celda's `decontX()`, `decontXcounts()`, `plotDecontXContamination()`,
  `plotDecontXMarkerExpression()`, `plotDecontXMarkerPercentage()`, and
  `simulateContamination()` are now thin, backward-compatible wrappers around
  the `decontX` package (added to `Suggests`).
* Removed celda's DecontX C++ backend (`src/DecontX.cpp`) and dropped the
  DecontX-only dependencies `MCMCprecision`, `scater`, `scran`, and
  `DelayedArray` from `Imports` (`scater` retained in `Suggests` for the
  vignettes).
* Bioconductor release readiness: replaced `T`/`F` logical literals with
  `TRUE`/`FALSE` in `findMarkersTree.R` (BiocCheck WARNING); added a `URL` field
  and bumped the R dependency to `R (>= 4.6.0)` in DESCRIPTION; set
  `LazyData: false`; added labels to unlabeled vignette knitr chunks; and added
  the required `url` field to `_pkgdown.yml`.
* Declared `Seurat` in `Suggests` and namespaced the `Seurat::Idents()` and
  `Seurat::RunUMAP()` calls in `findMarkersTree()`'s Seurat-object input path,
  clearing the remaining R CMD check "no visible global function" NOTE.

# celda v1.22.1 (2024-10-29)
* Fixed issue with enrichR not being loaded

# celda v1.22.0 (2024-10-29)
* Update to match Bioconductor release version

# celda v1.18.2 (2024-04-02)
* Updated Makevar files to new CRAN standards 
* Fixed unit test causing error

# celda v1.18.1 (2023-11-05)
* Update to match Bioconductor release version
* Removed multipanelfigure as a dependency

# celda v1.14.2 (2023-01-19)
* Update to match Bioconductor release version

# celda v1.13.0 (2022-10-20)
* Bug fixes related to cluster labels stored as factors and plotting
* Updated sparse matrix conversion to work with Matrix v1.4-2

# celda v1.12.0 (2022-04-30)
* Update to match Bioconductor 3.15 release version

# celda v1.11.1 (2022-03-31)
* Fixes to reports
* Use smoothe splines for perplexity and RPC plots

# celda v1.11.0 (2022-03-31)
* Improvments to decontX vignette
* Added ability to subsample to speed up perplexity calculations
* Added ability to use batch parameter with the raw matrix in decontX

# celda v1.10.0 (2021-12-28)
* Update to match Bioconductor release version

# celda v1.9.3 (2021-10-04)
* Fixed bug in checking background matrix with decontX
* Switched to using Github Actions for Continuous Integration
* Fixed plotting bugs in celda results reports
* Speed up final step in decontX when creating final decontaminated matrix

# celda v1.9.2 (2021-07-19)
* Added a `NEWS.md` file to track changes to the package.
* Added new tutorials and documentation generated with pkgdown.
* Removed warnings in plotRPC functions.
* Added use of "displayName" to several functions that show feature names. 
* Minor bug fix when the input matrix was sparse and contained non-integer values.
* Several improvements to plotting functions. 

# celda v1.7.7 (2021-04-12):
* Added handling for sparse matrices

# celda v1.7.6 (2021-04-04):
* Added functions for creating HTML reports
* Fixed bug in decontX plotting

# celda v1.7.4 (2021-03-09):
* Enable input of raw/droplet matrix into decontX to estimate ambient RNA

# celda v1.1.6 (2019-07-16):
* Add multiclass decision tree

# celda v1.1.4 (2019-05-28):
* Add Alternate headings support for plotDimReduceFeature

# celda v1.1.3 (2019-05-14):
* Add multiclass decision tree (MCDT) cell cluster annotation

# celda v1.1.2 (2019-05-14):
* Fix a bug in celdaHeatmap

# celda v1.0.1 (2019-05-09):
* Default seed setting to maintain reproducibility

# celda v0.99.34 (2019-04-23):
* Minor changes to the vignettes

# celda v0.99.23 (2019-04-10):
* Remove pheatmap import

# celda v0.99.22 (2019-04-09):
* Package celda, for bi-clustering of single-cell 'omics data.

# celda v0.99.8 (2019-03-11):
* Second submission to Bioconductor

# celda v0.99.0 (2018-05-15):
* First submission to Bioconductor
