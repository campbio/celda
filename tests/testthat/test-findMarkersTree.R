# findMarkersTree
library(celda)

# Build a small features-by-cells matrix with `nClass` classes of 20 cells.
# f1 marks class 1 and f2 marks class 2. f3 is high in classes 1-3 and low
# in the others, so it separates class 3 from class 4 (and above) but is not
# a one-off marker. Classes 4 and above differ only by noise.
# With `f3Class3Only = TRUE`, f3 is high only in class 3, apart from three
# class-3 cells, so its one-off statistic is about 0.94.
.markerTreeFixture <- function(nClass = 4, f3Class3Only = FALSE) {
  withr::with_seed(410, {
    class <- rep(seq_len(nClass), each = 20)
    n <- length(class)
    f1 <- ifelse(class == 1, runif(n, 5, 6), runif(n, 0, 1))
    f2 <- ifelse(class == 2, runif(n, 5, 6), runif(n, 0, 1))
    if (f3Class3Only) {
      f3 <- ifelse(class == 3, runif(n, 5, 6), runif(n, 0, 1))
      f3[which(class == 3)[seq_len(3)]] <- runif(3, 0, 1)
    } else {
      f3 <- ifelse(class %in% c(1, 2, 3), runif(n, 5, 6), runif(n, 0, 1))
    }
  })
  features <- rbind(f1 = f1, f2 = f2, f3 = f3)
  colnames(features) <- paste0("Cell_", seq_len(n))
  list(features = features, class = class)
}

# These tests supply `metaclusters` so that the top-level tree is built
# without the UMAP step of `autoMetaclusters = TRUE`, which is the path from
# issue 410. Both paths share the top-level tree.

test_that("findMarkersTree merges metaclusters left without markers", {
  fixture <- .markerTreeFixture()
  metaclusters <- list(M1 = 1, M2 = 2, M3 = 3, M4 = 4)
  expect_message(
    tree <- findMarkersTree(
      fixture$features,
      fixture$class,
      metaclusters = metaclusters
    ),
    regexp = "Metaclusters M3, M4 have no positive marker"
  )
  merged <- "M3+M4"
  expect_setequal(unique(tree$metaclusterLabels), c("M1", "M2", merged))
  expect_named(
    tree$rules,
    c("M1(1)", "M2(2)", paste0(merged, c("(3)", "(4)"))),
    ignore.order = TRUE
  )
  # The merged clusters are separated in their own subtree by f3
  subtreeRules <- tree$rules[[paste0(merged, "(3)")]]
  f3Up <- subtreeRules$feature == "f3" & subtreeRules$direction == 1
  expect_true(any(f3Up & subtreeRules$metacluster == merged))
  # The root of the dendrogram holds every cluster, merged ones included
  root <- attributes(tree$dendro)
  expect_setequal(
    root$classLabels,
    c("M1(1)", "M2(2)", paste0(merged, c("(3)", "(4)")))
  )
  expect_equal(root$members, 4)
  expect_s3_class(plotDendro(tree), "ggplot")
})

test_that("findMarkersTree merges a multi-cluster metacluster", {
  fixture <- .markerTreeFixture(nClass = 5)
  metaclusters <- list(M1 = 1, M2 = 2, M3 = 3, M4 = c(4, 5))
  expect_message(
    tree <- findMarkersTree(
      fixture$features,
      fixture$class,
      metaclusters = metaclusters
    ),
    regexp = "Metaclusters M3, M4 have no positive marker"
  )
  merged <- "M3+M4"
  expect_setequal(unique(tree$metaclusterLabels), c("M1", "M2", merged))
  expect_named(
    tree$rules,
    c("M1(1)", "M2(2)", paste0(merged, c("(3)", "(4)", "(5)"))),
    ignore.order = TRUE
  )
})

test_that("findMarkersTree keeps a single metacluster without markers", {
  fixture <- .markerTreeFixture(nClass = 3)
  metaclusters <- list(M1 = 1, M2 = 2, M3 = 3)
  expect_message(
    tree <- findMarkersTree(
      fixture$features,
      fixture$class,
      metaclusters = metaclusters
    ),
    regexp = "Metacluster M3 has no positive marker"
  )
  expect_named(tree$rules, c("M1(1)", "M2(2)", "M3(3)"), ignore.order = TRUE)
  expect_false(any(tree$rules[["M3(3)"]]$direction == 1))
  expect_s3_class(plotDendro(tree), "ggplot")
})

# Classes 1, 2 and 3 have 20 cells each. f1 marks class 1 and f2 marks
# class 2. f3 is spread over 2 to 3 in class 3 and in 11 of the 20 cells of
# class 1, and below 0.5 elsewhere. The pairwise AUC cut is below 0.5, so it
# takes in classes 1 and 3 and f3 cannot be a one-off marker. The modified
# F1 cut of an alternative split falls between 2 and 3, where it keeps over
# half of class 3 and under half of class 1, so f3 marks class 3 there.
.weakMarkerFixture <- function() {
  withr::with_seed(443, {
    class <- rep(seq_len(3), each = 20)
    n <- length(class)
    f1 <- ifelse(class == 1, runif(n, 5, 6), runif(n, 0, 1))
    f2 <- ifelse(class == 2, runif(n, 5, 6), runif(n, 0, 1))
  })
  f3 <- c(
    seq(2.02, 2.98, length.out = 11), seq(0, 0.48, length.out = 9),
    seq(0.01, 0.49, length.out = 20),
    seq(2, 3, length.out = 20)
  )
  features <- rbind(f1 = f1, f2 = f2, f3 = f3)
  colnames(features) <- paste0("Cell_", seq_len(n))
  list(features = features, class = class)
}

test_that("the top level never gets a forced marker", {
  # Issues 443 and 450: f3 could be forced on M3 as a marker, but the top
  # level keeps only real markers, whatever altSplit is
  fixture <- .weakMarkerFixture()
  metaclusters <- list(M1 = 1, M2 = 2, M3 = 3)
  for (altSplit in c(TRUE, FALSE)) {
    expect_message(
      tree <- findMarkersTree(
        fixture$features,
        fixture$class,
        oneoffMetric = "pairwise AUC",
        altSplit = altSplit,
        metaclusters = metaclusters
      ),
      regexp = "Metacluster M3 has no positive marker"
    )
    expect_false(any(tree$rules[["M3(3)"]]$direction == 1))
  }
})

test_that("the top level does not try an alternative split", {
  # Issue 443: no feature is left for M3, so an attempt would say so
  fixture <- .markerTreeFixture(nClass = 3)
  features <- fixture$features[c("f1", "f2"), ]
  for (altSplit in c(TRUE, FALSE)) {
    messages <- capture_messages(findMarkersTree(
      features,
      fixture$class,
      altSplit = altSplit,
      metaclusters = list(M1 = 1, M2 = 2, M3 = 3)
    ))
    expect_false(any(grepl("No alternative split added", messages)))
  }
})

# Classes 1, 2 and 3 have 20 cells each. f1 is high in classes 1 and 2, so
# it marks them together but neither alone, and f3 marks class 3. f2 is only
# slightly higher in class 2, too weak to be a top-level marker, but enough
# to separate classes 1 and 2 from each other.
.balancedSplitFixture <- function() {
  withr::with_seed(441, {
    class <- rep(seq_len(3), each = 20)
    n <- length(class)
    f1 <- ifelse(class %in% c(1, 2), runif(n, 5, 6), runif(n, 0, 1))
    f2 <- ifelse(class == 2, runif(n, 0.6, 1.6), runif(n, 0, 1))
    f3 <- ifelse(class == 3, runif(n, 5, 6), runif(n, 0, 1))
  })
  features <- rbind(f1 = f1, f2 = f2, f3 = f3)
  colnames(features) <- paste0("Cell_", seq_len(n))
  list(features = features, class = class)
}

test_that("findMarkersTree merges metaclusters in a top-level balanced split", {
  fixture <- .balancedSplitFixture()
  metaclusters <- list(M1 = 1, M2 = 2, M3 = 3)
  expect_no_warning(
    tree <- suppressMessages(findMarkersTree(
      fixture$features,
      fixture$class,
      metaclusters = metaclusters
    ))
  )
  merged <- "M1+M2"
  expect_setequal(unique(tree$metaclusterLabels), c(merged, "M3"))
  expect_setequal(unique(tree$classLabels), c("1", "2", "3"))
  expect_named(
    tree$rules,
    c(paste0(merged, c("(1)", "(2)")), "M3(3)"),
    ignore.order = TRUE
  )
  expect_true(paste0(merged, "_level_1") %in% names(tree$branchPoints))
  # The merged clusters are separated in their own subtree by f2
  subtreeRules <- tree$rules[[paste0(merged, "(2)")]]
  f2Up <- subtreeRules$feature == "f2" & subtreeRules$direction == 1
  expect_true(any(f2Up & subtreeRules$level == 2))
  expect_s3_class(plotDendro(tree), "ggplot")
})

test_that("findMarkersTree skips ambiguous alternative splits", {
  fixture <- .markerTreeFixture()
  expect_message(
    tree <- findMarkersTree(
      fixture$features,
      fixture$class,
      autoMetaclusters = FALSE
    ),
    regexp = "No unambiguous rule to separate 3"
  )
  expect_named(tree$rules, as.character(seq_len(4)), ignore.order = TRUE)
})

test_that("findMarkersTree adds an alternative split to its own class", {
  fixture <- .markerTreeFixture(f3Class3Only = TRUE)
  expect_message(
    tree <- findMarkersTree(
      fixture$features,
      fixture$class,
      threshold = 0.95,
      autoMetaclusters = FALSE
    ),
    regexp = "No unused features to separate 4"
  )
  rules3 <- tree$rules[["3"]]
  rules4 <- tree$rules[["4"]]
  expect_true(any(rules3$feature == "f3" & rules3$direction == 1))
  expect_false(any(rules4$direction == 1))
})

# Classes 1 and 2 have 40 cells, class 3 has 4. f4 marks class 1 and f2
# marks class 2. f1 is high in class 1 and in two class-3 cells, so its
# best one-off split (statistic about 0.74) marks both class 1 and class 3.
.multiClassFixture <- function() {
  withr::with_seed(440, {
    class <- rep(c(1, 2, 3), c(40, 40, 4))
    n <- length(class)
    f4 <- ifelse(class == 1, runif(n, 5, 6), runif(n, 0, 1))
    f2 <- ifelse(class == 2, runif(n, 5, 6), runif(n, 0, 1))
    f1 <- ifelse(class == 1, runif(n, 5, 6), runif(n, 0, 1))
    f1[which(class == 3)[1:2]] <- c(5.5, 5.6)
  })
  features <- rbind(f1 = f1, f2 = f2, f4 = f4)
  colnames(features) <- paste0("Cell_", seq_len(n))
  list(features = features, class = class)
}

test_that("one-off splits each mark exactly one class", {
  fixture <- .multiClassFixture()
  split <- celda:::.wrapSplitHybrid(
    t(fixture$features),
    as.factor(fixture$class),
    threshold = 0.7,
    oneoffMetric = "modified F1"
  )
  # The fixture's premise: f1 passes the threshold, and its split marks two
  # classes
  f1Alone <- celda:::.getSplit(
    "f1",
    c(f1 = 1),
    t(fixture$features),
    as.factor(fixture$class),
    celda:::.splitMetricModF1
  )
  expect_identical(f1Alone$group1Consensus, c("1", "3"))
  f1Stat <- celda:::.splitMetricModF1(
    "f1",
    as.factor(fixture$class),
    t(fixture$features),
    rPerf = TRUE
  )
  expect_gte(f1Stat, 0.7)

  expect_identical(split$statUsed, "One-off")
  nodes <- split[names(split) != "statUsed"]
  nodeFeatures <- unlist(lapply(nodes, function(node) node$featureName))
  expect_false("f1" %in% nodeFeatures)
  expect_true(all(nzchar(names(nodes))))
  group1 <- lapply(nodes, function(node) node$group1Consensus)
  expect_true(all(lengths(group1) == 1))
  expect_false(anyDuplicated(unlist(group1)) > 0)
  # Every feature of a node, split on its own, marks that node's class
  for (node in nodes) {
    for (feat in node$featureName) {
      alone <- celda:::.getSplit(
        feat,
        node$stat[node$featureName == feat],
        t(fixture$features),
        as.factor(fixture$class),
        celda:::.splitMetricModF1
      )
      expect_identical(alone$group1Consensus, node$group1Consensus)
    }
  }
})

test_that("findMarkersTree works when a one-off split marks two classes", {
  fixture <- .multiClassFixture()
  tree <- findMarkersTree(
    fixture$features,
    fixture$class,
    threshold = 0.7,
    autoMetaclusters = FALSE
  )
  rules <- do.call(rbind, tree$rules)
  expect_false(anyNA(rules$feature))
  expect_true(all(nzchar(rules$feature)))
  f4Up <- rules$feature == "f4" & rules$direction == 1
  expect_true(any(rules$class == 1 & f4Up))
  expect_s3_class(plotDendro(tree), "ggplot")
})

test_that("plotDendro does not use ggplot2's deprecated label.size", {
  # Show soft deprecations every time, not once per session (#445)
  withr::local_options(lifecycle_verbosity = "warning")
  fixture <- .multiClassFixture()
  tree <- findMarkersTree(
    fixture$features,
    fixture$class,
    threshold = 0.7,
    autoMetaclusters = FALSE
  )
  # expect_no_warning() skips deprecations unless their class is named
  plot <- expect_no_warning(
    plotDendro(tree),
    class = "lifecycle_warning_deprecated"
  )
  expect_s3_class(plot, "ggplot")
})

test_that("plotDendro builds its plot without messages", {
  fixture <- .multiClassFixture()
  tree <- findMarkersTree(
    fixture$features,
    fixture$class,
    threshold = 0.7,
    autoMetaclusters = FALSE
  )
  plot <- expect_no_message(plotDendro(tree))
  expect_s3_class(plot, "ggplot")
})

test_that("a balanced split is used when no one-off split marks one class", {
  fixture <- .multiClassFixture()
  split <- celda:::.wrapSplitHybrid(
    t(fixture$features["f1", , drop = FALSE]),
    as.factor(fixture$class),
    threshold = 0.7,
    oneoffMetric = "modified F1"
  )
  expect_identical(split$statUsed, "Split")
  expect_length(split[names(split) != "statUsed"], 1)
})

test_that("pairwise AUC uses the largest pairwise cut-off", {
  # B overlaps A the most (lowest AUC) but its best cut-off, 6.5, would let
  # all of C through; C's cut-off, 9.75, leaves all of C and most of B
  # below it (#457)
  class <- factor(rep(c("A", "B", "C"), c(4, 5, 4)))
  values <- c(10, 11, 12, 13, 0, 1, 2, 3, 10.5, 8, 8.5, 9, 9.5)
  features <- matrix(
    values,
    ncol = 1,
    dimnames = list(paste0("cell", seq_along(values)), "f1")
  )
  value <- celda:::.splitMetricPairwiseAUC("f1", class, features)
  expect_equal(value, 9.75)
  stat <- celda:::.splitMetricPairwiseAUC("f1", class, features, rPerf = TRUE)
  expect_equal(stat, 0.95)
  split <- celda:::.getSplit(
    "f1",
    c(f1 = stat),
    features,
    class,
    celda:::.splitMetricPairwiseAUC
  )
  expect_identical(split$group1Consensus, "A")
})

test_that("findMarkersTree with pairwise AUC keeps one class per node", {
  # pROC's deprecated coords(transpose = TRUE) is no longer used (#447).
  # Matching the message also catches it if pROC makes it a lifecycle
  # deprecation, which expect_no_warning() otherwise skips
  withr::local_options(lifecycle_verbosity = "warning")
  fixture <- .multiClassFixture()
  split <- expect_no_warning(
    celda:::.wrapSplitHybrid(
      t(fixture$features),
      as.factor(fixture$class),
      threshold = 0.7,
      oneoffMetric = "pairwise AUC"
    ),
    message = "transpose"
  )
  nodes <- split[names(split) != "statUsed"]
  group1 <- lapply(nodes, function(node) node$group1Consensus)
  expect_true(all(lengths(group1) == 1))
  expect_true(all(nzchar(names(nodes))))

  tree <- expect_no_warning(
    findMarkersTree(
      fixture$features,
      fixture$class,
      oneoffMetric = "pairwise AUC",
      threshold = 0.7,
      autoMetaclusters = FALSE
    ),
    message = "transpose"
  )
  rules <- do.call(rbind, tree$rules)
  expect_true(all(nzchar(rules$feature)))
  expect_named(tree$rules, c("1", "2", "3"), ignore.order = TRUE)
})

# Stop `expr` with an error once it has run for `seconds`, so that a
# threshold loop that never ends fails the test instead of hanging it
.withTimeLimit <- function(expr, seconds = 60) {
  setTimeLimit(elapsed = seconds, transient = TRUE)
  on.exit(setTimeLimit(elapsed = Inf))
  expr
}

test_that("findMarkersTree merges unmarked metaclusters with reuseFeatures", {
  # Issue 438: f3 separates class 3 from class 4 in a balanced split, but
  # can never mark M3, M4 or their merge alone, which once kept the
  # threshold loop going
  fixture <- .markerTreeFixture()
  metaclusters <- list(M1 = 1, M2 = 2, M3 = 3, M4 = 4)
  expect_message(
    tree <- .withTimeLimit(findMarkersTree(
      fixture$features,
      fixture$class,
      metaclusters = metaclusters,
      reuseFeatures = TRUE
    )),
    regexp = "Metaclusters M3, M4 have no positive marker"
  )
  merged <- "M3+M4"
  expect_setequal(unique(tree$metaclusterLabels), c("M1", "M2", merged))
  expect_named(
    tree$rules,
    c("M1(1)", "M2(2)", paste0(merged, c("(3)", "(4)"))),
    ignore.order = TRUE
  )
})

# Classes 1-4 have 20 cells each. g marks classes 3 and 4 (metacluster M2)
# and h is high in classes 1 and 3, so it is the only feature left to split
# each metacluster
.twoMetaclusterFixture <- function() {
  withr::with_seed(455, {
    class <- rep(seq_len(4), each = 20)
    n <- length(class)
    g <- ifelse(class %in% c(3, 4), runif(n, 5, 6), runif(n, 0, 1))
    h <- ifelse(class %in% c(1, 3), runif(n, 5, 6), runif(n, 0, 1))
  })
  features <- rbind(g = g, h = h)
  colnames(features) <- paste0("Cell_", seq_len(n))
  list(features = features, class = class)
}

test_that("findMarkersTree splits a metacluster with one feature left", {
  fixture <- .twoMetaclusterFixture()
  expect_message(
    tree <- findMarkersTree(
      fixture$features,
      fixture$class,
      metaclusters = list(M1 = c(1, 2), M2 = c(3, 4))
    ),
    regexp = "Metacluster M1 has no positive marker"
  )
  expect_named(tree$rules, c("M1(1)", "M1(2)", "M2(3)", "M2(4)"),
               ignore.order = TRUE)
})

# Classes 1-4 have 20 cells each. f1 marks class 1, f2 marks class 2 and b
# marks classes 3 and 4 together. f3 is high in class 3 only, so it splits
# classes 3 and 4.
.namedMetaclusterFixture <- function() {
  withr::with_seed(455, {
    class <- rep(seq_len(4), each = 20)
    n <- length(class)
    f1 <- ifelse(class == 1, runif(n, 5, 6), runif(n, 0, 1))
    f2 <- ifelse(class == 2, runif(n, 5, 6), runif(n, 0, 1))
    b <- ifelse(class %in% c(3, 4), runif(n, 5, 6), runif(n, 0, 1))
    f3 <- ifelse(class == 3, runif(n, 5, 6), runif(n, 0, 1))
  })
  features <- rbind(f1 = f1, f2 = f2, b = b, f3 = f3)
  colnames(features) <- paste0("Cell_", seq_len(n))
  list(features = features, class = class)
}

test_that("findMarkersTree keeps metacluster names with parentheses", {
  # Issue 455: "(cluster)" was removed from names with a greedy regex
  fixture <- .namedMetaclusterFixture()
  metaclusters <- list("T (CD4)" = 1, "T (CD8)" = 2, "B (all)" = c(3, 4))
  expect_no_warning(
    tree <- suppressMessages(findMarkersTree(
      fixture$features,
      fixture$class,
      metaclusters = metaclusters
    ))
  )
  expect_setequal(unique(tree$metaclusterLabels), names(metaclusters))
  expect_identical(tree$classLabels, as.character(fixture$class))
  expect_named(
    tree$rules,
    c("T (CD4)(1)", "T (CD8)(2)", "B (all)(3)", "B (all)(4)"),
    ignore.order = TRUE
  )
  for (label in names(tree$rules)) {
    rules <- tree$rules[[label]]
    expect_identical(unique(rules$class),
                     sub("^.*\\((.*)\\)$", "\\1", label))
    expect_identical(unique(rules$metacluster),
                     sub("\\([^()]*\\)$", "", label))
  }
  expect_setequal(unique(tree$branchPoints$top_level$metacluster),
                  names(metaclusters))
  expect_true("B (all)_level_1" %in% names(tree$branchPoints))
  plot <- plotDendro(tree)
  plotLabels <- unlist(lapply(plot$layers, function(layer) {
    as.character(layer$data$label)
  }))
  expect_true(all(names(metaclusters) %in% plotLabels))
  # Leaves show the clusters
  leafLabels <- plot$scales$get_scales("x")$labels
  expect_setequal(leafLabels, as.character(seq_len(4)))
})

test_that("merged metaclusters keep names with parentheses", {
  fixture <- .markerTreeFixture()
  metaclusters <- list("A (x)" = 1, "B (y)" = 2, "C (z)" = 3, "D (w)" = 4)
  expect_message(
    tree <- findMarkersTree(
      fixture$features,
      fixture$class,
      metaclusters = metaclusters
    ),
    regexp = "Metaclusters C (z), D (w) have no positive marker",
    fixed = TRUE
  )
  expect_setequal(unique(tree$metaclusterLabels),
                  c("A (x)", "B (y)", "C (z)+D (w)"))
})

test_that("branch points group class labels that contain spaces", {
  # Level 1 splits classes "T (a)" and "T (b)" from "T (c)" and "T (d)".
  # Level 2 has a one-off split in each branch.
  rulesRow <- function(cl, feature, direction, statUsed, level) {
    data.frame(feature = feature, direction = direction, stat = 0.9,
               statUsed = statUsed, level = level, class = cl,
               stringsAsFactors = FALSE)
  }
  classes <- c("T (a)", "T (b)", "T (c)", "T (d)")
  rules <- lapply(seq_along(classes), function(i) {
    cl <- classes[i]
    left <- i <= 2
    rbind(
      rulesRow(cl, "f0", if (left) 1 else -1, "Split", 1),
      rulesRow(cl, if (left) "fx" else "fy", if (i %% 2 == 1) 1 else -1,
               "One-off", 2)
    )
  })
  names(rules) <- classes
  branchPoints <- celda:::.createBranchPoints(rules, character(0))
  levelTwo <- branchPoints[startsWith(names(branchPoints), "level_2")]
  groups <- lapply(levelTwo, function(br) sort(unique(br$class)))
  expect_setequal(groups, list(classes[1:2], classes[3:4]))
})

# Classes 1-12 have 10 cells each. Metacluster M1 holds classes 1 and 2,
# which m1 marks, and f1 marks class 1. Each other class k has its own
# metacluster, M2 to M11, marked by f<k>.
.manyMetaclusterFixture <- function() {
  withr::with_seed(444, {
    class <- rep(seq_len(12), each = 10)
    n <- length(class)
    features <- t(vapply(seq_len(12), function(k) {
      ifelse(class == k, runif(n, 5, 6), runif(n, 0, 1))
    }, FUN.VALUE = double(n)))
    m1 <- ifelse(class %in% c(1, 2), runif(n, 5, 6), runif(n, 0, 1))
  })
  features <- rbind(features[-2, ], m1)
  rownames(features) <- c(paste0("f", c(1, 3:12)), "m1")
  colnames(features) <- paste0("Cell_", seq_len(n))
  metaclusters <- c(list(M1 = c(1, 2)),
                    stats::setNames(as.list(3:12), paste0("M", 2:11)))
  list(features = features, class = class, metaclusters = metaclusters)
}

test_that("findMarkersTree relabels a metacluster's nodes exactly", {
  # Issue 444: M1 must not pick up the clusters of M10 and M11
  fixture <- .manyMetaclusterFixture()
  tree <- suppressMessages(findMarkersTree(
    fixture$features,
    fixture$class,
    metaclusters = fixture$metaclusters
  ))
  root <- attributes(tree$dendro)
  expect_false(anyDuplicated(root$classLabels) > 0)
  expect_equal(root$members, 12)
  expect_setequal(root$classLabels, names(tree$rules))
})

# A top-level balanced split of metaclusters A and B against C, with the
# fields .generateTreeList() adds
.balancedTopLevel <- function() {
  list(f = list(group1Consensus = c("A", "B"), group2Consensus = "C"),
       statUsed = "Split", fUsed = "f", dirs = 1)
}

test_that("metaclusters sharing a balanced split's marker are unmarked", {
  labels <- rep(c("A", "B", "C"), each = 2)
  expect_identical(
    celda:::.unmarkedMetaclusters(.balancedTopLevel(), labels),
    c("A", "B", "C")
  )
  oneOff <- list(f = list(group1Consensus = "A",
                          group2Consensus = c("B", "C")),
                 statUsed = "One-off", fUsed = "f", dirs = 1)
  expect_identical(celda:::.unmarkedMetaclusters(oneOff, labels),
                   c("B", "C"))
})

test_that("findMarkersTree explains when no feature is left for a subtree", {
  # g and h both mark M2, so neither is left to split classes 3 and 4
  withr::with_seed(455, {
    class <- rep(seq_len(4), each = 20)
    n <- length(class)
    g <- ifelse(class %in% c(3, 4), runif(n, 5, 6), runif(n, 0, 1))
    h <- ifelse(class %in% c(3, 4), runif(n, 5, 6), runif(n, 0, 1))
  })
  features <- rbind(g = g, h = h)
  colnames(features) <- paste0("Cell_", seq_len(n))
  expect_error(
    suppressWarnings(suppressMessages(findMarkersTree(
      features,
      class,
      metaclusters = list(M1 = c(1, 2), M2 = c(3, 4))
    ))),
    regexp = "No features are left to split the clusters of metacluster M2"
  )
})

# Classes 1, 2 and 3 have 20 cells each. f1 marks class 1 and f2 marks
# class 2, but no feature marks class 3. w is high in 15 class-3 cells and
# in 8 class-2 cells, so a marker forced on it for class 3 would also take
# in class-2 cells and miss the other class-3 cells.
.overlapFixture <- function() {
  withr::with_seed(450, {
    class <- rep(seq_len(3), each = 20)
    n <- length(class)
    f1 <- ifelse(class == 1, runif(n, 5, 6), runif(n, 0, 1))
    f2 <- ifelse(class == 2, runif(n, 5, 6), runif(n, 0, 1))
    wHigh <- c(rep(FALSE, 20), rep(c(TRUE, FALSE), c(8, 12)),
               rep(c(TRUE, FALSE), c(15, 5)))
    w <- ifelse(wHigh, runif(n, 2, 3), runif(n, 0, 1))
  })
  features <- rbind(f1 = f1, f2 = f2, w = w)
  colnames(features) <- paste0("Cell_", seq_len(n))
  list(features = features, class = class)
}

test_that("the top level keeps only real markers (issue 450)", {
  fixture <- .overlapFixture()
  for (altSplit in c(TRUE, FALSE)) {
    messages <- capture_messages(
      tree <- findMarkersTree(
        fixture$features,
        fixture$class,
        altSplit = altSplit,
        metaclusters = list(M1 = 1, M2 = 2, M3 = 3)
      )
    )
    expect_false(any(grepl("Decreasing classifier threshold", messages)))
    expect_true(any(grepl("Metacluster M3 has no positive marker",
                          messages)))
    topM3 <- tree$rules[["M3(3)"]]
    expect_false(any(topM3$level == 1 & topM3$direction == 1))
    # M3 is identified by the absence of f1 and f2, so no cell is missed
    expect_false(any(tree$prediction == "MISSING"))
    expect_equal(tree$performance$accuracy, 1)
  }
})

test_that("forced markers are not used for prediction", {
  # Without metaclusters, class 3 has no marker and gets one forced on f3
  fixture <- .weakMarkerFixture()
  trees <- lapply(c(TRUE, FALSE), function(altSplit) {
    suppressMessages(findMarkersTree(
      fixture$features,
      fixture$class,
      oneoffMetric = "pairwise AUC",
      altSplit = altSplit,
      autoMetaclusters = FALSE
    ))
  })
  rules3 <- trees[[1]]$rules[["3"]]
  forced <- rules3$feature == "f3" & rules3$direction == 1
  expect_true(any(forced))
  # Only the forced marker's row is marked as alternative
  expect_identical(rules3$alternative, forced)
  expect_identical(trees[[1]]$prediction, trees[[2]]$prediction)
})

test_that("getDecisions skips rules marked as alternative", {
  # Class A is low on g and has a forced marker on f; class B is high on g
  rules <- list(
    A = data.frame(feature = c("f", "g"), direction = c(1, -1),
                   cutoff = c(1, 1), stat = c(0.6, 0.9),
                   statUsed = "One-off", level = 1,
                   alternative = c(TRUE, FALSE)),
    B = data.frame(feature = c("f", "g"), direction = c(-1, 1),
                   cutoff = c(1, 1), stat = c(0.6, 0.9),
                   statUsed = "One-off", level = 1,
                   alternative = c(TRUE, FALSE))
  )
  features <- rbind(f = c(0, 2, 0), g = c(0, 0, 2))
  expect_identical(unname(getDecisions(rules, features)),
                   c("A", "A", "B"))
  # Rules without the column, as in older trees, use every rule
  oldRules <- lapply(rules, function(r) r[names(r) != "alternative"])
  expect_identical(unname(getDecisions(oldRules, features)),
                   c(NA, "A", "B"))
})

test_that("findMarkersTree drops metaclusters that have no marker", {
  # f1 and f2 each mark one cluster of M1, and f3 is high in M1 and in
  # half of M2, so no feature marks M1 or M2 alone
  fixture <- .markerTreeFixture()
  expect_message(
    tree <- findMarkersTree(
      fixture$features,
      fixture$class,
      metaclusters = list(M1 = c(1, 2), M2 = c(3, 4))
    ),
    regexp = "built without metaclusters"
  )
  flat <- suppressMessages(findMarkersTree(
    fixture$features,
    fixture$class,
    autoMetaclusters = FALSE
  ))
  expect_identical(tree$rules, flat$rules)
  expect_identical(tree$prediction, flat$prediction)
})

test_that("gene-level rules keep metaclusters without a marker", {
  # Each feature of .overlapFixture() becomes two genes
  fixture <- .overlapFixture()
  features <- fixture$features
  counts <- round(rbind(features * 10, features * 10 + 1))
  rownames(counts) <- c(paste0(rownames(features), "a"),
                        paste0(rownames(features), "b"))
  featureLabels <- rep(rownames(features), 2)
  # M3 alone has no marker, then M1 is the only metacluster with one
  for (metaclusters in list(list(M1 = 1, M2 = 2, M3 = 3),
                            list(M1 = 1, M23 = c(2, 3)))) {
    tree <- suppressMessages(findMarkersTree(
      features,
      fixture$class,
      metaclusters = metaclusters,
      featureLabels = featureLabels,
      counts = counts
    ))
    rulesM1 <- tree$rules[["M1(1)"]]
    expect_true(all(rulesM1$direction == 1))
    expect_setequal(rulesM1$gene, c("f1a", "f1b"))
  }
  # M3 is described by the absence of the top-level markers
  rulesM3 <- tree$rules[["M23(3)"]]
  expect_true(all(rulesM3$direction[rulesM3$level == 1] == -1))
  expect_true(any(rulesM3$level == 1))
})

test_that("rules keep their cut-offs and getDecisions accepts them", {
  # Issue 463: the output's rules had no cut values, so getDecisions failed
  fixture <- .markerTreeFixture()
  flat <- suppressMessages(findMarkersTree(
    fixture$features,
    fixture$class,
    autoMetaclusters = FALSE
  ))
  meta <- suppressMessages(findMarkersTree(
    fixture$features,
    fixture$class,
    metaclusters = list(M1 = 1, M2 = 2, M3 = 3, M4 = 4)
  ))
  for (tree in list(flat, meta)) {
    expect_true(all(vapply(tree$rules, function(r) "cutoff" %in% names(r),
                           logical(1))))
    votes <- getDecisions(tree$rules, fixture$features)
    votes[is.na(votes)] <- "MISSING"
    expect_identical(unname(votes), unname(tree$prediction))
  }
  expect_true(all(vapply(meta$branchPoints,
                         function(b) "cutoff" %in% names(b), logical(1))))
})

.geneLevelTree <- function(fixture, metaclusters) {
  features <- fixture$features
  counts <- round(rbind(features * 10, features * 10 + 1))
  rownames(counts) <- c(paste0(rownames(features), "a"),
                        paste0(rownames(features), "b"))
  suppressMessages(findMarkersTree(
    features,
    fixture$class,
    metaclusters = metaclusters,
    featureLabels = rep(rownames(features), 2),
    counts = counts
  ))
}

test_that("gene-level rules give each gene row once", {
  # Issue 464: with single-cluster metaclusters, top-level gene rows were
  # found in both the level_1 and top_level branch points
  tree <- .geneLevelTree(.overlapFixture(),
                         list(M1 = 1, M2 = 2, M3 = 3))
  for (rules in tree$rules) {
    expect_false(any(duplicated(rules)))
  }
  expect_setequal(tree$rules[["M1(1)"]]$gene, c("f1a", "f1b"))
  expect_equal(nrow(tree$rules[["M1(1)"]]), 2)
  # A metacluster with two clusters has its top-level rules in each
  # cluster's rules table
  tree <- .geneLevelTree(.markerTreeFixture(nClass = 4),
                         list(M1 = 1, M2 = 2, M34 = c(3, 4)))
  for (rules in tree$rules) {
    expect_false(any(duplicated(rules)))
    # Each top-level feature has one row for each of its two genes
    topLevel <- rules[rules$level == 1, ]
    expect_gt(nrow(topLevel), 0)
    expect_true(all(table(topLevel$feature) == 2))
  }
})

test_that("metacluster subtrees use altSplitThreshold", {
  # In M23's subtree, f2 marks cluster 2 and cluster 3 can only get a
  # forced marker
  fixture <- .overlapFixture()
  metaclusters <- list(M1 = 1, M23 = c(2, 3))
  tree <- suppressMessages(findMarkersTree(
    fixture$features,
    fixture$class,
    metaclusters = metaclusters,
    altSplitThreshold = 0
  ))
  expect_true(any(tree$rules[["M23(3)"]]$alternative))
  expect_message(
    tree <- findMarkersTree(
      fixture$features,
      fixture$class,
      metaclusters = metaclusters,
      altSplitThreshold = 1
    ),
    regexp = "reaches altSplitThreshold \\(1\\)"
  )
  expect_false(any(tree$rules[["M23(3)"]]$alternative))
})

test_that("forced markers need a statistic of altSplitThreshold", {
  # Issue 439: class 3 has no marker, and w is high in 15 of its 20 cells
  # but also in 8 of class 2, so a forced marker on w is weak (about 0.70)
  fixture <- .overlapFixture()
  tree <- suppressMessages(findMarkersTree(
    fixture$features,
    fixture$class,
    autoMetaclusters = FALSE
  ))
  rules3 <- tree$rules[["3"]]
  expect_true(any(rules3$alternative & rules3$feature == "w"))
  expect_message(
    tree <- findMarkersTree(
      fixture$features,
      fixture$class,
      autoMetaclusters = FALSE,
      altSplitThreshold = 0.7
    ),
    regexp = "No rule to separate 3 from 1, 2 reaches altSplitThreshold"
  )
  rules3 <- tree$rules[["3"]]
  expect_false(any(rules3$alternative))
  expect_false(any(rules3$direction == 1))
  expect_error(
    findMarkersTree(fixture$features, fixture$class,
                    autoMetaclusters = FALSE, altSplitThreshold = 2),
    regexp = "'altSplitThreshold' must be a single number between 0 and 1"
  )
})

# Classes 1-4 have 20 cells each. a-d each mark one class, ab marks classes
# 1 and 2 together and cd marks classes 3 and 4 together.
.fourClassFixture <- function() {
  withr::with_seed(508, {
    class <- rep(seq_len(4), each = 20)
    n <- length(class)
    markedClasses <- list(a = 1, b = 2, c = 3, d = 4, ab = 1:2, cd = 3:4)
    features <- t(vapply(markedClasses, function(marked) {
      ifelse(class %in% marked, runif(n, 5, 6), runif(n, 0, 1))
    }, FUN.VALUE = double(n)))
  })
  colnames(features) <- paste0("Cell_", seq_len(n))
  list(features = features, class = class)
}

.quietTree <- function(...) suppressMessages(findMarkersTree(...))

# Stands in for uwot::umap(), with the cells of each group close together and
# the groups far apart. The real layout of these small fixtures, and whether
# irlba warns while making it, depend on the platform and the irlba version.
.fixedUmap <- function(group) {
  function(...) cbind(100 * group, seq_along(group) / 1000)
}

test_that("findMarkersTree gives the same tree for every type of label", {
  # Issue 508: factors and names stopped with an error with metaclusters
  fixture <- .fourClassFixture()
  features <- fixture$features
  class <- fixture$class
  metaclusters <- list(A = 1:2, B = 3:4)
  local_mocked_bindings(umap = .fixedUmap(rep(1:2, each = 40)),
                        .package = "uwot")
  auto <- .quietTree(features, class)
  expect_identical(auto$metaclusterLabels, rep(c("M1", "M2"), each = 40))
  explicit <- .quietTree(features, class, metaclusters = metaclusters)

  for (labels in list(as.character(class), factor(class),
                      factor(class, ordered = TRUE))) {
    expect_no_error(tree <- .quietTree(features, labels))
    expect_identical(tree, auto)
    expect_no_error(
      tree <- .quietTree(features, labels, metaclusters = metaclusters)
    )
    expect_identical(tree, explicit)
  }

  clusterNames <- c("B cell", "Mono", "NK", "T")
  namedMetaclusters <- lapply(metaclusters, function(i) clusterNames[i])
  for (labels in list(clusterNames[class], factor(clusterNames[class]))) {
    # Names are not numbers, but that is not worth a warning
    expect_no_warning(
      expect_no_error(tree <- .quietTree(features, labels))
    )
    expect_identical(tree$classLabels, clusterNames[class])
    expect_identical(tree$metaclusterLabels, auto$metaclusterLabels)
    expect_no_error(
      tree <- .quietTree(features, labels, metaclusters = namedMetaclusters)
    )
    expect_identical(tree$classLabels, clusterNames[class])
    expect_identical(tree$metaclusterLabels, explicit$metaclusterLabels)
  }
})

test_that("findMarkersTree keeps numeric labels in numeric order", {
  fixture <- .fourClassFixture()
  class <- c(1, 2, 10, 11)[fixture$class]
  tree <- .quietTree(fixture$features, as.character(class),
                     autoMetaclusters = FALSE)
  expect_named(tree$rules, c("1", "2", "10", "11"))
  expect_identical(levels(tree$classLabels), c("1", "2", "10", "11"))

  # A factor with its levels in another order and an unused level
  labels <- factor(class, levels = c(1, 10, 11, 2, 99))
  metaclusters <- list(A = c(1, 2), B = c(10, 11))
  expect_no_error(
    tree <- .quietTree(fixture$features, labels, metaclusters = metaclusters)
  )
  expect_identical(
    tree,
    .quietTree(fixture$features, class, metaclusters = metaclusters)
  )
})

test_that("findMarkersTree keeps the order of a factor's names", {
  fixture <- .fourClassFixture()
  clusterNames <- c("T", "NK", "Mono", "B cell")
  labels <- factor(clusterNames[fixture$class], levels = clusterNames)
  tree <- .quietTree(fixture$features, labels, autoMetaclusters = FALSE)
  expect_named(tree$rules, clusterNames)
  expect_identical(tree$classLabels, labels)
})

test_that("findMarkersTree ignores unused factor levels", {
  fixture <- .fourClassFixture()
  expect_no_error(
    tree <- .quietTree(fixture$features, factor(fixture$class, levels = 1:6),
                       autoMetaclusters = FALSE)
  )
  expect_identical(
    tree,
    .quietTree(fixture$features, fixture$class, autoMetaclusters = FALSE)
  )
  # NA as a factor level is still an NA label
  labels <- fixture$class
  labels[1] <- NA
  expect_error(.quietTree(fixture$features, addNA(labels)), "NA class values")
})

test_that("a metacluster can have the same name as a cluster", {
  # Each metacluster was matched against labels already replaced by others
  fixture <- .fourClassFixture()
  tree <- .quietTree(fixture$features, fixture$class,
                     metaclusters = list("2" = 1, "9" = 2, Z = 3:4))
  expect_identical(tree$metaclusterLabels, rep(c("2", "9", "Z"), c(20, 20, 40)))

  class <- c("T1", "T2", "T", "NK")[fixture$class]
  metaclusters <- list(T = c("T1", "T2"), Other = c("T", "NK"))
  tree <- .quietTree(fixture$features, class, metaclusters = metaclusters)
  expect_identical(tree$metaclusterLabels, rep(c("T", "Other"), each = 40))

  # Automatic metaclusters are named M1, M2 and so on
  local_mocked_bindings(umap = .fixedUmap(fixture$class), .package = "uwot")
  class <- paste0("M", 4:1)[fixture$class]
  expect_no_error(tree <- .quietTree(fixture$features, class))
  auto <- .quietTree(fixture$features, fixture$class)
  # Metacluster names can differ, but not the cells they group
  firstCell <- function(labels) match(labels, labels)
  expect_identical(firstCell(tree$metaclusterLabels),
                   firstCell(auto$metaclusterLabels))
  expect_identical(firstCell(tree$metaclusterLabels),
                   firstCell(fixture$class))
})

test_that("metaclusters can list large cluster numbers", {
  # as.character(100000) is "1e+05", which isn't the name of the cluster
  fixture <- .fourClassFixture()
  class <- c(99999L, 100000L, 200000L, 300000L)[fixture$class]
  metaclusters <- list(A = c(99999, 100000), B = c(200000, 300000))
  tree <- NULL
  expect_no_error(
    tree <- .quietTree(fixture$features, class, metaclusters = metaclusters)
  )
  expect_identical(tree$metaclusterLabels, rep(c("A", "B"), each = 40))
})

test_that("a cluster can't be in two metaclusters", {
  # Issue 562: it stayed in the first one without a message. If that left a
  # metacluster with one cluster or none, the call could stop with an unclear
  # error.
  fixture <- .fourClassFixture()
  overlaps <- list("2" = list(A = 1:2, B = 2:4),
                   "2" = list(A = 1:2, B = 2:3, C = 4),
                   "1, 2" = list(A = 1:2, B = 1:2, C = 3:4),
                   "3" = list(A = c("1", "3"), B = 2:4))
  for (i in seq_along(overlaps)) {
    expect_error(
      .quietTree(fixture$features, fixture$class,
                 metaclusters = overlaps[[i]]),
      paste0("only one of the 'metaclusters'. Listed more than once: ",
             names(overlaps)[i], "."),
      fixed = TRUE
    )
  }
})

test_that("findMarkersTree accepts celda_CG models with factor labels", {
  # Issue 507: fitted models have factor labels, which stopped with an error
  # with metaclusters. The bundled model has integer labels.
  data(celdaCGSim, celdaCGMod, package = "celda", envir = environment())
  counts <- celdaCGSim$counts
  factorModel <- celdaCGMod
  factorModel@clusters <- lapply(celdaCGMod@clusters, factor)

  clusters <- seq_len(params(celdaCGMod)$K)
  metaclusters <- list(A = clusters[1:2], B = clusters[-(1:2)])
  metaclusterArguments <- list(
    automatic = list(),
    explicit = list(metaclusters = metaclusters),
    none = list(autoMetaclusters = FALSE)
  )
  for (arguments in metaclusterArguments) {
    arguments$counts <- counts
    expected <- do.call(.quietTree, c(arguments, celda = celdaCGMod))
    expect_no_error(
      tree <- do.call(.quietTree, c(arguments, celda = factorModel))
    )
    expect_identical(tree, expected)
  }

  # Trees with metaclusters give rules for the genes of each module
  tree <- .quietTree(counts = counts, celda = celdaCGMod,
                     metaclusters = metaclusters)
  modules <- paste0("L", celdaClusters(celdaCGMod)$y)
  for (rules in tree$rules) {
    expect_true(all(c("gene", "geneAUC") %in% names(rules)))
    expect_identical(modules[match(rules$gene, rownames(counts))],
                     rules$feature)
  }
})

test_that("findMarkersTree rejects input that is not a celda_CG model", {
  data(celdaCSim, celdaCMod, celdaGSim, celdaGMod, sceCeldaCG,
       package = "celda", envir = environment())
  message <- "'celda' must be a celda_CG model"
  expect_error(findMarkersTree(counts = celdaCSim$counts, celda = celdaCMod),
               message)
  expect_error(findMarkersTree(counts = celdaGSim$counts, celda = celdaGMod),
               message)
  # The message comes before the one about missing counts
  expect_error(findMarkersTree(celda = sceCeldaCG), message)
})

test_that("findMarkersTree needs counts with a celda_CG model", {
  data(celdaCGMod, package = "celda", envir = environment())
  expect_error(findMarkersTree(celda = celdaCGMod),
               "Please provide counts matrix")
})

# PCA loadings of 9 genes: g1-g4 load on PC_1, g5 on PC_2 and g6-g9 on PC_3
.seuratLoadings <- function() {
  loadings <- matrix(0, nrow = 9, ncol = 3)
  loadings[cbind(1:9, rep(1:3, c(4, 1, 4)))] <- 1
  dimnames(loadings) <- list(paste0("g", 1:9), paste0("PC_", 1:3))
  loadings
}

# A Seurat object with 20 genes and three clusters ("0" to "2") of 20 cells.
# g1-g3 mark cluster 0 and g4-g6 mark cluster 1. The PCA has only the genes
# in `loadings`. With `emptyCell = TRUE`, the first cell has no counts in
# g1-g9. With `normalize = FALSE`, a v5 object has no data layer.
.seuratFixture <- function(version, loadings = .seuratLoadings(),
                           emptyCell = FALSE, normalize = TRUE,
                           assay = "RNA") {
  skip_if_not_installed("Seurat", "5.0.0")
  withr::local_options(Seurat.object.assay.version = version)
  withr::with_seed(470, {
    class <- rep(0:2, each = 20)
    marked <- rep(0:2, c(3, 3, 14))
    counts <- vapply(class, function(cluster) {
      rpois(20, 1 + 20 * (marked == cluster))
    }, FUN.VALUE = double(20))
    embeddings <- matrix(rnorm(60 * 3, mean = 10 * outer(class, 0:2, "==")),
                         nrow = 60)
  })
  if (emptyCell) {
    counts[1:9, 1] <- 0
  }
  dimnames(counts) <- list(paste0("g", 1:20), paste0("c", 1:60))
  dimnames(embeddings) <- list(colnames(counts), colnames(loadings))
  seurat <- Seurat::CreateSeuratObject(methods::as(counts, "dgCMatrix"),
                                       assay = assay)
  if (normalize) {
    seurat <- Seurat::NormalizeData(seurat, verbose = FALSE)
  }
  seurat[["pca"]] <- Seurat::CreateDimReducObject(
    embeddings = embeddings,
    loadings = loadings,
    key = "PC_",
    assay = assay
  )
  Seurat::Idents(seurat) <- factor(class)
  seurat
}

test_that("findMarkersTree sums only the genes of each Seurat PC", {
  # Issue 506: the genes of the PCA were matched to those of the assay by
  # position
  seurat <- .seuratFixture("v3")
  counts <- as.matrix(Seurat::GetAssayData(seurat, assay = "RNA",
                                           layer = "data"))
  features <- rbind(PC_1 = colSums(counts[1:4, ]), PC_2 = counts[5, ],
                    PC_3 = colSums(counts[6:9, ]))
  features <- sweep(features, 2, colSums(features), "/")
  expected <- .quietTree(features, rep(0:2, each = 20),
                         autoMetaclusters = FALSE, counts = counts,
                         featureLabels = rep(c("PC_1", "PC_2", "PC_3", NA),
                                             c(4, 1, 4, 11)))
  tree <- .quietTree(seurat = seurat, autoMetaclusters = FALSE)
  expect_equal(tree$rules, expected$rules)
  expect_equal(tree$prediction, expected$prediction)

  # Neither the order of the genes nor ties change which PC a gene is in: a
  # tie goes to the first PC
  shuffled <- .seuratLoadings()[c(7, 2, 9, 5, 1, 3, 8, 6, 4), ]
  tied <- .seuratLoadings()
  tied["g1", "PC_2"] <- 1
  for (loadings in list(shuffled, tied)) {
    seurat <- .seuratFixture("v3", loadings)
    expect_equal(.quietTree(seurat = seurat, autoMetaclusters = FALSE), tree)
  }
})

test_that("gene-level rules for Seurat PCs list only the genes of the PC", {
  loadings <- .seuratLoadings()[c(7, 2, 9, 5, 1, 3, 8, 6, 4), ]
  seurat <- .seuratFixture("v3", loadings)
  tree <- .quietTree(seurat = seurat,
                     metaclusters = list(A = c("0", "1"), B = "2"))
  rules <- do.call(rbind, tree$rules)
  genePcs <- stats::setNames(rep(paste0("PC_", 1:3), c(4, 1, 4)),
                             paste0("g", 1:9))
  expect_identical(unname(genePcs[rules$gene]), rules$feature)

  # featureLabels has one entry per gene, NA for genes without a loading
  expect_identical(tree$featureLabels, c(unname(genePcs), rep(NA, 11)))
  withr::local_pdf(NULL)
  counts <- Seurat::GetAssayData(seurat, assay = "RNA", layer = "data")
  expect_no_error(plotMarkerHeatmap(tree, counts, "top_level"))
})

test_that("a cell without counts in the PCA genes does not stop the tree", {
  seurat <- .seuratFixture("v3", emptyCell = TRUE)
  expect_no_error(
    tree <- .quietTree(seurat = seurat, autoMetaclusters = FALSE)
  )
  expect_length(tree$prediction, 60)
})

test_that("findMarkersTree stops if no gene of the PCA is in the assay", {
  loadings <- .seuratLoadings()
  rownames(loadings) <- paste0("other", 1:9)
  seurat <- .seuratFixture("v3", loadings)
  message <- "No gene in the PCA of 'seurat' is in its RNA assay"
  expect_error(findMarkersTree(seurat = seurat), message)

  # A PCA from another tool can have no loadings at all
  seurat[["pca"]] <- Seurat::CreateDimReducObject(
    embeddings = Seurat::Embeddings(seurat, reduction = "pca"),
    key = "PC_",
    assay = "RNA"
  )
  expect_no_warning(expect_error(findMarkersTree(seurat = seurat), message))
})

test_that("findMarkersTree accepts Seurat v5 objects", {
  # Issue 470: the slots of v3 objects were read directly
  seurat <- .seuratFixture("v5")
  expect_no_error(
    tree <- .quietTree(seurat = seurat, autoMetaclusters = FALSE)
  )
  expect_equal(
    tree,
    .quietTree(seurat = .seuratFixture("v3"), autoMetaclusters = FALSE)
  )
  # Seurat warns about its default UMAP method once per session
  expect_no_error(
    tree <- suppressWarnings(.quietTree(seurat = seurat))
  )
  expect_identical(tree$classLabels, as.character(rep(0:2, each = 20)))
})

test_that("findMarkersTree explains what a Seurat object is missing", {
  splitLayers <- .seuratFixture("v5")
  splitLayers[["RNA"]] <- split(splitLayers[["RNA"]],
                                f = rep(c("a", "b"), 30))
  expect_error(findMarkersTree(seurat = splitLayers), "Run JoinLayers()",
               fixed = TRUE)

  notNormalized <- .seuratFixture("v5", normalize = FALSE)
  expect_no_warning(
    expect_error(findMarkersTree(seurat = notNormalized),
                 "Run NormalizeData()", fixed = TRUE)
  )

  noPca <- .seuratFixture("v5")
  noPca[["pca"]] <- NULL
  expect_error(findMarkersTree(seurat = noPca), "Run RunPCA()", fixed = TRUE)

  noRna <- .seuratFixture("v5", assay = "Spatial")
  expect_error(findMarkersTree(seurat = noRna), "must have an \"RNA\" assay")
})

test_that("findMarkersTree does not use scaled data as normalized data", {
  # Without a data layer, Seurat returns scale.data when asked for "data"
  seurat <- .seuratFixture("v5")
  seurat <- Seurat::ScaleData(seurat, features = rownames(seurat),
                              verbose = FALSE)
  seurat[["RNA"]]$data <- NULL
  expect_error(.quietTree(seurat = seurat, autoMetaclusters = FALSE),
               "no normalized data")
})

test_that("findMarkersTree ignores other Seurat layers named like data", {
  seurat <- .seuratFixture("v5")
  expected <- .quietTree(seurat = seurat, autoMetaclusters = FALSE)
  seurat[["RNA"]]$data_raw <- seurat[["RNA"]]$counts
  tree <- NULL
  expect_no_error(
    tree <- .quietTree(seurat = seurat, autoMetaclusters = FALSE)
  )
  expect_identical(tree, expected)
})

test_that("plotMarkerHeatmap does not need featureLabels for genes", {
  # Issue 509: `==` was used instead of an assignment
  fixture <- .fourClassFixture()
  features <- fixture$features
  flat <- .quietTree(features, fixture$class, autoMetaclusters = FALSE)
  meta <- .quietTree(features, fixture$class,
                     metaclusters = list(A = 1:2, B = 3:4))
  withr::local_pdf(NULL)
  expect_no_error(plotMarkerHeatmap(flat, features, "level_1"))
  expect_no_error(plotMarkerHeatmap(meta, features, "top_level"))
  expect_no_error(plotMarkerHeatmap(meta, features, "A_level_1"))
  expect_no_error(
    plotMarkerHeatmap(meta, features, "top_level", featureLabels = NULL)
  )

  # Labels are still needed when the features are not rows of the counts
  renamed <- features
  rownames(renamed) <- paste0("gene", seq_len(nrow(renamed)))
  for (branchPoint in c("top_level", "A_level_1")) {
    expect_error(plotMarkerHeatmap(meta, renamed, branchPoint),
                 "Please provide feature labels")
  }
  expect_no_error(
    plotMarkerHeatmap(meta, renamed, "top_level",
                      featureLabels = rownames(features))
  )
})

test_that("findMarkersTree works with only one metacluster", {
  # Issue 548: a top-level tree needs at least two metaclusters
  # Overlapping classes, with all cells in one group of the UMAP
  withr::with_seed(548, {
    class <- rep(seq_len(3), each = 20)
    features <- t(vapply(seq_len(3), function(k) {
      ifelse(class == k, runif(60, 0.5, 1.5), runif(60, 0, 1))
    }, FUN.VALUE = double(60)))
  })
  dimnames(features) <- list(paste0("f", 1:3), paste0("Cell_", 1:60))
  flat <- .quietTree(features, class, autoMetaclusters = FALSE)

  local_mocked_bindings(umap = .fixedUmap(rep(1, 60)), .package = "uwot")
  messages <- character()
  collectMessages <- function(expr) {
    messages <<- capture_messages(tree <- expr)
    tree
  }
  expect_no_error(auto <- collectMessages(findMarkersTree(features, class)))
  expect_match(messages, "Identified 1 metaclusters", all = FALSE)
  expect_match(messages, "All clusters are in one metacluster", all = FALSE)
  expect_identical(auto, flat)

  expect_no_error(explicit <- collectMessages(
    findMarkersTree(features, class, metaclusters = list(A = 1:3),
                    counts = features, featureLabels = rownames(features))
  ))
  expect_match(messages, "All clusters are in one metacluster", all = FALSE)
  flatWithGenes <- .quietTree(features, class, autoMetaclusters = FALSE,
                              counts = features,
                              featureLabels = rownames(features))
  expect_identical(explicit, flatWithGenes)

  # One listed metacluster can be enough, as unlisted clusters keep their
  # own labels
  fixture <- .fourClassFixture()
  tree <- .quietTree(fixture$features, fixture$class,
                     metaclusters = list(A = 1:2))
  expect_identical(tree$metaclusterLabels, rep(c("A", "3", "4"),
                                               c(40, 20, 20)))
})

test_that("findMarkersTree needs at least two clusters", {
  features <- .fourClassFixture()$features
  class <- factor(rep("T", ncol(features)), levels = c("T", "B"))
  message <- "'class' must have at least two clusters"
  expect_error(.quietTree(features, class), message)
  expect_error(.quietTree(features, class, autoMetaclusters = FALSE), message)
  expect_error(.quietTree(features, class, metaclusters = list(A = "T")),
               message)
})

test_that("findMarkersTree treats NULL arguments as not given", {
  # Issue 560: an argument given as NULL counted as given
  fixture <- .fourClassFixture()
  features <- fixture$features
  flat <- .quietTree(features, fixture$class, autoMetaclusters = FALSE)
  tree <- NULL
  expect_no_error(
    tree <- .quietTree(features, fixture$class, metaclusters = NULL,
                       celda = NULL, seurat = NULL,
                       autoMetaclusters = FALSE)
  )
  expect_identical(tree, flat)

  # The gene-level step needs both the feature labels and the counts. With
  # counts = NULL it removed every rule.
  metaclusters <- list(A = 1:2, B = 3:4)
  meta <- .quietTree(features, fixture$class, metaclusters = metaclusters)
  labels <- rownames(features)
  for (input in list(list(featureLabels = labels, counts = NULL),
                     list(featureLabels = NULL, counts = features))) {
    arguments <- c(list(features, fixture$class, metaclusters = metaclusters),
                   input)
    tree <- NULL
    expect_no_error(tree <- do.call(.quietTree, arguments))
    expect_identical(tree, meta)
  }

  data(celdaCGMod, package = "celda", envir = environment())
  expect_error(.quietTree(celda = celdaCGMod, counts = NULL),
               "Please provide counts matrix")
})

test_that("findMarkersTree does not mix a celda model and a Seurat object", {
  # Issue 560: the features came from celda and the UMAP from Seurat
  data(celdaCGSim, celdaCGMod, package = "celda", envir = environment())
  expect_error(
    .quietTree(celda = celdaCGMod, counts = celdaCGSim$counts,
               seurat = .seuratFixture("v3"), autoMetaclusters = FALSE),
    "Give either 'celda' or 'seurat', not both"
  )
})

# Classes 1-6 have 20 cells each. s splits classes 1-3 from classes 4-6. x
# marks class 1 among the first three and class 4 among the others. y marks
# class 2 and z marks class 5, each among its three classes.
.sharedMarkerFixture <- function() {
  withr::with_seed(511, {
    class <- rep(seq_len(6), each = 20)
    n <- length(class)
    markedClasses <- list(s = 1:3, x = c(1, 4), y = c(2, 4:6), z = c(5, 1:3))
    features <- t(vapply(markedClasses, function(marked) {
      ifelse(class %in% marked, runif(n, 5, 6), runif(n, 0, 1))
    }, FUN.VALUE = double(n)))
  })
  colnames(features) <- paste0("Cell_", seq_len(n))
  list(features = features, class = class)
}

test_that("each branch point has the classes of one node", {
  # Issue 511: two nodes with the same marker, x, were one branch point
  fixture <- .sharedMarkerFixture()
  tree <- .quietTree(fixture$features, fixture$class,
                     autoMetaclusters = FALSE)
  isLevelTwo <- startsWith(names(tree$branchPoints), "level_2")
  levelTwo <- tree$branchPoints[isLevelTwo]
  classes <- lapply(levelTwo, function(br) unique(br$class))
  expect_identical(classes, list("level_2_one-off_B" = c("1", "2", "3"),
                                 "level_2_one-off_A" = c("4", "5", "6")))
})

# Rules of a tree that splits 64 classes in half at each of six levels, with
# another feature in every node. The last level, with 32 nodes, uses
# `lastStat`.
.binaryTreeRules <- function(lastStat) {
  rules <- lapply(seq_len(64), function(i) {
    isUp <- as.integer(intToBits(i - 1))[6:1] == 1
    nodes <- vapply(seq_len(6), function(level) {
      paste(c("node", as.integer(isUp[seq_len(level - 1)])), collapse = "")
    }, FUN.VALUE = character(1))
    data.frame(class = as.character(i), feature = nodes,
               direction = ifelse(isUp, 1, -1), stat = 0.9,
               statUsed = rep(c("Split", lastStat), c(5, 1)),
               level = seq_len(6), stringsAsFactors = FALSE)
  })
  names(rules) <- seq_len(64)
  rules
}

test_that("branch points have unique names with more than 26 on a level", {
  # Issue 511: LETTERS ran out, and the names became NA
  for (stat in c("One-off", "Split")) {
    branchPoints <- celda:::.createBranchPoints(.binaryTreeRules(stat))
    levelSix <- names(branchPoints)[startsWith(names(branchPoints), "level_6")]
    suffixes <- c(paste0("A", LETTERS[6:1]), LETTERS[26:1])
    expect_identical(levelSix,
                     paste0("level_6_", tolower(stat), "_", suffixes))
  }
})

test_that("branch points keep dots in metacluster names", {
  # Issue 511: the last dot of each name became an underscore
  fixture <- .fourClassFixture()
  tree <- .quietTree(fixture$features, fixture$class,
                     metaclusters = list("CD4.T" = 1:2, B = 3:4))
  expect_named(tree$branchPoints,
               c("CD4.T_level_1", "B_level_1", "top_level"))
})

test_that("the top level is not repeated as a level_1 branch point", {
  # Issue 468: without a metacluster of several clusters, level_1 had the
  # same rules as top_level
  fixture <- .overlapFixture()
  tree <- .quietTree(fixture$features, fixture$class,
                     metaclusters = list(M1 = 1, M2 = 2, M3 = 3))
  expect_named(tree$branchPoints, "top_level")
  # Trees without metaclusters have no top_level
  flat <- .quietTree(fixture$features, fixture$class,
                     autoMetaclusters = FALSE)
  expect_true("level_1" %in% names(flat$branchPoints))
})

test_that("gene-level rules keep their class and give the same predictions", {
  # Issue 466: top-level rows of clusters 3 and 4 had their metacluster as
  # the class
  fixture <- .markerTreeFixture(nClass = 4)
  tree <- .geneLevelTree(fixture, list(M1 = 1, M2 = 2, M34 = c(3, 4)))
  classes <- lapply(tree$rules, function(rules) unique(rules$class))
  expect_identical(classes, list("M1(1)" = "1", "M2(2)" = "2",
                                 "M34(3)" = "3", "M34(4)" = "4"))
  # The top-level down rules of M1 and M2 are left out. They aren't needed,
  # as a cluster with a positive marker is predicted by that marker alone.
  votes <- getDecisions(tree$rules, fixture$features)
  votes[is.na(votes)] <- "MISSING"
  expect_identical(unname(votes), unname(tree$prediction))
})

test_that("trees without metaclusters have gene-level rules", {
  # Issue 559: feature labels and counts were ignored without metaclusters
  fixture <- .fourClassFixture()
  features <- fixture$features
  counts <- rbind(features, features + 1)
  rownames(counts) <- paste0(rownames(features), rep(c("A", "B"), each = 6))
  labels <- rep(rownames(features), 2)
  flat <- .quietTree(features, fixture$class, autoMetaclusters = FALSE)
  tree <- .quietTree(features, fixture$class, autoMetaclusters = FALSE,
                     featureLabels = labels, counts = counts)
  expect_identical(tree$featureLabels, labels)
  expect_identical(tree$prediction, flat$prediction)

  # Every rule has a row for both of its genes, and is otherwise the same
  for (element in c("rules", "branchPoints")) {
    expect_named(tree[[element]], names(flat[[element]]))
    for (name in names(flat[[element]])) {
      genes <- tree[[element]][[name]]
      expected <- flat[[element]][[name]]
      expect_identical(genes$gene, paste0(genes$feature, c("A", "B")))
      expect_true(all(genes$geneAUC >= 0.5))
      withoutGenes <- unique(genes[names(expected)])
      key <- function(rows) sort(do.call(paste, rows))
      expect_identical(key(withoutGenes), key(expected))
    }
  }
})

test_that("gene-level rules keep nodes that no feature can split", {
  # t marks class 3, and nothing separates classes 1 and 2, so that node has
  # no up-regulated class and its genes have no AUC
  class <- rep(seq_len(3), each = 20)
  features <- rbind(t = ifelse(class == 3, 5, 0) + rep(seq_len(20), 3) / 100,
                    k = 0, j = 0)
  colnames(features) <- paste0("Cell_", seq_along(class))
  counts <- rbind(features, features)
  rownames(counts) <- paste0(rownames(features), rep(1:2, each = 3))
  tree <- NULL
  expect_no_error(
    tree <- .quietTree(features, class, autoMetaclusters = FALSE,
                       featureLabels = rep(rownames(features), 2),
                       counts = counts)
  )
  levelTwo <- tree$rules[["1"]][tree$rules[["1"]]$level == 2, ]
  expect_identical(levelTwo$gene, c("k1", "k2"))
  expect_identical(levelTwo$geneAUC, c(NA_real_, NA_real_))
})

test_that("gene-level rules work with a single gene", {
  class <- rep(1:2, each = 20)
  counts <- matrix(5 * (class == 2) + rep(seq_len(20), 2) / 100, nrow = 1,
                   dimnames = list("a", paste0("Cell_", seq_along(class))))
  for (arguments in list(list(autoMetaclusters = FALSE),
                         list(metaclusters = list(A = 1, B = 2)))) {
    arguments <- c(list(counts, class, featureLabels = "a", counts = counts),
                   arguments)
    tree <- NULL
    expect_no_error(tree <- do.call(.quietTree, arguments))
    expect_identical(unique(tree$rules[[1]]$gene), "a")
  }
})

test_that("gene-level rules need counts that fit the features and labels", {
  # These were ignored, gave no rows or dropped genes without a message
  fixture <- .fourClassFixture()
  features <- fixture$features
  labels <- rownames(features)
  fewerCells <- features[, -1]
  message <- c(rows = "'featureLabels' must have one label for each row",
               cells = "'counts' must have the same number of columns",
               names = "'counts' must have row names")
  for (arguments in list(list(autoMetaclusters = FALSE),
                         list(metaclusters = list(A = 1:2, B = 3:4)))) {
    geneTree <- function(labels, counts) {
      do.call(.quietTree, c(list(features, fixture$class, counts = counts,
                                 featureLabels = labels), arguments))
    }
    expect_error(geneTree(labels[-1], features), message["rows"])
    expect_error(geneTree(c(labels, "a"), features), message["rows"])
    expect_error(geneTree(labels, fewerCells), message["cells"])
    expect_error(geneTree(labels, cbind(features, features)),
                 message["cells"])
    expect_error(geneTree(labels, unname(features)), message["names"])

    # A data frame gives the same tree as a matrix
    tree <- NULL
    expect_no_error(tree <- geneTree(labels, as.data.frame(features)))
    expect_identical(tree, geneTree(labels, features))
  }

  # celda_CG models don't need row names, but the gene-level rules do
  data(celdaCGSim, celdaCGMod, package = "celda", envir = environment())
  counts <- celdaCGSim$counts
  rownames(counts) <- NULL
  expect_error(.quietTree(celda = celdaCGMod, counts = counts,
                          autoMetaclusters = FALSE), message["names"])
})

# The rows that plotMarkerHeatmap() shows, with their feature labels
.plottedRows <- function(...) {
  showRows <- function(counts, y, featureIx, ...) {
    testthat::expect_length(y, nrow(counts))
    data.frame(gene = rownames(counts), feature = y)[featureIx, ]
  }
  testthat::local_mocked_bindings(plotHeatmap = showRows)
  plotMarkerHeatmap(...)
}

test_that("plotMarkerHeatmap shows the genes with the highest AUC", {
  # Modules u and v both mark class 1. Gene i is high in all but i of its 30
  # cells, so the best ten genes are the first five of each module.
  class <- rep(seq_len(3), each = 30)
  high <- rbind(
    outer(seq_len(24), seq_along(class), function(i, cell) cell <= 30 - i),
    w1 = class == 2, w2 = class == 2
  )
  counts <- 5 * high + rep(seq_len(30), each = nrow(high)) / 100
  labels <- c(rep(c("u", "v"), 12), "w", "w")
  dimnames(counts) <- list(c(paste0("g", seq_len(24)), "w1", "w2"),
                           paste0("Cell_", seq_along(class)))
  features <- rowsum(counts, labels) / as.vector(table(labels))
  tree <- .quietTree(features, class, autoMetaclusters = FALSE,
                     featureLabels = labels, counts = counts)
  branch <- tree$branchPoints$level_1
  expect_setequal(branch$feature[branch$class == 1 & branch$direction == 1],
                  c("u", "v"))
  rows <- .plottedRows(tree, counts, "level_1")
  expect_setequal(rows$gene, c(paste0("g", seq_len(10)), "w1", "w2"))
})

test_that("plotMarkerHeatmap accepts other matrices than the tree's counts", {
  # Gene-level trees have one-off, balanced and top-level branch points here
  four <- .fourClassFixture()
  three <- .balancedSplitFixture()
  settings <- list(
    list(four, list(autoMetaclusters = FALSE)),
    list(three, list(autoMetaclusters = FALSE)),
    list(four, list(metaclusters = list(A = 1:2, B = 3:4)))
  )
  byGene <- function(rows) {
    rows <- rows[order(rows$gene), ]
    rownames(rows) <- NULL
    rows
  }
  types <- NULL
  for (setting in settings) {
    features <- setting[[1]]$features
    counts <- rbind(features, features + 1)
    labels <- rep(rownames(features), 2)
    rownames(counts) <- paste0(labels, rep(c("A", "B"), each = nrow(features)))
    input <- c(list(features, setting[[1]]$class), setting[[2]])
    plain <- do.call(.quietTree, input)
    tree <- do.call(.quietTree, c(input, list(featureLabels = labels,
                                              counts = counts)))
    reordered <- rev(seq_along(labels))
    renamed <- counts
    rownames(renamed) <- paste0("gene", seq_along(labels))

    for (branchPoint in names(tree$branchPoints)) {
      types <- c(types, tree$branchPoints[[branchPoint]]$statUsed[1])
      rows <- .plottedRows(tree, counts, branchPoint)
      expect_identical(rows$feature, sub("[AB]$", "", rows$gene))
      expect_identical(.plottedRows(tree, counts, branchPoint, labels), rows)

      # Rows in another order, or only some of them, keep their own label
      for (given in list(NULL, labels[reordered], labels)) {
        other <- .plottedRows(tree, counts[reordered, ], branchPoint, given)
        expect_identical(byGene(other), byGene(rows))
      }
      onlyA <- seq_len(nrow(features))
      for (given in list(NULL, labels[onlyA])) {
        other <- .plottedRows(tree, counts[onlyA, ], branchPoint, given)
        expect_identical(byGene(other), byGene(rows[grep("A$", rows$gene), ]))
      }

      # A matrix without the tree's genes is plotted by its feature labels
      expect_identical(.plottedRows(tree, features, branchPoint),
                       .plottedRows(plain, features, branchPoint))
      expect_identical(.plottedRows(tree, renamed, branchPoint, labels),
                       .plottedRows(plain, renamed, branchPoint, labels))
      expect_error(plotMarkerHeatmap(tree, renamed, branchPoint),
                   "Please provide feature labels")
    }
  }
  expect_setequal(types, c("One-off", "Split"))
})

test_that("plotMarkerHeatmap keeps modules when only some genes are found", {
  # Module "a" has the name of its first gene, so it is a row of both matrices
  fixture <- .fourClassFixture()
  features <- fixture$features
  counts <- rbind(features, features + 1)
  labels <- rep(rownames(features), 2)
  rownames(counts) <- c("a", paste0("gene", 2:12))
  plain <- .quietTree(features, fixture$class, autoMetaclusters = FALSE)
  tree <- .quietTree(features, fixture$class, autoMetaclusters = FALSE,
                     featureLabels = labels, counts = counts)
  rows <- NULL
  expect_no_error(rows <- .plottedRows(tree, features, "level_1"))
  expect_identical(rows, .plottedRows(plain, features, "level_1"))
  expect_identical(
    .plottedRows(tree, features, "level_1", rownames(features)), rows
  )

  # Every gene but the first has another name
  rownames(counts)[-1] <- paste0("renamed", 2:12)
  expect_identical(.plottedRows(tree, counts, "level_1", labels),
                   .plottedRows(plain, counts, "level_1", labels))
})

test_that("plotMarkerHeatmap works if the tree's labels are not characters", {
  fixture <- .fourClassFixture()
  features <- fixture$features
  counts <- rbind(features, features + 1)
  labels <- rep(rownames(features), 2)
  rownames(counts) <- paste0(labels, rep(c("A", "B"), each = nrow(features)))
  geneTree <- function(labels) {
    .quietTree(features, fixture$class, autoMetaclusters = FALSE,
               featureLabels = labels, counts = counts)
  }
  withr::local_pdf(NULL)
  tree <- geneTree(as.list(labels))
  expect_no_error(plotMarkerHeatmap(tree, counts, "level_1"))
  expect_no_error(plotMarkerHeatmap(tree, counts, "level_1", labels))

  # A factor keeps its order, without the unused levels
  levels <- rev(rownames(features))
  tree <- geneTree(factor(labels, levels = c("unused", levels)))
  rows <- .plottedRows(tree, counts, "level_1")
  expect_identical(levels(rows$feature), levels)
  expect_identical(as.character(rows$feature), sub("[AB]$", "", rows$gene))
})

test_that("gene-level rules keep the order of clusters in the heatmap", {
  # With the features in reverse, the first marker is not that of cluster 1
  fixture <- .fourClassFixture()
  features <- fixture$features[6:1, ]
  plain <- .quietTree(features, fixture$class, autoMetaclusters = FALSE)
  tree <- .quietTree(features, fixture$class, autoMetaclusters = FALSE,
                     featureLabels = rownames(features), counts = features)
  local_mocked_bindings(plotHeatmap = function(colGroupOrder, ...) {
    as.character(colGroupOrder$groupName)
  })
  clusters <- plotMarkerHeatmap(plain, features, "level_1")
  expect_identical(clusters, as.character(1:4))
  expect_identical(plotMarkerHeatmap(tree, features, "level_1"), clusters)
})

test_that("plotMarkerHeatmap labels genes with spaces in their names", {
  # Pasted together, gene "A B" of "C" looks like gene "A" of "B C"
  class <- rep(1:2, each = 20)
  noise <- rep(seq_len(20), 2) / 100
  features <- rbind(C = 5 * (class == 1) + noise,
                    "B C" = 5 * (class == 2) + noise)
  colnames(features) <- paste0("Cell_", seq_along(class))
  counts <- features[c(1, 2, 1, 2), ]
  rownames(counts) <- c("A B", "A", "x", "y")
  tree <- .quietTree(features, class, autoMetaclusters = FALSE,
                     featureLabels = rep(rownames(features), 2),
                     counts = counts)
  rows <- .plottedRows(tree, counts[c(1, 2, 4), ], "level_1",
                       c("C", "wrong", "B C"))
  expect_identical(rows$feature[rows$gene == "A"], "B C")
})

test_that("plotMarkerHeatmap of a split does not need its forced marker", {
  # f2 splits the two classes, and g is forced as a marker of class 1
  f2 <- .balancedSplitFixture()$features["f2", 1:40]
  features <- rbind(f2 = f2, g = replace(rev(f2), 1:3, 0))
  colnames(features) <- names(f2)
  counts <- rbind(features, features + 1)
  labels <- rep(rownames(features), 2)
  rownames(counts) <- c("f2A", "gA", "f2B", "gB")
  tree <- .quietTree(features, rep(1:2, each = 20), autoMetaclusters = FALSE,
                     featureLabels = labels, counts = counts)
  branch <- tree$branchPoints$level_1
  expect_identical(branch$statUsed[1], "Split")
  expect_identical(unique(branch$feature[branch$alternative]), "g")
  for (given in list(NULL, c("f2", "f2"))) {
    rows <- NULL
    expect_no_error(
      rows <- .plottedRows(tree, counts[c(1, 3), ], "level_1", given)
    )
    expect_identical(rows$gene, c("f2A", "f2B"))
  }
})

test_that("plotMarkerHeatmap works for a branch point with one gene", {
  # Issue 563: a single row can't be clustered. The first level is a one-off
  # split and the second a balanced one, each with one marker.
  fixture <- .balancedSplitFixture()
  tree <- .quietTree(fixture$features, fixture$class,
                     autoMetaclusters = FALSE)
  statUsed <- vapply(tree$branchPoints, function(br) br$statUsed[1],
                     FUN.VALUE = character(1))
  expect_setequal(statUsed, c("One-off", "Split"))

  # A counts matrix with one row
  class <- rep(1:2, each = 20)
  counts <- fixture$features["f1", seq_along(class), drop = FALSE]
  counts[] <- 5 * (class == 1) + seq_along(class) / 100
  oneRow <- .quietTree(counts, class, autoMetaclusters = FALSE)

  withr::local_pdf(NULL)
  for (branchPoint in names(tree$branchPoints)) {
    heatmap <- NULL
    expect_no_error(
      heatmap <- plotMarkerHeatmap(tree, fixture$features, branchPoint)
    )
    expect_s3_class(heatmap, "gtable")
  }
  heatmap <- NULL
  expect_no_error(heatmap <- plotMarkerHeatmap(oneRow, counts, "level_1"))
  expect_s3_class(heatmap, "gtable")
})

# Four classes of 20 cells. f1 splits classes 1 and 2 from 3 and 4, f2 marks
# class 1 in the first pair and f3 marks class 3 in the second. Both have any
# value in the other pair, so they can't be used first.
.twoPairsFixture <- function() {
  withr::with_seed(590, {
    class <- rep(seq_len(4), each = 20)
    f1 <- 10 * (class <= 2) + runif(80)
    f2 <- ifelse(class <= 2, 7 * (class == 1), runif(80, 0, 10)) + runif(80)
    f3 <- ifelse(class > 2, 7 * (class == 3), runif(80, 0, 10)) + runif(80)
  })
  features <- rbind(f1 = f1, f2 = f2, f3 = f3)
  colnames(features) <- paste0("Cell_", seq_along(class))
  list(features = features, class = class)
}

test_that("findMarkersTree does not need unique cell names", {
  # Issue 590: the cells of a branch were looked up by name. The first tree
  # starts with a one-off split and the second with a balanced one.
  oneoff <- .markerTreeFixture()
  # A branch with only one feature left isn't split
  oneoff$features <- rbind(oneoff$features, k = 0)
  balanced <- .twoPairsFixture()

  expectSameTree <- function(fixture, ...) {
    features <- fixture$features
    expected <- .quietTree(features, fixture$class, ...)
    expect_identical(expected$performance$accuracy, 1)
    unnamed <- unname(features)
    rownames(unnamed) <- rownames(features)
    repeated <- features
    colnames(repeated) <- rep(paste0("Cell_", seq_len(20)), 4)

    for (input in list(unnamed, repeated)) {
      tree <- NULL
      expect_no_error(tree <- .quietTree(input, fixture$class, ...))
      same <- c("rules", "dendro", "branchPoints", "performance")
      expect_identical(tree[same], expected[same])
      expect_identical(unname(tree$prediction), unname(expected$prediction))
      expect_identical(names(tree$prediction), colnames(input))
    }
  }

  expectSameTree(oneoff, autoMetaclusters = FALSE)
  expectSameTree(balanced, autoMetaclusters = FALSE)
  expectSameTree(oneoff, metaclusters = list(A = 1, B = 2:4))
})

# Clusters A and B each have a marker. f3 marks C and D, which have the same
# values.
.inseparableFixture <- function() {
  class <- rep(c("A", "B", "C", "D"), each = 15)
  features <- rbind(f1 = 10 * (class == "A"), f2 = 10 * (class == "B"),
                    f3 = 10 * (class %in% c("C", "D")))
  colnames(features) <- paste0("Cell_", seq_along(class))
  list(features = features, class = class)
}

.leafLabels <- function(tree) {
  dendextend::get_leaves_attr(tree$dendro, "label")
}

test_that("a metacluster that no feature can split is kept together", {
  # Issue 584: this stopped with "argument is of length zero"
  fixture <- .inseparableFixture()
  tree <- NULL
  expect_no_error(
    tree <- .quietTree(fixture$features, fixture$class,
                       metaclusters = list(M1 = "A", M2 = "B",
                                           M3 = c("C", "D")))
  )
  leaves <- c("M1(A)", "M2(B)", "M3(C)", "M3(D)")
  expect_identical(.leafLabels(tree), leaves)
  expect_setequal(names(tree$rules), leaves)
  expect_identical(unname(tree$prediction),
                   rep(c("M1(A)", "M2(B)", "MISSING"), c(15, 15, 30)))
  plot <- NULL
  expect_no_error(plot <- plotDendro(tree))
  expect_s3_class(plot, "ggplot")

  # f3 marks neither M3 nor M4 alone, so they are merged
  tree <- NULL
  expect_no_error(
    tree <- .quietTree(fixture$features, fixture$class,
                       metaclusters = list(M1 = "A", M2 = "B", M3 = "C",
                                           M4 = "D"))
  )
  expect_identical(.leafLabels(tree),
                   c("M1(A)", "M2(B)", "M3+M4(C)", "M3+M4(D)"))
})

test_that("plotDendro works when no feature separates some clusters", {
  # Issue 584: "replacement has length zero". t marks cluster 10, and nothing
  # separates clusters 1 and 2.
  class <- rep(c(1, 2, 10), each = 20)
  constant <- matrix(0, nrow = 3, ncol = 60,
                     dimnames = list(c("k", "j", "i"), paste0("c", 1:60)))
  someSeparate <- rbind(t = 5 * (class == 10), constant)
  leaves <- list(c("10", "1", "2"), c("1", "2", "10"))
  inputs <- list(someSeparate, constant)
  for (i in seq_along(inputs)) {
    tree <- .quietTree(inputs[[i]], class, autoMetaclusters = FALSE)
    plot <- NULL
    expect_no_error(plot <- plotDendro(tree))
    expect_s3_class(plot, "ggplot")
    expect_identical(.leafLabels(tree), leaves[[i]])
  }
})

test_that("findMarkersTree ends when no feature separates two clusters", {
  # Issue 586: with reuseFeatures, classes 1 and 2 were split forever. Without
  # it, they were split again with every feature that was left.
  class <- rep(seq_len(5), each = 20)
  noise <- rep(seq_len(20), 5) / 100
  features <- rbind(t = 5 * (class > 2) + noise, k = 5 * (class == 3) + noise,
                    j = 5 * (class == 4) + noise, n1 = noise, n2 = noise,
                    n3 = noise, n4 = noise)
  colnames(features) <- paste0("Cell_", seq_along(class))

  for (reuseFeatures in c(TRUE, FALSE)) {
    tree <- NULL
    expect_no_error(tree <- .withTimeLimit(
      .quietTree(features, class, autoMetaclusters = FALSE,
                 reuseFeatures = reuseFeatures),
      seconds = 20
    ))
    # Level 1 marks classes 3 and 4, level 2 splits off class 5, and level 3
    # separates nothing
    rules <- tree$rules[["1"]]
    expect_identical(unique(rules$level), 1:3)
    expect_identical(unique(rules$level[is.na(rules$cutoff)]), 3L)
  }

  # In a metacluster's subtree
  tree <- NULL
  expect_no_error(tree <- .withTimeLimit(
    .quietTree(features, class, reuseFeatures = TRUE,
               metaclusters = list(A = c(1, 2, 5), B = 3, C = 4)),
    seconds = 20
  ))
  expect_setequal(names(tree$rules),
                  c("A(1)", "A(2)", "A(5)", "B(3)", "C(4)"))
})

test_that("plotMarkerHeatmap shows markers constant in their own cluster", {
  # Issue 585: a is 5 in all of class 1 and 0 in the others
  fixture <- .fourClassFixture()
  class <- fixture$class
  features <- fixture$features[c("a", "b", "c", "d"), ]
  features["a", ] <- 5 * (class == 1)
  counts <- rbind(features, features)
  rownames(counts) <- paste0(rownames(features), rep(1:2, each = 4))
  labels <- rep(rownames(features), 2)

  for (metaclusters in list(NULL, list(A = 1, B = 2, C = 3, D = 4))) {
    branchPoint <- if (is.null(metaclusters)) "level_1" else "top_level"
    tree <- .quietTree(features, class, metaclusters = metaclusters,
                       autoMetaclusters = FALSE)
    rows <- .plottedRows(tree, features, branchPoint)
    expect_setequal(rows$gene, rownames(features))

    withGenes <- .quietTree(features, class, metaclusters = metaclusters,
                            autoMetaclusters = FALSE, counts = counts,
                            featureLabels = labels)
    rows <- .plottedRows(withGenes, counts, branchPoint)
    expect_setequal(rows$gene, rownames(counts))
  }

  # It's the only gene to plot
  one <- features["a", , drop = FALSE]
  tree <- .quietTree(one, class == 1, autoMetaclusters = FALSE)
  withr::local_pdf(NULL)
  heatmap <- NULL
  expect_no_error(heatmap <- plotMarkerHeatmap(tree, one, "level_1"))
  expect_s3_class(heatmap, "gtable")
})

test_that("plotMarkerHeatmap works for clusters that can't be separated", {
  # Issues 584 and 585: the gene of this balanced split is constant in all
  # cells of the branch point
  fixture <- .inseparableFixture()
  features <- fixture$features
  metaclusters <- list(M1 = "A", M2 = "B", M3 = c("C", "D"))
  trees <- list(
    .quietTree(features, fixture$class, metaclusters = metaclusters),
    .quietTree(features, fixture$class, metaclusters = metaclusters,
               counts = features, featureLabels = rownames(features))
  )
  withr::local_pdf(NULL)
  for (tree in trees) {
    expect_identical(tree$branchPoints$M3_level_1$statUsed[1], "Split")
    for (branchPoint in c("M3_level_1", "top_level")) {
      heatmap <- NULL
      expect_no_error(
        heatmap <- plotMarkerHeatmap(tree, features, branchPoint)
      )
      expect_s3_class(heatmap, "gtable")
    }
  }
})

test_that("a value equal to the cut-off is predicted as in the split", {
  # Issue 467: for pairwise AUC, the cut-off between classes 1 and 2 is 2,
  # halfway between 1 and 3. A cell of class 3 has that value: it was below
  # the cut-off in the tree and above it in the prediction.
  class <- rep(seq_len(3), each = 20)
  x <- c(rep(c(1, 3), c(2, 18)), rep(c(1, 0), c(3, 17)), 2, rep(0, 19))
  features <- rbind(x = x, y = 3 * (class == 2), z = 1 * (class == 3))
  colnames(features) <- paste0("Cell_", seq_along(class))
  tree <- .quietTree(features, class, oneoffMetric = "pairwise AUC",
                     autoMetaclusters = FALSE)
  rules <- tree$rules[["1"]]
  expect_identical(rules$cutoff[rules$feature == "x"], 2)
  expect_identical(tree$prediction[["Cell_41"]], "3")
})

test_that("getDecisions puts a value equal to the cut-off below it", {
  # Issue 467
  rule <- data.frame(feature = "x", direction = 1, cutoff = 2, stat = 1,
                     level = 1)
  rules <- list(up = rule, down = transform(rule, direction = -1))
  features <- rbind(x = c(1, 2, 3))
  expect_identical(getDecisions(rules, features), c("down", "down", "up"))
})

test_that("each noise cluster gets its own metacluster", {
  # Issue 558: dbscan labels noise 0, and these clusters were put together in
  # a metacluster named M0
  fixture <- .fourClassFixture()
  class <- fixture$class
  local_mocked_bindings(umap = .fixedUmap(class), .package = "uwot")
  metaclusterLabels <- function(clusters) {
    local_mocked_bindings(dbscan = function(...) list(cluster = clusters),
                          .package = "dbscan")
    tree <- .quietTree(fixture$features, class)
    tree$metaclusterLabels
  }
  expect_identical(metaclusterLabels(c(1L, 2L, 0L, 0L)[class]),
                   paste0("M", class))
  # One noise cluster
  expect_identical(metaclusterLabels(c(1L, 1L, 2L, 0L)[class]),
                   c("M1", "M1", "M2", "M3")[class])
  # No cluster has most of its cells in dbscan's cluster 2
  expect_identical(metaclusterLabels(c(1L, 3L, 0L, 0L)[class]),
                   c("M1", "M3", "M4", "M5")[class])
})

test_that("the tree has no metaclusters if every cluster is noise", {
  fixture <- .fourClassFixture()
  class <- fixture$class
  local_mocked_bindings(umap = .fixedUmap(class), .package = "uwot")
  local_mocked_bindings(dbscan = function(...) list(cluster = 0L * class),
                        .package = "dbscan")
  expect_identical(
    .quietTree(fixture$features, class),
    .quietTree(fixture$features, class, autoMetaclusters = FALSE)
  )
})

test_that("a metacluster can't have the name of an unlisted cluster", {
  # Issue 562: cluster 3 joined the metacluster without a message
  fixture <- .fourClassFixture()
  expect_error(
    .quietTree(fixture$features, fixture$class,
               metaclusters = list("3" = 1:2)),
    "name of a cluster that isn't listed: 3. Rename them"
  )
})

test_that("empty and repeated entries of metaclusters are ignored", {
  # Issue 562: these stopped with unclear errors
  fixture <- .fourClassFixture()
  features <- fixture$features
  class <- fixture$class
  local_mocked_bindings(umap = .fixedUmap(class), .package = "uwot")
  for (autoMetaclusters in c(TRUE, FALSE)) {
    expected <- .quietTree(features, class,
                           autoMetaclusters = autoMetaclusters)
    for (empty in list(list(), list(A = NULL), list(A = integer(0)))) {
      tree <- NULL
      expect_no_error(
        tree <- .quietTree(features, class, metaclusters = empty,
                           autoMetaclusters = autoMetaclusters)
      )
      expect_identical(tree, expected)
    }
  }

  expected <- .quietTree(features, class,
                         metaclusters = list(A = 1, B = 2:4))
  for (metaclusters in list(list(A = c(1, 1), B = 2:4),
                            list(A = 1, Z = integer(0), B = 2:4))) {
    tree <- NULL
    expect_no_error(
      tree <- .quietTree(features, class, metaclusters = metaclusters)
    )
    expect_identical(tree, expected)
  }

  # An empty entry can have the name of a cluster that isn't listed
  tree <- NULL
  expect_no_error(
    tree <- .quietTree(features, class,
                       metaclusters = list("3" = integer(0), A = 1:2))
  )
  expect_identical(tree, .quietTree(features, class,
                                    metaclusters = list(A = 1:2)))
})

test_that("findMarkersTree stops for input that the object replaces", {
  # Issue 583: these arguments were ignored without a message
  data(celdaCGSim, celdaCGMod, package = "celda", envir = environment())
  fixture <- .fourClassFixture()
  counts <- celdaCGSim$counts
  celdaTree <- function(...) {
    .quietTree(..., celda = celdaCGMod, counts = counts,
               autoMetaclusters = FALSE)
  }
  expect_error(
    celdaTree(fixture$features, fixture$class),
    "'features' and 'class' can't be combined with 'celda', which provides"
  )
  expect_error(celdaTree(features = fixture$features),
               "'features' can't be combined with 'celda'")
  expect_error(celdaTree(class = fixture$class),
               "'class' can't be combined with 'celda'")
  expect_error(celdaTree(featureLabels = rownames(counts)),
               "'featureLabels' can't be combined with 'celda'")
  # NULL counts as not given
  tree <- NULL
  expect_no_error(tree <- celdaTree(features = NULL, class = NULL,
                                    featureLabels = NULL))
  expect_identical(tree, celdaTree())
})

test_that("findMarkersTree stops for input that a Seurat object replaces", {
  seurat <- .seuratFixture("v3")
  seuratTree <- function(...) {
    .quietTree(..., seurat = seurat, autoMetaclusters = FALSE)
  }
  counts <- matrix(1, nrow = 20, ncol = 60)
  inputs <- list(features = counts, class = rep(1:3, each = 20),
                 featureLabels = rep("a", 20), counts = counts)
  for (input in names(inputs)) {
    expect_error(do.call(seuratTree, inputs[input]),
                 paste0("'", input, "' can't be combined with 'seurat'"))
  }
  expect_error(
    do.call(seuratTree, inputs),
    "'features', 'class', 'featureLabels' and 'counts' can't be combined"
  )
  tree <- NULL
  expect_no_error(tree <- seuratTree(features = NULL, class = NULL,
                                     featureLabels = NULL, counts = NULL))
  expect_identical(tree, seuratTree())
})
