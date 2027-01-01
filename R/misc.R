#' @title Celda models
#' @description List of available Celda models with correpsonding descriptions.
#' @export
#' @examples
#' celda()
#' @return None
celda <- function() {
    message(
        "celda_C: Clusters the columns of a count matrix containing",
        " single-cell data into K subpopulations."
    )
    message(
        "celda_G: Clusters the rows of a count matrix containing",
        " single-cell data into L modules."
    )
    message(
        "celda_CG: Clusters the rows and columns of a count matrix",
        " containing single-cell data into L modules and K subpopulations,",
        " respectively."
    )
    message(
        "celdaGridSearch: Run Celda with different combinations of",
        " parameters and multiple chains in parallel."
    )
}


#' @title Append two celdaList objects
#' @description Returns a single celdaList representing the combination of two
#'  provided celdaList objects. Both lists must contain the same type of celda
#'  model and have the same columns in \link{runParams}.
#' @return A celdaList object. This object contains all resList entries and
#'  runParam records from both lists. The models are numbered again from 1 in
#'  the \code{index} column of \link{runParams}. Perplexity is kept if both
#'  lists have it, were run on the same counts, and used the same number of
#'  resamplings. Otherwise it is removed, and can be calculated again with
#'  \link{resamplePerplexity}.
#' @param list1 A celdaList object
#' @param list2 A celdaList object to be joined with \code{list1}. A warning is
#'  given if the lists were run with different \code{paramsFixed} in
#'  \link{celdaGridSearch}, or with different priors or labels in
#'  \link{recursiveSplitCell} or \link{recursiveSplitModule}.
#' @examples
#' data(celdaCGGridSearchRes)
#' appendedList <- appendCeldaList(
#'   celdaCGGridSearchRes,
#'   celdaCGGridSearchRes
#' )
#' @importFrom methods new
#' @export
appendCeldaList <- function(list1, list2) {
  if (!is.element("celdaList", class(list1)) |
    !is.element("celdaList", class(list2))) {
    stop("Both parameters to appendCeldaList must be of class celdaList.")
  }
  models <- unique(vapply(c(resList(list1), resList(list2)), function(mod) {
    class(mod)[1]
  }, character(1)))
  if (length(models) > 1) {
    stop(
      "'list1' and 'list2' must contain the same type of model. Found: ",
      paste(models, collapse = ", "), "."
    )
  }
  runParams1 <- runParams(list1)
  runParams2 <- runParams(list2)
  columns1 <- setdiff(names(runParams1), "mean_perplexity")
  columns2 <- setdiff(names(runParams2), "mean_perplexity")
  if (!setequal(columns1, columns2)) {
    stop(
      "runParams(list1) and runParams(list2) must have the same columns. ",
      "Found in only one: ",
      paste(c(setdiff(columns1, columns2), setdiff(columns2, columns1)),
        collapse = ", "
      ), "."
    )
  }

  sameCounts <- countChecksum(list1) == countChecksum(list2)
  if (!sameCounts) {
    warning(
      "Provided lists have different countChecksums and may have",
      " been generated from different count matrices. Using checksum",
      " from first list..."
    )
  }
  if (sameCounts && .canAppendPerplexity(list1, list2)) {
    newPerplexity <- rbind(celdaPerplexity(list1), celdaPerplexity(list2))
  } else {
    if ("mean_perplexity" %in% c(names(runParams1), names(runParams2))) {
      message(
        "Perplexity was removed because the values in the two lists can't ",
        "be combined. Run resamplePerplexity() on the combined list."
      )
    }
    runParams1$mean_perplexity <- NULL
    runParams2$mean_perplexity <- NULL
    newPerplexity <- matrix(nrow = 0, ncol = 0)
  }

  # Each list numbers its models from 1, so number them again
  newRunParams <- rbind(runParams1, runParams2)
  newRunParams$index <- seq_len(nrow(newRunParams))
  rownames(newRunParams) <- NULL

  methods::new(
    "celdaList",
    runParams = newRunParams,
    resList = c(resList(list1), resList(list2)),
    countChecksum = countChecksum(list1),
    perplexity = newPerplexity,
    celdaGridSearchParameters = .mergeSettings(
      .searchSettings(list1), .searchSettings(list2), models
    )
  )
}


# Settings recorded by celdaGridSearch(). Lists saved before May 2020 don't
# have the slot.
.searchSettings <- function(celdaList) {
  if (!methods::.hasSlot(celdaList, "celdaGridSearchParameters")) {
    return(list())
  }
  celdaList@celdaGridSearchParameters
}


# TRUE if both lists have one row of perplexity per model, from the same
# number of resamplings
.canAppendPerplexity <- function(list1, list2) {
  hasPerplexity <- vapply(list(list1, list2), function(x) {
    "mean_perplexity" %in% names(runParams(x)) &&
      nrow(celdaPerplexity(x)) == length(resList(x))
  }, logical(1))
  all(hasPerplexity) &&
    ncol(celdaPerplexity(list1)) == ncol(celdaPerplexity(list2))
}


# Names of the entries that differ between two lists of settings
.differentSettings <- function(settings1, settings2) {
  settings <- union(names(settings1), names(settings2))
  Filter(function(i) {
    !identical(settings1[[i]], settings2[[i]])
  }, settings)
}


# Settings of recursiveSplitCell() or recursiveSplitModule() that differ and
# that the models depend on. Grid searches don't record any of these here.
.differentSplits <- function(settings1, settings2, model) {
  labels <- c("sampleLabel", "yInit", "zInit")
  used <- switch(model,
    celda_C = c("alpha", "beta", "sampleLabel"),
    celda_G = c("beta", "delta", "gamma"),
    celda_CG = c("alpha", "beta", "delta", "gamma", labels)
  )
  # 'yInit' belongs to one function and 'zInit' to the other
  used <- Reduce(intersect, list(used, names(settings1), names(settings2)))
  Filter(function(i) {
    values <- list(settings1[[i]], settings2[[i]])
    # NA marks a setting that differed in a list that was already combined
    combined <- vapply(values, identical, logical(1), NA)
    if (any(combined)) {
      return(!all(combined))
    }
    if (!i %in% labels) {
      return(values[[1]] != values[[2]])
    }
    # Compare labels as groups, whatever the names. No labels is one group.
    groups <- lapply(values, function(x) match(x, unique(x)))
    numbers <- vapply(groups, function(x) max(x, 1L), integer(1))
    if (i != "sampleLabel" && numbers[1] != numbers[2]) {
      # These models have another L or K, which runParams() shows
      return(FALSE)
    }
    max(numbers) > 1 && !identical(groups[[1]], groups[[2]])
  }, used)
}


# Warn about settings that runParams() doesn't show
.warnDifferent <- function(what, settings) {
  if (length(settings) > 0) {
    warning(
      "'list1' and 'list2' were run with different ", what, ": ",
      paste(settings, collapse = ", "), ". runParams() doesn't show ",
      "these, and selectBestModel() compares models without regard to them.",
      call. = FALSE
    )
  }
}


# Settings for a combined celdaList. A setting that differs between the lists
# becomes NA, since it no longer describes every model.
.mergeSettings <- function(settings1, settings2, model) {
  # Lists combined by older versions have no settings, so nothing is known
  # about some of the models. celdatosce() adds the three below.
  known <- vapply(list(settings1, settings2), function(x) {
    recorded <- names(Filter(Negate(is.null), x))
    length(setdiff(recorded, c("xClass", "useAssay", "model"))) > 0
  }, logical(1))
  if (!all(known)) {
    return(list(model = model))
  }

  fixed1 <- as.list(settings1$paramsFixed)
  fixed2 <- as.list(settings2$paramsFixed)
  differentFixed <- .differentSettings(fixed1, fixed2)
  .warnDifferent("'paramsFixed'", differentFixed)
  .warnDifferent("settings", .differentSplits(settings1, settings2, model))

  merged <- settings1
  merged[.differentSettings(settings1, settings2)] <- NA
  merged$model <- model
  # Only grid searches have 'paramsTest' and 'paramsFixed'
  if (!is.null(settings1$paramsTest) && !is.null(settings2$paramsTest)) {
    tested <- names(settings1$paramsTest)
    names(tested) <- tested
    merged$paramsTest <- lapply(tested, function(i) {
      union(settings1$paramsTest[[i]], settings2$paramsTest[[i]])
    })
  }
  if ("paramsFixed" %in% names(merged)) {
    fixed1[differentFixed] <- NA
    merged["paramsFixed"] <- list(if (length(fixed1) > 0) fixed1)
  }
  merged
}
