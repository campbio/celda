# Declare ggplot2 non-standard-evaluation variables used in plotDendro aes()
utils::globalVariables(c("xend", "y", "label"))

#' @title Generate marker decision tree from single-cell clustering output
#' @description Create a decision tree that identifies gene markers for given
#'  cell populations. The algorithm uses a decision tree procedure to generate
#'  a set of rules for each cell cluster defined by single-cell clustering.
#'  Splits are determined by one of two metrics at each split: a one-off metric
#'  to determine rules for identifying clusters by a single feature, and a
#'  balanced metric to determine rules for identifying sets of similar clusters.
#' @param features features-by-samples numeric matrix, e.g. counts matrix. Leave
#'  it out if \code{celda} or \code{seurat} is given.
#' @param class Vector of cell cluster labels: integer, character or factor.
#'  Labels that are all numbers are listed in numeric order. Otherwise, a
#'  factor keeps the order of its levels and other labels are sorted. Unused
#'  factor levels are ignored. Leave it out if \code{celda} or \code{seurat}
#'  is given.
#' @param oneoffMetric A character string. What one-off metric to run, either
#'  `modified F1` or `pairwise AUC`. Default is 'modified F1'.
#' @param metaclusters List where each element is a metacluster (e.g. known
#' cell type) and all the clusters within that metacluster (e.g. subtypes).
#' A cluster can be in only one metacluster. Clusters that aren't listed keep
#' their own name, which can't also be the name of a metacluster.
#' Default is NULL, where \code{autoMetaclusters} decides whether they are
#' identified.
#' @param featureLabels  Vector of feature assignments, e.g. which cluster
#'  does each gene belong to? Useful when using clusters of features
#'  (e.g. gene modules or Seurat PCs) and user wishes to expand tree results
#'  to individual features (e.g. score individual genes within marker gene modules).
#'  Must have one label for each row of \code{counts}. Leave it out if
#'  \code{celda} or \code{seurat} is given. Default is NULL.
#' @param counts Numeric counts matrix. Useful when using clusters
#'  of features (e.g. gene modules) and user wishes to expand tree results to
#'  individual features (e.g. score individual genes within marker gene
#'  modules). Must have the individual feature names as row names, and the same
#'  cells as \code{features}. Leave it out if \code{seurat} is given. Default is
#'  NULL.
#' @param celda A \emph{celda_CG} model. Its modules are used as features and
#'  its cell clusters as classes. Counts matrix has to be provided as well.
#'  For other clusterings, use \code{features} and \code{class}. It can't be
#'  combined with \code{seurat}. Default is NULL.
#' @param seurat A Seurat object, v3 or v5, with a normalized "RNA" assay and
#'  a "pca" reduction. The Seurat functions \emph{NormalizeData},
#'  \emph{RunPCA} and \emph{FindClusters} must have been run on the object. If
#'  the assay has split layers, join them first with \emph{JoinLayers}. Each
#'  gene belongs to the PC with its highest loading, and the features are the
#'  proportion of each PC's genes in each cell. It can't be combined with
#'  \code{celda}. Default is NULL.
#' @param threshold Numeric between 0 and 1. The threshold for the oneoff
#'  metric. Smaller values will result in more one-off splits. Default is 0.90.
#'  When metaclusters are used, the top-level tree gives a positive marker
#'  only to metaclusters with a one-off marker at this threshold. A
#'  metacluster without one is identified by the absence of the other
#'  metaclusters' markers. Two or more without one are merged into one
#'  metacluster (names joined with "+") whose clusters are separated in its
#'  own subtree. If no metacluster has a marker, or there is only one
#'  metacluster, the tree is built without metaclusters.
#' @param reuseFeatures Logical. Whether or not a feature can be used more than
#'  once on the same cluster. Default is FALSE.
#' @param altSplit Logical. Whether or not to force a marker for clusters that
#'  are solely defined by the absence of markers. A forced marker is shown in
#'  the rules (with \code{alternative = TRUE}) and in the dendrogram, but is
#'  not used for prediction: such clusters are still predicted by the absence
#'  of the other markers. A forced marker is added only if its statistic
#'  reaches \code{altSplitThreshold}. With metaclusters, this applies to each
#'  metacluster's subtree; the top-level tree never gets a forced marker.
#'  Default is TRUE.
#' @param consecutiveOneoff Logical. Whether or not to allow one-off splits at
#'  consecutive brances. Default is FALSE.
#' @param autoMetaclusters Logical. Whether to identify metaclusters prior to
#'  creating the tree based on the distance between clusters in a UMAP 
#'  dimensionality reduction projection. A metacluster is simply a large
#'  cluster that includes several clusters within it. Clusters whose cells are
#'  mostly outliers in the UMAP each get their own metacluster, unless this is
#'  so for every cluster. Default is TRUE.
#' @param seed Numeric. Seed used to enable reproducible UMAP results
#'  for identifying metaclusters. Default is 12345.
#' @param altSplitThreshold Numeric between 0 and 1. The smallest statistic
#'  a marker forced by \code{altSplit} must have to be added. The statistic
#'  is computed as for the "modified F1" one-off metric. Lower values keep
#'  weaker forced markers. Default is 0.6.
#' @return A named list with these elements:
#' \itemize{
#'   \item rules - A named list with one data frame for every label. Each
#'  data frame gives the set of rules for distinguishing each label, with
#'  these columns:
#'   \itemize{
#'    \item class - The label the rules are for.
#'    \item feature - Marker feature, e.g. marker gene name.
#'    \item direction - Relationship to feature value. -1 if cluster is
#'    down-regulated for this feature, 1 if cluster is up-regulated.
#'    \item cutoff - The feature value that splits the classes. A cell
#'  follows the rule if its value is above \code{cutoff} for direction 1, or
#'  not above it for direction -1.
#'    \item stat - The performance value returned by the splitting metric for
#'  this split.
#'    \item statUsed - Which performance metric was used. "Split" if information
#'  gain and "One-off" if one-off.
#'    \item level - The level of the tree at which is rule was defined. 1 is the
#'  level of the first split of the tree.
#'    \item alternative - TRUE if the rule comes from a marker forced by
#'  \code{altSplit}. These rules are not used for prediction.
#'    \item metacluster - Optional. If metaclusters were used, the metacluster
#'     this rule is applied to.
#'    \item gene, geneAUC - Optional. If there are feature labels and counts,
#'     each rule has one row for every gene with that feature label, with the
#'     gene's name and its AUC. The AUC is NA if no feature can separate the
#'     clusters. With metaclusters, the level 1 rules with direction -1 are
#'     then left out for a metacluster that has one with direction 1. This
#'     doesn't change predictions.
#'   }
#'  \item dendro - A dendrogram object of the decision tree output. Plot with 
#'  plotDendro(). Clusters that no feature separates are leaves of one node.
#'  Their cells are predicted as "MISSING".
#'  \item classLabels - A vector of the class labels used in the model, i.e.
#'   cell cluster labels.
#'  \item metaclusterLabels - Optional. If metaclusters were used, a vector of
#'   the metacluster labels used in the model
#'  \item branchPoints - A named list with a table of rules for each branch
#'   point of the tree. Plot with plotMarkerHeatmap(). Names give the level,
#'   e.g. "level_1", after the metacluster if it has its own subtree. If a
#'   level has several branch points, the type of split and a letter are added,
#'   e.g. "level_2_one-off_A". With metaclusters, "top_level" has the markers
#'   of the metaclusters.
#'  \item featureLabels - Optional. The feature labels used to get the
#'   gene-level rules.
#'  \item prediction - A character vector of label of predictions of the
#'  training data using the final model. "MISSING" if label prediction was
#'  ambiguous.
#'  \item performance - A named list denoting the training performance of the
#'  model:
#'  \itemize{
#'   \item accuracy - (number correct/number of samples) for the whole set of
#'  samples.
#'   \item balAcc - mean sensitivity across all clusters
#'   \item meanPrecision - mean precision across all clusters
#'   \item correct - the number of correct predictions of each cluster
#'   \item sizes - the number of actual counts of each cluster
#'   \item sensitivity - the sensitivity of the prediciton of each cluster
#'   \item precision - the precision of the prediciton of each cluster
#'  }
#' }
#' @examples
#' # Generate simulated single-cell dataset using celda 
#' sce <- celda::simulateCells("celda_CG", K = 4, L = 10, G = 100)
#' 
#' # Select top features
#' sce <- selectFeatures(sce)
#' 
#' # Celda clustering into 5 clusters & 10 modules
#' sce <- celda_CG(sce, K=5, L=10, verbose=FALSE)
#' 
#' # Get features matrix and cluster assignments
#' factorizedCounts <- factorizeMatrix(sce, type = "counts")
#' featureMatrix <- factorizedCounts$counts$cell
#' classes <- as.integer(celdaClusters(sce))
#' 
#' # Generate Decision Tree
#' DecTree <- findMarkersTree(featureMatrix, classes)
#' 
#' # Plot dendrogram
#' plotDendro(DecTree)
#' 
#' @importFrom stats dendrapply model.matrix setNames
#' @importFrom utils head
#' @import dbscan
#' @import uwot
#' @import pROC
#' @import withr
#' @export
findMarkersTree <- function(features,
                            class,
                            oneoffMetric = c("modified F1", "pairwise AUC"),
                            metaclusters = NULL,
                            featureLabels = NULL,
                            counts = NULL,
                            celda = NULL,
                            seurat = NULL,
                            threshold = 0.90,
                            reuseFeatures = FALSE,
                            altSplit = TRUE,
                            consecutiveOneoff = FALSE,
                            autoMetaclusters = TRUE,
                            seed = 12345,
                            altSplitThreshold = 0.6) {
  
  if (!is.null(celda) && !is.null(seurat)) {
    stop("Give either 'celda' or 'seurat', not both.")
  }

  # The celda or Seurat object gives these, so they can't be given too
  if (!is.null(celda) || !is.null(seurat)) {
    given <- c(
      features = !missing(features) && !is.null(features),
      class = !missing(class) && !is.null(class),
      featureLabels = !is.null(featureLabels),
      counts = !is.null(seurat) && !is.null(counts)
    )
    .checkNoneGiven(names(given)[given],
                    if (is.null(celda)) "seurat" else "celda")
  }

  # Ignore metaclusters without clusters. An empty list is the same as NULL.
  metaclusters <- metaclusters[lengths(metaclusters) > 0]
  if (length(metaclusters) == 0) {
    metaclusters <- NULL
  }

  # Get the input from the celda or Seurat object if one is given
  input <- NULL
  if (!is.null(celda)) {
    input <- .celdaTreeInput(celda, counts)
  } else if (!is.null(seurat)) {
    input <- .seuratTreeInput(seurat)
    counts <- input$counts
  }
  if (!is.null(input)) {
    features <- input$features
    class <- input$class
    featureLabels <- input$featureLabels
  }

  if (ncol(features) != length(class)) {
    stop("Number of columns of features must equal length of class")
  }

  class <- .orderedClass(class)
  
  if (any(is.na(class))) {
    stop("NA class values")
  }
  
  if (any(is.na(features))){
    stop("NA feature values")
  }

  if (nlevels(class) < 2) {
    stop("'class' must have at least two clusters.")
  }
  
  # Match the oneoffMetric argument
  oneoffMetric <- match.arg(oneoffMetric)

  validAltSplitThreshold <- is.numeric(altSplitThreshold) &&
    length(altSplitThreshold) == 1 && !is.na(altSplitThreshold) &&
    altSplitThreshold >= 0 && altSplitThreshold <= 1
  if (!validAltSplitThreshold) {
    stop("'altSplitThreshold' must be a single number between 0 and 1.")
  }
  
  # Transpose features
  features <- t(features)
  
  # If no detailed cell types are provided or to be identified
  if (is.null(metaclusters) && !autoMetaclusters) {
    .findMarkersTreeFlat(features, class, oneoffMetric, threshold,
                         reuseFeatures, altSplit, consecutiveOneoff,
                         altSplitThreshold, featureLabels, counts)
  } else {
    # If metaclusters are provided or to be identified
    
    #consecutive one-offs break the code(tricky to find 1st balanced split)
    if(consecutiveOneoff){
      stop("Cannot use metaclusters if consecutive one-offs are allowed.
                 Please set the consecutiveOneoff parameter to FALSE.")
    }
    
    # Check if need to identify metaclusters
    if (is.null(metaclusters)) {
      message("Identifying metaclusters...")
      
      #if seurat object then use seurat's UMAP parameters
      if (!is.null(seurat)) {
        nPcs <- ncol(Seurat::Loadings(seurat, reduction = "pca"))
        seurat <- Seurat::RunUMAP(seurat, dims = seq_len(nPcs),
                                  verbose = FALSE)
        umap <- Seurat::Embeddings(seurat, reduction = "umap")
      }
      else{
        if(is.null(seed)){
          umap <- uwot::umap(t(sqrt(t(features))),
                             n_neighbors=15, min_dist = 0.01,
                             spread = 1, n_sgd_threads = 1)
        }
        else{
          withr::with_seed(
            seed,
            umap <- uwot::umap(t(sqrt(t(features))),
                               n_neighbors = 15, min_dist = 0.01,
                               spread = 1, n_sgd_threads = 1))
        }
      }
      # dbscan to find metaclusters
      dbscan <- dbscan::dbscan(umap, eps = 1)
      
      # place each population in the correct metacluster
      mapping <-
        unlist(lapply(levels(class),
                      function(population) {
                        #get indexes of occurences of this population
                        indexes <- which(class == population)
                        
                        #get corresponding metaclusters
                        metaIndices <- dbscan$cluster[indexes]
                        
                        #return corresponding metacluster with majority vote
                        return(names(sort(table(metaIndices),decreasing=TRUE)[1]))
                      }))
      
      # dbscan labels noise 0, which isn't a group of cells
      mapping <- .separateNoise(mapping)

      # create list which will contain subtypes of each metacluster
      metaclusters <- vector(mode = "list")
      
      # fill in list of populations for each metacluster
      for(i in unique(mapping)){
        metaclusters[[i]] <- 
          levels(class)[which(mapping == i)]
      }
      names(metaclusters) <- paste0("M", unique(mapping))
      
      message("Identified ", length(metaclusters), " metaclusters")
    }
    
    # Compare clusters by name, whatever type the labels are
    metaclusters <- lapply(metaclusters, function(clusters) {
      unique(.clusterNames(clusters, class))
    })

    # Check that cell types match class labels
    if (mean(unlist(metaclusters) %in% unique(class)) != 1) {
      stop("Provided cell types do not match class labels. ",
           "Please check the 'metaclusters' argument.")
    }
    .checkMetaclusters(metaclusters, class)

    # Create vector with metacluster labels. Clusters are looked up in
    # `class`, as a metacluster can have the same name as a cluster.
    metaclusterLabels <- as.character(class)
    for (i in names(metaclusters)) {
      metaclusterLabels[class %in% metaclusters[[i]]] <- i
    }
    
    # Rename metaclusters with just one cluster
    isSingle <- lengths(metaclusters) == 1
    oneCluster <- names(metaclusters)[isSingle]
    if(length(oneCluster) > 0){
      oneClusterIndices <- which(metaclusterLabels %in% oneCluster)
      metaclusterLabels[oneClusterIndices] <-
        paste0(metaclusterLabels[oneClusterIndices],"(",
               class[oneClusterIndices],")")
      names(metaclusters)[isSingle] <-
        paste0(oneCluster, "(", unlist(metaclusters[isSingle]), ")")
    }
    
    # Build the top-level tree from the metaclusters' real markers
    top <- .buildTopLevelTree(features, metaclusterLabels, metaclusters,
                              class, oneoffMetric, threshold, reuseFeatures,
                              consecutiveOneoff)
    if (is.null(top)) {
      return(.findMarkersTreeFlat(features, class, oneoffMetric, threshold,
                                  reuseFeatures, altSplit,
                                  consecutiveOneoff, altSplitThreshold,
                                  featureLabels, counts))
    }
    metaclusterLabels <- top$metaclusterLabels
    metaclusters <- top$metaclusters

    #re-format output
    finalTree <- top$tree
    tree <- list(rules = .mapClass2features(finalTree, features,
                                            as.factor(metaclusterLabels),
                                            topLevelMeta = TRUE)$rules)
    
    #store final set of top-level markers
    topLevelMarkers <- unlist(lapply(tree$rules, function(cluster){
      markers <- cluster[cluster$direction==1, "feature"]
      return(paste(markers, collapse = ";"))
    }))

    # Name only the top-level splits: the rules of metaclusters without a
    # positive marker come last and have no split of their own
    nTopSplits <- sum(!names(finalTree[[1]][[1]]) %in%
                        c("statUsed", "fUsed", "dirs"))
    topLevelMarkers <- head(topLevelMarkers, nTopSplits)

    #create tree dendrogram
    tree$dendro <-
      .convertToDendrogram(finalTree, as.factor(metaclusterLabels),
                           splitNames = topLevelMarkers)
    
    #add metacluster label to rules table
    for(metacluster in names(tree$rules)){
      tree$rules[[metacluster]]$metacluster <- metacluster
    }
    
    # Store tree's dendrogram in a separate variable
    dendro <- tree$dendro
    
    # Find which metaclusters have more than one cluster
    largeMetaclusters <- names(metaclusters[lengths(metaclusters) > 1])
    
    # Update subtype labels for large metaclusters
    subtypeLabels <- metaclusterLabels
    subtypeLabels[subtypeLabels %in% largeMetaclusters] <- paste0(
      subtypeLabels[subtypeLabels %in% largeMetaclusters],
      "(",
      class[subtypeLabels %in% largeMetaclusters],
      ")"
    )
    
    # Update metaclusters list with the subtype labels of large metaclusters,
    # the only ones used from here on
    for (metacluster in largeMetaclusters) {
      subtypes <- metaclusters[metacluster]
      subtypes <- lapply(subtypes, function(subtype){
        paste0(metacluster,"(",subtype,")")
      })
      metaclusters[metacluster] <- subtypes
    }
    
    # Create separate trees for each cell type with more than one cluster
    newTrees <- lapply(largeMetaclusters, function(metacluster){
      
      # Print current status
      message("Building tree for metacluster ", metacluster)
      
      # Remove used features
      featUse <- colnames(features)
      if (!reuseFeatures) {
        tmpRules <- tree$rules[[metacluster]]
        featUse <-
          featUse[!featUse %in% 
                    tmpRules[tmpRules$direction == 1, "feature"]]
      }
      if (length(featUse) == 0) {
        stop("No features are left to split the clusters of metacluster ",
             .metaclusterDisplayNames(metacluster, metaclusterLabels, class),
             ", as all are its top-level markers. Set reuseFeatures = TRUE ",
             "to use them again.", call. = FALSE)
      }
      
      # Features of this metacluster's cells, kept a matrix when only one
      # feature is left
      featSub <- features[metaclusterLabels == metacluster, featUse,
                          drop = FALSE]

      # Create new tree
      newTree <-
        .generateTreeList(
          featSub,
          as.factor(subtypeLabels[metaclusterLabels == metacluster]),
          oneoffMetric,
          threshold,
          reuseFeatures,
          consecutiveOneoff
        )
      
      # Add alternative node for the solely down-regulated leaf
      if (altSplit) {
        newTree <- .addAlternativeSplit(
          newTree,
          featSub,
          as.factor(subtypeLabels[metaclusterLabels == metacluster]),
          altSplitThreshold
        )
      }
      
      newTree <- list(
        rules = .mapClass2features(newTree,
                                   features[metaclusterLabels
                                            == metacluster,],
                                   as.factor(subtypeLabels[
                                     metaclusterLabels== metacluster]
                                   ))$rules,
        dendro = .convertToDendrogram(newTree,
                                      as.factor(
                                        subtypeLabels[
                                          metaclusterLabels == 
                                            metacluster]))
      )
      
      # Adjust 'rules' table for new tree
      newTree$rules <- lapply(newTree$rules, function(rules){
        rules$level <- rules$level +
          max(tree$rules[[metacluster]]$level)
        rules$metacluster <- metacluster
        rules <- rbind(tree$rules[[metacluster]], rules)
      })
      
      return(newTree)
    })
    names(newTrees) <- largeMetaclusters
    
    # Fix max depth in original tree
    if(length(newTrees) > 0){
      maxDepth <- max(unlist(lapply(newTrees, function(newTree) {
        lapply(newTree$rules, function(ruleDF) {
          ruleDF$level
        })
      })))
      addDepth <- maxDepth - attributes(dendro)$height
      
      dendro <- dendrapply(dendro, function(node, addDepth) {
        if (attributes(node)$height > 1) {
          attributes(node)$height <- attributes(node)$height +
            addDepth + 1
        }
        return(node)
      }, addDepth)
    }
    
    # Find indices of cell type nodes in tree
    indices <- lapply(largeMetaclusters,
                      function(metacluster) {
                        # Initialize sub trees, indices string, and flag
                        dendSub <- dendro
                        index <- ""
                        flag <- TRUE
                        
                        while (flag) {
                          # Get the edge with the class of interest
                          whEdge <- which(unlist(
                            lapply(dendSub,
                                   function(edge)
                                     metacluster %in%
                                     attributes(edge)$classLabels)
                          ))
                          
                          # Add this as a string
                          index <- paste0(index, "[[", whEdge, "]]")
                          
                          # Move to this branch
                          dendSub <- eval(parse(text = paste0(
                            "dendro", index)))
                          
                          # Is this the only class in that branch
                          flag <- length(
                            attributes(dendSub)$classLabels) > 1
                        }
                        
                        return(index)
                      }
    )
    names(indices) <- largeMetaclusters
    
    # Add each cell type tree
    for (metacluster in largeMetaclusters) {
      
      # Get current tree
      metaclusterDendro <- newTrees[[metacluster]]$dendro
      
      # Adjust labels, member count, and midpoint of nodes
      dendro <- dendrapply(dendro, function(node){
        # Check if in right branch
        if (metacluster %in%
            as.character(attributes(node)$classLabels)) {
          # Replace cell type label with subtype labels
          labels <- attributes(node)$classLabels
          labels <- as.character(labels)
          labels <- labels[labels != metacluster]
          subtypes <- unique(subtypeLabels[metaclusterLabels == metacluster])
          labels <- c(labels, subtypes)
          attributes(node)$classLabels <- labels
          
          # Assign new member count for this branch
          attributes(node)$members <-
            length(attributes(node)$classLabels)
          
          # Assign new midpoint for this branch
          attributes(node)$midpoint <-
            (attributes(node)$members - 1) / 2
        }
        return(node)
      })
      
      # Replace label at new tree's branch point
      branchPointAttr <- attributes(eval(parse(
        text = paste0("dendro", indices[[metacluster]]))))
      branchPointLabel <- branchPointAttr$label
      branchPointStatUsed <- branchPointAttr$statUsed
      
      if (!is.null(branchPointLabel)) {
        attributes(metaclusterDendro)$label <- branchPointLabel
        attributes(metaclusterDendro)$statUsed <- branchPointStatUsed
      }
      
      # Fix height
      indLoc <- gregexpr("\\[\\[", indices[[metacluster]])[[1]]
      indLoc <- indLoc[length(indLoc)]
      parentIndexString <- substr(indices[[metacluster]],
                                  0,
                                  indLoc - 1)
      parentHeight <- attributes(eval(parse(
        text = paste0("dendro", parentIndexString))))$height
      metaclusterHeight <- attributes(metaclusterDendro)$height
      metaclusterDendro <- dendrapply(metaclusterDendro,
                                      function(node, parentHeight,
                                               metaclusterHeight) {
                                        if (attributes(node)$height > 1){
                                          attributes(node)$height <-
                                            parentHeight - 1 - 
                                            (metaclusterHeight -
                                               attributes(node)$height)
                                        }
                                        return(node)
                                      }, parentHeight, metaclusterHeight)
      
      # Add new tree to original tree
      eval(parse(text = paste0(
        "dendro", indices[[metacluster]], " <- metaclusterDendro")))
      
      # Append new tree's 'rules' tables to original tree
      tree$rules <- append(tree$rules, newTrees[[metacluster]]$rules,
                           after = which(names(tree$rules)==metacluster))
      
      # Remove old tree's rules
      tree$rules <- tree$rules[-which(names(tree$rules) == metacluster)]
    }
    
    # Set final tree dendro
    tree$dendro <- dendro
    
    # Get performance statistics
    message("Computing performance statistics...")
    perfList <- .getPerformance(tree$rules,
                                features,
                                as.factor(subtypeLabels))
    tree$prediction <- perfList$prediction
    tree$performance <- perfList$performance

    #add column to each rules table which specifies its class
    tree$rules <- mapply(cbind, "class" = as.character(names(tree$rules)),
                         tree$rules, SIMPLIFY = FALSE)
    
    # Create the branch points of the metaclusters' subtrees. Without a
    # subtree, the top level, added below, is the only branch point.
    branchPoints <- list()
    if (length(largeMetaclusters) > 0) {
      branchPoints <- .createBranchPoints(tree$rules, largeMetaclusters,
                                          metaclusters)
    }
    
    #collapse all rules tables into one large table
    collapsed <- do.call("rbind", tree$rules)
    
    #get top-level rules
    topLevelRules <- collapsed[collapsed$level == 1,]
    
    #add 'class' column
    topLevelRules$class <- topLevelRules$metacluster

    # Keep each top-level rule once: a metacluster with several clusters
    # has its top-level rules in each cluster's rules table
    topLevelRules <- topLevelRules[!duplicated(topLevelRules), ]

    #add to branch point list
    branchPoints[["top_level"]] <- topLevelRules
    
    # Expand the rules to the genes of each feature
    if (!is.null(featureLabels) && !is.null(counts)) {
      # Keep only up-regulated markers at the top level, except for a
      # metacluster without one, which is identified by the absence of the
      # other metaclusters' markers
      tree$rules <- lapply(tree$rules, function(rule) {
        topLevel <- rule$level == 1
        if (any(topLevel & rule$direction == 1)) {
          rule <- rule[!(topLevel & rule$direction == -1), , drop = FALSE]
        }
        rule
      })
      tree <- .addGeneRows(tree, branchPoints, subtypeLabels,
                           metaclusterLabels, featureLabels, counts)
      branchPoints <- tree$branchPoints
    }
    
    #simplify top-level branch point to save memory
    branchPoints$top_level <- branchPoints$top_level[
      branchPoints$top_level$direction==1,]
    branchPoints$top_level <- branchPoints$top_level[
      !duplicated(branchPoints$top_level),]
    
    #remove branch points row names
    branchPoints <- lapply(branchPoints, function(br){
      rownames(br) <- NULL
      return(br)
    })
    
    #adjust subtype labels
    # Look the labels up rather than parse them, as metacluster names can
    # contain parentheses
    branchPoints <- lapply(branchPoints, function(br) {
      br$class <- .subtypeClusters(br$class, subtypeLabels, class)
      br$metacluster <- .metaclusterDisplayNames(
        as.character(br$metacluster), metaclusterLabels, class
      )
      return(br)
    })
    #adjust subtype labels
    tree$rules <- lapply(tree$rules, function(r) {
      r$class <- .subtypeClusters(r$class, subtypeLabels, class)
      r$metacluster <- .metaclusterDisplayNames(
        as.character(r$metacluster), metaclusterLabels, class
      )
      return(r)
    })
    
    
    #add to tree
    tree$branchPoints <- branchPoints
    
    #return class labels
    tree$classLabels <- as.character(class)
    tree$metaclusterLabels <- .metaclusterDisplayNames(
      metaclusterLabels, metaclusterLabels, class
    )
    
    # Final return
    return(tree)
  }
}

# Stop if any arguments, named in `given`, are given together with `object`,
# "celda" or "seurat", which replaces them
.checkNoneGiven <- function(given, object) {
  n <- length(given)
  if (n == 0) {
    return(invisible())
  }
  arguments <- paste0("'", given, "'")
  if (n > 1) {
    arguments <- paste(paste(arguments[-n], collapse = ", "), "and",
                       arguments[n])
  }
  stop(arguments, " can't be combined with '", object, "', which provides ",
       if (n > 1) "them" else "it", ".", call. = FALSE)
}

# Get the features (the proportion of each module in each cell), the cell
# cluster labels and the module label of each gene from a celda_CG model
.celdaTreeInput <- function(celda, counts) {
  if (!methods::is(celda, "celda_CG")) {
    stop("'celda' must be a celda_CG model. For other clusterings, use ",
         "'features' and 'class', with the labels from celdaClusters().",
         call. = FALSE)
  }
  if (is.null(counts)) {
    stop("Please provide counts matrix in addition to celda object.",
         call. = FALSE)
  }
  clusters <- celdaClusters(celda)
  factorized <- factorizeMatrix(counts, celda, type = "proportion")
  list(
    features = factorized$proportions$cell,
    class = clusters$z,
    # factorizeMatrix() names modules by label number
    featureLabels = paste0("L", .labelsToIntegers(clusters$y))
  )
}

# Get the normalized counts of a Seurat object's RNA assay, v3 or v5
.seuratNormalizedCounts <- function(seurat) {
  if (!"RNA" %in% Seurat::Assays(seurat)) {
    stop("'seurat' must have an \"RNA\" assay.", call. = FALSE)
  }
  # GetAssayData() stops for several data layers. Without a data layer it
  # warns and returns an empty matrix. In v5 assays it searches for the layer
  # by pattern, and "data" alone would also find "scale.data". Split layers
  # are named "data.<name>".
  isV3 <- methods::is(seurat[["RNA"]], "Assay")
  counts <- tryCatch(
    suppressWarnings(
      Seurat::GetAssayData(seurat, assay = "RNA",
                           layer = if (isV3) "data" else "^data($|\\.)")
    ),
    error = function(e) {
      if (!grepl("multiple layers", conditionMessage(e))) {
        stop(e)
      }
      stop("The RNA assay of 'seurat' has several data layers. Run ",
           "JoinLayers() on the assay first.", call. = FALSE)
    }
  )
  if (length(counts) == 0) {
    stop("The RNA assay of 'seurat' has no normalized data. Run ",
         "NormalizeData() first.", call. = FALSE)
  }
  counts
}

# Get the features (the proportion of each PC's genes in each cell), the
# cluster labels, the PC label of each gene and the normalized counts from a
# Seurat object. Each gene in the PCA belongs to the PC with its highest
# loading, the first one if tied. Genes of the assay that aren't in the PCA
# have an NA label.
.seuratTreeInput <- function(seurat) {
  if (!"pca" %in% Seurat::Reductions(seurat)) {
    stop("'seurat' must have a \"pca\" reduction. Run RunPCA() first.",
         call. = FALSE)
  }
  counts <- .seuratNormalizedCounts(seurat)
  loadings <- Seurat::Loadings(seurat, reduction = "pca")

  genePcs <- colnames(loadings)[max.col(loadings, ties.method = "first")]
  featureLabels <- genePcs[match(rownames(counts), rownames(loadings))]
  labelled <- which(!is.na(featureLabels))
  if (length(labelled) == 0) {
    stop("No gene in the PCA of 'seurat' is in its RNA assay.", call. = FALSE)
  }

  # Sum the genes of each PC, with the PCs in the order of the loadings
  features <- rowsum(as.matrix(counts[labelled, , drop = FALSE]),
                     featureLabels[labelled])
  pcs <- intersect(colnames(loadings), rownames(features))
  features <- features[pcs, , drop = FALSE]

  # Convert to proportions. A cell without counts in these genes keeps zeros.
  totals <- colSums(features)
  totals[totals == 0] <- 1
  list(
    features = sweep(features, 2, totals, "/"),
    class = Seurat::Idents(seurat),
    featureLabels = featureLabels,
    counts = counts
  )
}

# Give each cluster in dbscan's noise group, "0", a metacluster of its own,
# numbered after the others. If every cluster is noise, they stay together, as
# no metacluster was found.
.separateNoise <- function(mapping) {
  isNoise <- mapping == "0"
  if (any(isNoise) && !all(isNoise)) {
    last <- max(as.integer(mapping))
    mapping[isNoise] <- as.character(last + seq_len(sum(isNoise)))
  }
  mapping
}

# Convert cluster labels to a factor without unused levels. Levels are in
# numeric order if all are numbers. Otherwise, a factor keeps its order and
# other labels are sorted. For integers, this equals as.factor(class).
.orderedClass <- function(class) {
  labels <- levels(droplevels(as.factor(class)))
  numbers <- suppressWarnings(as.numeric(labels))
  if (!anyNA(numbers)) {
    labels <- labels[order(numbers)]
  }
  factor(class, levels = labels, ordered = FALSE)
}

# Names of the clusters listed in a metacluster. Numbers are also compared by
# value, because as.character(100000) is "1e+05".
.clusterNames <- function(clusters, class) {
  clusterNames <- as.character(clusters)
  unmatched <- which(!clusterNames %in% levels(class))
  if (is.numeric(clusters) && length(unmatched) > 0) {
    values <- suppressWarnings(as.numeric(levels(class)))
    found <- levels(class)[match(clusters[unmatched], values,
                                 incomparables = NA)]
    clusterNames[unmatched] <- ifelse(is.na(found), clusterNames[unmatched],
                                      found)
  }
  clusterNames
}

# Check that no cluster is in two metaclusters, and that no metacluster has
# the name of a cluster that isn't listed, as that cluster would join it
.checkMetaclusters <- function(metaclusters, class) {
  clusters <- unlist(metaclusters, use.names = FALSE)
  repeated <- unique(clusters[duplicated(clusters)])
  if (length(repeated) > 0) {
    stop("Each cluster can be in only one of the 'metaclusters'. Listed more ",
         "than once: ", paste(repeated, collapse = ", "), ".", call. = FALSE)
  }
  shared <- intersect(names(metaclusters), setdiff(levels(class), clusters))
  if (length(shared) > 0) {
    stop("'metaclusters' has metaclusters with the name of a cluster that ",
         "isn't listed: ", paste(shared, collapse = ", "), ". Rename them, or ",
         "list the cluster.", call. = FALSE)
  }
}

# Create a table of rules for each branch point, i.e. each node, of the tree.
# A level with several nodes has its branch points named by type and letter.
.createBranchPoints <- function(rules, largeMetaclusters = character(0),
                                metaclusters = NULL) {
  # First step differs if metaclusters were used
  
  if (length(largeMetaclusters) > 0) {
    #iterate over metaclusters and add the rules for each level
    branchPoints <- lapply(largeMetaclusters, function(metacluster){
      #get names of subtypes
      subtypes <- metaclusters[[metacluster]]
      
      #collapse rules tables of subtypes
      subtypeRules <- do.call("rbind", rules[subtypes])
      
      #get rules at each level
      # Subtree levels start at 2; name them from 1
      subtreeLevels <- seq_len(max(subtypeRules$level) - 1) + 1
      levels <- lapply(subtreeLevels, function(level) {
        return(subtypeRules[subtypeRules$level == level,])
      })
      names(levels) <- paste0(metacluster, "_level_", subtreeLevels - 1)
      
      return(levels)
    })
    branchPoints <- unlist(branchPoints, recursive = FALSE)
  }
  else{
    #collapse all rules into one table
    collapsed <- do.call("rbind", rules)
    
    #subset rules at each level
    branchPoints <- lapply(seq_len(max(collapsed$level)), function(level) {
      return(collapsed[collapsed$level==level,])
    })
    names(branchPoints) <- paste0("level_", seq_len(max(collapsed$level)))
  }
  
  # Split each level into its branch points
  branchPoints <- lapply(names(branchPoints), function(levelName) {
    level <- branchPoints[[levelName]]
    nodes <- .ruleNodes(level, rules)
    if (length(unique(nodes)) == 1) {
      return(setNames(list(level), levelName))
    }

    # One-off splits are in the order of their first positive marker
    isOneoff <- level$statUsed == "One-off"
    oneoffs <- unique(nodes[isOneoff & level$direction == 1])
    splits <- unique(nodes[!isOneoff])
    tables <- lapply(c(oneoffs, splits), function(node) {
      level[nodes == node, ]
    })
    types <- rep(c("one-off", "split"), c(length(oneoffs), length(splits)))
    suffixes <- c(.branchPointLetters(length(oneoffs)),
                  .branchPointLetters(length(splits)))
    setNames(tables, paste(levelName, types, suffixes, sep = "_"))
  })
  unlist(branchPoints, recursive = FALSE)
}

# Get the tree node of each row of `level`, the rules of one tree level, as a
# number. Classes are in the same node if they followed the same rules, in the
# same direction, at every earlier level.
.ruleNodes <- function(level, rules) {
  class <- as.character(level$class)
  paths <- vapply(rules[unique(class)], function(rule) {
    earlier <- rule[rule$level < level$level[1], ]
    paste(earlier$feature, earlier$direction, collapse = "\n")
  }, FUN.VALUE = character(1))
  nodes <- match(paths, unique(paths))
  nodes[match(class, unique(class))]
}

# Get the letters that name `n` branch points, in reverse so that the last one
# is "A". After "Z" come "AA", "AB" and so on.
.branchPointLetters <- function(n) {
  suffixes <- LETTERS
  while (length(suffixes) < n) {
    suffixes <- c(LETTERS, paste0(rep(suffixes, each = 26), LETTERS))
  }
  rev(suffixes[seq_len(n)])
}

# Expand each row of the rules in `tree` and of `branchPoints` to one row for
# every gene of its feature, with the gene's name and AUC. Returns the tree
# with the branch points and the feature labels added.
.addGeneRows <- function(tree, branchPoints, subtypeLabels,
                         metaclusterLabels, featureLabels, counts) {
  message("Computing scores for individual genes...")

  # Make sure the counts and feature labels match each other and the tree
  if (is.data.frame(counts)) {
    counts <- as.matrix(counts)
  }
  if (is.null(rownames(counts))) {
    stop("'counts' must have row names, the names of the individual features.")
  }
  if (length(featureLabels) != nrow(counts)) {
    stop("'featureLabels' must have one label for each row of 'counts'.")
  }
  if (ncol(counts) != length(subtypeLabels)) {
    stop("'counts' must have the same number of columns as 'features'.")
  }
  treeFeatures <- unlist(lapply(tree$rules, function(rules) rules$feature))
  if (!all(treeFeatures %in% featureLabels)) {
    stop("Provided feature labels don't match those in count matrix.")
  }

  branchPoints <- lapply(branchPoints, function(branch) {
    genes <- do.call("rbind", lapply(
      unique(branch$feature), .getGeneAUC, branch, subtypeLabels,
      metaclusterLabels, featureLabels, counts
    ))
    rownames(genes) <- NULL
    genes
  })

  # Look up the rows of each rule. A class is in one branch point per level.
  allBranches <- do.call("rbind", branchPoints)
  tree$rules <- lapply(tree$rules, function(rules) {
    # Top-level branch point rows have the metacluster as their class
    branchClass <- as.character(rules$class)
    if (!is.null(rules$metacluster)) {
      branchClass <- ifelse(rules$level == 1, rules$metacluster, branchClass)
    }
    expanded <- do.call("rbind", lapply(seq_len(nrow(rules)), function(i) {
      genes <- allBranches[allBranches$feature == rules$feature[i] &
                             allBranches$level == rules$level[i] &
                             allBranches$class == branchClass[i], ]
      genes$class <- rep(rules$class[i], nrow(genes))
      genes
    }))
    rownames(expanded) <- NULL
    expanded
  })

  tree$featureLabels <- featureLabels
  tree$branchPoints <- branchPoints
  tree
}

#helper function to get AUC for individual genes within feature
.getGeneAUC <- function(marker, table, subtypeLabels,
                        metaclusterLabels, featureLabels, counts){
  #get up-regulated & down-regulated classes for this feature
  upClass <-
    as.character(table[table$feature == marker &
                         table$direction == 1, "class"])
  downClasses <-
    as.character(table[table$feature == marker &
                         table$direction == (-1), "class"])
  
  #subset counts matrix
  if(table$level[1] > 1){
    subCounts <- counts[, which(subtypeLabels %in% c(upClass, downClasses)),
                        drop = FALSE]
  }
  else{
    subCounts <- counts[, which(metaclusterLabels %in%
                                  c(upClass, downClasses)), drop = FALSE]
  }
  
  #subset class labels
  if(table$level[1] > 1){
    subLabels <- subtypeLabels[which(subtypeLabels %in%
                                       c(upClass, downClasses))]
  }
  else{
    subLabels <- metaclusterLabels[which(metaclusterLabels %in%
                                           c(upClass, downClasses))]
  }
  
  #set label to 0 if not class of interest
  subLabels <- as.numeric(subLabels %in% upClass)
  
  #get individual features within this marker
  markers <- rownames(counts)[which(featureLabels == marker)]
  
  #get one-vs-all AUC for each gene
  auc <- unlist(lapply(markers, function(markerGene){
    # A node that no feature can split has no up-regulated class
    if (length(upClass) == 0) {
      return(NA_real_)
    }
    as.numeric(pROC::auc(pROC::roc(subLabels, subCounts[markerGene,],
                                   direction = "<", quiet = TRUE)))
  }))
  names(auc) <- markers
  
  #sort by AUC
  auc <- sort(auc, decreasing = TRUE, na.last = TRUE)
  
  #create table for this marker
  featTable <- table[table$feature == marker,]
  featTable <- featTable[rep(seq_len(nrow(featTable)), each=length(auc)),]
  featTable$gene <- rep(names(auc), length(c(upClass, downClasses)))
  featTable$geneAUC <- rep(auc, length(c(upClass, downClasses)))
  
  #return table for merging with main table
  return(featTable)
}

# This function generates the decision tree by recursively separating classes.
.generateTreeList <- function(
    features,
    class,
    oneoffMetric,
    threshold,
    reuseFeatures,
    consecutiveOneoff = FALSE) {
  
  # Initialize Tree
  treeLevel <- tree <- list()
  
  # Initialize the first split
  treeLevel[[1]] <- list()
  
  # Generate the first split at the first level
  treeLevel[[1]] <- .wrapSplitHybrid(
    features,
    class,
    threshold,
    oneoffMetric
  )
  
  # Add set of features used at this split
  treeLevel[[1]]$fUsed <- unlist(lapply(
    treeLevel[[1]][names(treeLevel[[1]]) != "statUsed"],
    function(X) {
      X$featureName
    }))
  
  # Initialize split directions
  treeLevel[[1]]$dirs <- 1
  
  # Add split list as first level
  tree[[1]] <- treeLevel
  
  # Initialize tree depth
  mDepth <- 1
  
  # Build tree until all leafs are of a single cluster
  while (length(unlist(treeLevel)) > 0) {
    
    # Create list of branches on this level
    outList <- lapply(treeLevel, function(split, features, class) {
      
      # Check for consecutive oneoff
      tryOneoff <- TRUE
      if (!consecutiveOneoff & split$statUsed == "One-off") {
        tryOneoff <- FALSE
      }
      
      # If length(split == 4) than this split is binary node. If all classes
      # are on one side, no feature separates them and the branch ends.
      if (length(split) == 4 && length(split[[1]]$group2Consensus) > 0 &&
          length(split[[1]]$group1Consensus) > 1) {
        
        # Create branch from this split.
        branch1 <- .wrapBranchHybrid(
          split[[1]]$group1Consensus,
          features, class,
          split$fUsed,
          threshold,
          reuseFeatures,
          oneoffMetric,
          tryOneoff)
        
        if (!is.null(branch1)) {
          
          # Add feature to list of used features.
          branch1$fUsed <- c(split$fUsed, unlist(lapply(
            branch1[names(branch1) != "statUsed"],
            function(X) {
              X$featureName
            })))
          
          # Add the split direction (always 1 when splitting group 1)
          branch1$dirs <- c(split$dirs, 1)
        }
      } else {
        branch1 <- NULL
      }
      
      # If length(split == 4) than this split is binary node
      if (length(split) == 4 && length(split[[1]]$group1Consensus) > 0 &&
          length(split[[1]]$group2Consensus) > 1) {
        
        # Create branch from this split
        branch2 <- .wrapBranchHybrid(
          split[[1]]$group2Consensus,
          features,
          class,
          split$fUsed,
          threshold,
          reuseFeatures,
          oneoffMetric,
          tryOneoff)
        
        if (!is.null(branch2)) {
          
          # Add feature to list of used features.
          branch2$fUsed <- c(split$fUsed, unlist(lapply(
            branch2[names(branch2) != "statUsed"],
            function(X) {
              X$featureName
            })))
          
          # Add the split direction (always 2 when splitting group 2)
          branch2$dirs <- c(split$dirs, 2)
        }
        
        # If length(split > 4) than this split is more than 2 edges
        # In this case group 1 will always denote leaves.
      } else if (length(split) > 4) {
        
        # Get classes that are never in group 1 in this split
        nodes <- split[!names(split) %in% c("statUsed", "fUsed", "dirs")]
        group1Classes <- unlist(lapply(nodes, function(node) {
          node$group1Consensus
        }))
        group2Classes <- unlist(lapply(nodes, function(node) {
          node$group2Consensus
        }))
        group2Classes <- setdiff(group2Classes, group1Classes)

        # Check that there is still more than one class
        if (length(group2Classes) > 1) {
          
          # Create branch from this split
          branch2 <- .wrapBranchHybrid(
            group2Classes,
            features,
            class,
            split$fUsed,
            threshold,
            reuseFeatures,
            oneoffMetric,
            tryOneoff)
          
          if (!is.null(branch2)) {
            
            # Add multiple features
            branch2$fUsed <- c(split$fUsed, unlist(lapply(
              branch2[names(branch2) != "statUsed"],
              function(X) {
                X$featureName
              })))
            
            # Instead of 2, this direction is 1 + the num. splits
            branch2$dirs <- c(split$dirs,
                              sum(!names(split) %in%
                                    c("statUsed", "fUsed", "dirs")) + 1)
          }
        } else {
          branch2 <- NULL
        }
      } else {
        branch2 <- NULL
      }
      
      # Combine these branches
      outBranch <- list(branch1, branch2)
      
      # Only keep non-null branches
      outBranch <- outBranch[!unlist(lapply(outBranch, is.null))]
      if (length(outBranch) > 0) {
        return(outBranch)
      } else {
        return(NULL)
      }
    }, features, class)
    
    # Unlist outList so is one list per 'treeLevel'
    treeLevel <- unlist(outList, recursive = FALSE)
    
    # Increase tree depth
    mDepth <- mDepth + 1
    
    # Add this level to the tree
    tree[[mDepth]] <- treeLevel
  }
  return(tree)
}


# Wrapper to split the cells of `classes`, the classes of one branch
.wrapBranchHybrid <- function(
    classes,
    features,
    class,
    fUsed,
    threshold = 0.95,
    reuseFeatures = FALSE,
    oneoffMetric,
    tryOneoff) {
  
  # Subset for branch to run split
  gKeep <- class %in% classes
  
  # Remove used features?
  if (reuseFeatures) {
    fSub <- features[gKeep, ]
  } else {
    fSub <- features[gKeep, !colnames(features) %in% fUsed, drop = FALSE]
  }
  
  # Drop levels (class that are no longer in)
  cSub <- droplevels(class[gKeep])
  
  # If multiple columns in fSub run split, else return null
  if (ncol(fSub) > 1) {
    return(.wrapSplitHybrid(fSub, cSub, threshold, oneoffMetric, tryOneoff))
  } else {
    return(NULL)
  }
}

# Wrapper function to perform split metrics
.wrapSplitHybrid <- function(features,
                             class,
                             threshold = 0.95,
                             oneoffMetric,
                             tryOneoff = TRUE) {
  
  # Get best one-2-one splits
  ## Use modified f1 or pairwise auc?
  if (tryOneoff) {
    if (oneoffMetric == "modified F1") {
      splitMetric <- .splitMetricModF1
    } else {
      splitMetric <- .splitMetricPairwiseAUC
    }
    splitStats <- .splitMetricRecursive(
      features,
      class,
      splitMetric = splitMetric)
    splitStats <- splitStats[splitStats >= threshold]

    # Get the split of each feature, keeping only splits that mark exactly
    # one class: a split that marks no class, or several, is not a one-off
    # marker
    splitList <- lapply(
      names(splitStats),
      .getSplit,
      splitStats,
      features,
      class,
      splitMetric
    )
    marksOne <- vapply(splitList, function(split) {
      length(split$group1Consensus) == 1
    }, FUN.VALUE = logical(1))
    splitList <- splitList[marksOne]
    splitStats <- splitStats[marksOne]
    statUsed <- "One-off"
  } else {
    splitStats <- integer(0)
  }


  # If no one-2-one split meets threshold, run semi-supervised clustering
  if (length(splitStats) == 0) {
    splitMetric <- .splitMetricIGpIGd
    splitStats <- .splitMetricRecursive(features,
                                        class,
                                        splitMetric = splitMetric)[1] # Use top
    statUsed <- "Split"

    # Get split for best gene
    splitList <- lapply(
      names(splitStats),
      .getSplit,
      splitStats,
      features,
      class,
      splitMetric
    )
  }

  
  # Combine feature rules when same group1 class arises
  
  if (length(splitList) > 1) {
    
    # Each one-off split marks exactly one class, so this lines up with
    # splitList
    splitClass <- vapply(splitList, function(X) {
      X$group1Consensus
    }, FUN.VALUE = character(1))
    
    splitList <- lapply(
      unique(splitClass),
      function(group1, splitList, splitClass) {
        
        # Get subset with same group1
        splitListSub <- splitList[splitClass == group1]
        
        # Get feature, value, and stat for these
        splitFeature <- unlist(lapply(
          splitListSub,
          function(X) {
            X$featureName
          }))
        splitValue <- unlist(lapply(
          splitListSub,
          function(X) {
            X$value
          }))
        splitStat <- unlist(lapply(
          splitListSub,
          function(X) {
            X$stat
          }))
        
        # Create a single object and add these
        splitSingle <- splitListSub[[1]]
        splitSingle$featureName <- splitFeature
        splitSingle$value <- splitValue
        splitSingle$stat <- splitStat
        
        return(splitSingle)
      }, splitList, splitClass)
  }
  
  names(splitList) <- unlist(lapply(
    splitList,
    function(X) {
      paste(X$featureName, collapse = ";")
    }))
  
  # Add statUsed
  splitList$statUsed <- statUsed
  
  return(splitList)
}

# Recursively run split metric on every feature
.splitMetricRecursive <- function(features, class, splitMetric) {
  splitStats <- vapply(
    colnames(features),
    function(feat, features, class, splitMetric) {
      splitMetric(feat, class, features, rPerf = TRUE)
    }, features, class, splitMetric, FUN.VALUE = double(1))
  names(splitStats) <- colnames(features)
  splitStats <- sort(splitStats, decreasing = TRUE)
  
  return(splitStats)
}

# Run pairwise AUC metirc on single feature
#' @importFrom pROC auc roc coords
.splitMetricPairwiseAUC <- function(feat, class, features, rPerf = FALSE) {
  
  # Get current feature
  currentFeature <- features[, feat]
  
  # Get unique classes
  classUnique <- sort(unique(class))
  
  # Do one-to-all to determine top cluster
  # For each class K1 determine best AUC
  auc1toAll <- vapply(classUnique, function(k1, class, currentFeature) {
    
    # Set value to k1
    classK1 <- as.numeric(class == k1)
    
    # Get AUC value
    aucK1 <- pROC::auc(pROC::roc(classK1, currentFeature, direction = "<", quiet = TRUE))
    
    # Return
    return(aucK1)
  }, class, currentFeature, FUN.VALUE = double(1))
  
  # Get class with best AUC (Class with generally highest values)
  classMax <- as.character(classUnique[which.max(auc1toAll)])
  
  # Get other classes
  classRest <- as.character(classUnique[classUnique != classMax])
  
  # for each second cluster k2
  aucFram <- as.data.frame(do.call(rbind, lapply(
    classRest,
    function(k2, k1, class, currentFeature) {
      
      # keep cells in k1 or k2 only
      obsKeep <- class %in% c(k1, k2)
      currentFeatureSubset <- currentFeature[obsKeep]
      
      # update cluster assignments
      currentClusters <- class[obsKeep]
      
      # label cells whether they belong to k1 (0 or 1)
      currentLabels <- as.integer(currentClusters == k1)
      
      # get AUC value for this feat-cluster pair
      rocK2 <- pROC::roc(currentLabels, currentFeatureSubset,direction = "<", quiet=TRUE)
      aucK2 <- rocK2$auc
      coordK2 <- pROC::coords(rocK2, "best", ret = "threshold")$threshold[1]
      
      # Concatenate vectors
      statK2 <- c(threshold = coordK2, auc = aucK2)
      
      return(statK2)
    }, classMax, class, currentFeature)))
  
  # Get Min Value
  aucMin <- min(aucFram$auc)

  # Each threshold is the best cut between classMax and one other class.
  # The largest keeps most of every other class below it, where a smaller
  # one can let a whole class through. Splits that still don't mark only
  # classMax are dropped later. A pair's threshold is -Inf only when its
  # AUC is 0.5 or less.
  aucValue <- max(aucFram$threshold)
  
  # Return performance or value?
  if (rPerf) {
    return(aucMin)
  } else {
    return(aucValue)
  }
}


# Run modified F1 metric on single feature
.splitMetricModF1 <- function(feat, class, features, rPerf = FALSE) {
  
  # Get number of samples
  len <- length(class)
  
  # Get Values
  featValues <- features[, feat]
  
  # Get order of values
  ord <- order(featValues, decreasing = TRUE)
  
  # Get sorted class and values
  featValuesSort <- featValues[ord]
  classSort <- class[ord]
  
  # Keep splits of the data where the class changes
  keep <- c(
    classSort[seq(1, (len - 1))] != classSort[seq(2, (len))] &
      featValuesSort[seq(1, (len - 1))] != featValuesSort[seq(2, (len))],
    FALSE)
  
  # Create data.matrix
  X <- model.matrix(~ 0 + classSort)
  
  # Get cumulative sums
  sRCounts <- apply(X, 2, cumsum)
  
  # Keep only values where the class changes
  sRCounts <- sRCounts[keep, , drop = FALSE]
  featValuesKeep <- featValuesSort[keep]
  
  # Number of each class
  Xsum <- colSums(X)
  
  # Remove impossible splits (No class has > 50% of there samples on one side)
  sRProbs <- sRCounts %*% diag(Xsum^-1)
  sKeepPossible <- rowSums(sRProbs >= 0.5) > 0 & rowSums(sRProbs < 0.5) > 0
  
  # Remove anything after a full prob (Doesn't always happen)
  maxCheck <- min(c(which(apply(sRProbs, 1, max) == 1), nrow(sRProbs)))
  sKeepCheck <- seq(1, nrow(sRProbs)) %in% seq(1, maxCheck)
  
  # Combine logical vectors
  sKeep <- sKeepPossible & sKeepCheck
  
  if (sum(sKeep) > 0) {
    
    # Remove these if they exist
    sRCounts <- sRCounts[sKeep, , drop = FALSE]
    featValuesKeep <- featValuesKeep[sKeep]
    
    # Get left counts
    sLCounts <- t(Xsum - t(sRCounts))
    
    # Calculate the harmonic mean of Sens, Prec, and Worst Alt Sens
    statModF1 <- vapply(
      seq(nrow(sRCounts)),
      function(i, Xsum, sRCounts, sLCounts) {
        
        # Right Side
        sRRowSens <- sRCounts[i, ] / Xsum # Right sensitivities
        sRRowPrec <- sRCounts[i, ] / sum(sRCounts[i, ]) # Right prec
        sRRowF1 <- 2 * (sRRowSens * sRRowPrec) / (sRRowSens + sRRowPrec)
        sRRowF1[is.nan(sRRowF1)] <- 0 # Get right F1
        bestF1Ind <- which.max(sRRowF1) # Which is the best?
        bestSens <- sRRowSens[bestF1Ind] # The corresponding sensitivity
        bestPrec <- sRRowPrec[bestF1Ind] # The corresponding precision
        
        # Left Side
        sLRowSens <- sLCounts[i, ] / Xsum # Get left sensitivities
        worstSens <- min(sLRowSens[-bestF1Ind]) # Get the worst
        
        # Get harmonic mean of best sens, best prec, and worst sens
        HMout <- (3 * bestSens * bestPrec * worstSens) /
          (bestSens * bestPrec + bestPrec * worstSens +
             bestSens * worstSens)
        
        return(HMout)
      }, Xsum, sRCounts, sLCounts, FUN.VALUE = double(1))
    
    # Get Max Value
    ModF1Max <- max(statModF1) 
    
    # Get indices where this value occurs (use minimum row)
    ModF1Index <- which.max(statModF1)
    
    # Get value at this point
    ValueCeiling <- featValuesKeep[ModF1Index]
    ValueWhich <- which(featValuesSort == ValueCeiling)
    ModF1Value <- mean(
      c(featValuesSort[ValueWhich], featValuesSort[ValueWhich + 1]))
  } else {
    ModF1Max <- 0
    ModF1Value <- NA
  }
  
  if (rPerf) {
    return(ModF1Max)
  } else {
    return(ModF1Value)
  }
}

# Run Information Gain (probability + density) on a single feature
.splitMetricIGpIGd <- function(feat, class, features, rPerf = FALSE) {
  
  # Get number of samples
  len <- length(class)
  
  # Get Values
  featValues <- features[, feat]
  
  # Get order of values
  ord <- order(featValues, decreasing = TRUE)
  
  # Get sorted class and values
  featValuesSort <- featValues[ord]
  classSort <- class[ord]
  
  # Keep splits of the data where the class changes
  keep <- c(
    classSort[seq(1, (len - 1))] != classSort[seq(2, (len))] &
      featValuesSort[seq(1, (len - 1))] != featValuesSort[seq(2, (len))],
    FALSE)
  
  # Create data.matrix
  X <- model.matrix(~ 0 + classSort)
  
  # Get cumulative sums
  sRCounts <- apply(X, 2, cumsum)
  
  # Keep only values where the class changes
  sRCounts <- sRCounts[keep, , drop = FALSE]
  featValuesKeep <- featValuesSort[keep]
  
  # Number of each class
  Xsum <- colSums(X)
  
  # Remove impossible splits
  sRProbs <- sRCounts %*% diag(Xsum^-1)
  sKeep <- rowSums(sRProbs >= 0.5) > 0 & rowSums(sRProbs < 0.5) > 0
  
  if (sum(sKeep) > 0) {
    
    # Remove these if they exist
    sRCounts <- sRCounts[sKeep, , drop = FALSE]
    featValuesKeep <- featValuesKeep[sKeep]
    
    # Get left counts
    sLCounts <- t(Xsum - t(sRCounts))
    
    # Multiply them to get probabilities
    sRProbs <- t(t(sRCounts) %*%
                   diag(rowSums(sRCounts)^-1, nrow = nrow(sRCounts)))
    sLProbs <- t(t(sLCounts) %*%
                   diag(rowSums(sLCounts)^-1, nrow = nrow(sLCounts)))
    
    # Multiply them by there log
    sRTrans <- sRProbs * log(sRProbs)
    sRTrans[is.na(sRTrans)] <- 0
    sLTrans <- sLProbs * log(sLProbs)
    sLTrans[is.na(sLTrans)] <- 0
    
    # Get entropies
    HSR <- -rowSums(sRTrans)
    HSL <- -rowSums(sLTrans)
    
    # Get overall probabilities and entropy
    nProbs <- colSums(X) / len
    HS <- -sum(nProbs * log(nProbs))
    
    # Get split proporions
    sProps <- rowSums(sRCounts) / nrow(X)
    
    # Get information gain (Probability)
    IGprobs <- HS - (sProps * HSR + (1 - sProps) * HSL)
    IGprobs[is.nan(IGprobs)] <- 0
    IGprobsQuantile <- IGprobs / max(IGprobs)
    IGprobsQuantile[is.nan(IGprobsQuantile)] <- 0
    
    # Get proportions at each split
    classProps <- sRCounts %*% diag(Xsum^-1)
    classSplit <- classProps >= 0.5
    
    # Initialize information gain density vector
    splitIGdensQuantile <- rep(0, nrow(classSplit))
    
    # Get unique splits of the data
    classSplitUnique <- unique(classSplit)
    classSplitUnique <- classSplitUnique[!rowSums(classSplitUnique) %in%
                                           c(0, ncol(classSplitUnique)), , drop = FALSE]
    
    # Get density information gain
    if (nrow(classSplitUnique) > 0) {
      
      # Get log(determinant of full matrix)
      DET <- .psdet(stats::cov(features))
      
      # Information gain of every observation
      IGdens <- apply(
        classSplitUnique,
        1,
        .infoGainDensity,
        X,
        features,
        DET)
      
      names(IGdens) <- apply(
        classSplitUnique * 1,
        1,
        function(X) {
          paste(X, collapse = "")
        })
      
      IGdens[is.nan(IGdens) | IGdens < 0] <- 0
      IGdensQuantile <- IGdens / max(IGdens)
      IGdensQuantile[is.nan(IGdensQuantile)] <- 0
      
      # Get ID of each class split
      splitsIDs <- apply(
        classSplit * 1,
        1,
        function(x) {
          paste(x, collapse = "")
        })
      
      # Append information gain density vector
      for (ID in names(IGdens)) {
        splitIGdensQuantile[splitsIDs == ID] <- IGdensQuantile[ID]
      }
    }
    
    # Add this to the other matrix
    IG <- IGprobsQuantile + splitIGdensQuantile
    
    # Get IG(probabilty) of maximum value
    IGreturn <- IGprobs[which.max(IG)[1]]
    
    # Get maximum value
    maxVal <- featValuesKeep[which.max(IG)]
    wMax <- max(which(featValuesSort == maxVal))
    IGvalue <- mean(c(featValuesSort[wMax], featValuesSort[wMax + 1]))
    
  } else {
    IGreturn <- 0
    IGvalue <- NA
  }
  
  # Report maximum ID or value at maximum IG
  if (rPerf) {
    return(IGreturn)
  } else {
    return(IGvalue)
  }
}

# Function to find pseudo-determinant
.psdet <- function(x) {
  if (sum(is.na(x)) == 0) {
    svalues <- zapsmall(svd(x)$d)
    sum(log(svalues[svalues > 0]))
  } else {
    0
  }
}

# Function to calculate density information gain
.infoGainDensity <- function(splitVector, X, features, DET) {
  
  # Get Subsets of the feature matrix
  sRFeat <- features[as.logical(
    rowSums(X[, splitVector, drop = FALSE])), , drop = FALSE]
  sLFeat <- features[as.logical(
    rowSums(X[, !splitVector, drop = FALSE])), , drop = FALSE]
  
  # Get pseudo-determinant of covariance matrices
  DETR <- .psdet(cov(sRFeat))
  DETL <- .psdet(cov(sLFeat))
  
  # Get relative sizes
  sJ <- nrow(features)
  sJR <- nrow(sRFeat)
  sJL <- nrow(sLFeat)
  
  IUout <- 0.5 * (DET - (sJR / sJ * DETR + sJL / sJ * DETL))
  
  return(IUout)
}

# Wrapper function for getting split statistics
.getSplit <- function(feat, splitStats, features, class, splitMetric) {
  stat <- splitStats[feat]
  splitVal <- splitMetric(feat, class, features, rPerf = FALSE)
  featValues <- features[, feat]
  
  # Get classes split to one node
  node1Class <- class[featValues > splitVal]
  
  # Get proportion of each class at each node
  group1Prop <- table(node1Class) / table(class)
  group2Prop <- 1 - group1Prop
  
  # Get class consensus
  group1Consensus <- names(group1Prop)[group1Prop >= 0.5]
  group2Consensus <- names(group1Prop)[group1Prop < 0.5]
  
  # Get class vector
  group1Class <- droplevels(class[class %in% group1Consensus])
  group2Class <- droplevels(class[class %in% group2Consensus])
  
  return(list(
    featureName = feat,
    value = splitVal,
    stat = stat,
    
    group1Class = group1Class,
    group1Consensus = group1Consensus,
    group1Prop = c(group1Prop),
    
    group2Class = group2Class,
    group2Consensus = group2Consensus,
    group2Prop = c(group2Prop)
  ))
}

# Function to annotate alternate split of a soley downregulated terminal nodes.
# A split is added only if its statistic is at least `altSplitThreshold`.
.addAlternativeSplit <- function(tree, features, class, altSplitThreshold) {
  
  # Unlist decsision tree
  DecTree <- unlist(tree, recursive = FALSE)
  
  # Get leaves
  groupList <- lapply(DecTree, function(split) {
    
    # Remove directions
    split <- split[!names(split) %in% c("statUsed", "fUsed", "dirs")]
    
    # Get groups
    group1 <- unique(unlist(lapply(
      split,
      function(node) {
        node$group1Consensus
      })))
    group2 <- unique(unlist(lapply(
      split,
      function(node) {
        node$group2Consensus
      })))
    
    return(list(
      group1 = group1,
      group2 = group2
    ))
  })
  
  # Get vector of each group
  group1Vec <- unique(unlist(lapply(groupList, function(g) g$group1)))
  group2Vec <- unique(unlist(lapply(groupList, function(g) g$group2)))
  
  # Get groups that are never up-regulated
  group2only <- group2Vec[!group2Vec %in% group1Vec]

  # Add an alternative split for each of these groups in turn
  for (cInt in group2only) {
    tree <- .addAlternativeSplitClass(tree, groupList, features, class, cInt,
                                      altSplitThreshold)
  }

  tree
}

# Get the name shown in the output for each metacluster label in `labels`.
# A metacluster with a single cluster is labelled "<name>(<cluster>)" while
# the tree is built, and is shown as "<name>". Other labels are kept. The
# cluster is looked up in `class` rather than parsed, as names can contain
# parentheses.
.metaclusterDisplayNames <- function(labels, metaclusterLabels, class) {
  uniqueLabels <- unique(labels)
  displayNames <- vapply(uniqueLabels, function(label) {
    clusters <- unique(as.character(class[metaclusterLabels == label]))
    if (length(clusters) != 1) {
      return(label)
    }
    suffix <- paste0("(", clusters, ")")
    if (!endsWith(label, suffix)) {
      return(label)
    }
    substr(label, 1, nchar(label) - nchar(suffix))
  }, FUN.VALUE = character(1), USE.NAMES = FALSE)
  displayNames[match(labels, uniqueLabels)]
}

# Get the cluster of each subtype label ("<metacluster>(<cluster>)") in
# `labels`, looked up in `class` by the cells' `subtypeLabels`. Labels that
# are not subtype labels, such as names of metaclusters with several
# clusters, are kept.
.subtypeClusters <- function(labels, subtypeLabels, class) {
  labels <- as.character(labels)
  cells <- match(labels, subtypeLabels)
  isSubtype <- !is.na(cells)
  labels[isSubtype] <- as.character(class[cells[isSubtype]])
  labels
}

# Get the metaclusters that no node of the top-level split `topLevel`
# marks alone, i.e. that are not the only class in a node's group 1
.unmarkedMetaclusters <- function(topLevel, metaclusterLabels) {
  nodes <- topLevel[!names(topLevel) %in% c("statUsed", "fUsed", "dirs")]
  group1 <- lapply(nodes, function(node) node$group1Consensus)

  # A balanced split's group 1 can hold several metaclusters, which then
  # share their marker
  marked <- unlist(group1[lengths(group1) == 1])
  sort(setdiff(unique(metaclusterLabels), marked))
}

# Merge the metaclusters labelled `toMerge` in `metaclusterLabels` into one
# metacluster, so that they are separated in its own subtree. It is named by
# joining their names, sorted, with "+", without the "(cluster)" of
# single-cluster metaclusters. In the `metaclusters` list, the metaclusters
# to merge are found by their clusters and replaced by the merged one.
.mergeMetaclusters <- function(toMerge, metaclusterLabels, metaclusters,
                               class) {
  toMerge <- sort(toMerge)
  mergedName <- paste(
    .metaclusterDisplayNames(toMerge, metaclusterLabels, class),
    collapse = "+"
  )
  mergedClusters <- as.character(
    sort(unique(class[metaclusterLabels %in% toMerge]))
  )
  inMerge <- vapply(metaclusters, function(clusters) {
    all(clusters %in% mergedClusters)
  }, FUN.VALUE = logical(1))
  metaclusters <- metaclusters[!inMerge]
  metaclusters[mergedName] <- list(mergedClusters)
  metaclusterLabels[metaclusterLabels %in% toMerge] <- mergedName

  list(metaclusterLabels = metaclusterLabels,
       metaclusters = metaclusters,
       mergedName = mergedName)
}

# Build the top-level tree of a metacluster tree from real one-off markers
# at `threshold`: there is no alternative split and the threshold is not
# lowered. A metacluster without a marker is identified by the absence of
# the others' markers. Two or more without one are merged with
# .mergeMetaclusters() and the tree is built again, until at most one is
# left without a marker. Returns the tree and the metacluster labels and
# list, or NULL, with a message, when there is only one metacluster or none
# has a marker.
.buildTopLevelTree <- function(features, metaclusterLabels, metaclusters,
                               class, oneoffMetric, threshold,
                               reuseFeatures, consecutiveOneoff) {
  if (length(unique(metaclusterLabels)) == 1) {
    message("All clusters are in one metacluster, so the tree is built ",
            "without metaclusters.")
    return(NULL)
  }

  mergedNames <- character(0)
  repeat {
    message("Building top-level tree across all metaclusters...")
    tree <- .generateTreeList(features, as.factor(metaclusterLabels),
                              oneoffMetric, threshold, reuseFeatures,
                              consecutiveOneoff)
    topLevel <- tree[[1]][[1]]
    if (topLevel$statUsed != "One-off") {
      message("No metacluster has a positive marker at the top level, so ",
              "the tree is built without metaclusters.")
      return(NULL)
    }
    noMarker <- .unmarkedMetaclusters(topLevel, metaclusterLabels)
    if (length(noMarker) < 2) {
      break
    }

    # A one-off split marks at least one metacluster, so the merge leaves
    # two or more
    merged <- .mergeMetaclusters(noMarker, metaclusterLabels, metaclusters,
                                 class)
    baseNames <- .metaclusterDisplayNames(noMarker, metaclusterLabels, class)
    message("Metaclusters ", paste(baseNames, collapse = ", "), " have no ",
            "positive marker at the top level. They were merged into ",
            merged$mergedName, " and are separated in its own subtree.")
    mergedNames <- c(mergedNames, merged$mergedName)
    metaclusterLabels <- merged$metaclusterLabels
    metaclusters <- merged$metaclusters
  }

  # A merge without a marker was already reported
  if (length(noMarker) == 1 && !noMarker %in% mergedNames) {
    message("Metacluster ",
            .metaclusterDisplayNames(noMarker, metaclusterLabels, class),
            " has no positive marker at the top level. It is identified by ",
            "the absence of the other metaclusters' markers.")
  }
  list(tree = tree, metaclusterLabels = metaclusterLabels,
       metaclusters = metaclusters)
}

# Build the tree for the clusters `class` without metaclusters. `features`
# is samples by features. The rules are expanded to genes if `featureLabels`
# and `counts` aren't NULL.
.findMarkersTreeFlat <- function(features, class, oneoffMetric, threshold,
                                 reuseFeatures, altSplit,
                                 consecutiveOneoff, altSplitThreshold,
                                 featureLabels, counts) {
  message("Building tree...")

  # Set class to factor
  class <- as.factor(class)

  # Generate list of tree levels
  tree <- .generateTreeList(features, class, oneoffMetric, threshold,
                            reuseFeatures, consecutiveOneoff)

  # Add alternative node for the solely down-regulated leaf
  if (altSplit) {
    tree <- .addAlternativeSplit(tree, features, class, altSplitThreshold)
  }

  message("Computing performance metrics...")

  # Format tree output for plotting and generate summary statistics
  treeSummary <- .summarizeTree(tree, features, class)

  # Add column to each rules table which specifies its class
  treeSummary$rules <- mapply(cbind,
                              "class" = as.character(names(treeSummary$rules)),
                              treeSummary$rules, SIMPLIFY = FALSE)

  # Generate table for each branch point in the tree
  treeSummary$branchPoints <- .createBranchPoints(treeSummary$rules)

  # Expand the rules to the genes of each feature
  if (!is.null(featureLabels) && !is.null(counts)) {
    labels <- as.character(class)
    treeSummary <- .addGeneRows(treeSummary, treeSummary$branchPoints,
                                labels, labels, featureLabels, counts)
  }

  # Add class labels to output
  treeSummary$classLabels <- class

  treeSummary
}

# Add an alternative split that gives a positive marker to `cInt`, a class
# defined only by down-regulated features. The split is added to the last
# split in which `cInt` is in group 2. `groupList` holds the group 1 and
# group 2 classes of each split, as made by .addAlternativeSplit(). No split
# is added if the best statistic is below `altSplitThreshold`.
.addAlternativeSplitClass <- function(tree, groupList, features, class,
                                      cInt, altSplitThreshold) {

  # Get the last split in which this class is in group 2
  altDec <- max(which(vapply(groupList, function(g) {
    cInt %in% g$group2
  }, FUN.VALUE = logical(1))))

  # Get split from the current tree, which includes splits already added
  decTree <- unlist(tree, recursive = FALSE)
  downSplit <- decTree[[altDec]]
  downNode <- downSplit[[1]]

  # Get classes to rerun
  branchClasses <- names(downNode$group1Prop)
  otherClasses <- paste(branchClasses[branchClasses != cInt],
                        collapse = ", ")

  # Get samples from these classes and features from this cluster
  sampKeep <- class %in% branchClasses
  featKeep <- !colnames(features) %in% downSplit$fUsed
  if (!any(featKeep)) {
    message("No unused features to separate ", cInt, " from ",
            otherClasses, ". No alternative split added.")
    return(tree)
  }

  # Subset class and features
  cSub <- droplevels(class[sampKeep])
  fSub <- features[sampKeep, featKeep, drop = FALSE]

  # Get the other classes and their sizes
  altClasses <- unique(cSub)[unique(cSub) != cInt]
  altSizes <- vapply(altClasses, function(cAlt) {
    sum(cSub == cAlt)
  }, FUN.VALUE = double(1))

  # Score each unused feature for separating out this class
  altStats <- do.call(rbind, lapply(colnames(fSub), function(feat) {
    splitVal <- .splitMetricModF1(feat, cSub, fSub, rPerf = FALSE)

    # Get node1 classes
    node1Class <- cSub[fSub[, feat] > splitVal]

    # Get sensitivity and precision for this class
    sens <- sum(node1Class == cInt) / sum(cSub == cInt)
    prec <- mean(node1Class == cInt)

    # Get the worst sensitivity of the other classes
    altWrong <- vapply(altClasses, function(cAlt) {
      sum(node1Class == cAlt)
    }, FUN.VALUE = double(1))
    altSens <- min(1 - (altWrong / altSizes))

    # Get harmonic mean
    harmonicMean <- (3 * sens * prec * altSens) /
      (sens * prec + prec * altSens + sens * altSens)
    harmonicMean[is.nan(harmonicMean)] <- 0

    data.frame(feat = feat, val = splitVal, stat = harmonicMean,
               stringsAsFactors = FALSE)
  }))
  altStats <- altStats[order(altStats$stat, decreasing = TRUE), ]

  # Get alternative splits
  splitStats <- altStats$stat[1]
  names(splitStats) <- altStats$feat[1]
  altSplit <- .getSplit(
    altStats$feat[1],
    splitStats,
    fSub,
    cSub,
    .splitMetricModF1
  )

  # Check that this split separates out the class of interest
  if (!identical(altSplit$group1Consensus, cInt)) {
    message("No unambiguous rule to separate ", cInt, " from ",
            otherClasses, ". No alternative split added.")
    return(tree)
  }

  # Check that the best split is strong enough to be shown as a marker
  if (altStats$stat[1] < altSplitThreshold) {
    message("No rule to separate ", cInt, " from ", otherClasses,
            " reaches altSplitThreshold (", altSplitThreshold,
            "). No alternative split added.")
    return(tree)
  }

  # Mark it as forced, so its rules are shown but not used for prediction
  altSplit$alternative <- TRUE

  # Add it to split, and record its feature as used
  downSplit[[length(downSplit) + 1]] <- altSplit
  names(downSplit)[length(downSplit)] <- altStats$feat[1]
  downSplit$fUsed <- c(downSplit$fUsed, altStats$feat[1])
  downSplit <- downSplit[c(
    which(!names(downSplit) %in% c("statUsed", "fUsed", "dirs")),
    which(names(downSplit) %in% c("statUsed", "fUsed", "dirs"))
  )]

  # Get index of split to add it to
  branchLengths <- unlist(lapply(tree, length))
  branchCum <- cumsum(branchLengths)
  wBranch <- min(which(branchCum >= altDec))
  if (wBranch == 1) {
    wSplit <- 1
  } else {
    wSplit <- which(
      seq(branchCum[(wBranch - 1)] + 1, branchCum[wBranch]) == altDec
    )
  }

  # Add it to decision tree
  tree[[wBranch]][[wSplit]] <- downSplit

  tree
}

#' @title Gets cluster estimates using rules generated by
#'  `celda::findMarkersTree`
#' @description Get decisions for a matrix of features. Estimate cell
#'  cluster membership using feature matrix input.
#' @param rules List object. The `rules` element from  `findMarkersTree`
#'  output. Returns NA if cluster estimation was ambiguous. Rules with
#'  `alternative` set to TRUE (markers forced by `altSplit`) are skipped.
#'  Rules with a row for every gene give the same estimates.
#' @param features A L(features) by N(samples) numeric matrix.
#' @return A character vector of label predicitions.

getDecisions <- function(rules, features) {
  features <- t(features)
  votes <- apply(features, 1, .predictClass, rules)
  return(votes)
}

# Function to predict class from list of rules
.predictClass <- function(samp, rules){
  
  # Initilize possible classes and level
  classes <- names(rules)
  level <- 1
  
  # Set maximum levele possible to prevent infinity run
  maxLevel <- max(unlist(lapply(rules, function(ruleSet) {
    ruleSet$level
  })))
  
  while (length(classes) > 1 & level <= maxLevel) {
    
    # Get possible classes
    clLogical <- unlist(lapply(classes, function(cl, rules, level, samp) {
      
      # Get the rules for this class
      ruleClass <- rules[[cl]]
      
      # Get the rules for this level
      ruleClass <- ruleClass[ruleClass$level == level, , drop = FALSE]

      # Skip rules of forced (alternative) splits: they are shown but not
      # used, so their class is identified by the absence of the other
      # markers. Rules from older trees have no "alternative" column.
      if (!is.null(ruleClass$alternative)) {
        ruleClass <- ruleClass[!ruleClass$alternative, , drop = FALSE]
      }

      # Subset class for the features at this level
      ruleClass$sample <- samp[ruleClass$feature]
      
      # For multiple direction == 1, use one with the top stat
      if (sum(ruleClass$direction == 1) > 1){
        ruleClass <- ruleClass[order(
          ruleClass$direction
          , decreasing = TRUE), ]
        ruleClass <- ruleClass[c(which.max(
          ruleClass$stat[ruleClass$direction == 1]),
          which(ruleClass$direction == -1)), , drop = FALSE]
      }
      
      # Check for followed rules. As in .getSplit(), a value equal to the
      # cut-off isn't above it.
      ruleClass$check <- ruleClass$sample > ruleClass$cutoff
      ruleClass$check[ruleClass$direction == -1] <- !ruleClass$check[
        ruleClass$direction == -1]
      
      # Check that all rules were followed
      ruleFollowed <- mean(
        ruleClass$check & ruleClass$direction == 1) > 0 |
        mean(ruleClass$check) == 1
      
      return(ruleFollowed)
      
    }, rules, level, samp))
    
    # Subset possible classes
    classes <- classes[clLogical]
    
    # Add level
    level <- level + 1
  }
  
  # Return if only one class selected
  if (length(classes) == 1) {
    return(classes)
  } else {
    return(NA)
  }
}

# Function to summarize and format tree list output by .generateTreeList
.summarizeTree <- function(tree, features, class) {
  
  # Format tree into dendrogram object
  dendro <- .convertToDendrogram(tree, class)
  
  # Map classes to features
  class2features <- .mapClass2features(tree, features, class)
  
  # Get performance of the tree on training samples
  perfList <- .getPerformance(class2features$rules, features, class)
  
  return(list(
    rules = class2features$rules,
    dendro = dendro,
    prediction = perfList$prediction,
    performance = perfList$performance
  ))
}

# Function to reformat raw tree ouput to a dendrogram
.convertToDendrogram <- function(tree, class, splitNames = NULL) {
  
  # Unlist decision tree (one element for each split)
  DecTree <- unlist(tree, recursive = FALSE)

  # Leave out splits that separate nothing, so that their classes are leaves
  # of the same node
  separates <- vapply(DecTree, function(split) {
    length(split[[1]]$group1Consensus) > 0
  }, FUN.VALUE = logical(1))
  DecTree <- DecTree[separates]
  if (length(DecTree) == 0) {
    return(.singleNodeDendrogram(levels(droplevels(class))))
  }
  
  if(is.null(splitNames)){
    # Name split by gene and threshold
    splitNames <- lapply(DecTree, function(split) {
      
      # Remove non-split elements
      dirs <- paste0(split$dirs, collapse = "_")
      split <- split[!names(split) %in% c("statUsed", "fUsed", "dirs")]
      
      # Get set of features and values for each
      featuresplits <- lapply(split, function(node) {
        nodeFeature <- node$featureName
        nodeStrings <- paste(nodeFeature, collapse = ";")
      })
      
      # Get split directions
      names(featuresplits) <- paste(
        dirs,
        seq(length(featuresplits)),
        sep = "_")
      
      return(featuresplits)
    })
    splitNames <- unlist(splitNames)
    names(splitNames) <- sub("1_", "", names(splitNames))
  }
  else{
    names(splitNames) <- seq_len(length(DecTree[[1]]) - 3)
  }
  
  # Get Stat Used
  statUsed <- unlist(lapply(
    DecTree, function(split) {
      split$statUsed
    }))
  statRep <- unlist(lapply(
    DecTree,
    function(split) {
      length(split[!names(split) %in% c("statUsed", "fUsed", "dirs")])
    }))
  statUsed <- unlist(lapply(
    seq(length(statUsed)),
    function(i) {
      rep(statUsed[i], statRep[i])
    }))
  names(statUsed) <- names(splitNames)
  
  # Create Matrix of results
  mat <- matrix(0, nrow = length(DecTree), ncol = length(unique(class)))
  colnames(mat) <- unique(class)
  for (i in seq(1, length(DecTree))) {
    
    # If only one split than ezpz
    split <- DecTree[[i]]
    split <- split[!names(split) %in% c("statUsed", "fUsed", "dirs")]
    if (length(split) == 1) {
      mat[i, split[[1]]$group1Consensus] <- 1
      mat[i, split[[1]]$group2Consensus] <- 2
      
      # Otherwise we need to assign > 2 splits for different higher groups
    } else {
      # Get classes in group 1
      group1classUnique <- unique(lapply(
        split,
        function(X) {
          X$group1Consensus
        }))
      group1classVec <- unlist(group1classUnique)
      
      # Get classes always in group 2
      group2classUnique <- unique(unlist(lapply(
        split,
        function(X) {
          X$group2Consensus
        })))
      group2classUnique <- group2classUnique[!group2classUnique %in%
                                               group1classVec]
      
      # Assign
      for (j in seq(length(group1classUnique))) {
        mat[i, group1classUnique[[j]]] <- j
      }
      mat[i, group2classUnique] <- j + 1
    }
  }
  
  ## Collapse matrix to get set of direction to include in dendrogram
  matCollapse <- sort(apply(
    mat,
    2,
    function(x) {
      paste(x[x != 0], collapse = "_")
    }))
  matUnique <- unique(matCollapse)
  
  # Get branchlist
  bList <- c()
  j <- 1
  for (i in seq(max(ncharX(matUnique)))) {
    sLength <- matUnique[ncharX(matUnique) >= i]
    sLength <- unique(subUnderscore(sLength, i))
    for (k in sLength) {
      bList[j] <- k
      j <- j + 1
    }
  }
  
  # Initialize dendrogram list
  val <- max(ncharX(matUnique)) + 1
  dendro <- list()
  attributes(dendro) <- list(
    members = length(matCollapse),
    classLabels = unique(class),
    height = val,
    midpoint = (length(matCollapse) - 1) / 2,
    label = NULL,
    name = NULL)
  
  for (i in bList) {
    
    # Add element
    iSplit <- unlist(strsplit(i, "_"))
    iPaste <- paste0("dendro",
                     paste(paste0("[[", iSplit, "]]"), collapse = ""))
    eval(parse(
      text =
        paste0(iPaste, "<-list()")
    ))
    
    # Add attributes
    classLabels <- names(
      matCollapse[subUnderscore(matCollapse, ncharX(i)) == i])
    members <- length(classLabels)
    
    # Add height, set to one if leaf
    height <- val - ncharX(i)
    
    # Check that this isn't a terminal split
    if (members == 1) {
      height <- 1
    }
    
    # Add labels and stat used
    if (i %in% names(splitNames)) {
      lab <- splitNames[i]
      statUsedI <- statUsed[i]
    } else {
      lab <- NULL
      statUsedI <- NULL
    }
    att <- list(
      members = members,
      classLabels = classLabels,
      edgetext = lab,
      height = height,
      midpoint = (members - 1) / 2,
      label = lab,
      statUsed = statUsedI,
      name = i)
    eval(parse(
      text = paste0("attributes(", iPaste, ") <- att")))
    
    # Add leaves
    leaves <- matCollapse[matCollapse == i]
    if (length(leaves) > 0) {
      for (l in seq(1, length(leaves))) {
        
        # Add element
        lPaste <- paste0(iPaste, "[[", l, "]]")
        eval(parse(
          text = paste0(lPaste, "<-list()")))
        
        # Add attributes
        members <- 1
        leaf <- names(leaves)[l]
        height <- 0
        att <- list(
          members = members,
          classLabels = leaf,
          height = height,
          label = leaf,
          leaf = TRUE,
          name = i)
        eval(parse(
          text = paste0("attributes(", lPaste, ") <- att")))
      }
    }
  }
  class(dendro) <- "dendrogram"
  return(dendro)
}

# Make the dendrogram of one node with a leaf for each of `classes`
.singleNodeDendrogram <- function(classes) {
  dendro <- lapply(classes, function(leaf) {
    structure(list(), members = 1, classLabels = leaf, height = 0,
              label = leaf, leaf = TRUE, name = "1")
  })
  structure(dendro, members = length(classes), classLabels = classes,
            height = 1, midpoint = (length(classes) - 1) / 2,
            class = "dendrogram")
}

# Function to calculate the number of non-underscore characters in a string
ncharX <- function(x) unlist(lapply(strsplit(x, "_"), length))

# Function to subset a string of characters seperated by underscores
subUnderscore <- function(x, n) unlist(lapply(
  strsplit(x, "_"),
  function(y) {
    paste(y[seq(n)], collapse = "_")
  }))

# Function to calculate performance statistics
.getPerformance <- function(rules, features, class) {
  
  # Get classification accuracy, balanced accurecy, and per class sensitivity
  ## Get predictions
  votes <- getDecisions(rules, t(features))
  votes[is.na(votes)] <- "MISSING"
  
  ## Calculate accuracy statistics and per class sensitivity
  class <- as.character(class)
  acc <- mean(votes == as.character(class))
  classCorrect <- vapply(
    unique(class),
    function(x) {
      sum(votes == x & class == x)
    }, FUN.VALUE = double(1))
  classCount <- c(table(class))[unique(class)]
  sens <- classCorrect / classCount
  
  ## Calculate balanced accuracy
  balacc <- mean(sens)
  
  ## Calculate per class and mean precision
  voteCount <- c(table(votes))[unique(class)]
  prec <- classCorrect / voteCount
  meanPrecision <- mean(prec)
  
  ## Add performance metrics
  performance <- list(
    accuracy = acc,
    balAcc = balacc,
    meanPrecision = meanPrecision,
    correct = classCorrect,
    sizes = classCount,
    sensitivity = sens,
    precision = prec
  )
  
  return(list(
    prediction = votes,
    performance = performance
  ))
}

# Create rules of classes and features sequences
.mapClass2features <- function(tree, features, class, topLevelMeta = FALSE) {
  
  # Get class to feature indices
  class2featuresIndices <- do.call(rbind, lapply(
    seq(length(tree)),
    function(i) {
      treeLevel <- tree[[i]]
      c2fsub <- as.data.frame(do.call(rbind, lapply(
        treeLevel,
        function(split) {
          # Keep track of stat used for rule list
          statUsed <- split$statUsed
          
          # Keep only split information
          split <- split[!names(split) %in%
                           c("statUsed", "fUsed", "dirs")]
          
          # Create data frame of split rules
          edgeFram <- do.call(rbind, lapply(split, function(edge) {
            
            # Create data.frame of groups, split-dirs, feature IDs
            groups <- c(edge$group1Consensus, edge$group2Consensus)
            sdir <- c(
              rep(1, length(edge$group1Consensus)),
              rep(-1, length(edge$group2Consensus)))
            feat <- edge$featureName
            val <- edge$value
            stat <- edge$stat
            data.frame(
              class = rep(groups, length(feat)),
              feature = rep(feat, each = length(groups)),
              direction = rep(sdir, length(feat)),
              cutoff = rep(val, each = length(groups)),
              stat = rep(stat, each = length(groups)),
              alternative = isTRUE(edge$alternative),
              stringsAsFactors = FALSE
            )
          }))

          # Add stat used
          edgeFram$statUsed <- statUsed
          
          return(edgeFram)
          
        })))
      c2fsub$level <- i
      return(c2fsub)
    }))
  rownames(class2featuresIndices) <- NULL
  
  # Generate list of rules for each class
  if(topLevelMeta){
    orderedClass <- unique(
      class2featuresIndices[class2featuresIndices$direction==1,"class"])

    # Keep classes without a positive marker too, after the others
    orderedClass <- c(orderedClass, setdiff(levels(class), orderedClass))
  }
  else{
    orderedClass <- levels(class)
  }
  
  # Keep every column but the class, with "alternative" last
  ruleCols <- c(setdiff(colnames(class2featuresIndices),
                        c("class", "alternative")), "alternative")
  rules <- lapply(orderedClass, function(cl, class2featuresIndices) {

    class2featuresIndices[class2featuresIndices$class == cl, ruleCols]

  }, class2featuresIndices)
  names(rules) <- orderedClass
  
  return(list(
    rules = rules))
}

#' @title Plots dendrogram of \emph{findMarkersTree} output
#' @description Generates a dendrogram of the rules and performance
#' (optional) of the decision tree generated by findMarkersTree().
#' @param tree List object. The output of findMarkersTree()
#' @param classLabel A character value. The name of a specific label to draw
#'  the path and rules. If NULL (default), the tree for all clusters is shown.
#' @param addSensPrec Logical. Print training sensitivities and precisions
#'  for each cluster below leaf label? Default is FALSE.
#' @param maxFeaturePrint Numeric value. Maximum number of markers to print
#'  at a given split. Default is 4.  
#' @param leafSize Numeric value. Size of text below each leaf. Default is 24.
#' @param boxSize Numeric value. Size of rule labels. Default is 7.
#' @param boxColor Character value. Color of rule labels. Default is black.
#' @examples
#' # Generate simulated single-cell dataset using celda 
#' sce <- celda::simulateCells("celda_CG", K = 4, L = 10, G = 100)
#' 
#' # Select top features
#' sce <- selectFeatures(sce)
#' 
#' # Celda clustering into 5 clusters & 10 modules
#' sce <- celda_CG(sce, K=5, L=10, verbose=FALSE)
#' 
#' # Get features matrix and cluster assignments
#' factorizedCounts <- factorizeMatrix(sce, type = "counts")
#' featureMatrix <- factorizedCounts$counts$cell
#' classes <- as.integer(celdaClusters(sce))
#' 
#' # Generate Decision Tree
#' DecTree <- findMarkersTree(featureMatrix, classes)
#' 
#' # Plot dendrogram
#' plotDendro(DecTree)
#' 
#' @return A ggplot2 object
#' @import ggplot2
#' @importFrom ggdendro dendro_data ggdendrogram
#' @importFrom dendextend get_nodes_xy get_nodes_attr get_leaves_attr
#' @export
plotDendro <- function(tree,
                       classLabel = NULL,
                       addSensPrec = FALSE,
                       maxFeaturePrint = 4,
                       leafSize = 10,
                       boxSize = 2,
                       boxColor = "black") {
  
  # Get necessary elements
  dendro <- tree$dendro
  
  # Get performance information (training or CV based)
  if(addSensPrec){
    performance <- tree$performance
    
    # Create vector of per class performance
    perfVec <- paste0("Sens. ",
                      format(round(performance$sensitivity, 2), nsmall = 2),
                      "\n Prec. ",
                      format(round(performance$precision, 2), nsmall = 2)
    )
    names(perfVec) <- names(performance$sensitivity)
  }
  
  # Get dendrogram segments
  dendSegs <- ggdendro::dendro_data(dendro, type = "rectangle")$segments
  
  # Get necessary coordinates to add labels to
  # These will have y > 1
  dendSegs <- unique(dendSegs[dendSegs$y > 1, c("x", "y", "yend", "xend")])
  
  # Labeled splits will be vertical (x != xend) or
  # Length 0 (x == xend & y == yend)
  dendSegsAlt <- dendSegs[
    dendSegs$x != dendSegs$xend |
      (dendSegs$x == dendSegs$xend & dendSegs$y == dendSegs$yend),
    c("x", "xend", "y")]
  colnames(dendSegsAlt)[1] <- "xalt"
  
  # Label names will be at nodes, these will
  # Occur at the end of segments
  segs <- as.data.frame(dendextend::get_nodes_xy(dendro))
  colnames(segs) <- c("xend", "yend")
  
  # Add labels to nodes
  segs$label <- gsub(";", "\n", dendextend::get_nodes_attr(dendro, "label"))
  
  # Subset for max
  segs$label <- vapply(segs$label, function(lab, maxFeaturePrint) {
    loc <- gregexpr("\n", lab)[[1]][maxFeaturePrint]
    if(!is.na(loc)) {
      lab <- substr(lab, 1, loc-1)
    }
    return(lab)
  }, character(1), maxFeaturePrint)
  
  segs$statUsed <- dendextend::get_nodes_attr(dendro, "statUsed")
  
  # If highlighting a class label, remove non-class specific rules
  if (!is.null(classLabel)) {
    if (!classLabel %in% names(tree$rules)) {
      stop("classLabel not a valid class ID.")
    }
    dendro <- .highlightClassLabel(dendro, classLabel)
    keepLabel <- dendextend::get_nodes_attr(dendro, "keepLabel")
    keepLabel[is.na(keepLabel)] <- FALSE
    segs$label[!keepLabel] <- NA
  }
  
  # Remove non-labelled nodes &
  # leaf nodes (yend == 0)
  segs <- segs[!is.na(segs$label) & segs$yend != 0, ]
  
  # Merge to full set of coordinates
  dendSegsLabelled <- merge(dendSegs, segs)
  
  # Remove duplicated labels
  dendSegsLabelled <- dendSegsLabelled[order(dendSegsLabelled$y,
                                             decreasing = TRUE), ]
  dendSegsLabelled <- dendSegsLabelled[
    !duplicated(dendSegsLabelled[,
                                 c("xend", "x", "yend",
                                   "label", "statUsed")]), ]
  
  # Merge with alternative x-coordinates for alternative split
  dendSegsLabelled <- merge(dendSegsLabelled, dendSegsAlt)
  
  # Order by height and coordinates
  dendSegsLabelled <- dendSegsLabelled[order(dendSegsLabelled$x), ]
  
  # Find information gain splits
  igSplits <- dendSegsLabelled$statUsed == "Split" &
    !duplicated(dendSegsLabelled[, c("xalt", "y")])
  
  # Set xend for IG splits
  dendSegsLabelled$xend[igSplits] <- dendSegsLabelled$xalt[igSplits]
  
  # Set y for non-IG splits
  dendSegsLabelled$y[!igSplits] <- dendSegsLabelled$y[!igSplits] - 0.2
  
  # Get index of leaf labels
  leafLabels <- dendextend::get_leaves_attr(dendro, "label")
  
  # Adjust leaf labels if there are metacluster labels
  # Leaves are labelled "<metacluster>(<cluster>)": show the cluster
  if(!is.null(tree$metaclusterLabels)){
    subtypeLabels <- paste0(tree$metaclusterLabels, "(", tree$classLabels,
                            ")")
    leaf <- match(leafLabels, subtypeLabels)
    leafLabels[!is.na(leaf)] <- tree$classLabels[leaf[!is.na(leaf)]]
  }
  
  # Add sensitivity and precision measurements
  if (addSensPrec) {
    leafLabels <- paste(leafLabels, perfVec, sep = "\n")
    leafAngle <- 0
    leafHJust <- 0.5
    leafVJust <- -1
  } else {
    leafAngle <- 90
    leafHJust <- 1
    leafVJust <- 0.5
  }
  
  # Create plot of dendrogram. ggdendrogram() adds its own x and y scales,
  # and replacing them below makes ggplot2 print "Scale for x is already
  # present", so those messages are suppressed
  suppressMessages(dendroP <- ggdendro::ggdendrogram(dendro) +
                     ggplot2::geom_label(
                       data = dendSegsLabelled,
                       ggplot2::aes(x = dendSegsLabelled$xend,
                                    y = dendSegsLabelled$y,
                                    label = dendSegsLabelled$label),
                       size = boxSize,
                       linewidth = 1,
                       fontface = "bold",
                       vjust = 1,
                       nudge_y = 0.1,
                       color = boxColor) +
                     ggplot2::theme_bw() +
                     ggplot2::scale_x_reverse(breaks =
                                                seq(length(leafLabels)),
                                              label = leafLabels) +
                     ggplot2::scale_y_continuous(expand = c(0, 0)) +
                     ggplot2::theme(
                       panel.grid.major.y = ggplot2::element_blank(),
                       legend.position = "none",
                       panel.grid.minor.y = ggplot2::element_blank(),
                       panel.grid.minor.x = ggplot2::element_blank(),
                       panel.grid.major.x = ggplot2::element_blank(),
                       panel.border = ggplot2::element_blank(),
                       axis.title = ggplot2::element_blank(),
                       axis.ticks = ggplot2::element_blank(),
                       axis.text.x = ggplot2::element_text(
                         hjust = leafHJust,
                         angle = leafAngle,
                         size = leafSize,
                         family = "Palatino", 
                         face = "bold",
                         vjust = leafVJust),
                       axis.text.y = ggplot2::element_blank()
                     )
  )
  
  # Check if need to add metacluster labels
  if(!is.null(tree$metaclusterLabels)){
    #store metacluster labels to add
    # These are already the names shown, without "(cluster)"
    newLabels <- unique(tree$branchPoints$top_level$metacluster)
    
    # Create table for metacluster labels
    metaclusterText <- dendSegsLabelled[dendSegsLabelled$y ==
                                          max(dendSegsLabelled$y), 
                                        c("xend", "y", "label")]
    metaclusterText$label <- newLabels
    
    # Add metacluster labels to top of plot
    dendroP <- dendroP +
      geom_text(data = metaclusterText, 
                aes(x = xend, y = y,
                    label = label, fontface=2), 
                angle = 90, 
                nudge_y = 0.5,
                family = "Palatino", 
                size = leafSize/3) 
    
    #adjust coordinates of plot to show labels
    dendroP <- dendroP + coord_cartesian(ylim = 
                                           c(0, 
                                             max(dendSegsLabelled$y+1)))
    
  }
  
  # Increase line width slightly for aesthetic purposes
  dendroP$layers[[2]]$aes_params$size <- 1.3
  
  return(dendroP)
}

# Function to reformat the dendrogram to draw path to a specific class
.highlightClassLabel <- function(dendro, classLabel) {
  
  # Reorder dendrogram
  flag <- TRUE
  bIndexString <- ""
  
  # Get branch
  branch <- eval(parse(text = paste0("dendro", bIndexString)))
  
  while (flag) {
    
    # Get attributes
    att <- attributes(branch)
    
    # Get split with the label of interest
    labList <- lapply(branch, function(split)
      attributes(split)$classLabels)
    wSplit <- which(unlist(lapply(
      labList,
      function(vec) {
        classLabel %in% vec
      })))
    
    # Keep labels for this branch
    branch <- lapply(branch, function(edge) {
      attributes(edge)$keepLabel <- TRUE
      return(edge)
    })
    
    # Make a dendrogram class again
    class(branch) <- "dendrogram"
    attributes(branch) <- att
    
    # Add branch to dendro
    eval(parse(text = paste0("dendro", bIndexString, "<- branch")))
    
    # Create new bIndexString
    bIndexString <- paste0(bIndexString, "[[", wSplit, "]]")
    
    # Get branch
    branch <- eval(parse(text = paste0("dendro", bIndexString)))
    
    # Add flag
    flag <- attributes(branch)$members > 1
  }
  
  return(dendro)
}


#' @title Generate heatmap for a marker decision tree
#' @description Creates heatmap for a specified branch point in a marker tree.
#' @param tree A decision tree from CELDA's \emph{findMarkersTree} function.
#' @param counts Numeric matrix. Gene-by-cell counts matrix.
#' @param branchPoint Character. Name of branch point to plot heatmap for.
#' Name should match those in \emph{tree$branchPoints}.
#' @param featureLabels Vector of feature cluster assignments. Length should
#' be equal to number of rows in counts matrix, and formatting should match
#' that used in \emph{findMarkersTree()}. Required when using clusters
#' of features, unless they were provided to \emph{findMarkersTree()} and the
#' counts matrix has at least one gene, with the same name, of every marker at
#' the branch point. The labels are then taken from the tree. Not needed when
#' the tree's features are rows of the counts matrix, e.g. genes.
#' @param topFeatures Integer. Number of genes to plot for each cluster or
#' metacluster, or for the marker of a balanced split. Genes are sorted based
#' on their AUC for their respective cluster. Only used if the tree has
#' gene-level rules and the counts matrix has genes of every marker. Otherwise
#' all rows of the markers are plotted. Default is 10.
#' @param silent Deprecated. This argument has no effect. Use \code{plot()}
#' to draw the returned heatmap.
#' @return A \code{gtable} object with a heatmap of the counts matrix for the
#' cells and genes at the specified branch point. Use \code{plot()} to draw it.
#' @examples
#' sce <- celda::simulateCells("celda_CG", K = 4, L = 10, G = 100)
#' 
#' # Select top features
#' sce <- selectFeatures(sce)
#' 
#' # Celda clustering into 5 clusters & 10 modules
#' sce <- celda_CG(sce, K=5, L=10, verbose=FALSE)
#' 
#' # Get features matrix and cluster assignments
#' factorizedCounts <- factorizeMatrix(sce, type = "counts")
#' featureMatrix <- factorizedCounts$counts$cell
#' classes <- as.integer(celdaClusters(sce))
#' 
#' # Generate Decision Tree
#' DecTree <- findMarkersTree(featureMatrix, classes)
#' 
#' # Plot example heatmap
#' plot(plotMarkerHeatmap(DecTree, featureMatrix, branchPoint = "top_level",
#'   featureLabels = rownames(featureMatrix)))
#' 
#' @export
plotMarkerHeatmap <- function(tree, counts, branchPoint, featureLabels,
                              topFeatures = 10, silent = NULL){
  
  #get branch point to plot
  branch <- tree$branchPoints[[branchPoint]]
  
  #check that user entered valid branch point name
  if(is.null(branch)){
    stop("Invalid branch point. 
         Branch point name should match one of those in tree$branchPoints.")
  }
  
  #convert counts matrix to matrix (e.g. from dgCMatrix)
  counts <- as.matrix(counts)
  
  # A balanced split is plotted without the marker forced by altSplit, if any
  if (branchPoint != "top_level" && branch$statUsed[1] == "Split") {
    branch <- branch[branch$feature == branch$feature[1], ]
  }

  # Without metaclusters, keep the clusters in the order of the rules. Rows with
  # genes are sorted by marker, which would change the order in the heatmap.
  if (is.null(tree$metaclusterLabels)) {
    branch <- branch[order(match(branch$class, names(tree$rules))), ]
  }

  # Use the gene-level rows if every marker has a gene in the counts matrix.
  # They also have the label of every gene that is plotted.
  genes <- rownames(counts)
  inCounts <- branch$gene %in% genes
  if (all(branch$feature %in% branch$feature[inCounts])) {
    branch <- branch[inCounts, ]
    featureLabels <- branch$feature[match(genes, branch$gene)]

    # A factor sets the order and the colors of the labels
    if (is.factor(tree$featureLabels)) {
      featureLabels <- factor(
        featureLabels, levels = levels(droplevels(tree$featureLabels))
      )
    }
  } else {
    # Plot all rows of the markers, e.g. in a matrix of modules
    branch <- unique(branch[setdiff(names(branch), c("gene", "geneAUC"))])

    # If no labels are given, the features can still be rows of the matrix
    if (missing(featureLabels) || is.null(featureLabels)) {
      if (!all(branch$feature %in% rownames(counts))) {
        stop("Please provide feature labels, i.e. gene cluster labels")
      }
      featureLabels <- rownames(counts)
    }
    if (!all(branch$feature %in% featureLabels)) {
      stop("Provided feature labels don't match those in the tree.
             Please check the feature names in the tree's rules' table.")
    }
  }

  #if top-level in metaclusters tree
  if(branchPoint == "top_level"){
    #get unique metaclusters
    metaclusters <- unique(branch$metacluster)
    
    #list which will contain final set of genes for heatmap
    whichFeatures <- c()
    
    #loop over unique metaclusters
    for(meta in metaclusters){
      
      #subset table
      curMeta <- branch[branch$metacluster==meta,]
      
      #if we have gene-level info in the tree
      if("gene" %in% names(branch)){
        #sort by gene AUC score
        curMeta <- curMeta[order(curMeta$geneAUC, decreasing = TRUE),]
        
        #get genes
        genes <- unique(curMeta$gene)
        
        #keep top N features
        genes <- head(genes, topFeatures)
        
        #get gene indices
        markerGenes <- which(rownames(counts) %in% genes)
        
        #add to list of features
        whichFeatures <- c(whichFeatures, markerGenes)
      }
      else{
        #current markers
        curMarker <- unique(curMeta$feature)
        
        #get marker gene indices
        markerGenes <- which(featureLabels %in% curMarker)
        
        #add to list of features
        whichFeatures <- c(whichFeatures, markerGenes)
      }
    }
    
    #order the metaclusters by size
    colOrder <- data.frame(groupName = names(
      sort(table(tree$metaclusterLabels), decreasing = TRUE)), 
      groupIndex = seq_along(unique(tree$metaclusterLabels)))
    
    #order the markers for metaclusters
    allMarkers <- setNames(as.list(colOrder$groupName), colOrder$groupName)
    allMarkers <- lapply(allMarkers, function(x){
      unique(branch[branch$metacluster==x,"feature"])
    })
    rowOrder <- data.frame(groupName = unlist(allMarkers),
                           groupIndex = seq_along(unlist(allMarkers)))
    toRemove <- which(!rowOrder$groupName %in% featureLabels[whichFeatures])
    if(length(toRemove) > 0){
      rowOrder <- rowOrder[-toRemove,]
    }
    
    #sort cells according to metacluster size
    x <- tree$metaclusterLabels
    y <- colOrder$groupName
    sortedCells <- seq(ncol(counts))[order(match(x,y))]
    
    #create heatmap with only the markers
    return(
      plotHeatmap(counts = counts, z = tree$metaclusterLabels,
                  y = featureLabels, featureIx=whichFeatures, 
                  cellIx = sortedCells, showNamesFeature = TRUE,
                  main = "Top-level", silent = silent,
                  treeheightFeature = 0, colGroupOrder = colOrder,
                  rowGroupOrder = rowOrder, treeheightCell = 0)
    )
  }
  
  #if balanced split
  if(branch$statUsed[1] == "Split"){
    #get up-regulated and down-regulated classes
    upClasses <- unique(branch[branch$direction==1, "class"])
    downClasses <- unique(branch[branch$direction==(-1), "class"])
    
    #re-order cells to keep up and down separate on the heatmap
    reorderedCells <- c((which(tree$classLabels %in% upClasses)
                         [order(tree$classLabels[
                           tree$classLabels %in% upClasses])]),
                        (which(tree$classLabels %in% downClasses)
                         [order(tree$classLabels[
                           tree$classLabels %in% downClasses])]))
    
    #cell annotation based on split
    cellAnno <- data.frame(split = rep("Down-regulated", ncol(counts)),
                           stringsAsFactors = FALSE)
    cellAnno$split[which(tree$classLabels %in% upClasses)] <- "Up-regulated"
    rownames(cellAnno) <- colnames(counts)
    
    #if we have gene-level info in the tree
    if(("gene" %in% names(branch))){
      #get genes
      genes <- unique(branch$gene)
      
      #keep top N features
      genes <- head(genes, topFeatures)
      
      #get gene indices
      whichFeatures <- which(rownames(counts) %in% genes)
      
      #create heatmap with only the split feature and split classes
      return(plotHeatmap(counts = counts, z = tree$classLabels,
                         y=featureLabels, featureIx=whichFeatures,
                         cellIx = reorderedCells, clusterCell = FALSE,
                         showNamesFeature = TRUE, main = branchPoint, 
                         silent = silent, treeheightFeature = 0, 
                         treeheightCell = 0, annotationCell = cellAnno))
    }
    else{
      
      #get gene indices
      whichFeatures <- which(featureLabels == branch$feature[1])
      
      #create heatmap with only the split feature and split classes
      return(plotHeatmap(counts = counts, z = tree$classLabels,
                         y=featureLabels, featureIx=whichFeatures,
                         cellIx = reorderedCells, clusterCell = FALSE,
                         showNamesFeature = TRUE, main = branchPoint,
                         silent = silent, treeheightFeature = 0,
                         treeheightCell = 0, annotationCell = cellAnno))
    }
    
  }
  
  #if one-off split
  if(branch$statUsed[1] == "One-off"){
    
    #get unique classes
    classes <- unique(branch$class)
    
    #list which will contain final set of genes for heatmap
    whichFeatures <- c()
    
    #loop over unique classes
    for(class in classes){
      
      #subset table
      curClass <- branch[branch$class==class & branch$direction==1,]
      
      #if we have gene-level info in the tree
      if(("gene" %in% names(branch))){
        #sort by gene AUC score
        curClass <- curClass[order(curClass$geneAUC, decreasing = TRUE), ]

        #get genes
        genes <- unique(curClass$gene)
        
        #keep top N features
        genes <- head(genes, topFeatures)
        
        #get gene indices
        markerGenes <- which(rownames(counts) %in% genes)
        
        #add to list of features
        whichFeatures <- c(whichFeatures, markerGenes)
      }
      else{
        
        #get gene indices
        markerGenes <- which(featureLabels %in% unique(curClass$feature))
        
        #add to list of features
        whichFeatures <- c(whichFeatures, markerGenes)
      }
    }
    
    #order the clusters such that up-regulated come first
    colOrder <- data.frame(groupName = unique(
      branch[order(branch$direction, decreasing = TRUE),"class"]),
      groupIndex = seq_along(unique(branch$class)))
    
    #order the markers for clusters
    allMarkers <- setNames(as.list(colOrder$groupName), colOrder$groupName)
    allMarkers <- lapply(allMarkers, function(x){
      unique(branch[branch$class==x & branch$direction==1,"feature"])
    })
    rowOrder <- data.frame(groupName = unlist(allMarkers),
                           groupIndex = seq_along(unlist(allMarkers)))
    toRemove <- which(!rowOrder$groupName %in% featureLabels[whichFeatures])
    if(length(toRemove) > 0){
      rowOrder <- rowOrder[-toRemove,]
    }
    
    #sort cells according to metacluster size
    x <- tree$classLabels#[tree$classLabels %in% unique(branch$class)]
    y <- colOrder$groupName
    sortedCells <- seq(ncol(counts))[order(match(x,y))]
    sortedCells <- sortedCells[seq(sum(tree$classLabels %in% classes))]
    
    #create heatmap with only the split features and split classes
    return(plotHeatmap(counts = counts, z = tree$classLabels, 
                       y = featureLabels, featureIx=whichFeatures, 
                       cellIx = sortedCells,
                       showNamesFeature = TRUE, main = branchPoint, 
                       silent = silent, treeheightFeature = 0,
                       colGroupOrder = colOrder, rowGroupOrder = rowOrder, 
                       treeheightCell = 0))
  }
  
}
