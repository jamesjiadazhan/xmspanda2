# WGCNA module preservation (optional package WGCNA)

# Consensus modules of all classes
do_wgcna <-
  function(feature_table_file = NA, class_labels_file = NA, X = NA, Y = NA, sigfeats = NA) {
    check_installed(c("WGCNA", "corrplot"))
    if (typeof(X) == "logical") {
      data_matrix <- read.table(feature_table_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
    } else {
      data_matrix <- X
    }
    if (typeof(Y) == "logical") {
      classlabels <- read.table(class_labels_file, sep = "\t", header = TRUE)
    } else {
      classlabels <- Y
    }

    if (dim(classlabels)[2] > 2) {
      classgroup <- paste(classlabels[, 2], ":", classlabels[, 3], sep = "")
    } else {
      classgroup <- classlabels[, 2]
    }
    classlabels <- as.data.frame(classlabels)

    class_labels_levels <- levels(as.factor(classgroup))

    rnames <- paste(data_matrix$mz, data_matrix$time, sep = "_")

    data_matrix_orig <- data_matrix
    data_matrix <- data_matrix[, -c(1:2)]
    data_matrix <- na.omit(data_matrix)

    rnamesAB <- gsub(pattern = "NA_NA", replacement = NA, x = rnames)
    rnamesAB <- na.omit(rnamesAB)

    nSets <- length(class_labels_levels)
    multiExpr <- vector(mode = "list", length = nSets)
    data_matrix_list <- new("list")
    num_samps_groups <- new("list")
    for (i in 1:length(class_labels_levels)) {
      data_matrix_list[[i]] <- t(data_matrix[, which(classgroup == class_labels_levels[i])])
      num_samps_groups[[i]] <- dim(data_matrix_list[[i]])[1]
      multiExpr[[i]] <- list(data = as.data.frame(data_matrix_list[[i]]))
      rownames(multiExpr[[i]]$data) <- c(paste(rep(class_labels_levels[i], num_samps_groups[[i]]), seq(1, num_samps_groups[[i]]), sep = ""))
    }

    data_matrix_all <- t(data_matrix)

    # We work with two sets:
    # For easier labeling of plots, create a vector holding descriptive names of the two sets.
    setLabels <- as.character(class_labels_levels)
    shortLabels <- as.character(class_labels_levels)

    exprSize <- WGCNA::checkSets(multiExpr)

    sampleTrees <- list()
    for (set in 1:nSets)
    {
      sampleTrees[[set]] <- hclust(dist(multiExpr[[set]]$data), method = "average")
    }

    for (set in 1:nSets)
    {
      # Find clusters cut by the line
      # Keep the largest one (labeled by the number 1)
      multiExpr[[set]]$data <- multiExpr[[set]]$data
    }
    WGCNA::collectGarbage()

    # Check the size of the leftover data
    exprSize <- WGCNA::checkSets(multiExpr)
    exprSize

    traitData <- as.data.frame(classlabels)

    dim(traitData)
    names(traitData)

    # See how big the traits are and what are the trait and sample names
    # Form a multi-set structure that will hold the clinical traits.
    Traits <- vector(mode = "list", length = nSets)
    for (set in 1:nSets)
    {
      Traits[[set]] <- list(data = data_matrix_list[[i]])
      rownames(Traits[[1]]$data) <- rownames(data_matrix_list[[i]])
    }
    WGCNA::collectGarbage()
    # Define data set dimensions
    nGenes <- exprSize$nGenes
    nSamples <- exprSize$nSamples

    powers <- c(c(1:10), seq(from = 12, to = 20, by = 2))
    sft <- WGCNA::pickSoftThreshold(data = data_matrix_all, dataIsExpr = TRUE, powerVector = powers, verbose = 0)
    power_val <- sft$powerEstimate

    if (is_missing(power_val)) {
      power_val <- 6
    }

    netclassA <- suppressWarnings(WGCNA::blockwiseConsensusModules(multiExpr,
      power = power_val, minModuleSize = 10, deepSplit = 2,
      pamRespectsDendro = FALSE,
      mergeCutHeight = 0.2, numericLabels = TRUE, saveTOMs = FALSE, verbose = 0, saveIndividualTOMs = FALSE, useDiskCache = FALSE
    ))

    # open a graphics window
    WGCNA::sizeGrWindow(12, 9)
    # Convert labels to colors for plotting
    mergedColors <- WGCNA::labels2colors(netclassA$colors)

    classAmoduleLabels <- netclassA$colors
    classAmoduleColors <- WGCNA::labels2colors(netclassA$colors)
    classAMEs <- netclassA$MEs
    classAgeneTree <- netclassA$dendrograms[[1]]

    # Recalculate consMEs to give them color names
    consMEsC <- WGCNA::multiSetMEs(multiExpr, universalColors = classAmoduleColors)

    MET <- WGCNA::consensusOrderMEs(consMEsC)
    suppressWarnings(dir.create("Figures", showWarnings = FALSE))
    suppressWarnings(dir.create("Tables", showWarnings = FALSE))
    save(MET, setLabels, file = "WGCNA_modules.Rda")
    pdf("Figures/Module_preservation_analysis.pdf", width = 10, height = 8)

    plotEigengeneNetworks_custom(MET, setLabels,
      marDendro = c(0, 2, 2, 1), marHeatmap = c(3, 3, 2, 1), zlimPreservation = c(0.5, 1), plotPreservation = "standard",
      plotDendrograms = FALSE
    )
    try(dev.off(), silent = TRUE)
    graphics.off()
    graphics.off()

    colors_met <- cbind(data_matrix_orig[, c(1:2)], MET[[1]]$validColors)

    colors_met <- as.data.frame(colors_met)

    colnames(colors_met) <- c("mz", "time", "Module")

    write.table(colors_met, file = "Tables/Allfeature_modules.txt", sep = "\t", row.names = FALSE)

    if (!is_missing(sigfeats)) {
      sub_colors_met <- colors_met[which(data_matrix_orig$mz %in% sigfeats$mz), ]
      write.table(sub_colors_met, file = "Tables/Sigfeature_modules.txt", sep = "\t", row.names = FALSE)
    }

    return(list(MET = MET, setLabels = setLabels))
  }

# Eigengene networks and their preservation between classes (from WGCNA, GPL >= 2)
plotEigengeneNetworks_custom <-
  function(multiME, setLabels, letterSubPlots = FALSE, Letters = NULL,
           excludeGrey = TRUE, greyLabel = "grey", plotDendrograms = TRUE,
           plotHeatmaps = TRUE, setMargins = TRUE, marDendro = NULL,
           marHeatmap = NULL, colorLabels = TRUE, signed = TRUE, heatmapColors = NULL,
           plotAdjacency = TRUE, printAdjacency = FALSE, cex.adjacency = 0.8,
           coloredBarplot = TRUE, barplotMeans = TRUE, barplotErrors = FALSE,
           plotPreservation = "standard", zlimPreservation = c(0, 1),
           printPreservation = FALSE, cex.preservation = 0.8) {
    size <- WGCNA::checkSets(multiME, checkStructure = TRUE)
    if (!size$structureOK) {
      multiME <- WGCNA::fixDataStructure(multiME)
    }
    if (is.null(Letters)) {
      Letters <- "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    }
    if (is.null(heatmapColors)) {
      if (signed) {
      } else {
      }
    }
    heatmapColors <- topo.colors(30)

    heatmap_cols <- colorRampPalette(brewer.pal(10, "RdBu"))(256)
    heatmap_cols <- rev(heatmap_cols)

    nSets <- length(multiME)

    cex.before <- par("cex")
    cex <- par("cex")
    mar <- par("mar")
    nPlotCols <- 1
    nPlotRows <- 1
    if (nPlotRows == 0) {
      stop("Nothing to plot: neither dendrograms not heatmaps requested.")
    }
    par(mfrow = c(nPlotRows, nPlotCols))
    par(cex = cex)
    if (excludeGrey) {
      for (set in 1:nSets) {
        multiME[[set]]$data <- multiME[[set]]$data[
          ,
          substring(names(multiME[[set]]$data), 3) != greyLabel,
          drop = FALSE
        ]
      }
    }
    if (ncol(multiME[[1]]$data) < 2) {
      message("Skipping the module preservation plots: fewer than two modules were found.")
      return(invisible(NULL))
    }
    plotPresTypes <- c("standard", "hyperbolic", "both", "change", "differences")
    ipp <- pmatch(plotPreservation, plotPresTypes)
    if (is_missing(ipp)) {
      stop(paste(
        "Invalid 'plotPreservation'. Available choices are",
        paste(plotPresTypes, sep = ", ")
      ))
    }
    letter.ind <- 1

    if (plotHeatmaps) {
      for (i.row in (1:nSets)) {
        for (i.col in (i.row:nSets)) {
          letter.ind <- i.row * nSets + i.col
          if (letterSubPlots) {
            letter <- paste(substring(Letters,
              first = letter.ind,
              last = letter.ind
            ), ".  ", sep = "")
          } else {
            letter <- NULL
          }
          par(cex = cex)
          if (setMargins) {
            if (is.null(marHeatmap)) {
              if (colorLabels) {
                par(mar = c(1, 2, 3, 4) + 0.2)
              } else {
                par(mar = c(6, 7, 3, 5) + 0.2)
              }
            } else {
              par(mar = marHeatmap)
            }
          }
          nModules <- dim(multiME[[i.col]]$data)[2]
          textMat <- NULL

          par(cex = 0.7)

          if (i.row == i.col) {
            corME <- cor(multiME[[i.col]]$data, use = "p")
            pME <- WGCNA::corPvalueFisher(corME, nrow(multiME[[i.col]]$data))
            if (printAdjacency) {
              textMat <- paste(signif(corME, 2), "\n", signif(pME, 1))
              dim(textMat) <- dim(corME)
            }

            corrplot::corrplot(corME, col = heatmap_cols, cl.cex = 0.8, tl.cex = 0.45, title = setLabels[i.col], cl.offset = 2, tl.offset = 0.2, mar = c(1, 2, 4, 2) + 0.01)
          } else {
            corME1 <- cor(multiME[[i.col]]$data, use = "p")
            corME2 <- cor(multiME[[i.row]]$data, use = "p")
            cor.dif <- (corME1 - corME2) / 2

            corrplot::corrplot(cor.dif,
              col = heatmap_cols, cl.cex = 0.9, tl.cex = 0.45, title = paste("Delta correlation: ", setLabels[i.row], " vs ", setLabels[i.col], sep = ""),
              cl.offset = 2, tl.offset = 0.2, mar = c(1, 2, 4, 2) + 0.01
            )

            d <- tanh((corME1 - corME2) / (abs(corME1) + abs(corME2))^2)

            dp <- 1 - abs(cor.dif)
            method <- "Preservation"

            diag(dp) <- 0

            sum_dp <- mean(dp[upper.tri(dp)])
            means <- apply(dp, 2, sum) / (ncol(dp) - 1)
            if (barplotErrors) {
              errors <- sqrt((apply(dp^2, 2, sum) / (ncol(dp) - 1) - means^2) / (ncol(dp) - 2))
            } else {
              errors <- NULL
            }
            Dmatrix <- data.frame(colnames(multiME[[i.col]]$data), means)
            colnames(Dmatrix) <- c("Module", "meanPreservationScore")

            fname <- paste("Tables/mean_preservation_matrix_", i.row, "vs", i.col, ".txt", sep = "")
            write.table(Dmatrix, file = fname, sep = "\t", row.names = FALSE)
            WGCNA::labeledBarplot(means, colnames(multiME[[i.col]]$data),
              main = paste(method, " score for ", i.row, " vs ", i.col, ":", signif(
                sum_dp,
                2
              )), ylim = c(0, 1),
              stdErrors = errors, cex.lab = cex.preservation, cex.main = cex.preservation
            )
          }
        }
      }
    }

    par(cex = cex.before)
  }
