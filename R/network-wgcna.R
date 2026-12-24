# WGCNA module preservation (optional package WGCNA)

# Consensus modules (clusters of correlated features) of all classes, and plots that show if the modules are
# preserved between the classes. Input: feature table (mz, time, samples) and class labels (sample ID, one or
# two factors), as tables (X, Y) or as files. sigfeats: table with the m/z values of the selected features.
# Writes the module of each feature to Tables/ and returns the module eigengenes and the class names.
do_wgcna <-
  function(feature_table_file = NA, class_labels_file = NA, X = NA, Y = NA, sigfeats = NA) {
    check_installed(c("WGCNA", "corrplot"))

    # ---- Input data ----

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

    # with two factors, the classes are the combinations of both
    if (dim(classlabels)[2] > 2) {
      classgroup <- paste0(classlabels[, 2], ":", classlabels[, 3])
    } else {
      classgroup <- classlabels[, 2]
    }

    class_labels_levels <- levels(as.factor(classgroup))
    data_matrix_orig <- data_matrix
    data_matrix <- data_matrix[, -c(1:2)]
    data_matrix <- na.omit(data_matrix)

    # one data set per class, in the format of WGCNA: samples in rows, features in columns
    nSets <- length(class_labels_levels)
    multiExpr <- vector(mode = "list", length = nSets)
    for (i in 1:nSets) {
      class_data <- t(data_matrix[, which(classgroup == class_labels_levels[i])])
      multiExpr[[i]] <- list(data = as.data.frame(class_data))
      rownames(multiExpr[[i]]$data) <- paste0(class_labels_levels[i], seq(1, dim(class_data)[1]))
    }
    data_matrix_all <- t(data_matrix)

    # names of the data sets in the plots
    setLabels <- as.character(class_labels_levels)

    # stops if the data sets do not have the same features
    WGCNA::checkSets(multiExpr)

    # ---- Modules ----

    # Power for the correlations, so that the network is approximately scale-free; 6 if none is found
    powers <- c(c(1:10), seq(from = 12, to = 20, by = 2))
    sft <- WGCNA::pickSoftThreshold(data = data_matrix_all, dataIsExpr = TRUE, powerVector = powers, verbose = 0)
    power_val <- sft$powerEstimate
    if (is_missing(power_val)) {
      power_val <- 6
    }

    # modules that are found in all classes, with at least 10 features
    netclassA <- suppressWarnings(WGCNA::blockwiseConsensusModules(multiExpr,
      power = power_val, minModuleSize = 10, deepSplit = 2,
      pamRespectsDendro = FALSE,
      mergeCutHeight = 0.2, numericLabels = TRUE, saveTOMs = FALSE, verbose = 0,
      saveIndividualTOMs = FALSE, useDiskCache = FALSE
    ))

    WGCNA::sizeGrWindow(12, 9)

    # colors as names of the modules
    classAmoduleColors <- WGCNA::labels2colors(netclassA$colors)

    # module eigengenes (summary profile of each module) of every class, similar modules next to each other
    consMEsC <- WGCNA::multiSetMEs(multiExpr, universalColors = classAmoduleColors)
    MET <- WGCNA::consensusOrderMEs(consMEsC)

    # ---- Plots and tables ----

    suppressWarnings(dir.create("Figures", showWarnings = FALSE))
    suppressWarnings(dir.create("Tables", showWarnings = FALSE))
    save(MET, setLabels, file = "WGCNA_modules.Rda")
    pdf("Figures/Module_preservation_analysis.pdf", width = 10, height = 8)

    plotEigengeneNetworks_custom(MET, setLabels,
      marDendro = c(0, 2, 2, 1), marHeatmap = c(3, 3, 2, 1), zlimPreservation = c(0.5, 1),
      plotPreservation = "standard",
      plotDendrograms = FALSE
    )
    try(dev.off(), silent = TRUE)
    graphics.off()

    # module of each feature
    colors_met <- cbind(data_matrix_orig[, c(1:2)], MET[[1]]$validColors)
    colors_met <- as.data.frame(colors_met)
    colnames(colors_met) <- c("mz", "time", "Module")
    write.table(colors_met, file = "Tables/Allfeature_modules.txt", sep = "\t", row.names = FALSE)

    # modules of the selected features
    if (!is_missing(sigfeats)) {
      sub_colors_met <- colors_met[which(feature_id(data_matrix_orig) %in% feature_id(sigfeats)), ]
      write.table(sub_colors_met, file = "Tables/Sigfeature_modules.txt", sep = "\t", row.names = FALSE)
    }

    return(list(MET = MET, setLabels = setLabels))
  }

# Correlation plots of the module eigengenes of every class, and for every pair of classes the difference of
# the correlations and a bar plot of the preservation: 1 - |difference of the correlations / 2|, mean of each
# module. Based on plotEigengeneNetworks() from WGCNA (GPL >= 2); several arguments are not used here.
# multiME: eigengenes of each class; setLabels: names of the classes.
plotEigengeneNetworks_custom <-
  function(multiME, setLabels, letterSubPlots = FALSE, Letters = NULL,
           excludeGrey = TRUE, greyLabel = "grey", plotDendrograms = TRUE,
           plotHeatmaps = TRUE, setMargins = TRUE, marDendro = NULL,
           marHeatmap = NULL, colorLabels = TRUE, signed = TRUE, heatmapColors = NULL,
           plotAdjacency = TRUE, printAdjacency = FALSE, cex.adjacency = 0.8,
           coloredBarplot = TRUE, barplotMeans = TRUE, barplotErrors = FALSE,
           plotPreservation = "standard", zlimPreservation = c(0, 1),
           printPreservation = FALSE, cex.preservation = 0.8) {
    # ---- Check the input ----

    size <- WGCNA::checkSets(multiME, checkStructure = TRUE)
    if (!size$structureOK) {
      multiME <- WGCNA::fixDataStructure(multiME)
    }

    # blue: negative, white: no, red: positive correlation
    heatmap_cols <- rev(colorRampPalette(brewer.pal(10, "RdBu"))(256))

    nSets <- length(multiME)
    cex <- par("cex")
    par(mfrow = c(1, 1))
    par(cex = cex)

    # leave out the grey module, i.e. the features that belong to no module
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

    # ---- One plot per class and per pair of classes ----

    if (plotHeatmaps) {
      for (i.row in (1:nSets)) {
        for (i.col in (i.row:nSets)) {
          par(cex = cex)
          if (setMargins) {
            par(mar = case_when(
              !is.null(marHeatmap) ~ marHeatmap,
              colorLabels ~ c(1, 2, 3, 4) + 0.2,
              .default = c(6, 7, 3, 5) + 0.2
            ))
          }

          par(cex = 0.7)

          if (i.row == i.col) {
            # correlations between the modules in one class
            corME <- cor(multiME[[i.col]]$data, use = "p")
            corrplot::corrplot(corME,
              col = heatmap_cols, cl.cex = 0.8, tl.cex = 0.45, title = setLabels[i.col],
              cl.offset = 2, tl.offset = 0.2, mar = c(1, 2, 4, 2) + 0.01
            )
          } else {
            # difference of the correlations between two classes, scaled to the range -1 to 1
            corME1 <- cor(multiME[[i.col]]$data, use = "p")
            corME2 <- cor(multiME[[i.row]]$data, use = "p")
            cor.dif <- (corME1 - corME2) / 2

            corrplot::corrplot(cor.dif,
              col = heatmap_cols, cl.cex = 0.9, tl.cex = 0.45,
              title = paste0("Delta correlation: ", setLabels[i.row], " vs ", setLabels[i.col]),
              cl.offset = 2, tl.offset = 0.2, mar = c(1, 2, 4, 2) + 0.01
            )

            # preservation of each pair of modules; mean of all pairs (sum_dp) and of each module (means)
            dp <- 1 - abs(cor.dif)
            diag(dp) <- 0

            sum_dp <- mean(dp[upper.tri(dp)])
            means <- apply(dp, 2, sum) / (ncol(dp) - 1)
            # standard errors of the means
            if (barplotErrors) {
              errors <- sqrt((apply(dp^2, 2, sum) / (ncol(dp) - 1) - means^2) / (ncol(dp) - 2))
            } else {
              errors <- NULL
            }
            # table and bar plot of the preservation of each module
            Dmatrix <- data.frame(colnames(multiME[[i.col]]$data), means)
            colnames(Dmatrix) <- c("Module", "meanPreservationScore")

            fname <- paste0("Tables/mean_preservation_matrix_", i.row, "vs", i.col, ".txt")
            write.table(Dmatrix, file = fname, sep = "\t", row.names = FALSE)
            WGCNA::labeledBarplot(means, colnames(multiME[[i.col]]$data),
              main = paste("Preservation", " score for ", i.row, " vs ", i.col, ":", signif(sum_dp, 2)),
              ylim = c(0, 1),
              stdErrors = errors, cex.lab = cex.preservation, cex.main = cex.preservation
            )
          }
        }
      }
    }

    par(cex = cex)
  }
