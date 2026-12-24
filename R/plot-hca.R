# Heatmaps with hierarchical clustering

# Colors of the groups from the argument of a plot function: a palette name, or a vector of colors.
# The default argument lists all palettes; in this case the first one is used.
choose_plot_colors <- function(option, alphacol) {
  if (length(grep(option, pattern = "brewer.")) > 1) {
    option <- option[1]
  }
  if (length(option) == 1) {
    option <- get_hexcolors_for_palettes(color.palette = tolower(option), alpha.col = alphacol[1])
  }
  option
}

# Heatmap of a feature table (X or feature_table_file) with the groups of the samples (Y or
# class_labels_file). Chooses the colors of the samples and calls get_hca_child(), which describes
# the result.
get_hca <-
  function(feature_table_file = NA, parentoutput_dir, class_labels_file = NA, X = NA, Y = NA,
           heatmap.col.opt = "RdBu", cor.method = "spearman",
           is.data.znorm = FALSE, analysismode = "classification",
           sample.col.opt = c(
             "journal", "npg", "nejm", "jco", "lancet", "custom1", "brewer.RdYlBu", "brewer.RdBu", "brewer.PuOr",
             "brewer.PRGn", "brewer.PiYG", "brewer.BrBG", "brewer.Set2", "brewer.Paired", "brewer.Dark2", "brewer.YlGnBu", "brewer.YlGn",
             "brewer.YlOrRd", "brewer.YlOrBr", "brewer.PuBuGn", "brewer.PuRd", "brewer.PuBu", "brewer.OrRd", "brewer.GnBu", "brewer.BuPu",
             "brewer.BuGn", "brewer.blues", "black", "grey65", "terrain", "rainbow", "heat", "topo"
           ),
           plots.width = 8, plots.height = 8, plots.res = 600, plots.type = "cairo", alphacol = 1, hca_type = "two-way",
           newdevice = FALSE, input.type = "intensity", mainlab = "", cexRow = 0.5, cexCol = 0.5,
           plot.bycluster = FALSE, color.rows = TRUE,
           similarity.matrix = "correlation", deepsplit = 4, minclustsize = 2, mergeCutHeight = 0.05,
           num_nodes = 2, alphabetical.order = FALSE,
           pairedanalysis = FALSE, cutree.method = c("dynamic", "default"), study.design = c(
             "multiclass", "onewayanova", "twowayanova", "onewayanovarepeat",
             "twowayanovarepeat"
           ), labRow.value = FALSE,
           labCol.value = FALSE, power_val = 6, row.col.opt = "journal", show.silhouette = FALSE, cexLegend = 0.7,
           ylab_text = "", xlab_text = "") {
    check_method_packages(similarity.matrix = similarity.matrix[1])
    sample.col.opt <- choose_plot_colors(sample.col.opt, alphacol)

    get_hca_child(
      X = X, Y = Y, feature_table_file = feature_table_file, parentoutput_dir = parentoutput_dir,
      class_labels_file = class_labels_file, heatmap.col.opt = heatmap.col.opt, cor.method = cor.method,
      is.data.znorm = is.data.znorm, analysismode = analysismode, sample.col.opt = sample.col.opt,
      plots.width = plots.width, plots.height = plots.height, plots.res = plots.res, plots.type = plots.type,
      alphacol = alphacol, hca_type = hca_type, newdevice = newdevice, input.type = input.type, mainlab = mainlab,
      cexRow = cexRow, cexCol = cexCol, plot.bycluster = plot.bycluster, color.rows = color.rows,
      similarity.matrix = similarity.matrix, deepsplit = deepsplit, minclustsize = minclustsize,
      mergeCutHeight = mergeCutHeight, num_nodes = num_nodes, alphabetical.order = alphabetical.order,
      pairedanalysis = pairedanalysis, cutree.method = cutree.method[1], study.design = study.design,
      labRow.value = labRow.value, labCol.value = labCol.value, power_val = power_val, row.col.opt = row.col.opt,
      show.silhouette = show.silhouette, cexLegend = cexLegend, ylab_text = ylab_text, xlab_text = xlab_text
    )
  }

# Hierarchical clustering with the topological overlap matrix (TOM) of WGCNA. The dendrogram is
# drawn in a pdf file. Returns the tree and the distances (1 - TOM).
cluster_by_overlap <- function(simmat, power, file) {
  ADJdataOne <- WGCNA::adjacency.fromSimilarity(similarity = simmat, power = power)
  TOM <- WGCNA::TOMsimilarity(ADJdataOne, TOMType = "signed")

  # do not rename: the name of this variable is the label of the x axis in the pdf file
  dissTOMCormat <- 1 - TOM
  tree <- fastcluster::hclust(as.dist(dissTOMCormat), method = "complete")

  pdf(file)
  plot(tree, labels = F, main = "Dendrogram")
  dev.off()
  list(tree = tree, distances = dissTOMCormat)
}

# Clusters features and samples and draws a heatmap. hca_type:
#   "two-way":                                 cluster features and samples
#   "one-way", "oneway_features", "features":  cluster only the features
#   "samples", "oneway_samples":               cluster only the samples
#   other values:                              heatmap without clustering
# Tables with the clusters are written to the folder "Tables". Returns a list with the heatmap
# object, the clusters, the mean silhouette widths and the adjusted Rand index (agreement between
# groups and clusters of the samples).
get_hca_child <-
  function(feature_table_file, parentoutput_dir, class_labels_file, X = NA, Y = NA, heatmap.col.opt = "RdBu",
           cor.method = "spearman", is.data.znorm = FALSE, analysismode = "classification",
           sample.col.opt = "rainbow", plots.width = 8, plots.height = 8, plots.res = 600, plots.type = "cairo", alphacol = 0.3,
           hca_type, newdevice = FALSE, input.type = "intensity", mainlab = "", cexRow = 0.5, cexCol = 0.5,
           plot.bycluster = FALSE, color.rows = FALSE, similarity.matrix = "correlation", deepsplit = 2,
           minclustsize = 10, mergeCutHeight = 0.1,
           num_nodes = 2, alphabetical.order = FALSE, pairedanalysis = FALSE, cutree.method = "halfheight",
           study.design = "multiclass", labRow.value = FALSE,
           labCol.value = FALSE, power_val = 6, row.col.opt = "journal", show.silhouette = FALSE, cexLegend = 0.7,
           ylab_text = "", xlab_text = "") {
    analysistype <- study.design[1]

    # ---- Feature table ----

    if (typeof(X) == "logical") {
      data_matrix <- read.table(feature_table_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
    } else {
      data_matrix <- X
    }

    # columns 1 and 2 become mz and time; the names of the features become the row names
    features <- split_name_column(data_matrix)
    data_matrix <- features$table
    if (!is.null(features$mapping)) {
      rownames(data_matrix) <- features$mapping$Name
    }

    dir.create(parentoutput_dir, showWarnings = FALSE)
    setwd(parentoutput_dir)
    suppressWarnings(dir.create("Tables", showWarnings = FALSE))

    # intensities: features in rows, samples in columns
    data_m <- as.matrix(data_matrix[, -c(1:2)])
    rownames(data_m) <- rownames(data_matrix)

    # labels of the heatmap; NA: no labels
    labRow.value <- if (labRow.value == TRUE) rownames(data_m) else NA
    labCol.value <- if (labCol.value == TRUE) colnames(data_m) else NA
    hca.show.legend <- !is_missing(cexLegend)

    # ---- Groups of the samples ----

    if (typeof(Y) != "logical") {
      classlabels <- Y
    } else if (!is_missing(class_labels_file)) {
      classlabels <- read.table(class_labels_file, sep = "\t", header = TRUE)
    } else {
      # no class labels: all samples are in one group
      classlabels <- rep("classA", dim(data_m)[2])
      classlabels <- cbind(classlabels, classlabels)
    }

    if (analysistype %in% c("twowayrepeat", "2wayrepeat", "onewayrepeat", "1wayrepeat")) {
      pairedanalysis <- TRUE
    }

    # repeated measurements: column 2 has the subject IDs
    if (dim(classlabels)[2] > 2 && pairedanalysis == TRUE) {
      classlabels <- classlabels[, -c(2)]
    }

    # two-way designs: a group is a combination of the levels of both factors, e.g. "A:B"
    two_factors <- dim(classlabels)[2] > 2 &&
      analysistype %in% c("twowayrepeat", "2wayrepeat", "twoway", "2way", "twowayanova", "twowayanovarepeat")
    classgroup <- if (two_factors) paste0(classlabels[, 2], ":", classlabels[, 3]) else classlabels[, 2]
    classlabels[, 2] <- classgroup
    names(classgroup) <- classlabels[, 1]

    # keeps the class order same as in the input file; avoids arrangement by alphabetical order
    if (alphabetical.order == FALSE) {
      classlabels[, 2] <- factor_in_order(classlabels[, 2])
    }

    class_labels_levels <- levels(as.factor(classlabels[, 2]))
    ordered_labels <- classlabels[, 2]

    # ---- Colors of the samples and of the heatmap ----

    col_vec <- palette_colors(sample.col.opt, n_colors = length(class_labels_levels), alphacol = alphacol, custom = "ramp")

    # the color bar with the groups is only drawn for classification
    col_samples <- analysismode == "classification"
    if (col_samples) {
      patientcolors <- rep("green", nrow(classlabels))
      classlabels <- as.data.frame(classlabels)
      for (c in 1:length(class_labels_levels)) {
        patientcolors[which(ordered_labels == class_labels_levels[c])] <- col_vec[c]
      }
    }

    heatmap_cols <- heatmap_palette(heatmap.col.opt)

    # ---- Clustering of features and samples ----

    # Clusters of a tree with the dynamic tree cut; clusters of variables (columns of `variables`)
    # with similar profiles are merged. The clusters are kept if merging is not possible.
    find_clusters <- function(tree, distances, variables, pamStage = FALSE) {
      clusters <- cutreeDynamic(tree,
        distM = distances, deepSplit = deepsplit, method = "hybrid", minClusterSize = minclustsize,
        pamRespectsDendro = FALSE, pamStage = pamStage, verbose = 0
      )
      merged <- try(merge_close_clusters(variables, clusters, mergeCutHeight), silent = TRUE)
      if (is(merged, "try-error")) clusters else merged
    }

    # hr, mycl_metabs, s2.metab: tree, clusters and silhouette widths of the features (rows)
    # hc, mycl_samples, s1.samp: the same for the samples (columns)
    if (input.type == "intensity") {
      if (similarity.matrix == "TOM") {
        # features
        simmat <- cor(t(data_m), method = cor.method, use = "p")
        write.table(simmat, file = "Tables/pairwisecorrelation_selectedfeatures.txt", sep = "\t", row.names = TRUE)

        # soft threshold of WGCNA (power of the correlations); 6 if it can not be estimated
        if (is_missing(power_val)) {
          powers <- c(c(1:10), seq(from = 12, to = 20, by = 2))
          sft <- try(
            WGCNA::pickSoftThreshold.fromSimilarity(similarity = simmat, powerVector = powers, verbose = 0),
            silent = TRUE
          )
          power_val <- if (is(sft, "try-error")) NA else sft$powerEstimate
          if (is_missing(power_val)) {
            power_val <- 6
          }
        }

        overlap <- cluster_by_overlap(simmat, power_val, "metabplot.pdf")
        hr <- overlap$tree
        mycl_metabs <- find_clusters(hr, overlap$distances, t(data_m), pamStage = TRUE)
        s2.metab <- silhouette(mycl_metabs, dmatrix = overlap$distances)

        # samples
        simmat <- cor((data_m), method = cor.method, use = "p")
        write.table(simmat, file = "Tables/pairwisecorrelation_samples.txt", sep = "\t", row.names = TRUE)

        overlap <- cluster_by_overlap(simmat, power_val, "sampleplot.pdf")
        hc <- overlap$tree
        mycl_samples <- find_clusters(hc, overlap$distances, data_m)
        s1.samp <- silhouette(mycl_samples, dmatrix = overlap$distances)
      } else {
        # distance = 1 - correlation, for samples (c: columns) and features (r: rows)
        simmat <- cor(data_m, method = cor.method, use = "pairwise.complete.obs")
        distc_m <- 1 - simmat
        write.table(simmat, file = "Tables/pairwisecorrelation_samples.txt", sep = "\t", row.names = TRUE)

        simmat <- cor(t(data_m), method = cor.method, use = "pairwise.complete.obs")
        distr_m <- 1 - simmat
        write.table(simmat, file = "Tables/pairwisecorrelation_selectedfeatures.txt", sep = "\t", row.names = TRUE)

        distc <- as.dist(distc_m)
        distr <- as.dist(distr_m)

        if (cutree.method == "dynamic") {
          hc <- fastcluster::hclust(distc, method = "complete")
          mycl_samples <- find_clusters(hc, distc_m, data_m)
          names(mycl_samples) <- hc$labels

          hr <- fastcluster::hclust(distr, method = "complete")
          mycl_metabs <- find_clusters(hr, distr_m, t(data_m))
          names(mycl_metabs) <- hr$labels
        } else {
          # cut the trees at half of their height
          hc <- try(hclust(distc), silent = TRUE)
          hr <- try(hclust(distr), silent = TRUE)
          mycl_samples <- cutree(hc, h = max(hc$height) / 2)
          mycl_metabs <- cutree(hr, h = max(hr$height) / 2)
        }

        s1.samp <- silhouette(mycl_samples, distc)
        s2.metab <- silhouette(mycl_metabs, distr)
      }
    } else {
      # the table already has correlations, with the same variables in the rows and columns
      if (nrow(data_m) != ncol(data_m)) {
        stop("With input.type = \"correlation\", the table has to have the same number of rows and columns.")
      }
      distances <- as.dist(1 - data_m)
      hc <- hr <- hclust(distances)
      mycl_samples <- mycl_metabs <- cutree(hc, h = max(hc$height) / 2)
      s1.samp <- s2.metab <- silhouette(mycl_samples, distances)
    }

    # ---- Quality of the clusters ----

    # mean silhouette width; it is missing (NA) if there is only one cluster
    if (!is_missing(s1.samp)) {
      s1.samp <- round(mean(s1.samp[, 3], na.rm = TRUE), 2)
    }
    if (!is_missing(s2.metab)) {
      s2.metab <- try(round(mean(s2.metab[, 3], na.rm = TRUE), 2), silent = TRUE)
    }

    # agreement between the groups and the clusters of the samples
    classgroup <- as.data.frame(classgroup)
    colnames(classgroup) <- "factor_levels"
    ari_val <- try(round(adjusted_rand_index(classgroup[, 1], mycl_samples), 2), silent = TRUE)

    if (is(hr, "try-error") || is(hc, "try-error")) {
      print("Hierarchical clustering can not be performed. ")
    } else {
      # ---- Heatmap ----

      # Heatmap with the legend of the groups on the right side. Row_tree and col_tree are
      # dendrograms, or NULL to keep the order of the table. row_colors are the colors of the
      # feature clusters, or NA.
      draw_heatmap <- function(row_tree, col_tree, dendrogram, row_colors = NA) {
        # keep 10% of the width for the legend
        par(omd = c(0, 0.9, 0, 1), cex.main = 0.7)

        # the color bars are left out if there are no colors
        side_colors <- list()
        if (!is_missing(row_colors)) side_colors$RowSideColors <- row_colors
        if (col_samples) side_colors$ColSideColors <- patientcolors

        settings <- list(
          x = data_m, Rowv = row_tree, Colv = col_tree, dendrogram = dendrogram, col = heatmap_cols,
          scale = if (is.data.znorm == FALSE && input.type == "intensity") "row" else "none",
          key = TRUE, symkey = FALSE, density.info = "none", trace = "none", cexRow = cexRow, cexCol = cexCol,
          xlab = xlab_text, ylab = ylab_text, main = "", labRow = labRow.value, labCol = labCol.value, cex.main = 0.8
        )
        h73 <- do.call("heatmap.2", c(settings, side_colors))

        if (hca.show.legend) {
          legend(par("usr")[2], par("usr")[4],
            bty = "n", xpd = NA, class_labels_levels, col = col_vec, pch = rep(19, length(col_vec)),
            pt.cex = 0.8, title = "Class", cex = cexLegend
          )
        }
        h73
      }

      # Colors of the clusters of features or samples
      get_cluster_colors <- function(clusters) {
        cluster_palette(row.col.opt,
          n_colors = length(unique(clusters)), alphacol = alphacol, n_groups = length(class_labels_levels)
        )
      }

      if (newdevice == TRUE) {
        png("heatmap.png", width = plots.width, height = plots.height, res = plots.res, type = plots.type, units = "in")
      }

      if (hca_type == "two-way") {
        # clusters of features and samples
        rowcolors <- NA
        if (color.rows == TRUE) {
          # no color bar for 100 or more clusters
          if (length(unique(mycl_metabs)) < 100) {
            bar_colors <- cluster_colors(length(mycl_metabs))
            bar_colors <- bar_colors[!grepl("white$|^ivory|^black", bar_colors)]

            # features that are in no cluster have the label 0
            if (min(as.numeric(mycl_metabs), na.rm = TRUE) == 0) {
              rowcolors <- bar_colors[as.numeric(mycl_metabs) + 1]
            } else {
              rowcolors <- bar_colors[as.numeric(mycl_metabs)]
            }
          }
        }

        # color the samples by cluster instead of by group
        if (plot.bycluster == TRUE) {
          patientcolors <- get_cluster_colors(mycl_samples)[as.numeric(mycl_samples)]
        }

        h73 <- draw_heatmap(as.dendrogram(hr), as.dendrogram(hc), "both", rowcolors)
      } else if (hca_type %in% c("one-way", "oneway_features", "features")) {
        # clusters of features; the samples keep their order
        # features that are in no cluster have the label 0
        first_label <- min(as.numeric(mycl_metabs), na.rm = TRUE)
        color_number <- as.numeric(mycl_metabs) + if (first_label == 0) 1 else 0
        rowcolors <- if (color.rows == TRUE) get_cluster_colors(mycl_metabs)[color_number] else NA
        h73 <- draw_heatmap(as.dendrogram(hr), NULL, "row", rowcolors)
        mycl_samples <- seq(1, dim(data_m)[2])
      } else if (hca_type %in% c("samples", "oneway_samples")) {
        # clusters of samples; the features keep their order
        h73 <- draw_heatmap(NULL, as.dendrogram(hc), "column")
        mycl_metabs <- seq(1, dim(data_m)[1])
      } else {
        # only plot heatmap; no clustering
        h73 <- draw_heatmap(NULL, NULL, "none")
        mycl_samples <- seq(1, dim(data_m)[2])
        mycl_metabs <- seq(1, dim(data_m)[1])
      }

      if (newdevice == TRUE) {
        try(dev.off(), silent = TRUE)
      }

      # ---- Tables with the clusters ----

      # intensities in the order of the heatmap, with the cluster of each feature
      row_order <- rev(h73$rowInd)
      ord_data <- cbind(mycl_metabs[row_order], data_matrix[row_order, c(1:2)], data_m[row_order, h73$colInd])
      colnames(ord_data)[1] <- "mz_cluster_label"
      write.table(ord_data,
        file = paste0("Tables/Clustering_based_sorted_intensity_using_", mainlab, "features.txt"),
        sep = "\t", row.names = FALSE
      )

      # class labels and clusters of the samples, in the order of the heatmap
      sample_clust_num <- mycl_samples[h73$colInd]
      sample_names <- classlabels[h73$colInd, 1]
      sample_labels <- classlabels[match(sample_names, classlabels[, 1]), ]
      sample_table <- as.data.frame(cbind(sample_names, sample_labels, sample_clust_num))
      sample_table <- sample_table[, -c(1)]

      # regression: bar plot of the numeric outcome in the order of the heatmap
      if (analysismode == "regression") {
        outcome <- apply(as.data.frame(sample_table), 2, as.numeric)
        outcome <- as.vector(outcome[, 2])
        names(outcome) <- as.character(sample_table[, 1])

        if (newdevice == TRUE) {
          png("Figures/Barplot_dependent_variable_ordered_by_HCA.png",
            width = plots.width, height = plots.height, res = plots.res, type = plots.type, units = "in"
          )
        }

        barplot(outcome,
          col = "brown", ylab = "Y", cex.axis = 0.5, cex.names = 0.5,
          main = "Dependent variable levels in samples; \n ordered based on hierarchical clustering"
        )

        if (newdevice == TRUE) {
          try(dev.off(), silent = TRUE)
        }
      }

      write.table(sample_table,
        file = paste0("Tables/Sample_clusterlabels_using_", mainlab, "features.txt"),
        sep = "\t", row.names = FALSE
      )

      # clusters of the features, in the order of the heatmap (column "x")
      write.table(mycl_metabs[row_order],
        file = paste0("Tables/Metabolite_clusterlabels_for_", mainlab, "features.txt"),
        sep = "\t", row.names = TRUE
      )
    }

    return(list(
      "h73" = h73, "classgroup" = classgroup, "Silhouette.sample" = s1.samp, "Silhouette.feature" = s2.metab,
      "adj.rand.index" = ari_val, "metab.clusters" = mycl_metabs, "metab.samples" = mycl_samples
    ))
  }
