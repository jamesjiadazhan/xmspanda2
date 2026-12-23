# Correlation plots

# Mean pairwise Pearson correlation of the samples (biological replicates) in each group, with 95%
# confidence interval. Input: feature table (X or feature_table_file) and class labels with two
# factors (Y or class_labels_file). Writes the table myData_sum_cor.txt and the pdf file <filename>.pdf.
get_biorep.cor.plots <-
  function(X = NA, Y = NA, feature_table_file = NA, parentoutput_dir = NA,
           class_labels_file = NA, alphacol = 0.3, col_vec = NA, pairedanalysis = FALSE,
           point.cex.val = 4, legendlocation = "topright", pca.ellipse = TRUE,
           ellipse.conf.level = 0.95, filename = "QC_Correlation.Intragroup.Replicates", newdevice = TRUE,
           lineplot.col.opt = c("grey57"), ylabel = "Intensity", error.bar = TRUE,
           cex.plots = 0.8,
           lineplot.lty.option = c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash"),
           timeseries.lineplots = FALSE, name = NA, study.design = "oneway",
           alphabetical.order = TRUE, output.format = "pdf", multiple.figures.perpanel = TRUE) {
    analysistype <- study.design

    # ---- Read the feature table and the class labels ----

    if (is_missing(parentoutput_dir)) {
      parentoutput_dir <- getwd()
    }
    if (typeof(X) == "logical") {
      data_matrix <- read.table(feature_table_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
    } else {
      data_matrix <- X
    }
    if (typeof(Y) == "logical") {
      classlabels_orig <- read.table(class_labels_file, sep = "\t", header = TRUE)
    } else {
      classlabels_orig <- Y
    }

    data_matrix <- split_name_column(data_matrix)$table

    par(mfrow = c(1, 1), family = "sans", cex = cex.plots)
    dir.create(parentoutput_dir, showWarnings = FALSE)
    setwd(parentoutput_dir)

    # intensities: features in rows, samples in columns; features without names are called "mz_time"
    data_m <- as.matrix(data_matrix[, -c(1:2)])
    if (is_missing(name[1])) {
      rownames(data_m) <- paste(data_matrix[, 1], data_matrix[, 2], sep = "_")
    } else {
      rownames(data_m) <- name
    }

    # ---- Groups of the samples ----

    # two-way designs: a group is a combination of the levels of both factors, e.g. "A:B"
    if (dim(classlabels_orig)[2] > 2 && analysistype %in% c("twoway", "twowayrepeat", "twowayanova")) {
      classgroup <- paste0(classlabels_orig[, 2], ":", classlabels_orig[, 3])
    } else {
      classgroup <- classlabels_orig[, 2]
    }

    # ---- First page: explanation ----

    if (newdevice == TRUE) {
      pdf(paste0("", filename, ".pdf"))
    }

    plot(0:10, type = "n", xaxt = "n", yaxt = "n", bty = "n", xlab = "", ylab = "")
    text(5, 8, paste0(
      "This PDF includes QC plots to evaluate intra-group heterogeneity\n based on the mean pairwise Pearson ",
      "correlation between \nthe biological replicates in each group.\n\n\n Note: Wider error bars indicate higher ",
      "intra-group heterogeneity."
    ), cex = 0.9, font = 2)

    # The colors are not used here, but the call has to stay: with more than 28 groups, the "journal"
    # palette draws random numbers, and later random numbers would change.
    if (!is_missing(lineplot.col.opt)) {
      palette_colors(lineplot.col.opt,
        n_colors = length(levels(as.factor(classlabels_orig[, 2]))), alphacol = alphacol, custom = "ramp",
        n_groups = length(levels(as.factor(classgroup)))
      )
    }

    # NOTE: nothing is plotted for class labels with only one factor (two columns); in this case the
    # pdf file is not closed. Kept as in the original package.
    if (dim(data_m)[1] >= 1) {
      if (dim(classlabels_orig)[2] > 2) {
        # ---- Correlation between the samples ----

        # one row per sample: group, factor 1, factor 2, and the intensities of all features
        myData <- cbind(
          classgroup, as.data.frame(classlabels_orig[, 2]), as.data.frame(classlabels_orig[, 3]),
          t(data_m)
        )
        myData <- as.data.frame(myData)

        if (alphabetical.order == FALSE) {
          myData[, 2] <- factor_in_order(myData[, 2])
          myData[, 3] <- factor_in_order(myData[, 3])
        }

        # the correlation of a sample with itself is not used
        c1 <- cor(t(myData[, -c(1:3)]), use = "pairwise.complete.obs")
        diag(c1) <- NA

        # ---- Mean correlation in each group ----

        levels_groups <- levels(as.factor(myData[, 1]))
        myData_sum_cor <- lapply(levels_groups, function(g) {
          samples <- which(myData[, 1] == g)
          x <- as.numeric(as.character(c1[samples, samples]))

          se_val <- round(sd(x, na.rm = TRUE) / sqrt(length(x)), 2)
          mean_val <- round(mean(x, na.rm = TRUE), 2)
          upper.conf.limit <- mean_val + 1.96 * se_val
          lower.conf.limit <- mean_val - 1.96 * se_val

          # table with one row; the names of the vector become the column names
          y <- as.data.frame(c(
            group = g, mean.Pearson.cor = mean_val,
            sd.Pearson.cor = round(sd(x, na.rm = TRUE), 2), n = length(samples), se.Pearson.cor = se_val,
            lower.conf.limit = lower.conf.limit,
            upper.conf.limit = upper.conf.limit,
            width.conf.interval = round(upper.conf.limit - lower.conf.limit, 2)
          ))
          colnames(y) <- NULL
          return(t(y))
        })
        myData_sum_cor <- as.data.frame(bind_results(myData_sum_cor))
        write.table(myData_sum_cor, file = "myData_sum_cor.txt", sep = "\t")

        # numbers for the plot (all columns of the table are text)
        for (column in c("mean.Pearson.cor", "lower.conf.limit", "upper.conf.limit")) {
          myData_sum_cor[[column]] <- as.numeric(as.character(myData_sum_cor[[column]]))
        }

        # split the name of the group, e.g. "A:B", into "A" (group_num) and "B" (Factor2)
        group_num <- gsub(myData_sum_cor$group, pattern = ":[a-z|A-Z|0-9|_|-]*", replacement = "")
        myData_sum_cor <- cbind(myData_sum_cor, group_num)
        Factor2 <- gsub(myData_sum_cor$group, pattern = "[a-z|A-Z|0-9|-|_]*:", replacement = "")
        myData_sum_cor <- cbind(myData_sum_cor, Factor2)

        # ---- Plot: one panel per level of factor 1 ----

        plot_sample_cor <- ggplot(myData_sum_cor, aes(y = mean.Pearson.cor, x = Factor2, color = Factor2)) +
          geom_point() +
          facet_wrap(~group_num, scales = "free_x") +
          geom_errorbar(aes(ymin = lower.conf.limit, ymax = upper.conf.limit)) +
          theme_axis_lines(cex.plots, line_width = 1) +
          theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
          scale_y_continuous(
            name = "mean Pearson correlation\nbetween biological replicates in each group",
            breaks = pretty_axis_breaks(10)
          )

        print(plot_sample_cor)
        if (newdevice == TRUE) {
          try(dev.off())
        }
      }
    }
  }

# Heatmap of a correlation matrix, with clustering but without dendrograms
draw_correlation_heatmap <- function(cor1, main) {
  heatmap.2(cor1,
    col = brewer.pal(11, "RdBu"), Rowv = TRUE, Colv = TRUE, dendrogram = "none", scale = "none", key = TRUE,
    symkey = FALSE, density.info = "none", trace = "none", main = main, cexRow = 0.5, cexCol = 0.5, cex.main = 0.7
  )
}

# Heatmap of the pairwise correlations between all features. data_matrix: mz, time and the samples.
# Correlations below abs.cor.thresh, or with a p-value or q-value above the thresholds, are set to 0.
# Returns the correlation matrix, which is also saved without thresholds in corres.Rda.
plot.pairwise.correlation <-
  function(data_matrix, newdevice = FALSE, abs.cor.thresh = 0.4, pvalue.thresh = 0.05, cor.fdrthresh = 0.2,
           cex.plots = 0.7, output.device.type = "pdf", plots.width = 8, plots.height = 8, plots.res = 600,
           plots.type = "cairo", Y = NA, cor.method = "spearman") {
    goodfeats_temp <- data_matrix

    # NOTE: the file types are exchanged ("pdf" opens a png file), and the file is not closed here.
    # Kept as in the original package.
    if (newdevice == TRUE) {
      if (output.device.type != "pdf") {
        try(dev.off(), silent = TRUE)
        pdf("Pairwise.correlation.plots.pdf", width = plots.width, height = plots.height)
      } else {
        png("Pairwise.correlation.plots.png",
          width = plots.width, height = plots.height, res = plots.res, type = plots.type, units = "in"
        )
      }
    }

    par(mfrow = c(1, 1), family = "sans", cex = cex.plots, cex.main = 0.7)

    cor1 <- cor(t(goodfeats_temp[, -c(1:2)]), method = cor.method)
    save(cor1, abs.cor.thresh, pvalue.thresh, cor.fdrthresh, file = "corres.Rda")

    # ---- Set correlations that are weak or not significant to 0 ----

    if (!is_missing(abs.cor.thresh)) {
      cor1[(abs(cor1) < abs.cor.thresh)] <- 0
    }

    # the thresholds are applied to the upper triangle, which is then copied to the lower triangle
    newnet <- cor1
    if (!is_missing(pvalue.thresh)) {
      corpval1 <- apply(cor1, 2, function(x, goodfeats_temp) {
        cor_pvalue(x, n = ncol(goodfeats_temp[, -c(1:2)]))
      }, goodfeats_temp = goodfeats_temp)

      if (!is_missing(cor.fdrthresh)) {
        qval <- correlation_qvalues(cor1[upper.tri(cor1)], corpval1[upper.tri(corpval1)])
        newnet[upper.tri(newnet)][qval > cor.fdrthresh] <- 0
      }

      newnet[upper.tri(newnet)][as.vector(corpval1[upper.tri(corpval1)]) > pvalue.thresh] <- 0
    }
    newnet[lower.tri(newnet)] <- t(newnet)[lower.tri(newnet)]
    cor1 <- as.matrix(newnet)

    # ---- Heatmap ----

    cor_range <- round(range(cor1[upper.tri(cor1, diag = FALSE)], na.rm = TRUE), 2)
    mainlab1 <- paste0("Pairwise correlations between features\n correlation range: ", cor_range[1], " to ", cor_range[2])

    # features without variation have no correlation
    cor1[is.na(cor1)] <- 0
    draw_correlation_heatmap(cor1, mainlab1)

    return(cor1)
  }

# Heatmap and bubble plot of the correlations between two sets of features (data_matrix: rows,
# data_matrixB: columns). Both tables need the same columns: Name and/or mz and time, and the samples.
# Correlations below the thresholds are set to 0. Returns the correlation matrix (cor.matrix) and the
# same values in long format (link.matrix).
plot.pairwise.correlation.bipartite <-
  function(data_matrix, data_matrixB, newdevice = TRUE, abs.cor.thresh = 0.4, pvalue.thresh = 0.05,
           cor.fdrthresh = 0.2, cex.plots = 0.7, output.device.type = "pdf", plots.width = 8,
           plots.height = 8, plots.res = 600, plots.type = "cairo", cor.method = "spearman",
           do.clustering = TRUE) {
    # ---- Columns that are not intensities (col_ind_rm) ----

    cnames <- tolower(colnames(data_matrixB))
    check_names <- grep(cnames, pattern = "^name$")
    mz_column <- grep(cnames, pattern = "^mz$")
    time_column <- grep(cnames, pattern = "^time$")

    if (length(check_names) > 0) {
      if (check_names == 1) {
        rownames(data_matrix) <- data_matrix$Name
        rownames(data_matrixB) <- data_matrixB$Name

        if (length(mz_column) < 1 && length(time_column) < 1) {
          check_ind <- check_names
          col_ind_rm <- c(check_ind)
        } else if (length(mz_column) > 0 && length(time_column) > 0) {
          # NOTE: check_ind is not defined here, so tables with Name, mz and time stop with an error.
          # Kept as in the original package.
          col_ind_rm <- c(check_ind, mz_column, time_column)
        }
      }
    } else {
      if (!identical(cnames[1:2], c("mz", "time"))) {
        stop(
          "Invalid feature table format. The format should be either Name in column A or mz and time in columns A and B. ",
          "Please check example files."
        )
      }
      col_ind_rm <- c(mz_column, time_column)
    }

    goodfeats_temp <- rbind(data_matrix, data_matrixB)
    print(newdevice)
    print(output.device.type)

    if (newdevice == TRUE) {
      if (output.device.type == "pdf") {
        try(dev.off(), silent = TRUE)
        pdf("Pairwise.correlation.plots.pdf", width = plots.width, height = plots.height)
      } else {
        png("Pairwise.correlation.plots.png",
          width = plots.width, height = plots.height, res = plots.res, type = plots.type, units = "in"
        )
      }
    }

    par(mfrow = c(1, 1), family = "sans", cex = cex.plots, cex.main = 0.7)

    # ---- Correlations between the two sets ----

    # keep only the part of the matrix with set A in the rows and set B in the columns
    cor1 <- cor(t(goodfeats_temp[, -c(col_ind_rm)]), method = cor.method)
    cor1 <- cor1[1:nrow(data_matrix), (nrow(data_matrix) + 1):(nrow(data_matrix) + nrow(data_matrixB))]

    corpval1 <- apply(cor1, 2, function(x) {
      cor_pvalue(x, n = ncol(goodfeats_temp[, -c(col_ind_rm)]))
    })

    # set correlations that are weak or not significant to 0
    cor1[(abs(cor1) < abs.cor.thresh)] <- 0
    if (!is_missing(cor.fdrthresh)) {
      qval <- correlation_qvalues(cor1, corpval1)
      cor1[qval > cor.fdrthresh] <- 0
      cor1[as.vector(corpval1) > pvalue.thresh] <- 0
      cor1 <- as.matrix(cor1)
    }

    # long format: one row per pair of features
    correlations_melted <- na.omit(melt_matrix(cor1, value.name = "correlationCoef"))
    colnames(correlations_melted) <- c("from", "to", "weight")

    # ---- Heatmap and bubble plot ----

    cor_range <- round(range(cor1, na.rm = TRUE), 2)
    mainlab1 <- paste0("Pairwise correlation of variables \n correlation range: ", cor_range[1], " to ", cor_range[2])

    clustering <- do.clustering == TRUE
    heatmap.2(cor1,
      col = rev(brewer.pal(11, "RdBu")), Rowv = clustering, Colv = clustering,
      dendrogram = if (clustering) "both" else "none", scale = "none", key = TRUE, symkey = FALSE,
      density.info = "none", trace = "none", main = mainlab1, cexRow = 0.5, cexCol = 0.5, cex.main = 0.7,
      xlab = "Dataset B", ylab = "Dataset A"
    )

    correlations_melted$from <- factor_in_order(correlations_melted$from)
    correlations_melted$to <- factor_in_order(correlations_melted$to)
    p <- get_bubbleplot(correlations_melted[, c(2, 1, 3)], statistic.type = "correlation", newdevice = FALSE, reverse.yaxis = TRUE)
    print(p)

    if (newdevice == TRUE) {
      try(dev.off(), silent = TRUE)
    }
    return(list("cor.matrix" = cor1, "link.matrix" = correlations_melted))
  }

# Heatmap of the correlations between the samples of one group. X: features in rows, samples in
# columns. Correlations that are weak or not significant are set to 0.
plot_sample_correlation_child <-
  function(X, abs.cor.thresh = 0.4, pvalue.thresh = 0.05, cor.fdrthresh = 0.2, groupname = "", cor.method = "spearman") {
    cor1 <- cor(X, method = cor.method)

    if (!is_missing(abs.cor.thresh)) {
      cor1[(abs(cor1) < abs.cor.thresh)] <- 0
    }

    # p-values of the correlations
    get_pvalues <- function() {
      apply(cor1, 2, function(x) cor_pvalue(x, n = ncol(X)))
    }

    # the thresholds are applied to the upper triangle, which is then copied to the lower triangle
    newnet <- cor1
    if (!is_missing(cor.fdrthresh)) {
      pval <- get_pvalues()
      qval <- correlation_qvalues(cor1[upper.tri(cor1)], pval[upper.tri(pval)])
      newnet[upper.tri(newnet)][qval > cor.fdrthresh] <- 0
    }
    if (!is_missing(pvalue.thresh)) {
      pval <- get_pvalues()
      newnet[upper.tri(newnet)][as.vector(pval[upper.tri(pval)]) > pvalue.thresh] <- 0
    }
    newnet[lower.tri(newnet)] <- t(newnet)[lower.tri(newnet)]
    cor1 <- as.matrix(newnet)

    cor_range <- round(range(cor1[upper.tri(cor1, diag = FALSE)], na.rm = TRUE), 2)
    mainlab1 <- paste0(
      "Pairwise correlations between ", groupname, " samples\n correlation range: ", cor_range[1], " to ", cor_range[2]
    )

    # samples without variation have no correlation
    cor1[is.na(cor1)] <- 0
    draw_correlation_heatmap(cor1, mainlab1)
  }
