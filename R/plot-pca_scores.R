# Score distributions of the principal components

# PCA of a feature table (X or feature_table_file) and plots of the scores by group (Y or
# class_labels_file). Chooses the colors and calls get_pcascoredistplots_child(). Returns the PCA result.
get_pcascoredistplots <-
  function(X = NA, Y = NA, feature_table_file, parentoutput_dir, class_labels_file,
           sample.col.opt = c(
             "journal", "npg", "nejm", "jco", "lancet", "custom1", "brewer.RdYlBu", "brewer.RdBu", "brewer.PuOr",
             "brewer.PRGn", "brewer.PiYG", "brewer.BrBG", "brewer.Set2", "brewer.Paired", "brewer.Dark2", "brewer.YlGnBu", "brewer.YlGn",
             "brewer.YlOrRd", "brewer.YlOrBr", "brewer.PuBuGn", "brewer.PuRd", "brewer.PuBu", "brewer.OrRd", "brewer.GnBu", "brewer.BuPu",
             "brewer.BuGn", "brewer.blues", "black", "grey65", "terrain", "rainbow", "heat", "topo"
           ),
           plots.width = 2000, plots.height = 2000, plots.res = 300,
           alphacol = 0.3, col_vec = NA, pairedanalysis = FALSE, pca.cex.val = 3,
           legendlocation = "topright", pca.ellipse = FALSE, ellipse.conf.level = 0.95,
           filename = "all", paireddesign = NA, error.bar = TRUE, lineplot.col.opt = "black",
           lineplot.lty.option = c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash"),
           newdevice = FALSE, timeseries.lineplots = FALSE, alphabetical.order = FALSE, pcascale = TRUE,
           pcacenter = TRUE, study.design = "oneway", lme.modeltype = "RI", cex.plots = 0.8,
           ypos.adj.factor = 0.5, ...) {
    sample.col.opt <- choose_plot_colors(sample.col.opt, alphacol)

    # the line plots have the same colors as the samples; the argument lineplot.col.opt is not used
    get_pcascoredistplots_child(
      X = X, Y = Y, feature_table_file = feature_table_file, parentoutput_dir = parentoutput_dir,
      class_labels_file = class_labels_file, sample.col.opt = sample.col.opt, plots.width = plots.width,
      plots.height = plots.height, plots.res = plots.res, alphacol = alphacol, col_vec = col_vec,
      pairedanalysis = pairedanalysis, pca.cex.val = pca.cex.val, legendlocation = legendlocation,
      pca.ellipse = pca.ellipse, ellipse.conf.level = ellipse.conf.level, filename = filename,
      paireddesign = paireddesign, error.bar = error.bar, lineplot.col.opt = sample.col.opt,
      lineplot.lty.option = lineplot.lty.option, newdevice = newdevice, timeseries.lineplots = timeseries.lineplots,
      alphabetical.order = alphabetical.order, pcascale = pcascale, pcacenter = pcacenter,
      study.design = study.design, lme.modeltype = lme.modeltype, cex.plots = cex.plots,
      ypos.adj.factor = ypos.adj.factor, ...
    )
  }

# Standard deviation, standard error, mean and number of the scores in one group
summarize_scores <- function(y) {
  c(ysd = sd(y), yse = sd(y) / sqrt(length(y)), Score = mean(y), number = length(y))
}

# PCA, tables with scores and loadings, and plots of the scores of each component:
#   numeric outcome (study.design = "regression"): scatter plots of the first three components
#   groups:                                        mean and 95% confidence interval by group
# In the class labels, column 1 has the sample names and column 2 the groups. For repeated
# measurements, column 2 has the subject IDs and the groups follow.
get_pcascoredistplots_child <-
  function(X, Y, feature_table_file, parentoutput_dir, class_labels_file,
           sample.col.opt = "rainbow", plots.width = 2000, plots.height = 2000, plots.res = 300,
           alphacol = 0.3, col_vec = NA, pairedanalysis = FALSE, pca.cex.val = 4, legendlocation = "topright",
           pca.ellipse = TRUE, ellipse.conf.level = 0.95, filename = "all", paireddesign = NA,
           error.bar = TRUE, lineplot.col.opt = "black",
           lineplot.lty.option = c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash"),
           newdevice = FALSE, timeseries.lineplots = FALSE, alphabetical.order = FALSE, pcascale = TRUE,
           pcacenter = TRUE, study.design = "oneway", lme.modeltype = "RI", cex.plots = 0.8,
           ypos.adj.factor = 0.5, ...) {
    analysistype <- study.design

    # width of the axis lines and of the lines between the groups
    sizeval <- 1.5

    # ---- Read the feature table and the class labels ----

    if (is_missing(X)) {
      data_matrix <- read.table(feature_table_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
    } else {
      data_matrix <- X
    }
    if (typeof(Y) == "logical") {
      classlabels_orig <- read.table(class_labels_file, sep = "\t", header = TRUE)
    } else {
      classlabels_orig <- Y
    }

    dir.create(parentoutput_dir, showWarnings = FALSE)
    setwd(parentoutput_dir)

    if (newdevice == TRUE) {
      pdf(paste0("pcaplots", filename, ".pdf"))
    }

    features <- split_name_column(data_matrix, row_names = TRUE)
    data_matrix <- features$table

    # intensities: features in rows, samples in columns
    data_m <- as.matrix(data_matrix[, -c(1:2)])
    if (length(rownames(data_matrix)) > 0) {
      rownames(data_m) <- rownames(data_matrix)
    } else if (length(features$name_column) < 1) {
      # a matrix without row names: call the features "mz_time"
      rownames(data_m) <- paste(data_matrix[, 1], data_matrix[, 2], sep = "_")
    }

    # ---- Groups of the samples ----

    if (analysistype %in% c("twowayrepeat", "2wayrepeat", "onewayrepeat", "1wayrepeat")) {
      pairedanalysis <- TRUE
    }

    # The p-values of an ANOVA are only calculated for one factor without repeated measurements
    do_pca_anova <- FALSE
    if (dim(classlabels_orig)[2] > 2) {
      # repeated measurements: column 2 has the subject IDs
      if (pairedanalysis == TRUE) {
        if (is_missing(paireddesign)) {
          paireddesign <- classlabels_orig[, 2]
        }
        classlabels_orig <- classlabels_orig[, -c(2)]
      }

      # two-way designs: a group is a combination of the levels of both factors, e.g. "A:B"
      if (analysistype %in% c("twoway", "2way", "twowayrepeat", "2wayrepeat")) {
        if (dim(classlabels_orig)[2] > 2) {
          classgroup <- paste0(classlabels_orig[, 2], ":", classlabels_orig[, 3])
        }
      } else {
        classgroup <- classlabels_orig[, 2]
      }
    } else if (analysistype == "regression") {
      classgroup <- rep("A", nrow(classlabels_orig))
    } else {
      classgroup <- classlabels_orig[, 2]
      do_pca_anova <- TRUE
    }

    # keeps the class order same as in the input file; avoids arrangement by alphabetical order
    if (alphabetical.order == FALSE) {
      classgroup <- factor_in_order(classgroup)
    }
    class_labels_levels <- levels(as.factor(classgroup))

    if (is_missing(col_vec)) {
      col_vec <- palette_colors(sample.col.opt, n_colors = length(class_labels_levels), alphacol = alphacol, custom = "ramp")
    } else {
      col_vec <- colorRampPalette(col_vec)(length(class_labels_levels))
    }

    # ---- PCA ----

    suppressWarnings(dir.create("Tables", showWarnings = FALSE))

    if (dim(data_m)[1] < 3) {
      stop("At least three features are needed for the principal component analysis.")
    }

    res <- get_pca(
      X = data_m, samplelabels = classgroup, legendlocation = legendlocation, filename = filename, ncomp = 10,
      pcacenter = pcacenter, pcascale = pcascale, legendcex = 0.5, outloc = getwd(), col_vec = col_vec,
      sample.col.opt = sample.col.opt, alphacol = 0.3, class_levels = NA, pca.cex.val = pca.cex.val,
      pca.ellipse = pca.ellipse, do_pca_anova = do_pca_anova, paireddesign = paireddesign,
      classlabelsorig = classlabels_orig, alphabetical.order = alphabetical.order, analysistype = analysistype,
      pairedanalysis = pairedanalysis, lme.modeltype = lme.modeltype
    )
    pcnum_limit <- res$numcomp_plot
    pc_pval_vec <- res$pca_pval_vec
    res <- res$result

    # tables with the loadings and scores of the first 10 components
    loadings_res <- round(res$rotation, 2)
    scores_res <- round(res$x, 2)
    if (dim(loadings_res)[2] > 10) {
      loadings_res <- loadings_res[, c(1:10)]
      scores_res <- scores_res[, c(1:10)]
    }
    write.table(loadings_res, file = paste0("Tables/PCAloadings_", filename, "features.txt"), sep = "\t")

    classlabels_orig <- classlabels_orig[match(rownames(scores_res), classlabels_orig[, 1]), ]
    write.table(cbind(classlabels_orig, scores_res),
      file = paste0("Tables/PCAscores_", filename, "features.txt"), sep = "\t", row.names = FALSE
    )

    if (analysistype == "regression") {
      # ---- Scores against a numeric outcome ----

      # up to three components
      for (pc in 1:max(1, min(3, pcnum_limit))) {
        df.sub1 <- cbind(classlabels_orig[, 2], scores_res[, pc])
        colnames(df.sub1) <- c("Outcome", "PCscore")
        df.sub1 <- as.data.frame(df.sub1)

        # place the correlation coefficient above the highest score
        s1 <- summary(df.sub1$PCscore)
        sadj <- (s1[5] - s1[3]) * 0.5

        plot_res <- scatter_plot(df.sub1,
          x = "Outcome", y = "PCscore", xlab = "Outcome", ylab = paste0("PC", pc, "score"),
          title = paste0("Outcome vs PC", pc, " scores scatter plot"), color = "darkblue", shape = 20, size = 3,
          line.color = "#0072B2", line.fill = "lightgray", conf.int = TRUE
        ) +
          theme(plot.title = element_text(hjust = 0.5, size = 10)) +
          correlation_label(method = "spearman", label.y = max(df.sub1$PCscore + sadj))

        suppressMessages(print(plot_res))
      }
    } else {
      if (alphabetical.order == FALSE) {
        classlabels_orig[, 2] <- factor_in_order(classlabels_orig[, 2])
        if (dim(classlabels_orig)[2] > 2) {
          classlabels_orig[, 3] <- factor_in_order(classlabels_orig[, 3])
        }
      }

      col_vec <- palette_colors(sample.col.opt, n_colors = length(class_labels_levels), alphacol = alphacol, custom = "single")

      class_levels <- levels(as.factor(classlabels_orig[, 2]))
      if (length(class_levels) > 6) {
        lineplot.lty.option <- c(lineplot.lty.option, rep("solid", (length(class_levels) - 6)))
      }

      # p-values of the difference between the groups, for each component (one-way ANOVA)
      if (do_pca_anova == TRUE) {
        pc_pval_vec <- {}
        for (pcnum in 1:pcnum_limit) {
          pc1_pval <- anova(lm(cbind(scores_res[, pcnum]) ~ classlabels_orig[, 2]))
          pc1_pval <- round(pc1_pval[[5]][1], 3)
          pc_pval_vec <- c(pc_pval_vec, pc1_pval)
        }
      }

      if (dim(classlabels_orig)[2] > 2) {
        # ---- Mean scores: two factors, or one factor and time ----

        lapply(1:pcnum_limit, function(pc) {
          mzname <- paste0(
            "PC", pc, " scores distribution with 95% confidence interval \n in each group using ", filename,
            " feats vs ", if (pairedanalysis == FALSE) "factors" else "time"
          )

          # one row per sample: score (y), group (x), first factor (Class), second factor or time (time)
          df <- cbind(
            as.data.frame(res$x)[, pc], as.data.frame(classgroup),
            classlabels_orig[, 2], classlabels_orig[, 3]
          )
          colnames(df) <- c("y", "x", "Class", "time")
          df$y <- as.numeric(as.character(df$y))

          if (alphabetical.order == FALSE) {
            df$Class <- factor_in_order(df$Class)
            df$time <- factor_in_order(df$time)
          }

          # one row per combination of the factors; ymin and ymax: 95% confidence interval of the mean
          df.summary <- aggregate(df$y, by = list(df$Class, df$time), FUN = summarize_scores)
          df.summary <- do.call(data.frame, df.summary)
          colnames(df.summary) <- c("Class", "time", "sd", "se", "PCscore", "number")
          ymax <- df.summary$PCscore + 1.96 * df.summary$se
          ymin <- df.summary$PCscore - 1.96 * df.summary$se

          # groups as text, or as factor in the order of the input file
          df.summary$Class <- numbers_to_names(as.numeric(as.factor(df.summary$Class)), class_levels)
          if (alphabetical.order == FALSE) {
            df.summary$Class <- factor_in_order(df.summary$Class)
          }

          # the x axis has the numbers of the time points, with their names as labels
          df_time <- df.summary$time
          df.summary$time <- as.numeric(as.factor(df.summary$time))
          df.summary$x <- df.summary$time

          shape_vec1 <- get_group_shapes(df.summary$Class, shapes = c(0:2, 5:25))

          if (pairedanalysis == TRUE || timeseries.lineplots == TRUE) {
            # lines over time, with one color (and line type) per group
            shape_vec1 <- as.numeric(as.character(shape_vec1))

            if (pairedanalysis == TRUE || is_missing(lineplot.lty.option)) {
              mapping <- aes(x = as.factor(x), y = PCscore, color = as.factor(Class), linetype = Class)
            } else {
              mapping <- aes(x = as.factor(x), y = PCscore, color = as.factor(Class))
            }

            plot_res <- suppressWarnings(ggplot(df.summary, mapping) +
              geom_point(size = pca.cex.val, shape = shape_vec1) +
              geom_line(aes(group = Class), linewidth = sizeval) +
              geom_errorbar(aes(ymin = ymin, ymax = ymax), linewidth = 1, width = 0.1) +
              scale_color_manual(values = repeat_single_color(col_vec, length(class_labels_levels))) +
              scale_x_discrete(name = "Time", labels = as.factor(unique(df_time))))
          } else {
            # independent samples: points and error bars without lines
            plot_res <- suppressWarnings(ggplot(
              df.summary, aes(x = as.factor(x), y = PCscore, color = as.factor(Class))
            ) +
              geom_point(size = pca.cex.val, shape = shape_vec1) +
              geom_errorbar(aes(ymin = ymin, ymax = ymax), linewidth = 1, width = 0.1) +
              scale_color_manual(values = unique(col_vec)) +
              scale_x_discrete(name = "Factor2", labels = as.factor(unique(df_time))))
          }

          # the legend shows the symbols of the groups
          plot_res <- plot_res +
            labs(color = "Class") +
            theme_axis_lines(cex.plots) +
            scale_y_continuous(breaks = pretty_axis_breaks(10)) +
            theme(legend.text = element_text(size = 11 * cex.plots)) +
            guides(
              fill = guide_legend(title = FALSE),
              colour = guide_legend(override.aes = list(shape = unique(shape_vec1)))
            )

          # NOTE: 11**cex.plots is a power (elsewhere it is 11 * cex.plots). Kept as in the original package.
          print(add_plot_title(plot_res, mzname, cex.plots, x_size = 11**cex.plots))
        })
      } else {
        # ---- Mean scores: one factor ----

        class_levels <- levels(as.factor(classgroup))

        # one color per sample
        class_col_vec <- col_vec
        for (c in 1:length(class_levels)) {
          class_col_vec[which(as.factor(classgroup) == class_levels[c])] <- col_vec[c]
        }

        lapply(1:pcnum_limit, function(pc) {
          mzname <- paste0(
            "PC", pc, " scores distribution with 95% confidence interval in each group using ", filename,
            " feats vs ", if (pairedanalysis == FALSE) "factors" else "time", " (p=", pc_pval_vec[pc], ")"
          )

          # one row per sample: score (y) and group (Class)
          df <- as.data.frame(cbind(res$x[, pc], as.character(classlabels_orig[, 2])))
          colnames(df) <- c("y", "Class")
          df$y <- as.numeric(as.character(df$y))
          if (alphabetical.order == FALSE) {
            df$Class <- factor_in_order(df$Class)
          }

          # one row per group; ymin and ymax: 95% confidence interval of the mean
          df.summary <- aggregate(df$y, by = list(df$Class), FUN = summarize_scores)
          df.summary <- do.call(data.frame, df.summary)
          colnames(df.summary) <- c("Class", "sd", "se", "PCscore", "number")
          ymax <- df.summary$PCscore + 1.96 * df.summary$se
          ymin <- df.summary$PCscore - 1.96 * df.summary$se

          if (pairedanalysis == TRUE) {
            # repeated measurements: means connected by a line
            plot_res <- suppressWarnings(ggplot(df.summary, aes(x = as.factor(Class), y = PCscore, group = 1)) +
              geom_point(size = pca.cex.val) +
              geom_line(linewidth = sizeval) +
              geom_errorbar(aes(ymin = ymin, ymax = ymax), linewidth = 1, width = 0.1) +
              theme_axis_lines(cex.plots) +
              scale_y_continuous(breaks = pretty_axis_breaks(10)))
            plot_res <- plot_res +
              scale_x_discrete(name = "", labels = as.factor(class_levels)) +
              theme(legend.text = element_text(size = 11 * cex.plots)) +
              guides(fill = guide_legend(title = NULL))
          } else if (timeseries.lineplots == TRUE) {
            # time series: the groups are time points
            plot_res <- suppressWarnings(ggplot(df.summary, aes(x = as.factor(Class), y = PCscore, group = 1)) +
              geom_point(size = cex.plots) +
              geom_line(linewidth = sizeval) +
              geom_errorbar(aes(ymin = ymin, ymax = ymax), linewidth = 1, width = 0.1) +
              theme_axis_lines(cex.plots) +
              scale_y_continuous(breaks = pretty_axis_breaks(10)))
            plot_res <- plot_res +
              scale_x_discrete(name = "Time", labels = unique(df.summary$Class)) +
              theme(legend.text = element_text(size = 12)) +
              guides(fill = guide_legend(title = NULL))
          } else if (length(unique(class_col_vec)) == 1) {
            # all groups have the same color
            # NOTE: the closing bracket of ggplot() is in the wrong place (after the last layer), which
            # is probably an error for ggplot2. Kept as in the original package.
            plot_res <- suppressWarnings(ggplot(df.summary, aes(x = as.factor(Class), y = PCscore)
            + geom_point(size = pca.cex.val) +
              geom_errorbar(aes(ymin = ymin, ymax = ymax), linewidth = 1, width = 0.1) +
              xlab("") +
              theme_axis_lines(cex.plots) +
              scale_y_continuous(breaks = pretty_axis_breaks(10))))
            plot_res <- plot_res +
              scale_color_manual(values = class_col_vec) +
              theme(legend.title = element_blank())
          } else {
            # one color per group
            plot_res <- suppressWarnings(ggplot(
              df.summary, aes(x = as.factor(Class), y = PCscore, color = as.factor(Class))
            ) +
              geom_point(size = pca.cex.val) +
              labs(color = "Class") +
              geom_errorbar(aes(ymin = ymin, ymax = ymax), linewidth = 1, width = 0.1) +
              scale_color_manual(values = unique(class_col_vec)) +
              theme_axis_lines(cex.plots) +
              scale_y_continuous(breaks = pretty_axis_breaks(10)))
            plot_res <- plot_res +
              scale_x_discrete(name = "", labels = as.factor(class_levels)) +
              theme(legend.text = element_text(size = 11 * cex.plots)) +
              guides(fill = guide_legend(title = NULL))
          }

          suppressMessages(print(add_plot_title(plot_res, mzname, cex.plots)))
        })
      }
    }

    if (newdevice == TRUE) {
      dev.off()
    }
    return(res)
  }
