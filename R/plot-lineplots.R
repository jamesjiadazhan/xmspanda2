# Line plots

# ---- Helpers for plots of group means (also used for PCA scores and correlations) ----

# Theme with axis lines, without grid and border
theme_axis_lines <- function(cex, title_size = 16 * cex, line_width = 1.5) {
  theme_bw() + theme(
    panel.border = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(colour = "black", linewidth = line_width),
    axis.text = element_text(size = 14 * cex),
    axis.title = element_text(size = title_size, face = "bold"),
    strip.background = element_rect(colour = "#f0f0f0", fill = "#f0f0f0"),
    strip.text = element_text(face = "bold")
  )
}

# Add the title, set the size of the axis titles and rotate the labels of the x axis
add_plot_title <- function(p, title, cex, x_size = 11 * cex) {
  p + ggtitle(title) + theme(
    plot.title = element_text(size = 8),
    axis.title.x = element_text(size = 14 * cex),
    axis.title.y = element_text(size = 14 * cex),
    axis.text.x = element_text(angle = 45, hjust = 1, size = x_size)
  )
}

# Replace the numbers of the groups (1, 2, ...) by their names
numbers_to_names <- function(x, group_names) {
  for (i in 1:length(group_names)) {
    x[which(x == i)] <- group_names[i]
  }
  x
}

# Plot symbol of each group. NOTE: if `groups` is a factor, the result is NA (no symbols), because
# the symbols are not levels of this factor. Kept as in the original package.
get_group_shapes <- function(groups, shapes) {
  group_names <- levels(factor(groups))
  res <- groups
  for (i in 1:length(group_names)) {
    res[which(res == group_names[i])] <- shapes[i]
  }
  res
}

# One color per group; a single color is repeated
repeat_single_color <- function(colors, n_groups) {
  colors <- unique(colors)
  if (length(colors) == 1) rep(colors, n_groups) else colors
}

# ---- Line plots ----

# Mean and 95% confidence interval of each feature, by group and (with a third column in the class
# labels) by time or second factor. Input: feature table (X or feature_table_file) and class labels
# (Y or class_labels_file). Returns a list with one element per feature: the plot (plot_res) and the
# table with the statistics (df_write_temp).
get_lineplots <-
  function(X = NA, Y = NA, feature_table_file = NA, parentoutput_dir = NA,
           class_labels_file = NA, alphacol = 0.3, col_vec = NA, pairedanalysis = FALSE,
           point.cex.val = 4, legendlocation = "topright", pca.ellipse = TRUE,
           ellipse.conf.level = 0.95, filename = "all", newdevice = FALSE,
           lineplot.col.opt = c("journal"), ylabel = "Intensity", error.bar = TRUE,
           cex.plots = 0.8,
           lineplot.lty.option = c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash"),
           timeseries.lineplots = FALSE, name = NA, study.design = "oneway",
           alphabetical.order = TRUE, output.format = "pdf",
           multiple.figures.perpanel = TRUE, sizeval = 1.5, plot.height = 8, plot.width = 8) {
    analysistype <- study.design

    # width of the lines; the value of the argument is not used
    sizeval <- 1.5

    if (length(lineplot.col.opt) == 1) {
      lineplot.col.opt <- get_hexcolors_for_palettes(color.palette = lineplot.col.opt, alpha.col = alphacol[1])
    }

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

    # the names in the table replace the argument "name"
    features <- split_name_column(data_matrix)
    data_matrix <- features$table
    if (!is.null(features$mapping)) {
      name <- features$mapping$Name
    }

    par(mfrow = c(1, 1), family = "sans", cex = cex.plots)
    dir.create(parentoutput_dir, showWarnings = FALSE)
    setwd(parentoutput_dir)

    # intensities: features in rows, samples in columns; features without names are called "mz_time"
    data_m <- as.matrix(data_matrix[, -c(1:2)])
    if (is_missing(name[1])) {
      rnames <- paste(data_matrix[, 1], data_matrix[, 2], sep = "_")
    } else {
      rnames <- name
    }
    rownames(data_m) <- rnames

    # ---- Groups of the samples ----

    if (analysistype %in% c("onewayrepeat", "twowayrepeat", "onewayanovarepeat", "twowayanovarepeat")) {
      pairedanalysis <- TRUE
    }

    # keep the order of the groups in the input file
    two_factors <- dim(classlabels_orig)[2] > 2 && analysistype %in% c("twoway", "twowayrepeat", "twowayanova")
    if (alphabetical.order == FALSE) {
      classlabels_orig[, 2] <- factor_in_order(classlabels_orig[, 2])
      if (two_factors) {
        classlabels_orig[, 3] <- factor_in_order(classlabels_orig[, 3])
      }
    }

    # two-way designs: a group is a combination of the levels of both factors, e.g. "A:B"
    if (two_factors) {
      classgroup <- paste0(classlabels_orig[, 2], ":", classlabels_orig[, 3])
    } else {
      classgroup <- classlabels_orig[, 2]
    }
    class_labels_levels <- levels(as.factor(classgroup))

    if (newdevice == TRUE) {
      pdf(paste0("timeseriesplots", filename, ".pdf"))
    }

    # ---- Colors of the groups ----

    if (!is_missing(lineplot.col.opt)) {
      col_vec <- palette_colors(lineplot.col.opt,
        n_colors = length(levels(as.factor(classlabels_orig[, 2]))), alphacol = alphacol, custom = "repeat",
        n_groups = length(class_labels_levels)
      )
    } else {
      col_vec <- c("black")
    }
    col_vec <- alpha(colour = col_vec, alpha = alphacol)

    # myData_sum has one row per group. After the columns with the groups, there are four columns
    # for each feature: mean, sd, n and se (see summarize_group()).
    if (dim(data_m)[1] >= 1) {
      if (dim(classlabels_orig)[2] > 2) {
        # ---- Two factors, or one factor and time ----

        class_levels <- levels(as.factor(classlabels_orig[, 2]))

        myData <- cbind(
          classgroup, as.data.frame(classlabels_orig[, 2]), as.data.frame(classlabels_orig[, 3]),
          t(data_m)
        )
        myData <- as.data.frame(myData)

        if (alphabetical.order == FALSE) {
          myData[, 2] <- factor_in_order(myData[, 2])
          myData[, 3] <- factor_in_order(myData[, 3])
        }

        myData_sum <- do.call(data.frame, aggregate(list(myData[, -c(1:3)]),
          by = list(myData[, 2], myData[, 3]), FUN = summarize_group
        ))

        # one plot per feature
        first_columns <- seq(3, dim(myData_sum)[2], 4)
        plot_res <- lapply(first_columns, function(pc) {
          mzname <- rnames[which(first_columns == pc)]

          # statistics of the feature and 95% confidence interval of the mean
          df.summary <- myData_sum[, c(pc:(pc + 3), 1, 2)]
          colnames(df.summary) <- c("Intensity", "sd", "number", "se", "Class", "time")
          ymax <- df.summary$Intensity + 1.96 * df.summary$se
          ymin <- df.summary$Intensity - 1.96 * df.summary$se

          df_write_temp <- cbind(mzname, df.summary[, c("Class", "time", "number", "Intensity", "sd", "se")], ymin, ymax)
          colnames(df_write_temp) <- c(
            "Name", "Class", "time", "Number of subjects", "mean", "Std.deviation", "Std.error",
            "lower.limit.95%CI", "upper.limit.95%CI"
          )

          # groups as text, or as factor in the order of the input file
          df.summary$Class <- numbers_to_names(as.numeric(as.factor(df.summary$Class)), class_levels)
          df_time <- levels(df.summary$time)
          if (alphabetical.order == FALSE) {
            df.summary$Class <- factor_in_order(df.summary$Class)
            df.summary$time <- factor_in_order(df.summary$time)
          }
          df.summary$x <- factor(df.summary$time)

          shape_vec1 <- get_group_shapes(df.summary$Class, shapes = c(0:2, 4:25))
          shape_vec1 <- as.numeric(as.character(shape_vec1))

          # size of plots in Jupyter notebooks
          options(repr.plot.width = 3, repr.plot.height = 2)

          if (pairedanalysis == TRUE || timeseries.lineplots == TRUE) {
            # lines over time, with one color (and line type) per group
            if (pairedanalysis == TRUE || is_missing(lineplot.lty.option)) {
              mapping <- aes(x = as.factor(x), y = Intensity, color = Class, linetype = Class)
            } else {
              mapping <- aes(x = as.factor(x), y = Intensity, color = Class)
            }
            point_size <- if (pairedanalysis == TRUE) cex.plots else 4
            title_size <- if (pairedanalysis == TRUE) 16 * cex.plots else 16

            plot_res <- suppressWarnings(ggplot(df.summary, mapping) +
              geom_point(size = point_size, shape = shape_vec1) +
              geom_line(aes(group = Class), linewidth = sizeval) +
              geom_errorbar(aes(ymin = ymin, ymax = ymax), linewidth = 0.3, width = 0.1) +
              theme_axis_lines(cex.plots, title_size = title_size) +
              scale_y_continuous(name = ylabel, breaks = pretty_axis_breaks(10)))

            # the legend shows the symbols of the groups
            plot_res <- plot_res +
              scale_color_manual(values = repeat_single_color(col_vec, length(class_labels_levels))) +
              scale_x_discrete(name = "Time", limits = unique(df_time)) +
              guides(
                fill = guide_legend(title = FALSE),
                colour = guide_legend(override.aes = list(shape = unique(shape_vec1)))
              )
          } else {
            # independent samples: points and error bars without lines
            plot_res <- ggplot(df.summary, aes(x = as.factor(x), y = Intensity, color = Class)) +
              geom_point(size = point.cex.val, shape = shape_vec1) +
              geom_errorbar(aes(ymin = ymin, ymax = ymax), linewidth = sizeval) +
              scale_color_manual(values = col_vec) +
              theme_axis_lines(cex.plots) +
              scale_y_continuous(name = ylabel, breaks = pretty_axis_breaks(10)) +
              scale_x_discrete(name = "Factor", limits = unique(df_time))
          }

          plot_res <- add_plot_title(plot_res, mzname, cex.plots)
          return(list("df_write_temp" = df_write_temp, "plot_res" = plot_res))
        })

        # ---- Pages with one or four plots ----

        if (multiple.figures.perpanel == TRUE) {
          # Plot number k, or NULL.
          # NOTE: "<" instead of "<=", so the last plot can be missing. Kept as in the original package.
          get_plot <- function(k) {
            if (k < length(plot_res)) plot_res[[k]]$plot_res else NULL
          }

          res <- lapply(seq(1, length(plot_res), 4), function(i) {
            p1 <- plot_res[[i]]$plot_res
            p2 <- get_plot(i + 1)
            p3 <- get_plot(i + 2)
            p4 <- get_plot(i + 3)

            # fewer places on the page if there are fewer than three plots
            case_when(
              length(p2) > 0 && length(p3) > 0 && length(p4) > 0 ~
                arrange_plots(p1, p2, p3, p4, ncol = 2, nrow = 2, heights = c(4, 4), legend = "none", align = TRUE),
              length(p2) > 0 && length(p3) > 0 ~
                arrange_plots(p1, p2, p3, ncol = 2, nrow = 2, heights = c(4, 4), legend = "none", align = TRUE),
              length(p2) > 0 ~
                arrange_plots(p1, p2, ncol = 2, nrow = 1, heights = c(4, 4), legend = "none", align = TRUE),
              .default = arrange_plots(p1, ncol = 1, nrow = 1, heights = c(4, 4), legend = "none", align = TRUE)
            )
          })
        } else {
          res <- lapply(seq(1, length(plot_res), 1), function(i) {
            arrange_plots(plot_res[[i]]$plot_res, ncol = 1, nrow = 1, heights = plot.height, legend = "top", align = TRUE)
          })
        }
      } else {
        # ---- One-way anova or one-way with repeated measures ----

        class_levels <- levels(as.factor(classgroup))

        myData <- cbind(classgroup, classlabels_orig[, 2], t(data_m))
        myData <- as.data.frame(myData)

        if (alphabetical.order == FALSE) {
          myData[, 2] <- factor_in_order(myData[, 2])
        }

        myData_sum <- do.call(data.frame, aggregate(list(myData[, -c(1:2)]),
          by = list(myData[, 2]), FUN = summarize_group
        ))

        # one plot per feature
        first_columns <- seq(2, dim(myData_sum)[2], 4)
        plot_res <- lapply(first_columns, function(pc) {
          # title: name of the feature and type of the plot
          interval <- case_when(
            error.bar == FALSE ~ "",
            pairedanalysis == FALSE ~ "with 95% confidence interval ",
            .default = "95% confidence interval "
          )
          mzname <- paste0(
            rnames[which(first_columns == pc)], " distribution \n", interval, "in each group using ", filename,
            " feats vs ", if (pairedanalysis == FALSE) "factors" else "time"
          )

          # statistics of the feature and 95% confidence interval of the mean
          df.summary <- myData_sum[, c(pc:(pc + 3), 1)]
          colnames(df.summary) <- c("Intensity", "sd", "number", "se", "Class")
          df.summary$Class <- as.numeric(as.factor(df.summary$Class))
          ymax <- df.summary$Intensity + 1.96 * df.summary$se
          ymin <- df.summary$Intensity - 1.96 * df.summary$se

          # in this table, "Class" is the number of the group
          df_write_temp <- cbind(mzname, df.summary[, c("Class", "number", "Intensity", "sd", "se")], ymin, ymax)
          colnames(df_write_temp) <- c(
            "Name", "Class", "Number of subjects", "mean", "Std.deviation", "Std.error",
            "lower.limit.95%CI", "upper.limit.95%CI"
          )

          df.summary$Class <- numbers_to_names(df.summary$Class, class_levels)

          # size of plots in Jupyter notebooks
          options(repr.plot.width = 3, repr.plot.height = 2)

          # points, connected by a line for repeated measurements and time series
          if (pairedanalysis == FALSE && timeseries.lineplots == FALSE) {
            plot_res <- ggplot(df.summary, aes(x = Class, y = Intensity, color = Class)) +
              geom_point(size = point.cex.val)
          } else {
            plot_res <- ggplot(df.summary, aes(x = Class, y = Intensity, group = 1)) +
              geom_point(size = point.cex.val) +
              geom_line(linewidth = sizeval)
          }

          # error bars
          if (pairedanalysis == FALSE) {
            plot_res <- plot_res +
              geom_errorbar(aes(ymin = ymin, ymax = ymax), linewidth = 0.3, width = 0.1) +
              scale_x_continuous(breaks = seq(1, length(class_levels)))
          } else {
            plot_res <- plot_res + geom_errorbar(aes(ymin = ymin, ymax = ymax), width = 0.2, linewidth = sizeval)
          }

          plot_res <- plot_res +
            scale_color_manual(values = col_vec) +
            theme_axis_lines(cex.plots) +
            scale_y_continuous(name = ylabel, breaks = pretty_axis_breaks(10))

          plot_res <- add_plot_title(plot_res, mzname, cex.plots)
          return(list("plot_res" = plot_res, "df_write_temp" = df_write_temp))
        })

        # ---- Pages with one or four plots ----

        if (multiple.figures.perpanel == TRUE) {
          # Plot number k, or "" (see the note above about "<")
          get_plot <- function(k) {
            if (k < length(plot_res)) plot_res[[k]]$plot_res else ""
          }

          res <- lapply(seq(1, length(plot_res), 4), function(i) {
            arrange_plots(plot_res[[i]]$plot_res, get_plot(i + 1), get_plot(i + 2), get_plot(i + 3),
              ncol = 2, nrow = 2, heights = c(4, 4), legend = "none", align = TRUE
            )
          })
        } else {
          res <- lapply(seq(1, length(plot_res), 1), function(i) {
            arrange_plots(plot_res[[i]]$plot_res,
              ncol = 1, nrow = 1, heights = c(4, 4), legend = "none", align = TRUE
            )
          })
        }
      }

      # draw all pages, and the legend on a separate page
      for (i in 1:length(res)) {
        print(res[[i]])
      }
      legend <- extract_legend(plot_res[[i]]$plot_res)
      grid.newpage()
      grid.draw(legend)
    }

    if (newdevice == TRUE) {
      try(dev.off(), silent = TRUE)
    }
    try(dev.off(), silent = TRUE)
    return(plot_res)
  }
