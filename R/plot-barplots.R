# Bar plots

# Class labels for a bar plot: the table Y, the file, or one class ("classA") for all samples if
# neither of them is given
get_barplot_labels <- function(Y, class_labels_file, n_samples) {
  if (typeof(Y) != "logical") {
    classlabels <- Y
  } else if (!is_missing(class_labels_file)) {
    classlabels <- read.table(class_labels_file, sep = "\t", header = TRUE)
  } else {
    classlabels <- rep("classA", n_samples)
    classlabels <- cbind(classlabels, classlabels)
  }
  as.data.frame(classlabels)
}

# Title of the plot of feature i: its name, or m/z and time if no names are given
get_barplot_title <- function(name, mzlabels, timelabels, i) {
  if (is_missing(name[1])) paste0("mz_time: ", mzlabels[i], "_", timelabels[i]) else name[i]
}

# Mean, standard deviation, number of samples and standard error of one group
get_group_summary <- function(x) {
  x <- as.numeric(as.character(x))
  c(mean = mean(x), sd = sd(x), n = length(x), se = sd(x) / sqrt(length(x)))
}

# Bar plots of the group means with error bars (1.96 x standard error), one plot per feature.
# Input: feature table (mz, time, samples) and class labels (sample ID, one or two factors), as tables
# (X, Y) or as files. For a two-way design, the bars are grouped by the factor `barplot.xaxis`.
get_barplots <-
  function(feature_table_file, class_labels_file, X = NA, Y = NA, parentoutput_dir, newdevice = FALSE,
           ylabel = "Intensity", bar.colors = NA, cex.plots = 0.6, barplot.col.opt = "journal",
           error.bar = TRUE, barplot.xaxis = "Factor2", alphabetical.order = FALSE, name = NA,
           study.design = "oneway", alphacol = 1) {
    # ---- Input data ----

    if (typeof(X) == "logical") {
      data_matrix <- read.table(feature_table_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
    } else {
      data_matrix <- X
      rm(X)
    }

    dir.create(parentoutput_dir, showWarnings = FALSE)
    setwd(parentoutput_dir)

    # the first two columns are mz and time, the others are the samples
    mzlabels <- data_matrix[, 1]
    timelabels <- data_matrix[, 2]
    data_m <- as.matrix(data_matrix[, -c(1:2)])

    classlabels <- get_barplot_labels(Y, class_labels_file, n_samples = dim(data_m)[2])

    # two-way designs: the groups are the combinations of both factors
    tabbed_groups <- dim(classlabels)[2] > 2 && study.design %in% c("twowayrepeat", "2wayrepeat", "twoway", "2way")
    if (tabbed_groups) {
      Class <- paste0(classlabels[, 2], ":", classlabels[, 3])
    } else {
      Class <- classlabels[, 2]
    }

    # keep the order of the groups in the input file
    if (alphabetical.order == FALSE) {
      Class <- factor_in_order(Class)
    }
    class_labels_levels <- levels(as.factor(Class))

    # ---- Colors and output file ----

    barplot.col.opt <- barplot.col.opt[1]
    if (!is_missing(barplot.col.opt)) {
      col_vec <- palette_colors(barplot.col.opt, n_colors = length(class_labels_levels), alphacol = alphacol, custom = "asis")
    } else {
      col_vec <- c("grey57")
    }
    col_vec <- alpha(col_vec, alphacol)

    if (newdevice == TRUE) {
      pdf("barplots.pdf")

      # title page
      plot(0:10, type = "n", xaxt = "n", yaxt = "n", bty = "n", xlab = "", ylab = "")
      text(5, 8, "Barplots using the\n normalized intensities/adundance levels")
    }

    # samples in rows, features in columns
    mtcars <- t(data_m)
    Class <- as.character(Class)

    if (tabbed_groups == FALSE) {
      # ---- One factor: one bar per group ----

      mtcars <- cbind(Class, mtcars)
      mtcars <- as.data.frame(mtcars)
      mtcars <- do.call(data.frame, mtcars)

      if (alphabetical.order == FALSE) {
        mtcars$Class <- factor_in_order(mtcars$Class)
      }

      # one row per group; column 1 is the group, followed by mean, sd, n and se of every feature
      mtcars_sum <- do.call(
        data.frame,
        aggregate(list(mtcars[-c(1)]), by = list(mtcars$Class), FUN = get_group_summary)
      )

      label_inc_list <- seq(2, dim(mtcars_sum)[2], 4)
      lapply(label_inc_list, function(i) {
        myData <- mtcars_sum[, c(1, i:(i + 3))]
        colnames(myData) <- c("Class", "Intensity", "sd", "n", "se")
        mzlabel_cur <- get_barplot_title(name, mzlabels, timelabels, which(label_inc_list == i))

        # ends of the error bars, not below zero
        ymax <- myData$Intensity + 1.96 * myData$se
        ymin <- myData$Intensity - 1.96 * myData$se
        ymin[which(ymin < 0)] <- 0

        # the y axis starts below the lowest mean - 3 x standard error, but not below zero
        min_yval <- max(0, floor(min((myData$Intensity - (3 * myData$se)), na.rm = TRUE)))
        ylim <- range(pretty(c(min_yval, ymax)))

        myData$Class <- as.factor(myData$Class)
        t1 <- table(myData$Class)
        group_colors <- col_vec[1:length(t1)]
        barplot.col.opt1 <- rep(group_colors, t1)

        # leave 10% of the page on the right side for the legend
        w <- 0.1
        par(omd = c(0, 1 - w, 0, 1), cex.main = 0.7)

        rnum <- length(unique(myData$Class))
        if (rnum < 7) {
          # fixed width of the bars; with fewer groups there is more space between them
          space_vec <- c(2, 2, 1.5, 1, 0.5, 0.25)
          barCenters <- barplot(myData$Intensity,
            ylab = ylabel, xlab = "", main = mzlabel_cur, col = barplot.col.opt1, width = 0.125,
            xlim = c(0, 1), names.arg = NULL, xpd = FALSE, space = space_vec[rnum], ylim = ylim
          )
        } else {
          barCenters <- barplot(myData$Intensity,
            ylab = ylabel, xlab = "", main = mzlabel_cur, col = barplot.col.opt1,
            space = 0.1, names.arg = NULL, xpd = FALSE, ylim = ylim
          )
        }

        if (error.bar == TRUE) {
          arrows(barCenters, ymin, barCenters, ymax, angle = 90, code = 3, lty = 1, lwd = 1.25, length = 0.05)
        }

        legend(par("usr")[2], par("usr")[4],
          bty = "n", xpd = NA, unique(myData$Class), col = group_colors,
          pch = rep(19, length(group_colors)), pt.cex = 0.6, title = "Class", cex = 0.8
        )
      })
    } else {
      # ---- Two factors: bars grouped by one of them ----

      mtcars <- cbind(classlabels[, 2:3], mtcars)
      mtcars <- as.data.frame(mtcars)
      colnames(mtcars)[1:2] <- c("Factor1", "Factor2")
      mtcars <- do.call(data.frame, mtcars)

      if (alphabetical.order == FALSE) {
        mtcars$Factor1 <- factor_in_order(mtcars$Factor1)
        mtcars$Factor2 <- factor_in_order(mtcars$Factor2)
      }

      # one row per combination of the factors (columns 1-2), followed by mean, sd, n and se of
      # every feature
      mtcars_sum <- do.call(
        data.frame,
        aggregate(list(mtcars[-c(1:2)]),
          by = list(Factor1 = mtcars$Factor1, Factor2 = mtcars$Factor2), FUN = get_group_summary
        )
      )

      label_inc_list <- seq(3, dim(mtcars_sum)[2], 4)
      lapply(label_inc_list, function(i) {
        myData <- mtcars_sum[, c(1:2, i:(i + 3))]
        colnames(myData) <- c("Factor1", "Factor2", "Intensity", "sd", "n", "se")
        mzlabel_cur <- get_barplot_title(name, mzlabels, timelabels, which(label_inc_list == i))

        # one factor is on the x axis, the other one is shown by the colors
        if (barplot.xaxis == "Factor1") {
          axis_factor <- myData$Factor1
          color_factor <- myData$Factor2
        } else if (barplot.xaxis == "Factor2") {
          axis_factor <- myData$Factor2
          color_factor <- myData$Factor1
        }

        # tables of the means and standard errors: colors in rows, x axis in columns
        tabbedMeans <- tapply(myData$Intensity, list(color_factor, axis_factor), function(x) c(x = x))
        tabbedSE <- tapply(myData$se, list(color_factor, axis_factor), function(x) c(x = x))

        # ends of the error bars, not below zero
        ymax <- tabbedMeans + 1.96 * tabbedSE
        ymin <- tabbedMeans - 1.96 * tabbedSE
        ymin[which(ymin < 0)] <- 0

        # the y axis starts below the lowest mean - 3 x standard error, but not below zero
        min_yval <- max(0, floor(min((tabbedMeans - (3 * tabbedSE)), na.rm = TRUE)))
        ylim <- range(pretty(c(min_yval, ymax)))

        # the same colors for every group on the x axis
        t1 <- table(factor(color_factor))
        t2 <- table(factor(axis_factor))
        group_colors <- col_vec[1:length(t1)]
        barplot.col.opt1 <- rep(group_colors, length(t2))

        # leave 10% of the page on the right side for the legend
        w <- 0.1
        par(omd = c(0, 1 - w, 0, 1), cex.main = 1)

        barCenters <- barplot(tabbedMeans,
          beside = TRUE, ylab = ylabel, xlab = "", main = mzlabel_cur, col = barplot.col.opt1,
          las = 1, names.arg = NULL, xpd = FALSE, border = "black", ylim = ylim
        )

        # the vertical lines are always drawn, the ends of the error bars only on request
        segments(barCenters, ymin, barCenters, ymax, lwd = 1.25)
        if (error.bar == TRUE) {
          arrows(barCenters, ymin, barCenters, ymax, lwd = 1.25, angle = 90, code = 3, length = 0.05)
        }

        legend(par("usr")[2], par("usr")[4],
          bty = "n", xpd = NA, unique(color_factor), col = group_colors,
          pch = rep(19, length(group_colors)), pt.cex = 0.6, title = "", cex = 0.8
        )
      })
    }

    if (newdevice == TRUE) {
      try(dev.off(), silent = TRUE)
    }
  }

# One vertical line per sample (height = intensity), sorted and colored by class; one plot per feature.
# Same input as get_barplots().
get_individualsampleplots <-
  function(feature_table_file, class_labels_file, X = NA, Y = NA, parentoutput_dir, newdevice = FALSE,
           ylabel = "Intensity", bar.colors = NA, cex.plots = 0.75, sample.col.opt = c("grey57"),
           alphabetical.order = FALSE, name = NA) {
    # ---- Input data ----

    if (typeof(X) == "logical") {
      data_matrix <- read.table(feature_table_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
    } else {
      data_matrix <- X
      rm(X)
    }

    par(mfrow = c(1, 1), family = "sans", cex = cex.plots)

    dir.create(parentoutput_dir, showWarnings = FALSE)
    setwd(parentoutput_dir)

    # the first two columns are mz and time, the others are the samples
    mzlabels <- data_matrix[, 1]
    timelabels <- data_matrix[, 2]
    data_m <- as.matrix(data_matrix[, -c(1:2)])

    classlabels <- get_barplot_labels(Y, class_labels_file, n_samples = dim(data_m)[2])

    # with two factors, the groups are the combinations of both
    if (dim(classlabels)[2] > 2) {
      Class <- paste0(classlabels[, 2], ":", classlabels[, 3])
    } else {
      Class <- classlabels[, 2]
    }

    # keep the order of the groups in the input file
    if (alphabetical.order == FALSE) {
      Class <- factor_in_order(Class)
    }
    class_labels_levels <- levels(as.factor(Class))

    col_vec <- palette_colors(sample.col.opt, n_colors = length(class_labels_levels), alphacol = 0.3, custom = "ramp")

    # samples in rows, sorted by class; the features are in columns 2, 3, ...
    mtcars <- t(data_m)
    Class <- as.character(Class)
    mtcars <- cbind(Class, mtcars)
    mtcars <- as.data.frame(mtcars)
    mtcars <- mtcars[order(mtcars$Class), ]
    mtcars <- do.call(data.frame, mtcars)

    # ---- One plot per feature ----

    if (newdevice == TRUE) {
      pdf("individual.sample.plots.pdf")
    }

    lapply(2:dim(mtcars)[2], function(i) {
      myData <- as.numeric(as.character(mtcars[, i]))
      myData <- cbind(mtcars$Class, myData)
      colnames(myData) <- c("Class", "Intensity")
      myData <- as.data.frame(myData)
      myData <- myData[order(myData$Class), ]

      mzlabel_cur <- get_barplot_title(name, mzlabels, timelabels, i - 1)

      # color of every sample
      t1 <- table(myData$Class)
      group_colors <- col_vec[1:length(t1)]
      if (length(col_vec) < 2) {
        sample_colors <- rep(col_vec, length(myData$Class))
      } else {
        sample_colors <- rep(group_colors, t1)
      }

      # leave 10% of the page on the right side for the legend
      w <- 0.1
      par(omd = c(0, 1 - w, 0, 1), cex.main = 0.7)

      min_yval <- min(myData[, 2], na.rm = TRUE)
      ymax <- max(myData[, 2], na.rm = TRUE)
      ylim <- range(pretty(c(min_yval, ymax)))

      plot(as.vector(myData[, 2]),
        col = sample_colors, main = mzlabel_cur, ylab = ylabel, xlab = "Sample", type = "h", lwd = 2, ylim = ylim
      )
      legend(par("usr")[2], par("usr")[4],
        bty = "n", xpd = NA, levels(as.factor(mtcars$Class)), col = group_colors,
        pch = rep(19, length(group_colors)), pt.cex = 0.6, title = "Class", cex = 0.8
      )
    })

    if (newdevice == TRUE) {
      try(dev.off(), silent = TRUE)
    }
  }
