# Manhattan, volcano and bubble plots

# Remove the features in bad.feature.index (e.g. low quality) from the selected features
remove_bad_features <- function(goodip, bad.feature.index) {
  if (length(bad.feature.index) > 0 && !is_missing(bad.feature.index)) {
    goodip <- goodip[!(goodip %in% bad.feature.index)]
  }
  goodip
}

# Large colored points for the selected features: the first color (and symbol) for features with
# up_or_down > 0, the second one for the others. A smaller point of size cex.center is drawn on top.
draw_selected_points <- function(x, y, goodip, up_or_down, colorvec, pchvec, cex.center) {
  for (i in goodip) {
    k <- if (up_or_down[i] > 0) 1 else 2
    points(x[i], y[i], col = colorvec[k], cex = 0.8, pch = pchvec[k], bg = colorvec[k])
    points(x[i], y[i], col = colorvec[k], cex = cex.center, bg = colorvec[k])
  }
}

# Dashed grey line for a threshold, e.g. h = 2 or v = 1
draw_threshold <- function(...) {
  abline(..., col = "gray8", lty = 2, lwd = 0.8)
}

# Manhattan plot: statistic, e.g. -log10(p), against m/z or retention time (xvec). Features above
# y2thresh (or ythresh, if y2thresh is not given) are highlighted. up_or_down: sign of the change.
get_manhattanplots <-
  function(xvec, yvec, up_or_down, maintext = "", ythresh = 0.05, y2thresh = NA, ylab, xlab,
           colorvec = c("darkblue", "red3"),
           col_seq = c(
             "brown", "chocolate3", "orange3", "coral", "pink", "skyblue", "blue", "darkblue", "purple", "violet"
           ),
           xincrement = 100, yincrement = 1,
           pchvec = c(21, 21), background.points.col = "black", bad.feature.index = NA) {
    min_val <- min(c(0, xvec), na.rm = TRUE)[1]
    max_val <- max(xvec, na.rm = TRUE)[1]
    d4 <- as.vector(xvec)
    logp <- as.vector(yvec)

    if (is_missing(up_or_down)) {
      up_or_down <- rep(1, length(yvec))
    }

    # ---- All features ----

    plot(d4, logp,
      xaxt = "n", ylab = ylab, xlab = xlab, yaxt = "n", cex = 0.4, cex.main = 0.7,
      main = maintext, ylim = range(pretty(c(0, max(logp))))
    )
    axis(1, at = seq(min_val, max_val, by = xincrement), las = 2)
    axis(2, at = seq(0, (max(logp) + 2), by = yincrement), las = 2)

    if (length(col_seq) > 1) {
      # another color for every window of xincrement on the x axis
      s1 <- seq(xincrement, max_val, xincrement)
      in_window <- which(d4 >= 0 & d4 <= xincrement)
      points(d4[in_window], logp[in_window], col = col_seq[1], cex = 0.4, pch = 21, bg = background.points.col)
      for (i in 1:(length(s1) - 1)) {
        in_window <- which(d4 > s1[i] & d4 <= s1[i + 1])
        points(d4[in_window], logp[in_window],
          col = col_seq[i + 1], cex = 0.4, pch = 21, bg = background.points.col
        )
      }
    } else {
      points(d4, logp, col = background.points.col, bg = background.points.col, cex = 0.4, pch = 21)
    }

    # ---- Selected features ----

    goodip <- which(yvec > (if (is_missing(y2thresh)) ythresh else y2thresh))
    goodip <- remove_bad_features(goodip, bad.feature.index)
    draw_selected_points(d4, logp, goodip, up_or_down, colorvec, pchvec, cex.center = 0.2)

    # the removed features get the color of the background points
    if (length(bad.feature.index) > 0 && !is_missing(bad.feature.index)) {
      for (i in bad.feature.index) {
        points(d4[i], logp[i],
          col = background.points.col, cex = 0.4, pch = pchvec[1], bg = background.points.col
        )
      }
    }

    # thresholds
    if (length(goodip) > 0) {
      draw_threshold(h = ythresh)
      if (!is_missing(y2thresh)) {
        draw_threshold(h = y2thresh)
      }
    }
  }

# Volcano plot: statistic, e.g. -log10(p), against the fold change (xvec). Features above y2thresh (or
# ythresh, if y2thresh is not given) and with an absolute fold change above xthresh are highlighted.
get_volcanoplots <-
  function(xvec, yvec, up_or_down, maintext = "", ythresh = 0.05, y2thresh = NA,
           ylab, xlab, colorvec = c("darkblue", "red3"),
           col_seq = c(
             "brown", "chocolate3", "orange3", "coral",
             "pink", "skyblue", "blue", "darkblue", "purple", "violet"
           ),
           xincrement = 1, yincrement = 1, xthresh = 1, pchvec = c(21, 21),
           background.points.col = "gray50", bad.feature.index = NA, xlim.arg = NA, ylim.arg = NA) {
    min_val <- round(min(xvec, na.rm = TRUE) + 0.5)
    max_val <- round(max(xvec, na.rm = TRUE) + 0.5)
    d4 <- as.vector(xvec)
    logp <- as.vector(yvec)

    if (is_missing(up_or_down)) {
      up_or_down <- rep(1, length(yvec))
    }

    # ---- All features ----

    if (is_missing(xlim.arg) & is_missing(ylim.arg)) {
      # axes from the range of the data
      plot(d4, logp,
        xaxt = "n", ylab = ylab, xlab = xlab, yaxt = "n", cex = 0.4, cex.main = 0.7, main = maintext
      )
      axis(1, at = seq(min_val, max_val, by = xincrement), las = 2)
      axis(2, at = seq(0, (max(logp) + 2), by = yincrement), las = 2)
    } else {
      # axes chosen by the user
      plot(d4, logp,
        xaxt = "n", ylab = ylab, xlab = xlab, yaxt = "n", cex = 0.4, cex.main = 0.7, main = maintext,
        xlim = xlim.arg, ylim = ylim.arg
      )
      axis(1, at = seq(xlim.arg[1], xlim.arg[2], by = xincrement), las = 2)
      axis(2, at = seq(ylim.arg[1], ylim.arg[2], by = yincrement), las = 2)
    }

    # drawn twice, as in the original package (matters only for transparent colors)
    for (i in 1:2) {
      points(d4, logp, col = background.points.col, cex = 0.4, bg = background.points.col, pch = 21)
    }

    # ---- Selected features ----

    goodip <- which(yvec > (if (is_missing(y2thresh)) ythresh else y2thresh) & abs(xvec) > xthresh)
    goodip <- remove_bad_features(goodip, bad.feature.index)
    draw_selected_points(d4, logp, goodip, up_or_down, colorvec, pchvec, cex.center = 0.4)

    # the removed features get the color of the background points
    if (length(bad.feature.index) > 0 && !is_missing(bad.feature.index)) {
      for (i in bad.feature.index) {
        points(d4[i], logp[i], col = background.points.col, cex = 0.4, bg = background.points.col, pch = 21)
      }
    }

    # thresholds of the fold change (both directions) and of the statistic
    if (length(goodip) > 0) {
      draw_threshold(v = (-1) * xthresh)
      draw_threshold(v = xthresh)
      draw_threshold(h = ythresh)
      if (!is_missing(y2thresh)) {
        draw_threshold(h = y2thresh)
      }
    }
  }

# Bubble plot of a table with the columns x, y, statistic and, if GroupBy = TRUE, group (one panel per
# group). The size of a bubble shows the absolute value and the color the value. Returns the ggplot;
# it is also written to a pdf or png file if newdevice = TRUE.
get_bubbleplot <-
  function(Xmat, GroupBy = FALSE, xlab.name = "X", ylab.name = "Y", cex.plots = 0.8, newdevice = TRUE,
           filename = "bubbleplot", file.format = "pdf",
           plot.width = 8, plot.height = 8, plot.res = 300, color.scale = c("blue", "red"), statistic.type = "pvalue",
           reverse.yaxis = FALSE, sizerange = c(0.01, 6)) {
    old_options <- options(warn = -1)
    on.exit(options(old_options), add = TRUE)

    Xmat <- as.data.frame(Xmat)
    if (GroupBy == TRUE) {
      colnames(Xmat) <- c("X", "Y", "Statistic", "GroupBy")
    } else {
      colnames(Xmat) <- c("X", "Y", "Statistic")
    }
    Xmat$Statistic <- as.numeric(as.character(Xmat$Statistic))

    # ---- Plot ----

    p <- ggplot(Xmat, aes(x = X, y = Y)) +
      suppressWarnings(geom_point(aes(size = abs(Statistic)), pch = 21, show.legend = TRUE))

    if (GroupBy == TRUE) {
      p <- p + facet_wrap(~GroupBy, scales = "free_x", nrow = 1)
    }

    # negative values in the first color, zero in white, positive values in the second color
    p <- p + labs(x = xlab.name, y = ylab.name) +
      aes(fill = Statistic) +
      theme_bw() +
      scale_fill_gradient2(low = color.scale[1], mid = "white", high = color.scale[2]) +
      scale_size(range = sizerange)

    # white background, no grid lines, rotated labels on the x axis
    p <- p + theme(
      panel.border = element_blank(), panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.spacing = unit(1, "lines"),
      axis.line = element_line(colour = "black", linewidth = 1),
      axis.text = element_text(size = 14 * cex.plots),
      axis.title = element_text(size = 18 * cex.plots, face = "bold"),
      plot.title = element_text(hjust = 0.5, size = 18 * cex.plots),
      axis.ticks.length = unit(-0.05, "in"),
      axis.text.y = element_text(margin = unit(c(0.3, 0.3, 0.3, 0.3), "cm")),
      axis.text.x = element_text(margin = unit(c(0.3, 0.3, 0.3, 0.3), "cm")),
      axis.ticks.x = element_blank(),
      strip.background = element_rect(colour = "#f0f0f0", fill = "#f0f0f0"),
      strip.text = element_text(face = "bold")
    ) + theme(axis.text.x = element_text(angle = 45, hjust = 1))

    if (reverse.yaxis == TRUE) {
      p <- p + scale_y_discrete(limits = rev)
    }
    p <- p + theme(axis.title = element_blank())

    # ---- Output file ----

    if (newdevice == TRUE) {
      if (file.format == "pdf") {
        pdf(paste0(filename, ".pdf"), width = plot.width, height = plot.height)
      } else {
        png(paste0(filename, ".png"), width = plot.width, height = plot.height, res = plot.res, type = "cairo", units = "in")
      }
      print(p)
      dev.off()
    }

    return(p)
  }
