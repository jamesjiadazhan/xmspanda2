# Manhattan, volcano and bubble plots

# Statistic against m/z or retention time
get_manhattanplots <-
  function(xvec, yvec, up_or_down, maintext = "", ythresh = 0.05, y2thresh = NA, ylab, xlab, colorvec = c("darkblue", "red3"),
           col_seq = c("brown", "chocolate3", "orange3", "coral", "pink", "skyblue", "blue", "darkblue", "purple", "violet"), xincrement = 100, yincrement = 1,
           pchvec = c(21, 21), background.points.col = "black", bad.feature.index = NA) {
    d4 <- xvec
    min_val <- min(c(0, d4), na.rm = TRUE)[1]
    max_val <- max(d4, na.rm = TRUE)[1]

    windowsize <- xincrement

    d4 <- as.vector(d4)
    pvalues <- as.vector(yvec)

    logp <- as.vector(yvec)

    if (is_missing(up_or_down)) {
      up_or_down <- rep(1, length(yvec))
    }

    max_yval <- max(yvec, na.rm = TRUE)[1] + 1.96 * (sd(yvec, na.rm = TRUE) / (sqrt(length(yvec))))

    plot(d4, logp, xaxt = "n", ylab = ylab, xlab = xlab, xaxt = "n", yaxt = "n", cex = 0.4, cex.main = 0.7, main = maintext, ylim = range(pretty(c(0, max(logp)))))

    axis(1, at = seq(min_val, max_val, by = xincrement), las = 2)
    axis(2, at = seq(0, (max(logp) + 2), by = yincrement), las = 2)

    if (length(col_seq) > 1) {
      s1 <- seq(windowsize, max_val, windowsize)
      points(d4[which(d4 >= 0 & d4 <= windowsize)], logp[which(d4 >= 0 & d4 <= windowsize)], col = col_seq[1], cex = 0.4, pch = 21, bg = background.points.col)
      for (i in 1:(length(s1) - 1))
      {
        points(d4[which(d4 > s1[i] & d4 <= s1[i + 1])], logp[which(d4 > s1[i] & d4 <= s1[i + 1])], col = col_seq[i + 1], cex = 0.4, pch = 21, bg = background.points.col)
      }
    } else {
      points(d4, logp, col = background.points.col, bg = background.points.col, cex = 0.4, pch = 21)
    }

    if (is_missing(y2thresh)) {
      goodip <- which(yvec > ythresh)
    } else {
      goodip <- which(yvec > y2thresh)
    }

    if (length(bad.feature.index) > 0) {
      if (!is_missing(bad.feature.index)) {
        if (length(goodip) > 0) {
          check_bad_feat_index <- which(goodip %in% bad.feature.index)

          if (length(check_bad_feat_index) > 0) {
            goodip <- goodip[-check_bad_feat_index]
          }
        }
      }
    }

    for (i in goodip) {
      if (up_or_down[i] > 0) {
        points(d4[i], logp[i], col = colorvec[1], cex = 0.8, pch = pchvec[1], bg = colorvec[1])
        points(d4[i], logp[i], col = colorvec[1], cex = 0.2, bg = colorvec[1])
      } else {
        points(d4[i], logp[i], col = colorvec[2], cex = 0.8, pch = pchvec[2], bg = colorvec[2])
        points(d4[i], logp[i], col = colorvec[2], cex = 0.2, bg = colorvec[2])
      }
    }

    if (length(bad.feature.index) > 0) {
      if (!is_missing(bad.feature.index)) {
        for (i in bad.feature.index) {
          points(d4[i], logp[i], col = background.points.col, cex = 0.4, pch = pchvec[1], bg = background.points.col)
        }
      }
    }

    if (length(goodip) > 0) {
      abline(h = ythresh, col = "gray8", lty = 2, lwd = 0.8)
      if (!is_missing(y2thresh)) {
        abline(h = y2thresh, col = "gray8", lty = 2, lwd = 0.8)
      }
    }
  }

# Statistic against fold change
get_volcanoplots <-
  function(xvec, yvec, up_or_down, maintext = "", ythresh = 0.05, y2thresh = NA,
           ylab, xlab, colorvec = c("darkblue", "red3"),
           col_seq = c(
             "brown", "chocolate3", "orange3", "coral",
             "pink", "skyblue", "blue", "darkblue", "purple", "violet"
           ),
           xincrement = 1, yincrement = 1, xthresh = 1, pchvec = c(21, 21),
           background.points.col = "gray50", bad.feature.index = NA, xlim.arg = NA, ylim.arg = NA) {
    d4 <- xvec
    min_val <- round(min(d4, na.rm = TRUE) + 0.5)
    max_val <- round(max(d4, na.rm = TRUE) + 0.5)

    windowsize <- xincrement

    d4 <- as.vector(d4)

    logp <- as.vector(yvec)

    if (is_missing(up_or_down)) {
      up_or_down <- rep(1, length(yvec))
    }

    if (is_missing(xlim.arg) & is_missing(ylim.arg)) {
      plot(d4, logp, xaxt = "n", ylab = ylab, xlab = xlab, xaxt = "n", yaxt = "n", cex = 0.4, cex.main = 0.7, main = maintext)
      axis(1, at = seq(min_val, max_val, by = xincrement), las = 2)
      axis(2, at = seq(0, (max(logp) + 2), by = yincrement), las = 2)
    } else {
      plot(d4, logp, xaxt = "n", ylab = ylab, xlab = xlab, xaxt = "n", yaxt = "n", cex = 0.4, cex.main = 0.7, main = maintext, xlim = xlim.arg, ylim = ylim.arg)
      axis(1, at = seq(xlim.arg[1], xlim.arg[2], by = xincrement), las = 2)
      axis(2, at = seq(ylim.arg[1], ylim.arg[2], by = yincrement), las = 2)
    }

    points(d4, logp, col = background.points.col, cex = 0.4, bg = background.points.col, pch = 21)
    points(d4, logp, col = background.points.col, cex = 0.4, bg = background.points.col, pch = 21)

    if (is_missing(y2thresh)) {
      goodip <- which(yvec > ythresh & abs(xvec) > xthresh)
    } else {
      goodip <- which(yvec > y2thresh & abs(xvec) > xthresh)
    }

    if (length(bad.feature.index) > 0) {
      if (!is_missing(bad.feature.index)) {
        if (length(goodip) > 0) {
          check_bad_feat_index <- which(goodip %in% bad.feature.index)

          if (length(check_bad_feat_index) > 0) {
            goodip <- goodip[-check_bad_feat_index]
          }
        }
      }
    }

    for (i in goodip) {
      if (up_or_down[i] > 0) {
        points(d4[i], logp[i], col = colorvec[1], cex = 0.8, pch = pchvec[1], bg = colorvec[1])
        points(d4[i], logp[i], col = colorvec[1], cex = 0.4, bg = colorvec[1])
      } else {
        points(d4[i], logp[i], col = colorvec[2], cex = 0.8, pch = pchvec[2], bg = colorvec[2])
        points(d4[i], logp[i], col = colorvec[2], cex = 0.4, bg = colorvec[2])
      }
    }
    if (length(bad.feature.index) > 0) {
      if (!is_missing(bad.feature.index)) {
        for (i in bad.feature.index) {
          points(d4[i], logp[i], col = background.points.col, cex = 0.4, bg = background.points.col, pch = 21)
        }
      }
    }

    if (length(goodip) > 0) {
      abline(v = (-1) * xthresh, col = "gray8", lty = 2, lwd = 0.8)
      abline(v = xthresh, col = "gray8", lty = 2, lwd = 0.8)

      abline(h = ythresh, col = "gray8", lty = 2, lwd = 0.8)

      if (!is_missing(y2thresh)) {
        abline(h = y2thresh, col = "gray8", lty = 2, lwd = 0.8)
      }
    }
  }

# Matrix as bubbles; size and color show the values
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

    if (statistic.type == "pvalue") {
      p <- ggplot(
        Xmat,
        aes(x = X, y = Y)
      ) +
        suppressWarnings(geom_point(aes(size = abs(Statistic)), pch = 21, show.legend = TRUE))
    } else {
      if (statistic.type == "correlation") {
        p <- ggplot(
          Xmat,
          aes(x = X, y = Y)
        ) +
          suppressWarnings(geom_point(aes(size = abs(Statistic)), pch = 21, show.legend = TRUE))
      } else {
        p <- ggplot(
          Xmat,
          aes(x = X, y = Y)
        ) +
          suppressWarnings(geom_point(aes(size = abs(Statistic)), pch = 21, show.legend = TRUE))
      }
    }

    if (GroupBy == TRUE) {
      p <- p + facet_wrap(~GroupBy, scales = "free_x", nrow = 1)
    }

    p <- p + labs(x = xlab.name, y = ylab.name)

    p <- p + aes(fill = Statistic) + theme_bw()

    p <- p + scale_fill_gradient2(low = color.scale[1], mid = "white", high = color.scale[2]) + scale_size(range = sizerange)

    p <- p + theme(
      panel.border = element_blank(), panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.spacing = unit(1, "lines"),
      axis.line = element_line(colour = "black", linewidth = 1),
      axis.text = element_text(size = 14 * cex.plots), axis.title = element_text(size = 18 * cex.plots, face = "bold"),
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

    if (newdevice == TRUE) {
      if (file.format == "pdf") {
        fname <- paste(filename, ".pdf", sep = "")

        pdf(fname, width = plot.width, height = plot.height)
      } else {
        fname <- paste(filename, ".png", sep = "")

        png(fname, width = plot.width, height = plot.height, res = plot.res, type = "cairo", units = "in")
      }

      print(p)

      dev.off()
    } else {
    }

    return(p)
  }
