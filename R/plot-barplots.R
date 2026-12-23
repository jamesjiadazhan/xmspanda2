# Bar plots

# Mean and error bar by group, one plot per feature
get_barplots <-
  function(feature_table_file, class_labels_file, X = NA, Y = NA, parentoutput_dir, newdevice = FALSE,
           ylabel = "Intensity", bar.colors = NA, cex.plots = 0.6, barplot.col.opt = "journal",
           error.bar = TRUE, barplot.xaxis = "Factor2", alphabetical.order = FALSE, name = NA, study.design = "oneway", alphacol = 1) {
    analysistype <- study.design
    cex.val <- cex.plots
    xaxis <- barplot.xaxis

    if (typeof(X) == "logical") {
      data_matrix <- read.table(feature_table_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
    } else {
      data_matrix <- X
      rm(X)
    }

    dir.create(parentoutput_dir, showWarnings = FALSE)
    setwd(parentoutput_dir)

    mzlabels <- data_matrix[, 1]

    timelabels <- data_matrix[, 2]

    data_m <- data_matrix[, -c(1:2)]

    data_m <- as.matrix(data_m)

    col_samples <- TRUE

    if (typeof(Y) == "logical") {
      if (!is_missing(class_labels_file)) {
        classlabels <- read.table(class_labels_file, sep = "\t", header = TRUE)
      } else {
        classlabels <- rep("classA", dim(data_m)[2])
        classlabels <- cbind(classlabels, classlabels)

        col_samples <- FALSE
      }
    } else {
      classlabels <- Y
    }

    classlabels <- as.data.frame(classlabels)

    pairedanalysis <- FALSE
    if (analysistype == "twowayrepeat" | analysistype == "2wayrepeat" | analysistype == "onewayrepeat" | analysistype == "1wayrepeat") {
      pairedanalysis <- TRUE
    }

    if (dim(classlabels)[2] > 2) {
      if (pairedanalysis == TRUE) {
      }

      if (analysistype == "twowayrepeat" | analysistype == "2wayrepeat" | analysistype == "twoway" | analysistype == "2way") {
        Class <- paste(classlabels[, 2], ":", classlabels[, 3], sep = "")

        tabbed_groups <- TRUE
      } else {
        Class <- classlabels[, 2]

        tabbed_groups <- FALSE
      }
    } else {
      Class <- classlabels[, 2]

      tabbed_groups <- FALSE
    }

    if (alphabetical.order == FALSE) {
      Class <- factor(Class, levels = unique(Class))
    }

    class_labels_levels <- levels(as.factor(Class))

    barplot.col.opt <- barplot.col.opt[1]

    if (!is_missing(barplot.col.opt)) {
      if (barplot.col.opt[1] == "default") {
        col_vec <- c(
          "#CC0000", "#AAC000", "blue", "mediumpurple4", "mediumpurple1", "blueviolet", "cornflowerblue", "cyan4", "skyblue",
          "darkgreen", "seagreen1", "green", "yellow", "orange", "pink", "coral1", "palevioletred2",
          "red", "saddlebrown", "brown", "brown3", "white", "darkgray", "aliceblue",
          "aquamarine", "aquamarine3", "bisque", "burlywood1", "lavender", "khaki3", "black"
        )
      } else {
        if (barplot.col.opt[1] == "topo") {
          col_vec <- topo.colors(length(class_labels_levels), alpha = alphacol)
        } else {
          if (barplot.col.opt[1] == "heat") {
            col_vec <- heat.colors(length(class_labels_levels), alpha = alphacol)
          } else {
            if (barplot.col.opt[1] == "rainbow") {
              col_vec <- rainbow(length(class_labels_levels), start = 0, end = alphacol)
            } else {
              if (barplot.col.opt[1] == "terrain") {
                col_vec <- cm.colors(length(class_labels_levels), alpha = alphacol)
              } else {
                if (is_missing(barplot.col.opt)) {
                  col_vec <- c("black")
                } else {
                  if (barplot.col.opt[1] == "colorblind") {
                    if (length(class_labels_levels) < 9) {
                      col_vec <- c("#0072B2", "#E69F00", "#009E73", "#56B4E9", "#D55E00", "#CC79A7", "#E64B35FF", "grey57")
                    } else {
                      col_vec <- c(
                        "#0072B2", "#E69F00", "#009E73", "#56B4E9", "#D55E00", "#CC79A7", "#E64B35B2", "#4DBBD5B2", "#00A087B2", "#3C5488B2", "#F39B7FB2", "#8491B4B2", "#91D1C2B2", "#DC0000B2", "#7E6148B2",
                        "#374E55B2", "#DF8F44B2", "#00A1D5B2", "#B24745B2", "#79AF97B2", "#6A6599B2", "#80796BB2", "#0073C2B2", "#EFC000B2", "#868686B2", "#CD534CB2", "#7AA6DCB2", "#003C67B2", "grey57"
                      )
                    }
                  } else {
                    check_brewer <- grep(pattern = "brewer", x = barplot.col.opt)

                    if (length(check_brewer) > 0) {
                      barplot.col.opt <- gsub(x = barplot.col.opt, pattern = "brewer.", replacement = "")
                      col_vec <- colorRampPalette(brewer_palette(barplot.col.opt))(length(class_labels_levels))
                    } else {
                      if (barplot.col.opt[1] == "journal") {
                        col_vec <- c(
                          "#0072B2", "#E69F00", "#009E73", "#56B4E9", "#D55E00", "#CC79A7", "#E64B35FF", "#3C5488FF", "#F39B7FFF",
                          "#8491B4FF", "#91D1C2FF", "#DC0000FF", "#B09C85FF", "#5F559BFF",
                          "#808180FF", "#20854EFF", "#FFDC91FF", "#B24745FF",
                          "#374E55FF", "#8F7700FF", "#5050FFFF", "#6BD76BFF",
                          "#E64B3519", "#4DBBD519", "#631879E5", "grey75"
                        )
                        if (length(class_labels_levels) < 8) {
                          col_vec <- c("#0072B2", "#E69F00", "#009E73", "#56B4E9", "#D55E00", "#CC79A7", "grey75")
                        } else {
                          if (length(class_labels_levels) <= 28) {
                            col_vec <- c(
                              "#0072B2", "#E69F00", "#009E73", "#56B4E9", "#D55E00", "#CC79A7", "#E64B35FF", "#3C5488FF", "#F39B7FFF",
                              "#8491B4FF", "#91D1C2FF", "#DC0000FF", "#B09C85FF", "#5F559BFF",
                              "#808180FF", "#20854EFF", "#FFDC91FF", "#B24745FF",
                              "#374E55FF", "#8F7700FF", "#5050FFFF", "#6BD76BFF", "#8BD76BFF",
                              "#E64B3519", "#9DBBD0FF", "#631879E5", "#666666", "grey75"
                            )
                          } else {
                            colfunc <- colorRampPalette(c("#0072B2", "#E69F00", "#009E73", "#56B4E9", "#D55E00", "#CC79A7", "grey75"))
                            col_vec <- colfunc(length(class_labels_levels))

                            col_vec <- col_vec[sample(col_vec)]
                          }
                        }
                      } else {
                        col_vec <- barplot.col.opt
                      }
                    }
                  }
                }
              }
            }
          }
        }
      }
    } else {
      col_vec <- c("grey57")
    }

    mtcars <- t(data_m)
    Class <- as.character(Class)

    col_vec <- alpha(col_vec, alphacol)

    if (newdevice == TRUE) {
      pdf("barplots.pdf")

      plot(0:10, type = "n", xaxt = "n", yaxt = "n", bty = "n", xlab = "", ylab = "")

      text(5, 8, "Barplots using the\n normalized intensities/adundance levels")
    }

    myData_list <- new("list")

    time_start <- Sys.time()
    if (tabbed_groups == FALSE) {
      mtcars <- cbind(Class, mtcars)
      mtcars <- as.data.frame(mtcars)
      mtcars <- do.call(data.frame, mtcars)

      if (alphabetical.order == FALSE) {
        mtcars$Class <- factor(mtcars$Class, levels = unique(mtcars$Class))
      }

      mtcars_sum <- do.call(data.frame, aggregate(list(mtcars[-c(1)]), by = list(mtcars$Class), FUN = function(x) {
        x <- as.numeric(as.character(x))
        c(mean = mean(x), sd = sd(x), n = length(x), se = sd(x) / sqrt(length(x)))
      }))

      label_inc_list <- seq(2, dim(mtcars_sum)[2], 4)
      myData_list <- lapply(seq(2, dim(mtcars_sum)[2], 4), function(i) {
        myData <- mtcars_sum[, c(1, i:(i + 3))]
        colnames(myData) <- c("Class", "Intensity", "sd", "n", "se")

        get_label_ind <- which(label_inc_list == i)

        round_mzval <- mzlabels[get_label_ind]
        round_timeval <- timelabels[get_label_ind]

        if (is_missing(name[1])) {
          mzlabel_cur <- paste("mz_time: ", round_mzval, "_", round_timeval, sep = "")
        } else {
          mzlabel_cur <- name[get_label_ind]
        }

        ymax <- myData$Intensity + 1.96 * myData$se

        ymin <- myData$Intensity - 1.96 * myData$se

        max_yval <- ceiling(max((myData$Intensity + (3 * myData$se)), na.rm = TRUE))

        min_yval <- max(0, floor(min((myData$Intensity - (3 * myData$se)), na.rm = TRUE)))

        below_zero_check <- which(ymin < 0)
        if (length(below_zero_check) > 0) {
          ymin[below_zero_check] <- 0
        }

        myData$Class <- as.factor(myData$Class)

        colnames(myData) <- c("Class", "Intensity", "sd", "n", "se")

        t1 <- table(myData$Class)

        barplot.col.opt1 <- rep(col_vec[1:length(t1)], t1)

        w <- 0.1
        par(omd = c(0, 1 - w, 0, 1), cex.main = 0.7)
        ylim <- range(pretty(c(min_yval, ymax)))
        rnum <- length(unique(myData$Class))
        if (rnum < 7) {
          space_vec <- c(2, 2, 1.5, 1, 0.5, 0.25)
          name_vec <- unique(myData$Class)
          barCenters <- barplot(myData$Intensity, ylab = ylabel, xlab = "", main = mzlabel_cur, col = barplot.col.opt1, width = 0.125, xlim = c(0, 1), names.arg = NULL, xpd = FALSE, space = space_vec[rnum], ylim = ylim)
        } else {
          barCenters <- barplot(myData$Intensity, ylab = ylabel, xlab = "", main = mzlabel_cur, col = barplot.col.opt1, space = 0.1, names.arg = NULL, xpd = FALSE, ylim = ylim)
        }

        if (error.bar == TRUE) {
          arrows(barCenters, ymin, barCenters, ymax, angle = 90, code = 3, lty = 1, lwd = 1.25, length = 0.05)
        }

        legend(par("usr")[2], par("usr")[4], bty = "n", xpd = NA, unique(myData$Class), col = col_vec[1:length(t1)], pch = rep(19, length(col_vec[1:length(t1)])), pt.cex = 0.6, title = "Class", cex = 0.8)

        return(myData)
      })
    } else {
      mtcars <- cbind(classlabels[, 2:3], mtcars)
      mtcars <- as.data.frame(mtcars)
      cnames_mtcars <- colnames(mtcars)
      cnames_mtcars[1:2] <- c("Factor1", "Factor2")
      colnames(mtcars) <- cnames_mtcars
      mtcars <- do.call(data.frame, mtcars)

      if (alphabetical.order == FALSE) {
        mtcars$Factor1 <- factor(mtcars$Factor1, levels = unique(mtcars$Factor1))
        mtcars$Factor2 <- factor(mtcars$Factor2, levels = unique(mtcars$Factor2))
      }

      mtcars_sum <- do.call(data.frame, aggregate(list(mtcars[-c(1:2)]), by = list(Factor1 = mtcars$Factor1, Factor2 = mtcars$Factor2), FUN = function(x) {
        x <- as.numeric(as.character(x))
        c(mean = mean(x), sd = sd(x), n = length(x), se = sd(x) / sqrt(length(x)))
      }))

      label_inc_list <- seq(3, dim(mtcars_sum)[2], 4)
      myData_list <- lapply(seq(3, dim(mtcars_sum)[2], 4), function(i) {
        myData <- mtcars_sum[, c(1:2, i:(i + 3))]
        colnames(myData) <- c("Factor1", "Factor2", "Intensity", "sd", "n", "se")

        if (xaxis == "Factor1") {
          tabbedMeans <- tapply(
            myData$Intensity, list(myData$Factor2, myData$Factor1),
            function(x) c(x = x)
          )

          tabbedSE <- tapply(
            myData$se, list(myData$Factor2, myData$Factor1),
            function(x) c(x = x)
          )
        } else {
          if (xaxis == "Factor2") {
            tabbedMeans <- tapply(
              myData$Intensity, list(myData$Factor1, myData$Factor2),
              function(x) c(x = x)
            )

            tabbedSE <- tapply(
              myData$se, list(myData$Factor1, myData$Factor2),
              function(x) c(x = x)
            )
          }
        }
        get_label_ind <- which(label_inc_list == i)
        round_mzval <- mzlabels[get_label_ind]
        round_timeval <- timelabels[get_label_ind]

        if (is_missing(name[1])) {
          mzlabel_cur <- paste("mz_time: ", round_mzval, "_", round_timeval, sep = "")
        } else {
          mzlabel_cur <- name[get_label_ind]
        }

        ymax <- tabbedMeans + 1.96 * tabbedSE

        ymin <- tabbedMeans - 1.96 * tabbedSE

        max_yval <- ceiling(max((tabbedMeans + (3 * tabbedSE)), na.rm = TRUE))

        min_yval <- max(0, floor(min((tabbedMeans - (3 * tabbedSE)), na.rm = TRUE)))

        below_zero_check <- which(ymin < 0)

        if (length(below_zero_check) > 0) {
          ymin[below_zero_check] <- 0
        }

        if (xaxis == "Factor2") {
          t1 <- table(factor(myData$Factor1))
          t2 <- table(factor(myData$Factor2))
        } else {
          t1 <- table(factor(myData$Factor2))
          t2 <- table(factor(myData$Factor1))
        }

        barplot.col.opt1 <- rep(col_vec[1:length(t1)], length(t2))

        w <- 0.1
        par(omd = c(0, 1 - w, 0, 1), cex.main = 1)
        ylim <- range(pretty(c(min_yval, ymax)))

        barCenters <- barplot(tabbedMeans, beside = TRUE, ylab = ylabel, xlab = "", main = mzlabel_cur, col = barplot.col.opt1, las = 1, names.arg = unique(myData$Class), xpd = FALSE, border = "black", ylim = ylim)

        segments(barCenters, ymin, barCenters, ymax, lwd = 1.25)

        if (error.bar == TRUE) {
          arrows(barCenters, ymin, barCenters, ymax, lwd = 1.25, angle = 90, code = 3, length = 0.05)
        }

        if (xaxis == "Factor1") {
          legend(par("usr")[2], par("usr")[4], bty = "n", xpd = NA, unique(myData$Factor2), col = col_vec[1:length(t1)], pch = rep(19, length(col_vec[1:length(t1)])), pt.cex = 0.6, title = "", cex = 0.8)
        } else {
          legend(par("usr")[2], par("usr")[4], bty = "n", xpd = NA, unique(myData$Factor1), col = col_vec[1:length(t1)], pch = rep(19, length(col_vec[1:length(t1)])), pt.cex = 0.6, title = "", cex = 0.8)
        }
        return(myData)
      })
    }

    if (newdevice == TRUE) {
      try(dev.off(), silent = TRUE)
    }
  }

# One bar per sample
get_individualsampleplots <-
  function(feature_table_file, class_labels_file, X = NA, Y = NA, parentoutput_dir, newdevice = FALSE,
           ylabel = "Intensity", bar.colors = NA, cex.plots = 0.75, sample.col.opt = c("grey57"), alphabetical.order = FALSE, name = NA) {
    cex.val <- cex.plots

    plottype <- "barplot"

    if (typeof(X) == "logical") {
      data_matrix <- read.table(feature_table_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
    } else {
      data_matrix <- X
      rm(X)
    }

    par(mfrow = c(1, 1), family = "sans", cex = cex.val)
    alphacol <- 0.3

    dir.create(parentoutput_dir, showWarnings = FALSE)
    setwd(parentoutput_dir)

    mzlabels <- data_matrix[, 1]

    timelabels <- data_matrix[, 2]

    data_m <- data_matrix[, -c(1:2)]

    data_m <- as.matrix(data_m)

    col_samples <- TRUE

    if (typeof(Y) == "logical") {
      if (!is_missing(class_labels_file)) {
        classlabels <- read.table(class_labels_file, sep = "\t", header = TRUE)
      } else {
        classlabels <- rep("classA", dim(data_m)[2])
        classlabels <- cbind(classlabels, classlabels)

        col_samples <- FALSE
      }
    } else {
      classlabels <- Y
    }

    classlabels <- as.data.frame(classlabels)

    if (dim(classlabels)[2] > 2) {
      Class <- paste(classlabels[, 2], ":", classlabels[, 3], sep = "")
    } else {
      Class <- classlabels[, 2]
    }

    # keeps the class order same as in the input file; avoids arrangement by alphabetical order
    if (alphabetical.order == FALSE) {
      Class <- factor(Class, levels = unique(Class))
    }

    class_labels_levels <- levels(as.factor(Class))

    if (sample.col.opt[1] == "default") {
      col_vec <- c(
        "#CC0000", "#AAC000", "blue", "mediumpurple4", "mediumpurple1", "blueviolet", "cornflowerblue", "cyan4", "skyblue",
        "darkgreen", "seagreen1", "green", "yellow", "orange", "pink", "coral1", "palevioletred2",
        "red", "saddlebrown", "brown", "brown3", "white", "darkgray", "aliceblue",
        "aquamarine", "aquamarine3", "bisque", "burlywood1", "lavender", "khaki3", "black"
      )
    } else {
      if (sample.col.opt[1] == "topo") {
        col_vec <- topo.colors(length(class_labels_levels), alpha = alphacol)
      } else {
        if (sample.col.opt[1] == "heat") {
          col_vec <- heat.colors(length(class_labels_levels), alpha = alphacol)
        } else {
          if (sample.col.opt[1] == "rainbow") {
            col_vec <- rainbow(length(class_labels_levels), start = 0, end = alphacol)
          } else {
            if (sample.col.opt[1] == "terrain") {
              col_vec <- cm.colors(length(class_labels_levels), alpha = alphacol)
            } else {
              if (sample.col.opt[1] == "colorblind") {
                if (length(class_labels_levels) < 9) {
                  col_vec <- c("#0072B2", "#E69F00", "#009E73", "#56B4E9", "#D55E00", "#CC79A7", "#E64B35FF", "grey57")
                } else {
                  col_vec <- c(
                    "#0072B2", "#E69F00", "#009E73", "#56B4E9", "#D55E00", "#CC79A7", "#E64B35B2", "#4DBBD5B2", "#00A087B2", "#3C5488B2", "#F39B7FB2", "#8491B4B2", "#91D1C2B2", "#DC0000B2", "#7E6148B2",
                    "#374E55B2", "#DF8F44B2", "#00A1D5B2", "#B24745B2", "#79AF97B2", "#6A6599B2", "#80796BB2", "#0073C2B2", "#EFC000B2", "#868686B2", "#CD534CB2", "#7AA6DCB2", "#003C67B2", "grey57"
                  )
                }
              } else {
                check_brewer <- grep(pattern = "brewer", x = sample.col.opt)

                if (length(check_brewer) > 0) {
                  sample.col.opt_temp <- gsub(x = sample.col.opt, pattern = "brewer.", replacement = "")
                  col_vec <- colorRampPalette(brewer_palette(sample.col.opt_temp))(length(class_labels_levels))
                } else {
                  if (sample.col.opt[1] == "journal") {
                    col_vec <- c(
                      "#0072B2", "#E69F00", "#009E73", "#56B4E9", "#D55E00", "#CC79A7", "#E64B35FF", "#3C5488FF", "#F39B7FFF",
                      "#8491B4FF", "#91D1C2FF", "#DC0000FF", "#B09C85FF", "#5F559BFF",
                      "#808180FF", "#20854EFF", "#FFDC91FF", "#B24745FF",
                      "#374E55FF", "#8F7700FF", "#5050FFFF", "#6BD76BFF",
                      "#E64B3519", "#4DBBD519", "#631879E5", "grey75"
                    )
                    if (length(class_labels_levels) < 8) {
                      col_vec <- c("#0072B2", "#E69F00", "#009E73", "#56B4E9", "#D55E00", "#CC79A7", "grey75")
                    } else {
                      if (length(class_labels_levels) <= 28) {
                        col_vec <- c(
                          "#0072B2", "#E69F00", "#009E73", "#56B4E9", "#D55E00", "#CC79A7", "#E64B35FF", "#3C5488FF", "#F39B7FFF",
                          "#8491B4FF", "#91D1C2FF", "#DC0000FF", "#B09C85FF", "#5F559BFF",
                          "#808180FF", "#20854EFF", "#FFDC91FF", "#B24745FF",
                          "#374E55FF", "#8F7700FF", "#5050FFFF", "#6BD76BFF", "#8BD76BFF",
                          "#E64B3519", "#9DBBD0FF", "#631879E5", "#666666", "grey75"
                        )
                      } else {
                        colfunc <- colorRampPalette(c("#0072B2", "#E69F00", "#009E73", "#56B4E9", "#D55E00", "#CC79A7", "grey75"))
                        col_vec <- colfunc(length(class_labels_levels))

                        col_vec <- col_vec[sample(col_vec)]
                      }
                    }
                  } else {
                    if (length(sample.col.opt) == 1) {
                      col_vec <- rep(sample.col.opt, length(class_labels_levels))
                    } else {
                      if (length(sample.col.opt) >= length(class_labels_levels)) {
                        col_vec <- sample.col.opt
                        col_vec <- rep(col_vec, length(class_labels_levels))
                      } else {
                        colfunc <- colorRampPalette(sample.col.opt)
                        col_vec <- colfunc(length(class_labels_levels))
                      }
                    }
                  }
                }
              }
            }
          }
        }
      }
    }

    mtcars <- t(data_m)
    Class <- as.character(Class)

    barplot.col.opt <- col_vec

    mtcars <- cbind(Class, mtcars)
    mtcars <- as.data.frame(mtcars)

    mtcars <- mtcars[order(mtcars$Class), ]

    if (newdevice == TRUE) {
      pdf("individual.sample.plots.pdf")
    }

    col_per_group <- {}
    pch_per_group <- {}

    l2 <- levels(as.factor(Class))
    col1 <- rep("red", length(Class))

    par_rows <- 2
    max_per_row <- 2

    myData_list <- new("list")

    mtcars <- do.call(data.frame, mtcars)

    lapply(2:dim(mtcars)[2], function(i) {
      x <- as.numeric(as.character(mtcars[, i]))

      myData <- x

      myData <- cbind(mtcars$Class, myData)
      colnames(myData) <- c("Class", "Intensity")

      myData <- as.data.frame(myData)
      myData <- myData[order(myData$Class), ]

      round_mzval <- mzlabels[(i - 1)]
      round_timeval <- timelabels[(i - 1)]

      if (is_missing(name[1])) {
        mzlabel_cur <- paste("mz_time: ", round_mzval, "_", round_timeval, sep = "")
      } else {
        mzlabel_cur <- name[i - 1]
      }

      t1 <- table(myData$Class)
      if (length(barplot.col.opt) < 2) {
        barplot.col.opt1 <- rep(barplot.col.opt, length(myData$Class))
      } else {
        if (length(barplot.col.opt) == length(levels(factor(myData$Class)))) {
          barplot.col.opt1 <- rep(barplot.col.opt[1:length(t1)], t1)
        } else {
          barplot.col.opt1 <- rep(barplot.col.opt[1:length(t1)], t1)
        }
      }

      if (alphabetical.order == FALSE) {
        myData$Class <- factor(myData$Class, levels = unique(myData$Class))
      } else {
        myData$Class <- factor(myData$Class)
      }
      Samples <- seq(1, nrow(myData))
      Var2 <- rep(1, nrow(myData))
      myData <- cbind(myData, Samples, Var2)

      if (plottype == "barplot") {
        w <- 0.1
        par(omd = c(0, 1 - w, 0, 1), cex.main = 0.7)

        min_yval <- min(myData[, 2], na.rm = TRUE)
        ymax <- max(myData[, 2], na.rm = TRUE)
        ylim <- range(pretty(c(min_yval, ymax)))

        plot(as.vector(myData[, 2]), col = c(barplot.col.opt1), main = mzlabel_cur, ylab = ylabel, xlab = "Sample", type = "h", lwd = 2, ylim = ylim)

        legend(par("usr")[2], par("usr")[4], bty = "n", xpd = NA, levels(as.factor(mtcars$Class)), col = col_vec[1:length(t1)], pch = rep(19, length(col_vec[1:length(t1)])), pt.cex = 0.6, title = "Class", cex = 0.8)
      } else {
        if (plottype == "point") {
          plot(as.vector(myData[, 2]), col = c(barplot.col.opt1), main = mzlabel_cur, ylab = ylabel, xlab = "Samples", type = "p", ylim = range(pretty(c(0, max(myData[, 2], na.rm = TRUE)))))
        } else {
          if (plottype == "ggplot") {
            p <- ggplot(data = myData, aes(x = Class, y = Intensity, fill = Class)) +
              scale_fill_manual(values = c(barplot.col.opt1)) +
              ylab(ylabel)
            p <- p + geom_point(size = cex.plots) + ggtitle(mzlabel_cur)
            print(p)
          }
        }
      }
    })
    if (newdevice == TRUE) {
      try(dev.off(), silent = TRUE)
    }
  }
