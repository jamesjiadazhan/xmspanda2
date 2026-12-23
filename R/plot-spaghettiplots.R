# Line plots of single subjects

# One line per subject
get_spaghettiplots <-
  function(X, Y, feature_table_file, parentoutput_dir, class_labels_file, boxplot.col.opt = "journal", alphacol = 0.3, newdevice = TRUE, cex.plots = 0.8,
           replace.by.NA = FALSE, pairedanalysis = FALSE, filename = "", ylabel = "Intensity",
           alphabetical.order = FALSE, name = NA, add.jitter = TRUE, add.pvalues = TRUE, class.levels = NA, fill.plots = FALSE, connectpairedsamples = FALSE,
           boxplot.type = "ggplot", study.design = c(
             "multiclass", "onewayanova", "twowayanova", "onewayanovarepeat",
             "twowayanovarepeat"
           ), multiple.figures.perpanel = TRUE,
           ggplot.type1 = TRUE, replace.outliers = FALSE, plot.height = 8, plot.width = 8, ...) {
    analysistype <- study.design[1]

    if (boxplot.type == "ggplot") {
    } else {
    }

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
    rm(X)
    rm(Y)
    cnames <- colnames(data_matrix)
    cnames <- tolower(cnames)

    check_names <- grep(cnames, pattern = "^name$")

    if (length(check_names) > 0) {
      if (check_names == 1) {
        check_names1 <- grep(cnames, pattern = "^mz$")
        check_names2 <- grep(cnames, pattern = "^time$")

        if (length(check_names1) < 1 & length(check_names2) < 1) {
          mz <- seq(1.00001, nrow(data_matrix) + 1, 1)
          time <- seq(1.01, nrow(data_matrix) + 1, 1.00)
          check_ind <- gregexpr(cnames, pattern = "^name$")
          check_ind <- which(check_ind > 0)
          data_matrix <- as.data.frame(data_matrix)

          Name <- as.character(data_matrix[, check_ind])

          data_matrix <- cbind(mz, time, data_matrix[, -check_ind])
          names_with_mz_time <- cbind(Name, mz, time)

          names_with_mz_time <- as.data.frame(names_with_mz_time)
          data_matrix <- as.data.frame(data_matrix)

          write.table(names_with_mz_time, file = "Name_mz_time_mapping.txt", sep = "\t", row.names = FALSE)
        } else {
          if (length(check_names1) > 0 & length(check_names2) > 0) {
            check_ind <- gregexpr(cnames, pattern = "^name$")
            check_ind <- which(check_ind > 0)
            Name <- as.character(data_matrix[, check_ind])
            data_matrix <- data_matrix[, -check_ind]
            names_with_mz_time <- cbind(Name, data_matrix$mz, data_matrix$time)
            colnames(names_with_mz_time) <- c("Name", "mz", "time")
            names_with_mz_time <- as.data.frame(names_with_mz_time)
            data_matrix <- as.data.frame(data_matrix)
            write.table(names_with_mz_time, file = "Name_mz_time_mapping.txt", sep = "\t", row.names = FALSE)
          }
        }
      }
    } else {
      check_names1 <- grep(cnames[1], pattern = "^mz$")
      check_names2 <- grep(cnames[2], pattern = "^time$")
      if (length(check_names1) < 1 || length(check_names2) < 1) {
        stop("Invalid feature table format. The format should be either Name in column A or mz and time in columns A and B. Please check example files.")
      }
    }

    dir.create(parentoutput_dir, showWarnings = FALSE)
    setwd(parentoutput_dir)

    data_m <- data_matrix[, -c(1:2)]

    data_m <- as.matrix(data_m)

    mzvec <- data_matrix[, 1]
    timevec <- data_matrix[, 2]
    goodfeats <- data_m
    rm(data_m)

    multiple.groups <- FALSE

    study.design <- study.design[1]
    if (study.design == "onewayanovarepeat" | study.design == "twowayanovarepeat" | study.design == "twowayrepeat" | study.design == "onewayrepeat") {
      pairedanalysis <- TRUE
    }

    if (pairedanalysis == TRUE) {
      print("Using column 2 as subject identifiers")
      paireddesign <- classlabels[, 2]

      classlabels <- classlabels[, -c(2)]
    }

    if (dim(classlabels)[2] > 2) {
      if (study.design == "twowayanova" | study.design == "twowayanovarepeat" | study.design == "twoway" | study.design == "twowayrepeat") {
        Class <- paste(classlabels[, 2], ":", classlabels[, 3], sep = "")

        multiple.groups <- TRUE
      } else {
        if (study.design == "onewayanova" | study.design == "onewayanovarepeat" | study.design == "oneway") {
          Class <- classlabels[, 2]
        } else {
          Class <- classlabels[, 2]
        }
      }
    } else {
      Class <- classlabels[, 2]
    }

    if (alphabetical.order == FALSE) {
      Class <- factor(Class, levels = unique(Class))
    }

    class_levels <- levels(as.factor(Class))

    class_labels_levels <- levels(as.factor(Class))
    ordered_labels <- Class

    class_label_alphabets <- paste("C", 1:length(class_labels_levels), sep = "")

    if (is_missing(boxplot.col.opt)) {
      col_vec <- rep(c("white"), length(class_labels_levels))
      boxplot.col.opt <- col_vec
    }

    if (boxplot.col.opt[1] == "default") {
      col_vec <- c(
        "#CC0000", "#AAC000", "blue", "mediumpurple4", "mediumpurple1", "blueviolet", "cornflowerblue", "cyan4", "skyblue",
        "darkgreen", "seagreen1", "green", "yellow", "orange", "pink", "coral1", "palevioletred2",
        "red", "saddlebrown", "brown", "brown3", "white", "darkgray", "aliceblue",
        "aquamarine", "aquamarine3", "bisque", "burlywood1", "lavender", "khaki3", "black"
      )
    } else {
      if (boxplot.col.opt[1] == "topo") {
        col_vec <- topo.colors(length(class_labels_levels), alpha = alphacol)
      } else {
        if (boxplot.col.opt[1] == "heat") {
          col_vec <- heat.colors(length(class_labels_levels), alpha = alphacol)
        } else {
          if (boxplot.col.opt[1] == "rainbow") {
            col_vec <- rainbow(length(class_labels_levels), start = 0, end = alphacol)
          } else {
            if (boxplot.col.opt[1] == "terrain") {
              col_vec <- cm.colors(length(class_labels_levels), alpha = alphacol)
            } else {
              if (boxplot.col.opt[1] == "colorblind") {
                if (length(class_labels_levels) < 9) {
                  col_vec <- c("#0072B2", "#E69F00", "#009E73", "#56B4E9", "#D55E00", "#CC79A7", "#E64B35FF", "grey57")
                } else {
                  col_vec <- c(
                    "#0072B2", "#E69F00", "#009E73", "#56B4E9", "#D55E00", "#CC79A7", "#E64B35B2", "#4DBBD5B2", "#00A087B2", "#3C5488B2", "#F39B7FB2", "#8491B4B2", "#91D1C2B2", "#DC0000B2", "#7E6148B2",
                    "#374E55B2", "#DF8F44B2", "#00A1D5B2", "#B24745B2", "#79AF97B2", "#6A6599B2", "#80796BB2", "#0073C2B2", "#EFC000B2", "#868686B2", "#CD534CB2", "#7AA6DCB2", "#003C67B2", "grey57"
                  )
                }
              } else {
                check_brewer <- grep(pattern = "brewer", x = boxplot.col.opt)

                if (length(check_brewer) > 0) {
                  boxplot.col.opt <- gsub(x = boxplot.col.opt, pattern = "brewer.", replacement = "")
                  col_vec <- colorRampPalette(brewer_palette(boxplot.col.opt))(length(class_labels_levels))
                } else {
                  if (boxplot.col.opt[1] == "journal") {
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
                    col_vec <- boxplot.col.opt
                    col_vec <- rep(col_vec, length(class_labels_levels))
                  }
                }
              }
            }
          }
        }
      }
    }

    ordered_labels <- {}
    num_samps_group <- new("list")
    num_samps_group[[1]] <- 0
    groupwiseindex <- new("list")
    groupwiseindex[[1]] <- 0

    for (c in 1:length(class_labels_levels))
    {
      classlabels_index <- which(Class == class_labels_levels[c])
      num_samps_group[[c]] <- length(classlabels_index)
      groupwiseindex[[c]] <- classlabels_index
    }

    sampleclass <- {}
    patientcolors <- {}

    if (length(mzvec) > 4) {
      max_per_row <- 3

      par_rows <- ceiling(9 / max_per_row)
    } else {
      max_per_row <- length(mzvec)
      par_rows <- 1
    }

    file_ind <- 0
    boxplots_fname <- paste(filename, ".pdf", sep = "")

    if (newdevice == TRUE) {
      pdf(boxplots_fname, width = plot.width, height = plot.height)
    }

    plot(0:10, type = "n", xaxt = "n", yaxt = "n", bty = "n", xlab = "", ylab = "")

    text(5, 8, "This PDF includes spaghetti plots for each variable representing\n the longitudinal variation in
  individual subjects over time.
       \n\n\n Note: The panels are grouped by factor 1 (e.g. group).", cex = 1.5, font = 2)

    temp_dm <- cbind(as.character(Class), (t(goodfeats)))
    temp_dm <- as.data.frame(temp_dm)
    colnames(temp_dm) <- c("Class", rownames(goodfeats))
    class_levels <- levels(as.factor(temp_dm$Class))

    # keeps the class order same as in the input file; avoids arrangement by alphabetical order
    if (alphabetical.order == FALSE) {
      temp_dm$Class <- factor(temp_dm$Class, levels = unique(temp_dm$Class))
    }

    if (!is_missing(class.levels)) {
      match_test <- match(class.levels, levels(as.factor(temp_dm$Class)))
      if (length(which(is.na(match_test) == TRUE)) < 1) {
        if (alphabetical.order == FALSE) {
          temp_dm$Class <- factor(temp_dm$Class, levels = unique(class.levels))
        }
      } else {
        stop(paste("User defined class.levels ", paste(class.levels, sep = " ", collapse = ""), " do not match the levels in the class labels matrix, ", paste(class_levels, sep = " ", collapse = ""), sep = ""))
      }
    }

    plot_res <- lapply(1:dim(goodfeats)[1], function(m) {
      if (m %% 9 == 0) {
        file_ind <- file_ind + 1
        boxplots_fname <- paste("boxplots_file", file_ind, ".tiff", sep = "")
      }

      round_mzval <- mzvec[m]

      round_timeval <- timevec[m]

      if (is_missing(name[1])) {
        if (length(check_names) > 0) {
          if (check_names == 1) {
            mzname <- as.character(names_with_mz_time[m, 1])
          } else {
            mzname <- paste("mz_time: ", round_mzval, "_", round_timeval, sep = "")
          }
        } else {
          mzname <- paste("mz_time: ", round_mzval, "_", round_timeval, sep = "")
        }
      } else {
        mzname <- as.character(name[m])
      }
      if (length(class_labels_levels) >= 2) {
        if (length(class_labels_levels) >= 1) {
          t1 <- table(sampleclass)
          cur_d <- new("list")
          feat_vec <- {}
          class_vec <- {}
          id_vec <- {}

          for (c in 1:length(class_labels_levels))
          {
            num_samps_group[[1]] <- t1[1]
            cvec <- as.vector(t(goodfeats[m, c(groupwiseindex[[c]])]))
            if (replace.outliers == TRUE) {
              cvec <- replace_outliers(cvec, replace.by.NA)
            }
            cur_d[[c]] <- cvec
            feat_vec <- c(feat_vec, cvec)
            class_vec <- c(class_vec, rep(class_labels_levels[c], length(which(Class == class_labels_levels[c]))))
            id_vec <- c(id_vec, names(goodfeats[m, c(groupwiseindex[[c]])]))
          }

          temp_dm <- cbind(as.character(class_vec), as.vector(feat_vec), as.vector(id_vec))

          temp_dm <- as.data.frame(temp_dm)
          temp_dm2 <- temp_dm
          temp_dm2 <- as.data.frame(temp_dm2)
          colnames(temp_dm2) <- c("Class", "Feature", "SubjectID")
          temp_dm2$Feature <- as.numeric(as.character(temp_dm2$Feature))

          sum_yval1 <- summary(temp_dm2$Feature, na.rm = TRUE)
          max_yval1 <- max(temp_dm2$Feature, na.rm = TRUE) + (sum_yval1[5] - sum_yval1[2])

          fname1 <- paste("temp_dm2", mzname, "A1.Rda")
          Class <- temp_dm2

          if (!is_missing(class.levels)) {
            match_test <- match(class.levels, levels(as.factor(temp_dm2$Class)))
            if (length(which(is.na(match_test) == TRUE)) < 1) {
              if (alphabetical.order == FALSE) {
                temp_dm2$Class <- factor(temp_dm2$Class, levels = unique(class.levels))
              }
            } else {
              stop(paste("User defined class.levels ", paste(class.levels, sep = " ", collapse = ""), " do not match the levels in the class labels matrix, ", paste(class_levels, sep = " ", collapse = ""), sep = ""))
            }
          }

          if (multiple.groups == TRUE) {
            Factor1 <- gsub(temp_dm2$Class, pattern = ":([\\w|\\W])*", replacement = "", perl = TRUE)
            Factor2 <- gsub(temp_dm2$Class, pattern = "([\\w|\\W])*:", replacement = "", perl = TRUE)

            fname1 <- paste("temp_dm2", mzname, "A.Rda")
            temp_dm2 <- cbind(temp_dm2, Factor1, Factor2)
          }

          w <- 0.1
          par(omd = c(0, 1 - w, 0, 1), cex.main = 0.7)

          temp_dm2$SubjectID <- gsub(temp_dm2$SubjectID, pattern = "[a-z|0-9|A-Z]*_", replacement = "")

          temp_dm2 <- as.data.frame(temp_dm2)

          if (multiple.groups == FALSE) {
            p <- ggplot(temp_dm2, aes(y = as.numeric(Feature), x = Class, group = SubjectID)) +
              geom_line() +
              labs(title = mzname)
          } else {
            fname1 <- paste("temp_dm2", mzname, ".Rda")

            if (ggplot.type1 == TRUE) {
              p <- ggplot(temp_dm2, aes(y = as.numeric(Feature), x = Factor1, group = SubjectID, color = SubjectID)) +
                geom_point() +
                geom_line(linewidth = 1.25) +
                labs(title = mzname) +
                facet_wrap(~Factor2, scales = "free_x")
            } else {
              p <- ggplot(temp_dm2, aes(y = as.numeric(Feature), x = Factor2, group = SubjectID, color = SubjectID)) +
                geom_point() +
                geom_line(linewidth = 1.25) +
                labs(title = mzname) +
                facet_wrap(~Factor1, scales = "free_x")
            }
          }

          p <- p + labs(y = ylabel) + theme_bw() + theme(
            panel.border = element_blank(), panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(),
            panel.spacing = unit(1, "lines"),
            axis.line = element_line(colour = "black", linewidth = 1),
            axis.text = element_text(size = 14 * cex.plots), axis.title = element_text(size = 18 * cex.plots, face = "bold"),
            plot.title = element_text(hjust = 0.5, size = 18 * cex.plots),
            legend.background = element_rect(color = "black", fill = "white"),
            strip.background = element_rect(colour = "#f0f0f0", fill = "#f0f0f0"),
            strip.text.x = element_text(size = 14 * cex.plots, colour = "black"),
            strip.text = element_text(face = "bold")
          ) + scale_fill_manual(values = (col_vec[1:length(unique(temp_dm2$ID))])) + scale_y_continuous(breaks = pretty_axis_breaks(10)) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
          p <- p + theme(
            legend.title = element_text(size = 13 * cex.plots),
            legend.text = element_text(size = 13 * cex.plots)
          )

          return(p)
        }
      }
    })

    if (boxplot.type == "ggplot") {
      if (length(plot_res) > 0) {
        if (multiple.figures.perpanel == FALSE) {
          res <- lapply(seq(1, length(plot_res), 1), function(i) {
            p1 <- plot_res[[i]]
            figure <- arrange_plots(p1, ncol = 1, nrow = 1, heights = c(6), legend = "top", align = TRUE)
            return(figure)
          })
        } else {
          res <- lapply(seq(1, length(plot_res), 4), function(i) {
            p1 <- plot_res[[i]]
            p1 <- plot_res[[i]]
            p2 <- {}
            p3 <- {}
            p4 <- {}

            if ((i + 1) < length(plot_res)) {
              p2 <- plot_res[[i + 1]]
            }
            if ((i + 2) < length(plot_res)) {
              p3 <- plot_res[[i + 2]]
            }
            if ((i + 3) < length(plot_res)) {
              p4 <- plot_res[[i + 3]]
            }
            figure <- arrange_plots(p1, p2, p3, p4, ncol = 2, nrow = 2, heights = c(4, 4), legend = "none", align = TRUE)
            return(figure)
          })
        }
      }

      for (i in 1:length(res)) {
        p_fixed <- set_panel_size(plot_res[[i]] + theme(legend.position = "top"),
          width  = unit(plot.width - 0.5, "in"),
          height = unit(plot.height - 0.5, "in")
        )

        grid.newpage()
        grid.draw(p_fixed)
      }

      legend <- extract_legend(plot_res[[i]])

      grid.newpage()
      grid.draw(legend)
    }

    if (newdevice == TRUE) {
      try(dev.off(boxplots_fname), silent = TRUE)
    }

    par(mfrow = c(1, 1))
  }

# Fixed size of the panels of a ggplot
set_panel_size <-
  function(p = NULL, g = ggplot2::ggplotGrob(p), file = NULL,
           margin = unit(1, "mm"), width = unit(4, "cm"),
           height = unit(4, "cm")) {
    panels <- grep("panel", g$layout$name)
    panel_index_w <- unique(g$layout$l[panels])
    panel_index_h <- unique(g$layout$t[panels])
    nw <- length(panel_index_w)
    nh <- length(panel_index_h)
    g$widths[panel_index_w] <- rep(width, nw)
    g$heights[panel_index_h] <- rep(height, nh)
    if (!is.null(file)) {
      ggplot2::ggsave(file, g, width = grid::convertWidth(sum(g$widths) +
        margin, unitTo = "in", valueOnly = TRUE), height = grid::convertHeight(sum(g$heights) +
        margin, unitTo = "in", valueOnly = TRUE))
    }
    g
  }
