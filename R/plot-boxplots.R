# Box plots

# Colors and options, then get_boxplots_child()
get_boxplots <-
  function(X = NA, Y = NA, feature_table_file, parentoutput_dir, class_labels_file,
           boxplot.col.opt = c(
             "journal", "npg", "nejm", "jco", "lancet", "custom1", "brewer.RdYlBu", "brewer.RdBu", "brewer.PuOr",
             "brewer.PRGn", "brewer.PiYG", "brewer.BrBG", "brewer.Set2", "brewer.Paired", "brewer.Dark2", "brewer.YlGnBu", "brewer.YlGn",
             "brewer.YlOrRd", "brewer.YlOrBr", "brewer.PuBuGn", "brewer.PuRd", "brewer.PuBu", "brewer.OrRd", "brewer.GnBu", "brewer.BuPu",
             "brewer.BuGn", "brewer.blues", "black", "grey65", "terrain", "rainbow", "heat", "topo"
           ),
           alphacol = 1, newdevice = TRUE, cex.plots = 0.8, replace.by.NA = FALSE, pairedanalysis = FALSE,
           filename = "", ylabel = "Intensity", alphabetical.order = FALSE, name = NA,
           add.jitter = FALSE, add.pvalues = FALSE, class.levels = NA, fill.plots = TRUE,
           connectpairedsamples = FALSE, boxplot.type = "ggplot",
           study.design = c(
             "multiclass", "onewayanova", "twowayanova", "onewayanovarepeat",
             "twowayanovarepeat"
           ),
           multiple.figures.perpanel = FALSE, ggplot.type1 = TRUE, replace.outliers = FALSE,
           plot.height = 8, plot.width = 8,
           extra_text = NA, group_by_mat = NA, position_dodge_width = 0.75,
           numnodes = 2, hightlight.points = FALSE, ref.group.val = FALSE, facet.nrow = 1, facet.ncol = NULL, ylim.val = NA, ...) {
    match_col.opt <- match(boxplot.col.opt, c(
      "journal", "npg", "nejm", "jco", "lancet", "custom1", "brewer.RdYlBu", "brewer.RdBu", "brewer.PuOr", "brewer.PRGn", "brewer.PiYG", "brewer.BrBG",
      "brewer.Set2", "brewer.Paired", "brewer.Dark2", "brewer.YlGnBu", "brewer.YlGn", "brewer.YlOrRd", "brewer.YlOrBr", "brewer.PuBuGn",
      "brewer.PuRd", "brewer.PuBu",
      "brewer.OrRd", "brewer.GnBu", "brewer.BuPu", "brewer.BuGn", "brewer.blues", "black", "grey65", "terrain", "rainbow", "heat", "topo"
    ))

    match_col.opt <- length(which(is.na(match_col.opt) == TRUE))

    if (length(match_col.opt) < 1) {
      boxplot.col.opt <- boxplot.col.opt[1]
    } else {
      if (length(grep(boxplot.col.opt, pattern = "brewer.")) > 1) {
        boxplot.col.opt <- boxplot.col.opt[1]
      }
    }

    if (length(boxplot.col.opt) == 1) {
      boxplot.col.opt <- tolower(boxplot.col.opt)
      boxplot.col.opt <- get_hexcolors_for_palettes(color.palette = boxplot.col.opt[1], alpha.col = alphacol[1])
    }

    res <- suppressWarnings(suppressMessages(get_boxplots_child(
      X = X, Y = Y, feature_table_file = feature_table_file, parentoutput_dir = parentoutput_dir, class_labels_file = class_labels_file, boxplot.col.opt, alphacol = alphacol, newdevice = newdevice, cex.plots = cex.plots,
      replace.by.NA = replace.by.NA, pairedanalysis = pairedanalysis, filename = filename, ylabel = ylabel, alphabetical.order = alphabetical.order, name = name, add.jitter = add.jitter, add.pvalues = add.pvalues, class.levels = class.levels, fill.plots = fill.plots,
      connectpairedsamples = connectpairedsamples, boxplot.type = boxplot.type, study.design = study.design,
      multiple.figures.perpanel = multiple.figures.perpanel, ggplot.type1 = ggplot.type1,
      replace.outliers = replace.outliers, plot.height = plot.height,
      plot.width = plot.width, extra_text = extra_text, group_by_mat = group_by_mat,
      position_dodge_width = position_dodge_width, numnodes = numnodes,
      hightlight.points = hightlight.points, ref.group.val = ref.group.val, facet.nrow = facet.nrow, facet.ncol = facet.ncol, ylim.val = ylim.val, ...
    )))

    if (newdevice == TRUE) {
      try(dev.off(), silent = TRUE)
    }

    try(unlink("Rplots.pdf"), silent = TRUE)
    return(res)
  }

# One box plot per feature
get_boxplots_child <- function(X, Y, feature_table_file, parentoutput_dir, class_labels_file, boxplot.col.opt = "journal", alphacol = 0.3, newdevice = TRUE, cex.plots = 0.8, replace.by.NA = FALSE, pairedanalysis = FALSE, filename = "", ylabel = "Intensity",
                               alphabetical.order = FALSE, name = NA, add.jitter = TRUE, add.pvalues = TRUE, class.levels = NA, fill.plots = FALSE, connectpairedsamples = FALSE,
                               boxplot.type = "ggplot",
                               study.design = c(
                                 "multiclass", "onewayanova", "twowayanova", "onewayanovarepeat",
                                 "twowayanovarepeat"
                               ),
                               multiple.figures.perpanel = TRUE,
                               ggplot.type1 = TRUE, replace.outliers = FALSE, plot.height = 8, plot.width = 8,
                               extra_text = NA, group_by_mat = NA, position_dodge_width = 0.75,
                               numnodes = 2, hightlight.points = FALSE, ref.group.val = FALSE, facet.nrow = NULL, facet.ncol = NULL, ylim.val = NA, ...) {
  old_options <- options(warn = -1)
  on.exit(options(old_options), add = TRUE)
  analysistype <- study.design[1]

  paireddesign <- NA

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
    # Name is present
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
    paireddesign <- classlabels[, c(1, 2)]

    classlabels <- classlabels[, -c(2)]
  }

  pairedanalysis <- FALSE
  paireddesign <- NA

  if (dim(classlabels)[2] > 2) {
    if (study.design == "twowayanova" | study.design == "twowayanovarepeat" | study.design == "twoway" | study.design == "twowayrepeat") {
      if (alphabetical.order == FALSE) {
        classlabels[, 2] <- factor(classlabels[, 2], levels = unique(classlabels[, 2]))

        classlabels[, 3] <- factor(classlabels[, 3], levels = unique(classlabels[, 3]))
      }

      Class <- paste(classlabels[, 2], ":", classlabels[, 3], sep = "")

      multiple.groups <- TRUE
    } else {
      if (study.design == "onewayanova" | study.design == "onewayanovarepeat" | study.design == "oneway") {
        if (alphabetical.order == FALSE) {
          classlabels[, 2] <- factor(classlabels[, 2], levels = unique(classlabels[, 2]))
        }

        Class <- classlabels[, 2]
      } else {
        if (alphabetical.order == FALSE) {
          classlabels[, 2] <- factor(classlabels[, 2], levels = unique(classlabels[, 2]))
        }
        Class <- classlabels[, 2]
      }
    }
  } else {
    if (alphabetical.order == FALSE) {
      classlabels[, 2] <- factor(classlabels[, 2], levels = unique(classlabels[, 2]))
    }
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

  # ---- Colors of the groups ----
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
              check_brewer <- grep(pattern = "brewer", x = boxplot.col.opt[1])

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
                  if (length(boxplot.col.opt) == 1) {
                    col_vec <- rep(boxplot.col.opt, length(class_labels_levels))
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
    pdf(boxplots_fname)
  }

  if (!is_missing(extra_text)) {
  }

  temp_dm <- cbind(as.character(Class), (t(goodfeats)))
  temp_dm <- as.data.frame(temp_dm)
  colnames(temp_dm) <- c("Class", rownames(goodfeats))

  # keeps the class order same as in the input file; avoids arrangement by alphabetical order
  if (alphabetical.order == FALSE) {
    temp_dm$Class <- factor(temp_dm$Class, levels = unique(temp_dm$Class))
    class_levels <- levels(as.factor(temp_dm$Class))
  } else {
    class_levels <- levels(as.factor(temp_dm$Class))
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

  # ---- Box plots with base graphics ----
  if (boxplot.type == "simple") {
    for (m in 1:dim(goodfeats)[1])
    {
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

      t1 <- table(sampleclass)
      cur_d <- new("list")
      feat_vec <- {}
      class_vec <- {}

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
      }

      boxplot(cur_d, ylab = ylabel, main = mzname, xaxt = "n", cex.main = 0.7, col = "white")

      for (i in 1:length(class_labels_levels)) {
        axis(side = 1, at = c(i), labels = class_labels_levels[i], col = col_vec[i], cex.axis = cex.plots, srt = 90)
      }
    }
  } else {
    cl <- start_workers(numnodes)

    # ---- Box plots with ggplot2 ----
    plot_res <- workers_lapply(
      cl, 1:dim(goodfeats)[1], function(m, mzvec, timevec, check_names, name, class_labels_levels, sampleclass, col_vec, goodfeats, pairedanalysis, connectpairedsamples, boxplot.type,
                                        ggplot.type1, group_by_mat, cex.plots, boxplot.col.opt, add.jitter, add.pvalues, fill.plots, multiple.figures.perpanel, ylim.val) {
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
            sid_vec <- {}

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
              sid_vec <- c(sid_vec, names((goodfeats[m, c(groupwiseindex[[c]])])))
            }

            temp_dm <- cbind(as.character(sid_vec), as.character(class_vec), as.vector(feat_vec))

            temp_dm2 <- temp_dm
            temp_dm2 <- as.data.frame(temp_dm2)
            colnames(temp_dm2) <- c("SID", "Class", "Feature")
            temp_dm2$Feature <- as.numeric(as.character(temp_dm2$Feature))

            sum_yval1 <- summary(temp_dm2$Feature, na.rm = TRUE)
            max_yval1 <- max(temp_dm2$Feature, na.rm = TRUE) + (sum_yval1[5] - sum_yval1[2])

            if (alphabetical.order == FALSE) {
              temp_dm2$Class <- factor(temp_dm2$Class, levels = unique(temp_dm2$Class))
            }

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

              temp_dm2 <- as.data.frame(temp_dm2)

              if (alphabetical.order == FALSE) {
                temp_dm2$Factor1 <- factor(temp_dm2$Factor1, levels = unique(Factor1))

                temp_dm2$Factor2 <- factor(temp_dm2$Factor2, levels = unique(Factor2))
              }
            }
            if (!is_missing(group_by_mat)) {
              colnames(group_by_mat) <- c("SID", "GroupBy")

              temp_dm2 <- merge(temp_dm2, group_by_mat, by = "SID")
            }

            if (pairedanalysis == TRUE && connectpairedsamples == TRUE) {
              colnames(paireddesign) <- c("SID", "SubjectID")
              temp_dm2 <- merge(temp_dm2, paireddesign, by = "SID")
            }

            w <- 0.1
            par(omd = c(0, 1 - w, 0, 1), cex.main = 0.7)

            if (boxplot.type == "simple") {
              boxplot(cur_d, ylab = ylabel, main = mzname, xaxt = "n", cex.main = 0.7, col = "white")

              for (i in 1:length(class_labels_levels)) {
                axis(side = 1, at = c(i), labels = class_labels_levels[i], col = col_vec[i], cex.axis = cex.plots, srt = 45)
              }

              (legend(par("usr")[2], par("usr")[4], bty = "n", xpd = NA, class_labels_levels, col = col_vec[1:length(class_labels_levels)], pch = rep(19, length(col_vec[1:length(class_labels_levels)])), pt.cex = 0.6, title = "Class", cex = 0.8))
            } else {
              fname1 <- paste("temp_dm2", mzname, ".Rda")

              if (pairedanalysis == TRUE && connectpairedsamples == TRUE) {
                if (!is_missing(paireddesign)) {
                  temp_dm2$SubjectID <- as.numeric(as.factor(temp_dm2$SubjectID))
                }
              }

              if (TRUE) {
                if (multiple.groups == FALSE) {
                  if (!is_missing(group_by_mat)) {
                    p <- ggplot(temp_dm2, aes(y = as.numeric(Feature), x = Class, fill = Class)) +
                      labs(title = mzname) +
                      facet_wrap(~GroupBy, scales = "free_x", nrow = facet.nrow, ncol = facet.ncol)
                  } else {
                    p <- ggplot(temp_dm2, aes(y = as.numeric(Feature), x = Class, fill = Class)) +
                      labs(title = mzname)
                  }
                } else {
                  if (is_missing(group_by_mat)) {
                    if (!is_missing(ggplot.type1)) {
                      if (ggplot.type1 == TRUE) {
                        p <- ggplot(temp_dm2, aes(y = as.numeric(Feature), x = Factor1, fill = Factor1)) +
                          labs(title = mzname) +
                          facet_wrap(~Factor2, scales = "free_x", nrow = facet.nrow, ncol = facet.ncol)
                      } else {
                        p <- ggplot(temp_dm2, aes(y = as.numeric(Feature), x = Factor2, fill = Factor2)) +
                          labs(title = mzname) +
                          facet_wrap(~Factor1, scales = "free_x", nrow = facet.nrow, ncol = facet.ncol)
                      }
                    } else {
                      p <- ggplot(temp_dm2, aes(y = as.numeric(Feature), x = Factor1, fill = Factor2)) +
                        labs(title = mzname)
                    }
                  } else {
                    if (!is_missing(ggplot.type1)) {
                      if (ggplot.type1 == TRUE) {
                        p <- ggplot(temp_dm2, aes(y = as.numeric(Feature), x = Factor1, fill = GroupBy)) +
                          labs(title = mzname) +
                          facet_wrap(~Factor2, scales = "free_x", nrow = facet.nrow, ncol = facet.ncol)
                      } else {
                        p <- ggplot(temp_dm2, aes(y = as.numeric(Feature), x = Factor2, fill = GroupBy)) +
                          labs(title = mzname) +
                          facet_wrap(~Factor1, scales = "free_x", nrow = facet.nrow, ncol = facet.ncol)
                      }
                    } else {
                      p <- ggplot(temp_dm2, aes(y = as.numeric(Feature), x = Factor1, fill = GroupBy)) +
                        labs(title = mzname)
                    }
                  }
                }

                if (!is_missing(boxplot.col.opt)) {
                  p <- p + stat_boxplot(geom = "errorbar", width = 0.2)

                  if (boxplot.col.opt[1] == "white") {
                    p <- p + geom_boxplot()
                  } else {
                    geom_col_vec <- (col_vec[1:length(class_labels_levels)])

                    p <- p + geom_boxplot(alpha = alphacol, outlier.shape = NA)
                  }
                }

                fname_c <- paste("d2", m, ".Rda", sep = "")

                if (pairedanalysis == TRUE) {
                  if (connectpairedsamples == TRUE) {
                    if (!is_missing(ggplot.type1)) {
                      if (ggplot.type1 == TRUE) {
                        p <- p + geom_line(aes(Factor1, as.numeric(Feature), fill = factor(GroupBy), group = SubjectID),
                          position = position_dodge2(position_dodge_width)
                        )
                      } else {
                        p <- p + geom_line(aes(Factor2, as.numeric(Feature), fill = factor(GroupBy), group = SubjectID),
                          position = position_dodge2(position_dodge_width)
                        )
                      }
                    } else {
                      p <- p + geom_line(aes(Factor1, as.numeric(Feature), fill = factor(GroupBy), group = SubjectID),
                        position = position_dodge2(position_dodge_width)
                      )
                    }
                  }

                  if (add.jitter == TRUE) {
                    if (!is_missing(ggplot.type1)) {
                      if (ggplot.type1 == TRUE) {
                        p <- p + geom_point(aes(Factor1, as.numeric(Feature), fill = GroupBy),
                          shape = 21,
                          position = position_dodge(position_dodge_width)
                        )
                      } else {
                        p <- p + geom_point(aes(Factor2, as.numeric(Feature), fill = GroupBy),
                          shape = 21,
                          position = position_dodge(position_dodge_width)
                        )
                      }
                    } else {
                      p <- p + geom_point(aes(Factor1, as.numeric(Feature), fill = GroupBy),
                        shape = 21,
                        position = position_dodge(position_dodge_width)
                      )
                    }
                  }
                } else {
                  if (add.jitter == TRUE) {
                    if (multiple.groups == FALSE) {
                      p <- p + geom_point(aes(Class, as.numeric(Feature), fill = Class),
                        shape = 21,
                        position = position_dodge(position_dodge_width)
                      )
                    } else {
                      if (!is_missing(ggplot.type1)) {
                        if (ggplot.type1 == TRUE) {
                          p <- p + geom_point(aes(Factor1, as.numeric(Feature), fill = Factor1),
                            shape = 21,
                            position = position_dodge(position_dodge_width)
                          )
                        } else {
                          p <- p + geom_point(aes(Factor2, as.numeric(Feature), fill = Factor2),
                            shape = 21,
                            position = position_dodge(position_dodge_width)
                          )
                        }
                      } else {
                        p <- p + geom_point(aes(Factor1, as.numeric(Feature), fill = Factor1),
                          shape = 21,
                          position = position_dodge(position_dodge_width)
                        )
                      }
                    }
                  }
                }

                if (add.pvalues == TRUE) {
                  if (multiple.groups == FALSE) {
                    p <- p + group_pvalue(
                      data = temp_dm2, aes(group = Class),
                      label.x = 0.5, label.y = max_yval1, size = 5 * cex.plots
                    )
                  } else {
                    if (pairedanalysis == FALSE) {
                      if (ggplot.type1 == TRUE) {
                        if (is_missing(ref.group.val)) {
                          ref.group.val <- unique(temp_dm2$Factor1)[1]
                        } else {
                          if (ref.group.val == FALSE) {
                            p <- p + group_pvalue(
                              data = temp_dm2, aes(group = Factor1),
                              size = 5 * cex.plots
                            )
                          } else {
                            p <- p + group_pvalue(
                              data = temp_dm2, aes(group = Factor1),
                              size = 5 * cex.plots, ref.group = ref.group.val
                            )
                          }
                        }
                      } else {
                        if (is_missing(ref.group.val)) {
                          ref.group.val <- unique(temp_dm2$Factor2)[1]
                        } else {
                          if (ref.group.val == FALSE) {
                            p <- p + group_pvalue(
                              data = temp_dm2, aes(group = Factor1),
                              size = 5 * cex.plots
                            )
                          } else {
                            p <- p + group_pvalue(
                              data = temp_dm2, aes(group = Factor1),
                              size = 5 * cex.plots, ref.group = ref.group.val
                            )
                          }
                        }
                        p <- p + group_pvalue(
                          data = temp_dm2, aes(group = Factor2),
                          size = 5 * cex.plots, ref.group = ref.group.val
                        )
                      }
                    } else {
                      if (ggplot.type1 == TRUE) {
                        p <- p + group_pvalue(
                          data = temp_dm2, aes(group = Factor1),
                          size = 5 * cex.plots
                        )
                      } else {
                        p <- p + group_pvalue(
                          data = temp_dm2, aes(group = Factor2), paired = TRUE,
                          size = 5 * cex.plots
                        )
                      }
                    }
                  }
                }

                p <- p + labs(y = ylabel) + theme_bw() + theme(
                  panel.border = element_blank(), panel.grid.major = element_blank(),
                  panel.grid.minor = element_blank(),
                  panel.spacing = unit(1, "lines"),
                  axis.line = element_line(colour = "black", linewidth = 1),
                  axis.text = element_text(size = 12 * cex.plots),
                  axis.title = element_text(size = 14 * cex.plots, face = "bold"),
                  plot.title = element_text(hjust = 0.5, size = 16 * cex.plots),
                  legend.background = element_rect(color = "black", fill = "white"),
                  strip.background = element_rect(colour = "#f0f0f0", fill = "#f0f0f0"),
                  strip.text.x = element_text(size = 14 * cex.plots, colour = "black"),
                  strip.text = element_text(face = "bold")
                ) + scale_fill_manual(values = (col_vec[1:length(class_labels_levels)])) + scale_y_continuous(breaks = pretty_axis_breaks(10)) + theme(axis.text.x = element_text(angle = 45, hjust = 1))

                p <- p + theme(
                  legend.title = element_text(size = 13 * cex.plots),
                  legend.text = element_text(size = 13 * cex.plots)
                )
              } else {
                geom_col_vec <- (col_vec[1:length(class_labels_levels)])

                if (boxplot.col.opt[1] == "white" || length(unique(geom_col_vec)) == 1) {
                  geom_col_vec <- NULL

                  if (multiple.groups == FALSE) {
                    if (add.jitter == TRUE) {
                      p <- box_plot(temp_dm2, "Class", "Feature", palette = geom_col_vec, jitter = TRUE, title = mzname)
                    } else {
                      p <- box_plot(temp_dm2, "Class", "Feature", palette = geom_col_vec, title = mzname)
                    }
                  } else {
                    if (pairedanalysis == TRUE && connectpairedsamples == TRUE) {
                      if (add.jitter == TRUE) {
                        p <- box_plot(temp_dm2, "Factor1", "Feature", palette = geom_col_vec, jitter = TRUE, title = mzname, paired = TRUE)
                      } else {
                        p <- box_plot(temp_dm2, "Factor1", "Feature", palette = geom_col_vec, title = mzname, paired = TRUE)
                      }
                    } else {
                      if (add.jitter == TRUE) {
                        p <- box_plot(temp_dm2, "Factor1", "Feature", palette = geom_col_vec, jitter = TRUE, title = mzname)
                      } else {
                        p <- box_plot(temp_dm2, "Factor1", "Feature", palette = geom_col_vec, title = mzname)
                      }
                    }
                  }
                } else {
                  if (multiple.groups == FALSE) {
                    if (add.jitter == TRUE) {
                      p <- box_plot(temp_dm2, "Class", "Feature", color = "Class", palette = geom_col_vec, jitter = TRUE, title = mzname)
                    } else {
                      p <- box_plot(temp_dm2, "Class", "Feature", color = "Class", palette = geom_col_vec, title = mzname)
                    }
                  } else {
                    if (pairedanalysis == TRUE && connectpairedsamples == TRUE) {
                      if (add.jitter == TRUE) {
                        p <- box_plot(temp_dm2, "Factor1", "Feature", color = "Factor2", palette = geom_col_vec, jitter = TRUE, title = mzname, paired = TRUE)
                      } else {
                        p <- box_plot(temp_dm2, "Factor1", "Feature", color = "Factor2", palette = geom_col_vec, title = mzname, paired = TRUE)
                      }
                    } else {
                      if (add.jitter == TRUE) {
                        p <- box_plot(temp_dm2, "Factor1", "Feature", color = "Factor2", palette = geom_col_vec, jitter = TRUE, title = mzname)
                      } else {
                        p <- box_plot(temp_dm2, "Factor1", "Feature", color = "Factor2", palette = geom_col_vec, title = mzname)
                      }
                    }
                  }
                }

                if (add.pvalues == TRUE) {
                  if (multiple.groups == FALSE) {
                    p <- p + group_pvalue(label.x = 0.5, label.y = max_yval1, size = 5 * cex.plots)
                  } else {
                    if (pairedanalysis == FALSE) {
                      p <- p + group_pvalue(aes(group = Factor1), label.x = 0.5, label.y = max_yval1, size = 5 * cex.plots)
                      p <- p + group_pvalue(aes(group = Factor2), size = 5 * cex.plots)
                    } else {
                      p <- p + group_pvalue(aes(group = Factor1), label.x = 0.5, label.y = max_yval1, size = 5 * cex.plots)
                      p <- p + group_pvalue(aes(group = Factor2), paired = TRUE, size = 5 * cex.plots)
                    }
                  }
                }

                p <- p + theme(
                  axis.text = element_text(size = 14 * cex.plots, color = "black"), axis.title = element_text(size = 18 * cex.plots, color = "black"),
                  legend.text = element_text(size = 14 * cex.plots, color = "black")
                )
                p <- p + theme(plot.title = element_text(hjust = 0.5, size = 18 * cex.plots)) + labs(y = ylabel) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
              }

              if (!is_missing(ylim.val)) {
                p <- p + ylim(ylim.val[1], ylim.val[2])
              }

              return(p)
            }
          }
        }
      }, mzvec, timevec, check_names, name, class_labels_levels, sampleclass, col_vec, goodfeats, pairedanalysis, connectpairedsamples, boxplot.type,
      ggplot.type1, group_by_mat, cex.plots, boxplot.col.opt, add.jitter, add.pvalues,
      fill.plots, multiple.figures.perpanel, ylim.val
    )

    stop_workers(cl)

    # ---- Write the figures ----
    if (boxplot.type == "ggplot") {
      if (length(plot_res) > 0) {
        if (multiple.figures.perpanel == FALSE) {
          res <- lapply(seq(1, length(plot_res), 1), function(i) {
            p1 <- plot_res[[i]]
            figure <- arrange_plots(p1, ncol = 1, nrow = 1, heights = c(plot.height), legend = "top", align = TRUE)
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

      pdf(boxplots_fname, width = plot.width - 0.5, height = plot.height - 0.5)
      for (figure in res) print(figure)
      dev.off()
    }
  }

  if (newdevice == TRUE) {
    try(dev.off(boxplots_fname), silent = TRUE)
  }
}
