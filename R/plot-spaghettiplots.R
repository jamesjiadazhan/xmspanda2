# Line plots of single subjects

# Remove the column "Name" from a feature table. The names of the features are linked to mz and time in
# Name_mz_time_mapping.txt; without the columns mz and time, the features are numbered instead. Tables with
# only one of these two columns are not changed. `cnames` are the column names in lower case.
# Returns the table and the names (NULL if there is no mapping).
separate_name_column <- function(data_matrix, cnames) {
  name_column <- grep(cnames, pattern = "^name$")
  has_mz <- length(grep(cnames, pattern = "^mz$")) > 0
  has_time <- length(grep(cnames, pattern = "^time$")) > 0
  names_with_mz_time <- NULL

  if (!has_mz && !has_time) {
    mz <- seq(1.00001, nrow(data_matrix) + 1, 1)
    time <- seq(1.01, nrow(data_matrix) + 1, 1.00)
    data_matrix <- as.data.frame(data_matrix)
    Name <- as.character(data_matrix[, name_column])
    data_matrix <- cbind(mz, time, data_matrix[, -name_column])
    names_with_mz_time <- cbind(Name, mz, time)
  } else if (has_mz && has_time) {
    Name <- as.character(data_matrix[, name_column])
    data_matrix <- data_matrix[, -name_column]
    names_with_mz_time <- cbind(Name, data_matrix$mz, data_matrix$time)
    colnames(names_with_mz_time) <- c("Name", "mz", "time")
  }

  if (!is.null(names_with_mz_time)) {
    names_with_mz_time <- as.data.frame(names_with_mz_time)
    data_matrix <- as.data.frame(data_matrix)
    write.table(names_with_mz_time, file = "Name_mz_time_mapping.txt", sep = "\t", row.names = FALSE)
  }
  list(table = data_matrix, names = names_with_mz_time)
}

# Order of the classes chosen by the user (`class.levels`); stops if a class does not exist.
# `class_levels` are the classes in the data, for the error message.
order_classes <- function(Class, class.levels, class_levels, alphabetical.order) {
  if (is_missing(class.levels)) {
    return(Class)
  }
  if (anyNA(match(class.levels, levels(as.factor(Class))))) {
    stop(
      "User defined class.levels ", paste(class.levels, collapse = ""),
      " do not match the levels in the class labels matrix, ", paste(class_levels, collapse = "")
    )
  }
  if (alphabetical.order == FALSE) factor(Class, levels = unique(class.levels)) else Class
}

# One plot per feature with one line per subject, written to a pdf file.
# X: feature table (mz, time, samples; or Name, samples). Y: class labels (sample ID, subject ID for repeated
# measurements, one or two factors). The part of the sample names after the last "_" is used as subject ID.
get_spaghettiplots <-
  function(X, Y, feature_table_file, parentoutput_dir, class_labels_file, boxplot.col.opt = "journal", alphacol = 0.3,
           newdevice = TRUE, cex.plots = 0.8,
           replace.by.NA = FALSE, pairedanalysis = FALSE, filename = "", ylabel = "Intensity",
           alphabetical.order = FALSE, name = NA, add.jitter = TRUE, add.pvalues = TRUE, class.levels = NA,
           fill.plots = FALSE, connectpairedsamples = FALSE,
           boxplot.type = "ggplot", study.design = c(
             "multiclass", "onewayanova", "twowayanova", "onewayanovarepeat",
             "twowayanovarepeat"
           ), multiple.figures.perpanel = TRUE,
           ggplot.type1 = TRUE, replace.outliers = FALSE, plot.height = 8, plot.width = 8, ...) {
    # ---- Input data ----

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

    # the table starts either with "Name" or with mz and time
    cnames <- tolower(colnames(data_matrix))
    check_names <- grep(cnames, pattern = "^name$")
    if (length(check_names) > 0) {
      if (check_names == 1) {
        named_table <- separate_name_column(data_matrix, cnames)
        data_matrix <- named_table$table
        if (!is.null(named_table$names)) {
          names_with_mz_time <- named_table$names
        }
      }
    } else if (!identical(cnames[1:2], c("mz", "time"))) {
      stop(
        "Invalid feature table format. The format should be either Name in column A or ",
        "mz and time in columns A and B. Please check example files."
      )
    }

    dir.create(parentoutput_dir, showWarnings = FALSE)
    setwd(parentoutput_dir)

    mzvec <- data_matrix[, 1]
    timevec <- data_matrix[, 2]
    goodfeats <- as.matrix(data_matrix[, -c(1:2)])

    # ---- Study design and classes ----

    study.design <- study.design[1]
    if (study.design %in% c("onewayanovarepeat", "twowayanovarepeat", "twowayrepeat", "onewayrepeat")) {
      pairedanalysis <- TRUE
    }
    if (pairedanalysis == TRUE) {
      print("Using column 2 as subject identifiers")
      classlabels <- classlabels[, -c(2)]
    }

    # two-way designs: the classes are the combinations of both factors
    multiple.groups <- dim(classlabels)[2] > 2 &&
      study.design %in% c("twowayanova", "twowayanovarepeat", "twoway", "twowayrepeat")
    if (multiple.groups) {
      Class <- paste0(classlabels[, 2], ":", classlabels[, 3])
    } else {
      Class <- classlabels[, 2]
    }

    # keep the order of the classes in the input file; avoids arrangement by alphabetical order
    if (alphabetical.order == FALSE) {
      Class <- factor_in_order(Class)
    }
    class_labels_levels <- levels(as.factor(Class))

    # one color per class; white if no colors are given
    if (is_missing(boxplot.col.opt)) {
      boxplot.col.opt <- rep(c("white"), length(class_labels_levels))
    }
    col_vec <- palette_colors(boxplot.col.opt, n_colors = length(class_labels_levels), alphacol = alphacol, custom = "repeat")

    # columns of the samples of each class
    groupwiseindex <- new("list")
    groupwiseindex[[1]] <- 0
    for (c in 1:length(class_labels_levels)) {
      groupwiseindex[[c]] <- which(Class == class_labels_levels[c])
    }

    # ---- Output file with title page ----

    boxplots_fname <- paste0(filename, ".pdf")
    if (newdevice == TRUE) {
      pdf(boxplots_fname, width = plot.width, height = plot.height)
    }

    plot(0:10, type = "n", xaxt = "n", yaxt = "n", bty = "n", xlab = "", ylab = "")
    text(5, 8, "This PDF includes spaghetti plots for each variable representing\n the longitudinal variation in
  individual subjects over time.
       \n\n\n Note: The panels are grouped by factor 1 (e.g. group).", cex = 1.5, font = 2)

    # stop here if the classes chosen by the user do not exist
    class_names <- as.character(Class)
    class_levels <- levels(as.factor(class_names))
    order_classes(class_names, class.levels, class_levels, alphabetical.order)

    # ---- One plot per feature ----

    plot_res <- lapply(1:dim(goodfeats)[1], function(m) {
      # title: name given by the user, name in the feature table, or mz and time
      mzname <- case_when(
        !is_missing(name[1]) ~ as.character(name[m]),
        length(check_names) > 0 && check_names == 1 ~ as.character(names_with_mz_time[m, 1]),
        .default = paste0("mz_time: ", mzvec[m], "_", timevec[m])
      )

      # nothing is plotted for a single class
      if (length(class_labels_levels) >= 2) {
        # intensities, classes and sample names, class by class
        feat_vec <- {}
        class_vec <- {}
        id_vec <- {}
        for (c in 1:length(class_labels_levels)) {
          cvec <- as.vector(t(goodfeats[m, c(groupwiseindex[[c]])]))
          if (replace.outliers == TRUE) {
            cvec <- replace_outliers(cvec, replace.by.NA)
          }
          feat_vec <- c(feat_vec, cvec)
          class_vec <- c(class_vec, rep(class_labels_levels[c], length(groupwiseindex[[c]])))
          id_vec <- c(id_vec, names(goodfeats[m, c(groupwiseindex[[c]])]))
        }

        # table for the plot: one row per sample
        temp_dm2 <- cbind(as.character(class_vec), as.vector(feat_vec), as.vector(id_vec))
        temp_dm2 <- as.data.frame(temp_dm2)
        colnames(temp_dm2) <- c("Class", "Feature", "SubjectID")
        temp_dm2$Feature <- as.numeric(as.character(temp_dm2$Feature))
        temp_dm2$Class <- order_classes(temp_dm2$Class, class.levels, class_levels, alphabetical.order)

        # split "factor 1:factor 2" again
        if (multiple.groups == TRUE) {
          Factor1 <- gsub(temp_dm2$Class, pattern = ":([\\w|\\W])*", replacement = "", perl = TRUE)
          Factor2 <- gsub(temp_dm2$Class, pattern = "([\\w|\\W])*:", replacement = "", perl = TRUE)
          temp_dm2 <- cbind(temp_dm2, Factor1, Factor2)
        }

        w <- 0.1
        par(omd = c(0, 1 - w, 0, 1), cex.main = 0.7)

        # subject ID: the sample name without the part before "_"
        temp_dm2$SubjectID <- gsub(temp_dm2$SubjectID, pattern = "[a-z|0-9|A-Z]*_", replacement = "")
        temp_dm2 <- as.data.frame(temp_dm2)

        # two factors: one of them on the x axis, one panel per level of the other one
        if (multiple.groups == FALSE) {
          p <- ggplot(temp_dm2, aes(y = as.numeric(Feature), x = Class, group = SubjectID)) +
            geom_line() +
            labs(title = mzname)
        } else if (ggplot.type1 == TRUE) {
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

        # white background, no grid lines, rotated labels on the x axis
        p <- p + labs(y = ylabel) + theme_bw() + theme(
          panel.border = element_blank(), panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          panel.spacing = unit(1, "lines"),
          axis.line = element_line(colour = "black", linewidth = 1),
          axis.text = element_text(size = 14 * cex.plots),
          axis.title = element_text(size = 18 * cex.plots, face = "bold"),
          plot.title = element_text(hjust = 0.5, size = 18 * cex.plots),
          legend.background = element_rect(color = "black", fill = "white"),
          strip.background = element_rect(colour = "#f0f0f0", fill = "#f0f0f0"),
          strip.text.x = element_text(size = 14 * cex.plots, colour = "black"),
          strip.text = element_text(face = "bold")
        ) +
          scale_fill_manual(values = (col_vec[1:length(unique(temp_dm2$ID))])) +
          scale_y_continuous(breaks = pretty_axis_breaks(10)) +
          theme(axis.text.x = element_text(angle = 45, hjust = 1))
        p <- p + theme(
          legend.title = element_text(size = 13 * cex.plots),
          legend.text = element_text(size = 13 * cex.plots)
        )

        return(p)
      }
    })

    # ---- Draw the plots ----

    if (boxplot.type == "ggplot") {
      # `res` has one figure per plot, or one per four plots; only its length is used below
      if (length(plot_res) > 0) {
        if (multiple.figures.perpanel == FALSE) {
          res <- lapply(seq(1, length(plot_res), 1), function(i) {
            arrange_plots(plot_res[[i]], ncol = 1, nrow = 1, heights = c(6), legend = "top", align = TRUE)
          })
        } else {
          # plot number k, or NULL (empty place) at the end of the list
          plot_at <- function(k) if (k < length(plot_res)) plot_res[[k]] else NULL
          res <- lapply(seq(1, length(plot_res), 4), function(i) {
            arrange_plots(plot_res[[i]], plot_at(i + 1), plot_at(i + 2), plot_at(i + 3),
              ncol = 2, nrow = 2, heights = c(4, 4), legend = "none", align = TRUE
            )
          })
        }
      }

      # one page per plot, with panels of the same size
      for (i in 1:length(res)) {
        p_fixed <- set_panel_size(plot_res[[i]] + theme(legend.position = "top"),
          width  = unit(plot.width - 0.5, "in"),
          height = unit(plot.height - 0.5, "in")
        )
        grid.newpage()
        grid.draw(p_fixed)
      }

      # last page: legend with the subjects
      legend <- extract_legend(plot_res[[i]])
      grid.newpage()
      grid.draw(legend)
    }

    if (newdevice == TRUE) {
      try(dev.off(boxplots_fname), silent = TRUE)
    }

    par(mfrow = c(1, 1))
  }

# Set the width and height of the panels of a ggplot (p) or its grob (g). Returns the grob; it is also
# saved if `file` is given.
set_panel_size <-
  function(p = NULL, g = ggplot2::ggplotGrob(p), file = NULL,
           margin = unit(1, "mm"), width = unit(4, "cm"),
           height = unit(4, "cm")) {
    # columns and rows of the layout that contain panels
    panels <- grep("panel", g$layout$name)
    panel_index_w <- unique(g$layout$l[panels])
    panel_index_h <- unique(g$layout$t[panels])
    g$widths[panel_index_w] <- rep(width, length(panel_index_w))
    g$heights[panel_index_h] <- rep(height, length(panel_index_h))

    if (!is.null(file)) {
      ggplot2::ggsave(file, g,
        width = grid::convertWidth(sum(g$widths) + margin, unitTo = "in", valueOnly = TRUE),
        height = grid::convertHeight(sum(g$heights) + margin, unitTo = "in", valueOnly = TRUE)
      )
    }
    g
  }
