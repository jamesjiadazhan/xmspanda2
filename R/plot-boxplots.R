# Box plots

# Box plots of a feature table (X or feature_table_file) by group (Y or class_labels_file). Chooses
# the colors and calls get_boxplots_child(), which writes one pdf file with all features.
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
    boxplot.col.opt <- choose_plot_colors(boxplot.col.opt, alphacol)

    res <- suppressWarnings(suppressMessages(get_boxplots_child(
      X = X, Y = Y, feature_table_file = feature_table_file, parentoutput_dir = parentoutput_dir,
      class_labels_file = class_labels_file, boxplot.col.opt = boxplot.col.opt, alphacol = alphacol,
      newdevice = newdevice, cex.plots = cex.plots, replace.by.NA = replace.by.NA, pairedanalysis = pairedanalysis,
      filename = filename, ylabel = ylabel, alphabetical.order = alphabetical.order, name = name,
      add.jitter = add.jitter, add.pvalues = add.pvalues, class.levels = class.levels, fill.plots = fill.plots,
      connectpairedsamples = connectpairedsamples, boxplot.type = boxplot.type, study.design = study.design,
      multiple.figures.perpanel = multiple.figures.perpanel, ggplot.type1 = ggplot.type1,
      replace.outliers = replace.outliers, plot.height = plot.height,
      plot.width = plot.width, extra_text = extra_text, group_by_mat = group_by_mat,
      position_dodge_width = position_dodge_width, numnodes = numnodes,
      hightlight.points = hightlight.points, ref.group.val = ref.group.val, facet.nrow = facet.nrow,
      facet.ncol = facet.ncol, ylim.val = ylim.val, ...
    )))

    if (newdevice == TRUE) {
      try(dev.off(), silent = TRUE)
    }

    try(unlink("Rplots.pdf"), silent = TRUE)
    return(res)
  }

# One box plot per feature. Some arguments:
#   boxplot.type: "simple" (base graphics) or "ggplot"
#   ggplot.type1: only for two factors. TRUE: factor 1 on the x axis and one panel per level of
#                 factor 2; FALSE: the opposite; NA: factor 1 on the x axis and factor 2 as color
#   group_by_mat: optional table with sample names and a second grouping of the samples
#   class.levels: optional order of the groups
#   name:         optional titles of the plots; otherwise the names, or mz and time, of the features
get_boxplots_child <- function(X, Y, feature_table_file, parentoutput_dir, class_labels_file,
                               boxplot.col.opt = "journal", alphacol = 0.3, newdevice = TRUE, cex.plots = 0.8,
                               replace.by.NA = FALSE, pairedanalysis = FALSE, filename = "", ylabel = "Intensity",
                               alphabetical.order = FALSE, name = NA, add.jitter = TRUE, add.pvalues = TRUE,
                               class.levels = NA, fill.plots = FALSE, connectpairedsamples = FALSE,
                               boxplot.type = "ggplot",
                               study.design = c(
                                 "multiclass", "onewayanova", "twowayanova", "onewayanovarepeat",
                                 "twowayanovarepeat"
                               ),
                               multiple.figures.perpanel = TRUE,
                               ggplot.type1 = TRUE, replace.outliers = FALSE, plot.height = 8, plot.width = 8,
                               extra_text = NA, group_by_mat = NA, position_dodge_width = 0.75,
                               numnodes = 2, hightlight.points = FALSE, ref.group.val = FALSE,
                               facet.nrow = NULL, facet.ncol = NULL, ylim.val = NA, ...) {
  old_options <- options(warn = -1)
  on.exit(options(old_options), add = TRUE)

  # ---- Read the feature table and the class labels ----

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

  # not needed any more; all variables of this function are copied to the worker processes
  rm(X)
  rm(Y)

  features <- split_name_column(data_matrix)
  data_matrix <- features$table

  dir.create(parentoutput_dir, showWarnings = FALSE)
  setwd(parentoutput_dir)

  # intensities: features in rows, samples in columns
  goodfeats <- as.matrix(data_matrix[, -c(1:2)])

  # ---- Titles of the plots ----

  if (!is_missing(name[1])) {
    plot_titles <- as.character(name)
  } else if (length(features$name_column) > 0 && features$name_column == 1) {
    # stops with "object not found" if the table has only one of the columns mz and time
    if (!is.null(features$mapping)) {
      names_with_mz_time <- features$mapping
    }
    plot_titles <- as.character(names_with_mz_time[, 1])
  } else {
    plot_titles <- paste0("mz_time: ", data_matrix[, 1], "_", data_matrix[, 2])
  }
  rm(features)

  # ---- Groups of the samples ----

  study.design <- study.design[1]
  if (study.design %in% c("onewayanovarepeat", "twowayanovarepeat", "twowayrepeat", "onewayrepeat")) {
    pairedanalysis <- TRUE
  }

  # repeated measurements: remove the subject IDs; the samples are plotted as independent samples
  if (pairedanalysis == TRUE) {
    print("Using column 2 as subject identifiers")
    classlabels <- classlabels[, -c(2)]
  }

  # two-way designs: a group is a combination of the levels of both factors, e.g. "A:B"
  multiple.groups <- dim(classlabels)[2] > 2 &&
    study.design %in% c("twowayanova", "twowayanovarepeat", "twoway", "twowayrepeat")

  # keeps the class order same as in the input file; avoids arrangement by alphabetical order
  if (alphabetical.order == FALSE) {
    classlabels[, 2] <- factor_in_order(classlabels[, 2])
    if (multiple.groups) {
      classlabels[, 3] <- factor_in_order(classlabels[, 3])
    }
  }
  Class <- if (multiple.groups) paste0(classlabels[, 2], ":", classlabels[, 3]) else classlabels[, 2]
  if (alphabetical.order == FALSE) {
    Class <- factor_in_order(Class)
  }
  class_labels_levels <- levels(as.factor(Class))

  # positions of the samples of each group
  groupwiseindex <- lapply(class_labels_levels, function(group) which(Class == group))

  # the order of the groups given by the user has to contain only existing groups
  if (!is_missing(class.levels)) {
    class_levels <- levels(as.factor(as.character(Class)))
    if (alphabetical.order == FALSE) {
      class_levels <- class_labels_levels
    }
    if (anyNA(match(class.levels, class_levels))) {
      stop(paste0(
        "User defined class.levels ", paste(class.levels, sep = " ", collapse = ""),
        " do not match the levels in the class labels matrix, ", paste(class_levels, sep = " ", collapse = "")
      ))
    }
  }

  # ---- Colors of the groups ----

  if (is_missing(boxplot.col.opt)) {
    boxplot.col.opt <- rep(c("white"), length(class_labels_levels))
  }
  col_vec <- palette_colors(boxplot.col.opt, n_colors = length(class_labels_levels), alphacol = alphacol, custom = "repeat")

  boxplots_fname <- paste0(filename, ".pdf")
  if (newdevice == TRUE) {
    pdf(boxplots_fname)
  }

  # Intensities of feature m in one group (positions of the samples), optionally without outliers
  get_intensities <- function(m, samples) {
    values <- as.vector(t(goodfeats[m, c(samples)]))
    if (replace.outliers == TRUE) {
      values <- replace_outliers(values, replace.by.NA)
    }
    values
  }

  if (boxplot.type == "simple") {
    # ---- Box plots with base graphics ----

    for (m in 1:dim(goodfeats)[1]) {
      cur_d <- lapply(groupwiseindex, function(samples) get_intensities(m, samples))
      boxplot(cur_d, ylab = ylabel, main = plot_titles[m], xaxt = "n", cex.main = 0.7, col = "white")

      for (i in 1:length(class_labels_levels)) {
        axis(side = 1, at = c(i), labels = class_labels_levels[i], col = col_vec[i], cex.axis = cex.plots, srt = 90)
      }
    }
  } else {
    # ---- Box plots with ggplot2 ----

    # Box plot of feature m. The arguments are evaluated before they are sent to the worker
    # processes; all other variables are taken from the function around it.
    draw_boxplot <- function(m, plot_titles, class_labels_levels, col_vec, goodfeats, ggplot.type1, group_by_mat,
                             cex.plots, boxplot.col.opt, add.jitter, add.pvalues, ylim.val) {
      # no plot if there is only one group
      if (length(class_labels_levels) < 2) {
        return(NULL)
      }

      # ---- Data of the feature ----

      feat_vec <- {}
      class_vec <- {}
      sid_vec <- {}
      for (c in 1:length(class_labels_levels)) {
        samples <- groupwiseindex[[c]]
        feat_vec <- c(feat_vec, get_intensities(m, samples))
        class_vec <- c(class_vec, rep(class_labels_levels[c], length(samples)))
        sid_vec <- c(sid_vec, colnames(goodfeats)[samples])
      }

      # one row per sample: sample name, group and intensity
      temp_dm2 <- as.data.frame(cbind(as.character(sid_vec), as.character(class_vec), as.vector(feat_vec)))
      colnames(temp_dm2) <- c("SID", "Class", "Feature")
      temp_dm2$Feature <- as.numeric(as.character(temp_dm2$Feature))

      # height of the p-value: maximum + interquartile range
      sum_yval1 <- summary(temp_dm2$Feature, na.rm = TRUE)
      max_yval1 <- max(temp_dm2$Feature, na.rm = TRUE) + (sum_yval1[5] - sum_yval1[2])

      # order of the groups
      if (alphabetical.order == FALSE) {
        temp_dm2$Class <- factor_in_order(temp_dm2$Class)
        if (!is_missing(class.levels)) {
          temp_dm2$Class <- factor(temp_dm2$Class, levels = unique(class.levels))
        }
      }

      # two factors: split the name of the group, e.g. "A:B", into "A" and "B"
      if (multiple.groups) {
        Factor1 <- gsub(temp_dm2$Class, pattern = ":([\\w|\\W])*", replacement = "", perl = TRUE)
        Factor2 <- gsub(temp_dm2$Class, pattern = "([\\w|\\W])*:", replacement = "", perl = TRUE)
        temp_dm2 <- cbind(temp_dm2, Factor1, Factor2)
        if (alphabetical.order == FALSE) {
          temp_dm2$Factor1 <- factor_in_order(temp_dm2$Factor1)
          temp_dm2$Factor2 <- factor_in_order(temp_dm2$Factor2)
        }
      }

      # optional second grouping of the samples
      extra_groups <- !is_missing(group_by_mat)
      if (extra_groups) {
        colnames(group_by_mat) <- c("SID", "GroupBy")
        temp_dm2 <- merge(temp_dm2, group_by_mat, by = "SID")
      }

      par(omd = c(0, 0.9, 0, 1), cex.main = 0.7)

      # ---- Boxes: groups on the x axis, colors and panels ----

      no_panels <- is_missing(ggplot.type1)
      factor2_on_x <- !no_panels && ggplot.type1 != TRUE

      mapping <- case_when(
        !multiple.groups ~ aes(y = as.numeric(Feature), x = Class, fill = Class),
        extra_groups && factor2_on_x ~ aes(y = as.numeric(Feature), x = Factor2, fill = GroupBy),
        extra_groups ~ aes(y = as.numeric(Feature), x = Factor1, fill = GroupBy),
        no_panels ~ aes(y = as.numeric(Feature), x = Factor1, fill = Factor2),
        factor2_on_x ~ aes(y = as.numeric(Feature), x = Factor2, fill = Factor2),
        .default = aes(y = as.numeric(Feature), x = Factor1, fill = Factor1)
      )
      panels <- case_when(
        !multiple.groups && extra_groups ~ facet_wrap(~GroupBy, scales = "free_x", nrow = facet.nrow, ncol = facet.ncol),
        !multiple.groups || no_panels ~ NULL,
        factor2_on_x ~ facet_wrap(~Factor1, scales = "free_x", nrow = facet.nrow, ncol = facet.ncol),
        .default = facet_wrap(~Factor2, scales = "free_x", nrow = facet.nrow, ncol = facet.ncol)
      )

      p <- ggplot(temp_dm2, mapping) +
        labs(title = plot_titles[m]) +
        panels +
        stat_boxplot(geom = "errorbar", width = 0.2)
      if (boxplot.col.opt[1] == "white") {
        p <- p + geom_boxplot()
      } else {
        p <- p + geom_boxplot(alpha = alphacol, outlier.shape = NA)
      }

      # ---- Points of the samples ----

      if (add.jitter == TRUE) {
        point_mapping <- case_when(
          !multiple.groups ~ aes(Class, as.numeric(Feature), fill = Class),
          factor2_on_x ~ aes(Factor2, as.numeric(Feature), fill = Factor2),
          .default = aes(Factor1, as.numeric(Feature), fill = Factor1)
        )
        p <- p + geom_point(point_mapping, shape = 21, position = position_dodge(position_dodge_width))
      }

      # ---- p-values of the differences between groups ----

      if (add.pvalues == TRUE) {
        if (!multiple.groups) {
          p <- p + group_pvalue(
            data = temp_dm2, aes(group = Class),
            label.x = 0.5, label.y = max_yval1, size = 5 * cex.plots
          )
        } else {
          # ref.group.val: compare all groups with this group; FALSE: no reference group
          no_reference <- is_missing(ref.group.val)
          reference <- if (no_reference) {
            unique(temp_dm2$Factor2)[1]
          } else if (ref.group.val != FALSE) {
            ref.group.val
          }
          if (!no_reference) {
            p <- p + group_pvalue(
              data = temp_dm2, aes(group = Factor1), size = 5 * cex.plots, ref.group = reference
            )
          }
          if (factor2_on_x) {
            p <- p + group_pvalue(
              data = temp_dm2, aes(group = Factor2), size = 5 * cex.plots, ref.group = reference
            )
          }
        }
      }

      # ---- Labels, colors and theme ----

      p <- p + labs(y = ylabel) + theme_bw() + theme(
        panel.border = element_blank(), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.spacing = unit(1, "lines"),
        axis.line = element_line(colour = "black", linewidth = 1),
        axis.text = element_text(size = 12 * cex.plots),
        axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title = element_text(size = 14 * cex.plots, face = "bold"),
        plot.title = element_text(hjust = 0.5, size = 16 * cex.plots),
        legend.background = element_rect(color = "black", fill = "white"),
        legend.title = element_text(size = 13 * cex.plots),
        legend.text = element_text(size = 13 * cex.plots),
        strip.background = element_rect(colour = "#f0f0f0", fill = "#f0f0f0"),
        strip.text.x = element_text(size = 14 * cex.plots, colour = "black"),
        strip.text = element_text(face = "bold")
      ) +
        scale_fill_manual(values = (col_vec[1:length(class_labels_levels)])) +
        scale_y_continuous(breaks = pretty_axis_breaks(10))

      if (!is_missing(ylim.val)) {
        p <- p + ylim(ylim.val[1], ylim.val[2])
      }
      return(p)
    }

    # evaluate the other arguments used by draw_boxplot(), so that they also exist in the worker processes
    list(
      ylabel, facet.nrow, facet.ncol, replace.outliers, replace.by.NA, alphabetical.order, class.levels,
      position_dodge_width, ref.group.val, alphacol
    )
    cl <- start_workers(numnodes)
    plot_res <- workers_lapply(
      cl, 1:dim(goodfeats)[1], draw_boxplot, plot_titles, class_labels_levels, col_vec, goodfeats, ggplot.type1,
      group_by_mat, cex.plots, boxplot.col.opt, add.jitter, add.pvalues, ylim.val
    )
    stop_workers(cl)

    # ---- Write the figures: one or four box plots per page ----

    if (boxplot.type == "ggplot") {
      if (length(plot_res) > 0) {
        if (multiple.figures.perpanel == FALSE) {
          res <- lapply(seq(1, length(plot_res), 1), function(i) {
            arrange_plots(plot_res[[i]], ncol = 1, nrow = 1, heights = c(plot.height), legend = "top", align = TRUE)
          })
        } else {
          # plot number k, or NULL (empty place) after the last plot
          get_plot <- function(k) {
            if (k <= length(plot_res)) plot_res[[k]] else NULL
          }

          res <- lapply(seq(1, length(plot_res), 4), function(i) {
            arrange_plots(plot_res[[i]], get_plot(i + 1), get_plot(i + 2), get_plot(i + 3),
              ncol = 2, nrow = 2, heights = c(4, 4), legend = "none", align = TRUE
            )
          })
        }
      }

      if (newdevice == TRUE) {
        # the same file is opened again with the size for these pages; it is closed at the end
        dev.off()
      }
      pdf(boxplots_fname, width = plot.width - 0.5, height = plot.height - 0.5)
      for (figure in res) print(figure)
      if (newdevice == FALSE) {
        dev.off()
      }
    }
  }

  if (newdevice == TRUE) {
    try(dev.off(), silent = TRUE)
  }
}
