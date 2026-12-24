# Distribution of intensities
# The helper functions at the end of this file are also used by generate_distribution_concentration()

# Box plots of the intensities of all targets, one page per target, saved in up to three PDF files:
# by batch, for all samples together and (groupcheck = TRUE) by group.
# seq is the class label table with the columns: file name, sample ID, sample type (study or qstd), batch.
# The samples in targetID (at most 10) are shown as large colored points.
generate_distribution <-
  function(targeted_table, seq, outloc, groupcheck = FALSE, targetID = NA, min_num_nonmissing = 3) {
    # summarize the number of batches
    num_batches <- length(unique(seq[, 4]))

    # ---- Distribution in each batch ----

    pdf(paste(outloc, "batchwise_intensity_distribution.pdf", sep = "/"))
    for (ii in 1:dim(targeted_table)[1]) {
      # collect the non-zero values of the study samples and of the reference samples (qstd)
      inten_study <- c()
      batch_study <- c()
      inten_qstd <- c()
      batch_qstd <- c()
      for (jj in 1:num_batches) {
        study_list <- as.character(seq[seq[, 4] == jj & grepl("study", seq[, 3], ignore.case = TRUE), 1])
        qstd_list <- as.character(seq[seq[, 4] == jj & grepl("qstd", seq[, 3], ignore.case = TRUE), 1])
        tmp_intensity_study <- nonzero_values(targeted_table, ii, study_list)
        tmp_intensity_qstd <- nonzero_values(targeted_table, ii, qstd_list)

        # batches with too few study samples are not shown
        if (length(tmp_intensity_study) >= min_num_nonmissing) {
          inten_study <- c(inten_study, tmp_intensity_study)
          batch_study <- c(batch_study, rep(paste0("Batch", jj), times = length(tmp_intensity_study)))
          inten_qstd <- c(inten_qstd, tmp_intensity_qstd)
          batch_qstd <- c(batch_qstd, rep(paste0("Batch", jj), times = length(tmp_intensity_qstd)))
        }
      }

      if (length(inten_study) > 0) {
        draw_batch_distribution(
          inten_study, batch_study, inten_qstd, batch_qstd,
          subtitle = feature_subtitle(targeted_table, ii),
          title = as.character(targeted_table[ii, "Chemical_name"]),
          axis_name = "intensity"
        )
      }
    }
    dev.off()

    # ---- Distribution in all batches together ----

    pdf(paste(outloc, "overall_intensity_distribution.pdf", sep = "/"))
    for (ii in 1:dim(targeted_table)[1]) {
      study_list <- as.character(seq[grepl("study", seq[, 3], ignore.case = TRUE), 1])
      qstd_list <- as.character(seq[grepl("qstd", seq[, 3], ignore.case = TRUE), 1])
      tmp_intensity_study <- nonzero_values(targeted_table, ii, study_list)
      tmp_intensity_qstd <- nonzero_values(targeted_table, ii, qstd_list)

      if (length(tmp_intensity_study) >= min_num_nonmissing) {
        # points of the plot: study samples in black, reference samples in red
        plotdata_study <- data.frame(intensity = tmp_intensity_study, col = "black")
        plotdata <- plotdata_study
        if (length(tmp_intensity_qstd) > 0) {
          plotdata <- rbind(plotdata_study, data.frame(intensity = tmp_intensity_qstd, col = "red"))
        }
        point_colors <- c("black" = "black", "red" = "red")
        point_labels <- c("Sample", "QSTD")

        if (!any(is.na(targetID))) {
          if (!any(as.character(seq[, 2]) %in% targetID)) {
            stop("There is none of targetIDs that can find a match in class label file.", call. = TRUE)
          }
          if (length(targetID) > 10) {
            stop("The maximum number of allowed targetID is 10.", call. = TRUE)
          }

          # non-zero values of the samples in targetID
          plotdata_target <- seq[as.character(seq[, 2]) %in% targetID, c(1, 2)]
          plotdata_target <- cbind(plotdata_target, as.numeric(targeted_table[ii, as.character(plotdata_target[, 1])]))
          colnames(plotdata_target) <- c("FileName", "SampleID", "intensity")
          plotdata_target <- plotdata_target[!plotdata_target$intensity == 0, ]

          # add them as large points, each with its own color
          if (length(plotdata_target$intensity) > 0) {
            col <- target_colors(length(plotdata_target$intensity))
            plotdata[, "size"] <- 1
            plotdata <- rbind(plotdata, data.frame(intensity = plotdata_target$intensity, col = col, size = 8))
            point_colors <- c("black", "red", col)
            names(point_colors) <- point_colors
            point_labels <- c("Sample", "QSTD", as.character(plotdata_target$SampleID))
          }
        }

        draw_overall_distribution(
          plotdata_study, plotdata,
          subtitle = feature_subtitle(targeted_table, ii),
          title = as.character(targeted_table[ii, "Chemical_name"]),
          axis_name = "intensity", colors = point_colors, labels = point_labels
        )
      }
    }
    dev.off()

    # ---- Distribution in each group ----

    if (groupcheck == TRUE) {
      if (length(grep("group", colnames(seq), ignore.case = TRUE)) == 0) {
        stop(
          "There is no column called 'group' in class label file. ",
          "Please assign 'Group' to the name of the column with group label in class label file",
          call. = TRUE
        )
      }
      colnames(seq)[grep("group", colnames(seq), ignore.case = TRUE)] <- "Group"
      seq_group <- seq[!is.na(seq$Group), ]
      group <- unique(as.character(seq_group$Group))

      pdf(paste(outloc, "groupwise_intensity_distribution.pdf", sep = "/"))
      for (ii in 1:dim(targeted_table)[1]) {
        # collect the non-zero values, the group and the file name of the samples
        inten_group <- c()
        label_group <- c()
        name_group <- c()
        for (jj in 1:length(group)) {
          group_list <- as.character(seq_group[seq_group$Group == group[jj], 1])
          tmp_intensity_group <- as.numeric(targeted_table[ii, group_list])
          group_list <- group_list[!tmp_intensity_group == 0]
          tmp_intensity_group <- tmp_intensity_group[!tmp_intensity_group == 0]
          # groups with too few samples are not shown
          if (length(tmp_intensity_group) >= min_num_nonmissing) {
            inten_group <- c(inten_group, tmp_intensity_group)
            label_group <- c(label_group, rep(group[jj], length(tmp_intensity_group)))
            name_group <- c(name_group, group_list)
          }
        }

        if (length(inten_group) > 0) {
          plotdata <- data.frame(
            name = name_group, inten = inten_group,
            group = factor_in_order(label_group), col = "black"
          )
          # add the sample IDs
          plotdata <- merge(plotdata, seq[, c(1, 2)], by.x = "name", by.y = "FileName", all.x = TRUE)
          colnames(plotdata)[ncol(plotdata)] <- "sampleID"
          point_colors <- c("black" = "black")
          point_labels <- c("Sample")

          if (!any(is.na(targetID))) {
            if (!any(as.character(seq_group[, 2]) %in% targetID)) {
              stop("There is none of targetIDs that can find a match in class label file.", call. = TRUE)
            }
            if (length(targetID) > 10) {
              stop("The maximum number of allowed targetID is 10.", call. = TRUE)
            }

            # show the samples in targetID as large points, each with its own color
            target_files <- as.character(seq_group[as.character(seq_group[, 2]) %in% targetID, 1])
            is_target <- plotdata$name %in% target_files
            if (any(is_target)) {
              col <- target_colors(sum(is_target))
              plotdata <- cbind(plotdata, size = 1)
              plotdata[is_target, "size"] <- 8
              plotdata[is_target, "col"] <- col
              plotdata$col <- factor_in_order(plotdata$col)
              point_colors <- c("black", col)
              names(point_colors) <- point_colors
              point_labels <- c("Sample", as.character(plotdata[is_target, "sampleID"]))
            }
          }

          draw_group_distribution(
            plotdata,
            subtitle = feature_subtitle(targeted_table, ii),
            title = as.character(targeted_table[ii, "Chemical_name"]),
            axis_name = "intensity", colors = point_colors, labels = point_labels
          )
        }
      }
      dev.off()
    }
  }

# ---- Helpers for both distribution functions ----

# Values of target ii in the given columns (names or numbers) without the zeros (= not detected)
nonzero_values <- function(targeted_table, ii, columns) {
  values <- as.numeric(targeted_table[ii, columns])
  values[!values == 0]
}

# Colors for the n samples selected with targetID (at most 10)
target_colors <- function(n) {
  c(palette()[-c(1, 2)], c("darkorange1", "brown", "gold1", "deeppink1"))[1:n]
}

# Three lines with m/z and time of the feature, m/z and time of the reference, and their differences.
# The time error is only shown if the table has this column.
feature_subtitle <- function(targeted_table, ii) {
  rounded <- function(column, digits = 0) round(targeted_table[ii, column], digits)

  error_line <- paste0("mz error:", rounded("mz_error"), "ppm")
  if (length(grep("time_error", colnames(targeted_table))) > 0) {
    error_line <- paste0(error_line, "  time error:", rounded("time_error", 1), "s")
  }
  paste(
    paste0("mz:", rounded("mz", 5), "  time:", rounded("time", 1)),
    paste0("reference mz:", rounded("ref_mz", 5), "  reference time:", rounded("ref_time", 1)),
    error_line,
    sep = "\n"
  )
}

# Common theme of the distribution plots
distribution_theme <- function() {
  theme(
    axis.line.x = element_line(linewidth = 0.5, colour = "black"),
    axis.line.y = element_line(linewidth = 0.5, colour = "black"),
    axis.line = element_line(linewidth = 1, colour = "black"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    panel.background = element_blank(),
    plot.title = element_text(size = 20),
    legend.title = element_text(size = 13),
    legend.text = element_text(size = 10),
    text = element_text(size = 16),
    axis.text.x = element_text(colour = "black", size = 10),
    axis.text.y = element_text(colour = "black", size = 10)
  )
}

# One box per batch for the study samples; the points are study (black) and reference samples (red)
draw_batch_distribution <- function(inten_study, batch_study, inten_qstd, batch_qstd, subtitle, title, axis_name) {
  plotdata_study <- data.frame(inten_study, batch_study = factor_in_order(batch_study))
  plotdata <- data.frame(inten = inten_study, batch = factor_in_order(batch_study), col = "black")
  if (length(inten_qstd) > 0) {
    plotdata <- rbind(plotdata, data.frame(inten = inten_qstd, batch = factor_in_order(batch_qstd), col = "red"))
  }

  print(ggplot() +
    stat_boxplot(geom = "errorbar", width = 0.2) +
    geom_boxplot(data = plotdata_study, aes(x = batch_study, y = inten_study, fill = batch_study)) +
    geom_point(data = plotdata, aes(x = batch, y = inten, fill = batch, color = col)) +
    scale_y_continuous(name = axis_name) +
    scale_x_discrete(name = "", limits = rev(levels(plotdata_study$batch_study))) +
    coord_flip() +
    labs(subtitle = subtitle, title = title) +
    distribution_theme() +
    scale_colour_manual(
      name = "Category",
      values = c("black" = "black", "red" = "red"), breaks = c("black", "red"), labels = c("Sample", "QSTD")
    ) +
    guides(fill = "none"))
}

# One box for all study samples. plotdata has the points (columns intensity, col); it also has the
# column size if some samples are highlighted.
draw_overall_distribution <- function(plotdata_study, plotdata, subtitle, title, axis_name, colors, labels) {
  if ("size" %in% colnames(plotdata)) {
    points <- geom_point(data = plotdata, aes(x = "", y = intensity, color = col, size = size))
    hidden_legends <- guides(fill = "none", size = "none")
  } else {
    points <- geom_point(data = plotdata, aes(x = "", y = intensity, color = col))
    hidden_legends <- guides(fill = "none")
  }

  print(ggplot() +
    stat_boxplot(geom = "errorbar", width = 0.2) +
    geom_boxplot(data = plotdata_study, aes(x = "", y = intensity)) +
    points +
    scale_y_continuous(name = axis_name) +
    scale_x_discrete(name = "") +
    coord_flip() +
    labs(subtitle = subtitle, title = title) +
    distribution_theme() +
    scale_colour_manual(name = "Category", values = colors, breaks = names(colors), labels = labels) +
    hidden_legends)
}

# One box per group. plotdata has the columns inten, group and col; it also has the column size if
# some samples are highlighted.
draw_group_distribution <- function(plotdata, subtitle, title, axis_name, colors, labels) {
  if ("size" %in% colnames(plotdata)) {
    points <- geom_point(data = plotdata, aes(x = group, y = inten, fill = group, color = col, size = size))
    hidden_legends <- guides(fill = "none", size = "none")
  } else {
    points <- geom_point(data = plotdata, aes(x = group, y = inten, fill = group, color = col))
    hidden_legends <- guides(fill = "none")
  }

  print(ggplot() +
    stat_boxplot(geom = "errorbar", width = 0.2) +
    geom_boxplot(data = plotdata, aes(x = group, y = inten, fill = group)) +
    points +
    scale_y_continuous(name = axis_name) +
    scale_x_discrete(name = "") +
    coord_flip() +
    labs(subtitle = subtitle, title = title) +
    distribution_theme() +
    scale_colour_manual(name = "Category", values = colors, breaks = names(colors), labels = labels) +
    hidden_legends)
}
