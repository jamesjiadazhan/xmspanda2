# Distribution of concentrations
# The plots are drawn with the helper functions in quantify-distribution_intensity.R

# Box plots of the concentrations of all targets, one page per target, saved in up to three PDF files:
# by batch, for all samples together and (groupcheck = TRUE) by group.
# seq is the class label table with the columns: file name, sample ID, sample type (study or qstd), batch.
# The samples in targetID (at most 10) are shown as large colored points.
generate_distribution_concentration <-
  function(targeted_table, seq, outloc, groupcheck = FALSE, targetID = NA, min_num_nonmissing = 3) {
    # summarize the number of batches
    num_batches <- length(unique(seq[, 4]))

    # ---- Distribution in each batch ----

    pdf(paste(outloc, "batchwise_concentration_distribution.pdf", sep = "/"))
    for (ii in 1:dim(targeted_table)[1]) {
      # collect the non-zero values of the study samples and of the reference samples (qstd)
      inten_study <- c()
      batch_study <- c()
      inten_qstd <- c()
      batch_qstd <- c()
      for (jj in 1:num_batches) {
        study_list <- as.character(seq[seq[, 4] == jj & grepl("study", seq[, 3], ignore.case = TRUE), 1])
        qstd_list <- as.character(seq[seq[, 4] == jj & grepl("qstd", seq[, 3], ignore.case = TRUE), 1])
        # samples that are not in the table are ignored
        study_list <- which(colnames(targeted_table) %in% study_list)
        qstd_list <- which(colnames(targeted_table) %in% qstd_list)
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
          axis_name = "concentration"
        )
      }
    }
    dev.off()

    # ---- Distribution in all batches together ----

    pdf(paste(outloc, "overall_concentration_distribution.pdf", sep = "/"))
    for (ii in 1:dim(targeted_table)[1]) {
      study_list <- as.character(seq[grepl("study", seq[, 3], ignore.case = TRUE), 1])
      qstd_list <- as.character(seq[grepl("qstd", seq[, 3], ignore.case = TRUE), 1])
      study_list <- which(colnames(targeted_table) %in% study_list)
      qstd_list <- which(colnames(targeted_table) %in% qstd_list)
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
        axis_name <- "concentration"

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
          } else {
            # no selected sample has a value for this target: only the axis title is different
            axis_name <- "intensity"
          }
        }

        draw_overall_distribution(
          plotdata_study, plotdata,
          subtitle = feature_subtitle(targeted_table, ii),
          title = as.character(targeted_table[ii, "Chemical_name"]),
          axis_name = axis_name, colors = point_colors, labels = point_labels
        )
      }
    }
    dev.off()

    # ---- Distribution in each group ----

    if (groupcheck == TRUE) {
      if (length(grep("group", colnames(seq), ignore.case = TRUE)) == 0) {
        # without a group column, all samples are in one group
        Group <- rep(1, nrow(seq))
        seq <- cbind(seq, Group)
      }
      print(head(seq))
      colnames(seq)[grep("group", colnames(seq), ignore.case = TRUE)] <- "Group"
      seq_group <- seq[!is.na(seq$Group), ]
      group <- unique(as.character(seq_group$Group))

      pdf(paste(outloc, "groupwise_intensity_distribution.pdf", sep = "/"))
      for (ii in 1:dim(targeted_table)[1]) {
        # collect the non-zero values, the group and the column number of the samples
        inten_group <- c()
        label_group <- c()
        name_group <- c()
        for (jj in 1:length(group)) {
          group_list <- as.character(seq_group[seq_group$Group == group[jj], 1])
          group_list <- which(colnames(targeted_table) %in% group_list)
          tmp_intensity_group <- as.numeric(targeted_table[ii, group_list])
          group_list <- group_list[!tmp_intensity_group == 0]
          tmp_intensity_group <- tmp_intensity_group[!tmp_intensity_group == 0]
          # tmp_intensity_study still has the study samples of the last target
          if (length(tmp_intensity_study) >= min_num_nonmissing) {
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
            colors = point_colors, labels = point_labels
          )
        }
      }
      dev.off()
    }
  }
