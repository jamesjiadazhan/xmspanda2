# Targeted quantification with reference standards

# Finds the targets in the feature table, calculates concentrations and draws plots and KEGG maps.
# The input tables are given as file names (feature_table, class_file, ref_list, foldchange_list; NA if
# not used) or as data frames (Xmat, Ymat, Wmat, Zmat). `steps` has the numbers of the steps to run:
# 1 = plots of the intensities, 2 = concentrations and their plots, 3 = KEGG maps.
quant <-
  function(Xmat = NA, Ymat = NA, Wmat = NA, Zmat = NA, feature_table, class_file, ref_list, foldchange_list, outloc,
           num_replicates = 1,
           summarize_replicates = FALSE,
           rep.max.missing.thresh = 0.6,
           summary.method = "mean",
           mass_error = 10,
           time_error = 30,
           percent_node = 0.6,
           foldchange_thresh = 2,
           steps = "123",
           min_num_nonmissing = 3,
           targetID = NA,
           minhit = 3,
           groupcheck = TRUE,
           highcolor = "red",
           lowcolor = "blue",
           summary.na.replacement = "zeros", missing.val = 0, normalization.method = "none", alphabetical.order = FALSE) {
    old_session <- save_session()
    on.exit(restore_session(old_session), add = TRUE)
    old_theme <- theme_set(theme_classic())
    on.exit(theme_set(old_theme), add = TRUE)

    # TRUE if the number of the step is in `steps`
    run_step <- function(step) length(grep(step, steps)) != 0

    # ---- Read the input tables ----

    # feature table: m/z, time and the intensities of the samples
    if (!is_missing(feature_table)) {
      feature.table <- read.table(feature_table, sep = "\t", header = TRUE)
    } else if (is.data.frame(Xmat)) {
      feature.table <- Xmat
    } else {
      stop(
        "There is no feature table file. ",
        "Please provide the path of feature table file or feature table R object.",
        call. = TRUE
      )
    }
    if (is.numeric(feature.table[, 1]) == FALSE) {
      stop("Please double check the mz column in your feature table, it is not numeric.")
    }
    if (is.numeric(feature.table[, 2]) == FALSE) {
      stop("Please double check the time column in your feature table, it is not numeric.")
    }

    # class labels: file name, sample ID, sample type (study or qstd) and batch
    if (!is_missing(class_file)) {
      sample.mapping <- read.table(class_file, sep = "\t", header = TRUE)
    } else if (is.data.frame(Ymat)) {
      sample.mapping <- Ymat
    } else {
      stop("There is no class label file. Please provide the path of class label file or class label R object.", call. = FALSE)
    }
    colnames(sample.mapping)[1:4] <- c("FileName", "SampleID", "Sample_type", "Batch")

    # list of the targets: m/z, time, name and concentration in the reference samples (qstd)
    if (!is_missing(ref_list)) {
      ref_table <- read.table(ref_list, sep = "\t", header = TRUE, quote = "\"")
    } else if (is.data.frame(Wmat)) {
      ref_table <- Wmat
    } else {
      stop(
        "There is no reference standardization list. ",
        "Please provide the path of reference standardization list or list R object.",
        call. = FALSE
      )
    }
    colnames(ref_table)[c(1, 2, 3, 4)] <- c("ref_mz", "ref_time", "Chemical_name", "Qstd3")
    if (is.numeric(ref_table$ref_mz) == FALSE) {
      stop("Please double check the mz column in your reference standardization list, it is not numeric.")
    }
    if (is.numeric(ref_table$ref_time) == FALSE) {
      stop("Please double check the time column in your reference standardization list, it is not numeric.")
    }
    if (is.numeric(ref_table$Qstd3) == FALSE) {
      stop("Please double check the Qstd column in your reference standardization list, it is not numeric.")
    }

    if (run_step("3")) {
      # fold changes (third column) for the KEGG maps
      if (!is_missing(foldchange_list)) {
        foldchange_table <- read.table(foldchange_list, sep = "\t", header = TRUE, quote = "\"")
      } else if (is.data.frame(Zmat)) {
        foldchange_table <- Zmat
      } else {
        stop("There is no fold change list. Please provide the path of fold change list or list R object.", call. = FALSE)
      }
    }

    # ---- Match the samples and average the replicates ----

    # stop if both tables have samples that are not in the other one
    match1 <- setdiff(colnames(feature.table[, -c(1, 2)]), as.character(sample.mapping[, 1]))
    match2 <- setdiff(as.character(sample.mapping[, 1]), colnames(feature.table[, -c(1, 2)]))
    if (length(match1) != 0 && length(match2) != 0) {
      stop(
        "The file name in class file can't be matched with the name in feature table. ",
        "Please check if the fileName has '.' symbol. If so, please use '_' to replace it.",
        call. = FALSE
      )
    } else {
      feature.table <- feature.table[, c("mz", "time", as.character(sample.mapping[, 1]))]
    }

    outloc <- make_output_dir(outloc)
    setwd(outloc)

    # use data_preprocess() only to average the replicates, without any normalization step
    if (summarize_replicates == TRUE) {
      capture.output(avg_feature_table <- data_preprocess(
        Xmat = feature.table, feature_table_file = NA, parentoutput_dir = outloc,
        class_labels_file = NA, num_replicates = num_replicates, feat.filt.thresh = NA, summarize.replicates = TRUE,
        summary.method = summary.method, all.missing.thresh = NA, group.missing.thresh = NA,
        log2transform = FALSE, medcenter = FALSE, znormtransform = FALSE, quantile_norm = FALSE,
        lowess_norm = FALSE, madscaling = FALSE, missing.val = missing.val, samplermindex = NA,
        rep.max.missing.thresh = rep.max.missing.thresh, summary.na.replacement = summary.na.replacement,
        normalization.method = normalization.method, alphabetical.order = alphabetical.order
      ), file = "/dev/null")
      avg_feature_table <- avg_feature_table$data_matrix_afternorm_scaling
      unlink(paste(outloc, "Stage1", sep = "/"), recursive = TRUE)
    } else {
      avg_feature_table <- feature.table
    }
    # keep the class labels of the samples that are left
    sample.mapping <- sample.mapping[as.character(sample.mapping[, 1]) %in% colnames(avg_feature_table)[-c(1, 2)], ]

    # ---- Find the targets in the feature table ----

    capture.output(overlap <- find.Overlapping(ref_table[, c(1, 2)], avg_feature_table,
      mz.thresh = mass_error, time.thresh = time_error
    ), file = "/dev/null")

    # show error if there is no match between feature table and reference list
    if (length(overlap) == 0) {
      stop("There is no match between feature table and reference list.", call. = FALSE)
    }

    # Table of the targets that were found: columns of the reference list, fold change (step 3 only),
    # m/z error (ppm), time error (s, only if the time was used) and the feature table
    mz_error <- overlap$`mz.difference(ppm)`
    r_targeted_table <- ref_table[overlap$index.A, ]
    if (run_step("3")) {
      foldchange <- match_foldchange(foldchange_table, avg_feature_table)[overlap$index.B]
      r_targeted_table <- cbind(r_targeted_table, foldchange)
    }
    r_targeted_table <- cbind(r_targeted_table, mz_error)
    if (!is.null(overlap$time.difference)) {
      r_targeted_table <- cbind(r_targeted_table, time_error = overlap$time.difference)
    }
    r_targeted_table <- cbind(r_targeted_table, avg_feature_table[overlap$index.B, ])

    # ---- Step 1: distribution of the intensities ----

    if (run_step("1")) {
      print("1. Plotting the intensity distribution of samples and qstd.")
      outloc1 <- paste0(outloc, "/step1")
      suppressWarnings(dir.create(outloc1, showWarnings = FALSE))
      generate_distribution(
        targeted_table = r_targeted_table, seq = sample.mapping, outloc = outloc1,
        groupcheck = groupcheck, targetID = targetID, min_num_nonmissing = min_num_nonmissing
      )
      print("Step 1 complete")
    }

    # ---- Step 2: concentrations and their distribution ----

    if (run_step("2")) {
      print("2. Calculating the concentration for all samples.")
      outloc2 <- paste0(outloc, "/step2")
      suppressWarnings(dir.create(outloc2, showWarnings = FALSE))
      final_study_qstd_conc <- calculate_concentration(
        targeted_table = r_targeted_table, ref = ref_table, seq = sample.mapping, outloc = outloc2
      )
      generate_distribution_concentration(
        targeted_table = final_study_qstd_conc, seq = sample.mapping, outloc = outloc2,
        groupcheck = groupcheck, targetID = targetID, min_num_nonmissing = min_num_nonmissing
      )
      print("Step 2 complete")
    }

    # ---- Step 3: KEGG maps ----

    if (run_step("3")) {
      print("3. Pulling the KEGG maps out from KEGG website.")
      outloc3 <- paste0(outloc, "/step3")
      suppressWarnings(dir.create(outloc3, showWarnings = FALSE))
      draw_keggmap(
        targeted_table = r_targeted_table, outloc = outloc3, foldchange.thresh = foldchange_thresh,
        minhit = minhit, highcolor = highcolor, lowcolor = lowcolor, percent_node = percent_node
      )
      print("Step 3 complete")
    }
  }

# Fold change (third column) of each row of the feature table. The rows are matched by mz and time (columns 1
# and 2). If this is not possible, both tables need the same features in the same order.
match_foldchange <- function(foldchange_table, feature_table) {
  row_id <- function(tab) paste(round(as.numeric(tab[, 1]), 5), round(as.numeric(tab[, 2]), 2))
  rows <- suppressWarnings(match(row_id(feature_table), row_id(foldchange_table)))
  if (!anyNA(rows)) {
    return(foldchange_table[rows, 3])
  }
  if (nrow(foldchange_table) != nrow(feature_table)) {
    stop("The features (mz and time) in the fold change list and in the feature table are not the same.")
  }
  foldchange_table[, 3]
}

# Concentrations from the response factors of the reference samples (qstd) of each batch:
# response factor = known concentration / mean intensity in the reference samples,
# concentration = response factor * intensity.
# missing: largest proportion of batches without a response factor. batch_qstd_missing: in a batch, the
# proportion of missing reference samples has to be below this limit.
# Writes the tables to outloc and returns the concentrations of all samples.
calculate_concentration <-
  function(targeted_table, ref, seq, outloc, missing = 0.3, batch_qstd_missing = 0.4) {
    # last column with an m/z or time error; the next two columns are m/z and time, then the samples
    count <- max(grep("_error", colnames(targeted_table)))

    # summarize the number of batches
    num_batches <- length(unique(seq[, 4]))

    # adds a table or a line of text to a file in outloc
    write_result <- function(x, file, ...) {
      write.table(x, paste(outloc, file, sep = "/"), sep = "\t", row.names = FALSE, ...)
    }

    # intensities in the reference samples
    qstd_sample_mapping <- seq[grepl("qstd", seq[, 3], ignore.case = TRUE), ]
    qstd_int <- targeted_table[, as.character(qstd_sample_mapping[, 1])]

    # start the summary file
    print(paste0("Number of batches: ", num_batches))
    write_result(paste0("Number of batches: ", num_batches), "step2_summary.txt", col.names = FALSE)
    print(paste("Number of reference standards(QSTD samples): ", ncol(qstd_int), paste = ""))
    write_result(paste0("Number of reference standards: ", ncol(qstd_int)), "step2_summary.txt",
      append = TRUE, col.names = FALSE
    )

    # ---- Mean intensity of the reference samples ----

    # One column per batch. Zeros are missing values; targets with too many of them in a batch get 0.
    rf_ls <- c()
    for (ii in 1:num_batches) {
      batch_qs <- qstd_sample_mapping[qstd_sample_mapping[, 4] == ii, ]
      qstd_int_batch <- qstd_int[, as.character(batch_qs[, 1])]
      qstd_int_batch[qstd_int_batch == 0] <- NA
      pass <- apply(is.na(qstd_int_batch), 1, sum) / dim(qstd_int_batch)[2] < batch_qstd_missing
      tmp <- rowMeans(qstd_int_batch, na.rm = TRUE)
      tmp[!(pass)] <- 0
      rf_ls <- cbind(rf_ls, tmp)
    }

    if (num_batches > 1) {
      # remove targets that are missing in too many batches or have no reference concentration
      prop_missing <- rowSums(rf_ls == 0) / num_batches
      remove_i <- unique(c(which(prop_missing > missing), which(is.na(targeted_table[, 4]))))
      if (length(remove_i) != 0) {
        rf_ls <- rf_ls[-remove_i, ]
        targeted_table <- targeted_table[-remove_i, ]
      }

      # replace the missing batches by the mean of the other batches
      rf_ls[rf_ls == 0] <- NA
      row_means <- rowMeans(rf_ls, na.rm = TRUE)
      rf_ls_final <- rf_ls
      for (ii in 1:nrow(rf_ls)) {
        sub_rf <- rf_ls[ii, ]
        jj <- which(is.na(sub_rf), arr.ind = TRUE)
        if (length(jj) > 0) {
          rf_ls_final[ii, jj] <- row_means[ii]
        }
      }

      # coefficient of variation (%) of the batch means of each target
      cv_res <- apply(rf_ls_final, 1, sd) / rowMeans(rf_ls_final) * 100
      print(paste0("Average QSTD CV for all targets: ", round(mean(cv_res), 2), "%"))
      write_result(paste0("Average QSTD CV for all targets: ", round(mean(cv_res), 2), "%"), "step2_summary.txt",
        append = TRUE, col.names = FALSE
      )

      pdf(paste(outloc, "CV_distribution_Qstd_intensity.pdf", sep = "/"))
      hist(cv_res, breaks = 40, xlab = "CV", main = "Distribution of QSTD Intensity CV")
      dev.off()

      # table with name, m/z and time of the target, CV and the mean of each batch
      rf_ls_final <- as.data.frame(rf_ls_final)
      colnames(rf_ls_final) <- paste0("Batch", seq(1:dim(rf_ls_final)[2]))
      CV <- cv_res
      qstd_avg_table <- cbind(targeted_table[, c(3, 1, 2)], CV, rf_ls_final)
      write_result(qstd_avg_table, "Batchwise_Qstd_average_intensity.txt")
    } else {
      # only one batch: remove targets without a reference concentration
      remove_i <- unique(c(which(is.na(targeted_table[, 4]))))
      if (length(remove_i) != 0) {
        rf_ls <- rf_ls[-remove_i, ]
        targeted_table <- targeted_table[-remove_i, ]
      }

      # remove the targets that were not found in enough reference samples
      rf_ls_final <- rf_ls[!rf_ls == 0]
      targeted_table <- targeted_table[!rf_ls == 0, ]

      rf_ls_final <- as.data.frame(rf_ls_final)
      colnames(rf_ls_final) <- paste0("Batch", seq(1:dim(rf_ls_final)[2]))
      qstd_avg_table <- cbind(targeted_table[, c(3, 1, 2)], rf_ls_final)
      write_result(qstd_avg_table, "Batchwise_Qstd_average_intensity.txt")
    }

    # ---- Response factors ----

    # concentration in the reference samples (column 4) / mean intensity, one column per batch
    rf_final <- {}
    for (ii in 1:nrow(rf_ls_final)) {
      l1 <- targeted_table[ii, 4] / rf_ls_final[ii, ]
      rf_final <- rbind(rf_final, l1)
    }

    rf_table <- cbind.data.frame(targeted_table[, c(3, 1, 2)], rf_final)
    write_result(rf_table, "Batchwise_response_factors.txt")

    # ---- Concentrations ----

    # study and reference samples, batch by batch; the first column is only a placeholder
    res_concentrations <- data.frame(matrix(0, ncol = 1, nrow = nrow(targeted_table)))
    for (ii in 1:num_batches) {
      batch_feature_table <- targeted_table[, as.character(seq[seq[, 4] == ii, 1])]
      res_1 <- c()
      for (jj in 1:nrow(batch_feature_table)) {
        res_1 <- rbind(res_1, rf_final[jj, ii] * batch_feature_table[jj, ])
      }
      res_concentrations <- cbind(res_concentrations, res_1)
    }
    res_concentrations <- res_concentrations[, -1]

    final_concentrations <- cbind(targeted_table[1:(count + 2)], res_concentrations)

    # study samples only
    first_columns <- 1:(count + 2)
    study_files <- as.character(seq[grepl("study", seq[, 3], ignore.case = TRUE), 1])
    sample_only_concentrations <- cbind(final_concentrations[, first_columns], final_concentrations[, study_files])

    # mean concentration of the study samples in each batch, without the zeros
    sample_mean_concentration_batchwise <- final_concentrations[, first_columns]
    for (ii in 1:num_batches) {
      batch_files <- as.character(seq[seq[, 4] == ii & grepl("study", seq[, 3], ignore.case = TRUE), 1])
      res_tmp <- final_concentrations[, batch_files]
      res_tmp[res_tmp == 0] <- NA
      sample_mean_concentration_batchwise <- cbind(
        sample_mean_concentration_batchwise,
        apply(res_tmp, 1, mean, na.rm = TRUE)
      )
    }
    batch_columns <- (count + 3):((count + 2) + num_batches)
    colnames(sample_mean_concentration_batchwise)[batch_columns] <- paste0("Batch", seq(1:num_batches))
    # batches without any value get 0
    no_value <- is.na(sample_mean_concentration_batchwise[, batch_columns])
    sample_mean_concentration_batchwise[, batch_columns][no_value] <- 0

    write_result(final_concentrations, "Final_concentrations_with_Qstd_and_study.txt")
    write_result(sample_only_concentrations, "Final_concentrations_with_study_only.txt")
    write_result(sample_mean_concentration_batchwise, "Final_average_concentrations_with_study_only.txt")

    return(final_concentrations)
  }
