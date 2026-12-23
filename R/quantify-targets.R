# Targeted quantification with reference standards

# Finds the targets in the feature table, calculates concentrations and draws plots and KEGG maps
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
           lowcolor = "blue", summary.na.replacement = "zeros", missing.val = 0, normalization.method = "none", alphabetical.order = FALSE) {
    old_session <- save_session()
    on.exit(restore_session(old_session), add = TRUE)
    old_theme <- theme_set(theme_classic())
    on.exit(theme_set(old_theme), add = TRUE)

    # read in data tables
    if (!is_missing(feature_table)) {
      feature.table <- read.table(feature_table, sep = "\t", header = TRUE)
    } else {
      if (is.data.frame(Xmat)) {
        feature.table <- Xmat
      } else {
        stop("There is no feature table file. Please provide the path of feature table file or feature table R object.", call. = TRUE)
      }
    }
    if (is.numeric(feature.table[, 1]) == FALSE) {
      stop("Please double check the mz column in your feature table, it is not numeric.")
    }
    if (is.numeric(feature.table[, 2]) == FALSE) {
      stop("Please double check the time column in your feature table, it is not numeric.")
    }

    # read in sample id mapping
    if (!is_missing(class_file)) {
      sample.mapping <- read.table(class_file, sep = "\t", header = TRUE)
    } else {
      if (is.data.frame(Ymat)) {
        sample.mapping <- Ymat
      } else {
        stop("There is no class label file. Please provide the path of class label file or class label R object.", call. = FALSE)
      }
    }
    colnames(sample.mapping)[1:4] <- c("FileName", "SampleID", "Sample_type", "Batch")

    # read in reference standardization list
    if (!is_missing(ref_list)) {
      ref_table <- read.table(ref_list, sep = "\t", header = TRUE, quote = "\"")
    } else {
      if (is.data.frame(Wmat)) {
        ref_table <- Wmat
      } else {
        stop("There is no reference standardization list. Please provide the path of reference standardization list or list R object.", call. = FALSE)
      }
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

    if (length(grep("3", steps)) != 0) {
      # read in fold change list
      if (!is_missing(foldchange_list)) {
        foldchange_table <- read.table(foldchange_list, sep = "\t", header = TRUE, quote = "\"")
      } else {
        if (is.data.frame(Zmat)) {
          foldchange_table <- Zmat
        } else {
          stop("There is no fold change list. Please provide the path of fold change list or list R object.", call. = FALSE)
        }
      }
    }

    # check if the file name can match with feature table
    match1 <- setdiff(colnames(feature.table[, -c(1, 2)]), as.character(sample.mapping[, 1]))
    match2 <- setdiff(as.character(sample.mapping[, 1]), colnames(feature.table[, -c(1, 2)]))
    if (length(match1) != 0 && length(match2) != 0) {
      stop("The file name in class file can't be matched with the name in feature table. Please check if the fileName has '.' symbol. If so, please use '_' to replace it.", call. = FALSE)
    } else {
      feature.table <- feature.table[, c("mz", "time", as.character(sample.mapping[, 1]))]
    }

    outloc <- make_output_dir(outloc)
    setwd(outloc)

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
    # create average sample mapfile
    sample.mapping <- sample.mapping[as.character(sample.mapping[, 1]) %in% colnames(avg_feature_table)[-c(1, 2)], ]

    # create feature table with reference masses
    # matches ref list massess with feature table
    capture.output(overlap <- find.Overlapping(ref_table[, c(1, 2)], avg_feature_table, mz.thresh = mass_error, time.thresh = time_error), file = "/dev/null")

    # show error if there is no match between feature table and reference list
    if (length(overlap) == 0) {
      stop("There is no match between feature table and reference list.", call. = FALSE)
    }

    # calculate ppm error between reference mass and feature table
    mz_error <- overlap$`mz.difference(ppm)`
    # merges detected metabolites in reference list with feature table; includes all samples
    if (is.null(overlap$time.difference)) {
      if (length(grep("3", steps)) != 0) {
        foldchange <- foldchange_table[overlap$index.B, 3]
        r_targeted_table <- cbind(ref_table[overlap$index.A, ], foldchange, mz_error, avg_feature_table[overlap$index.B, ])
      } else {
        r_targeted_table <- cbind(ref_table[overlap$index.A, ], mz_error, avg_feature_table[overlap$index.B, ])
      }
    } else {
      if (length(grep("3", steps)) != 0) {
        foldchange <- foldchange_table[overlap$index.B, 3]
        r_targeted_table <- cbind(ref_table[overlap$index.A, ], foldchange, mz_error, overlap$time.difference, avg_feature_table[overlap$index.B, ])
        colnames(r_targeted_table)[match("overlap$time.difference", colnames(r_targeted_table))] <- "time_error"
      } else {
        r_targeted_table <- cbind(ref_table[overlap$index.A, ], mz_error, overlap$time.difference, avg_feature_table[overlap$index.B, ])
        colnames(r_targeted_table)[match("overlap$time.difference", colnames(r_targeted_table))] <- "time_error"
      }
    }

    # check distribution
    if (length(grep("1", steps)) != 0) {
      print("1. Plotting the intensity distribution of samples and qstd.")
      outloc1 <- paste(outloc, "/step1", sep = "")
      suppressWarnings(dir.create(outloc1, showWarnings = FALSE))
      generate_distribution(targeted_table = r_targeted_table, seq = sample.mapping, outloc = outloc1, groupcheck = groupcheck, targetID = targetID, min_num_nonmissing = min_num_nonmissing)
      print("Step 1 complete")
    }

    # calculate the concentration
    if (length(grep("2", steps)) != 0) {
      print("2. Calculating the concentration for all samples.")
      outloc2 <- paste(outloc, "/step2", sep = "")
      suppressWarnings(dir.create(outloc2, showWarnings = FALSE))
      final_study_qstd_conc <- calculate_concentration(targeted_table = r_targeted_table, ref = ref_table, seq = sample.mapping, outloc = outloc2)

      generate_distribution_concentration(targeted_table = final_study_qstd_conc, seq = sample.mapping, outloc = outloc2, groupcheck = groupcheck, targetID = targetID, min_num_nonmissing = min_num_nonmissing)

      print("Step 2 complete")
    }

    # draw kegg map
    if (length(grep("3", steps)) != 0) {
      print("3. Pulling the KEGG maps out from KEGG website.")
      outloc3 <- paste(outloc, "/step3", sep = "")
      suppressWarnings(dir.create(outloc3, showWarnings = FALSE))
      draw_keggmap(targeted_table = r_targeted_table, outloc = outloc3, foldchange.thresh = foldchange_thresh, minhit = minhit, highcolor = highcolor, lowcolor = lowcolor, percent_node = percent_node)
      print("Step 3 complete")
    }
  }

# Concentrations from the response factors of the reference samples of each batch
calculate_concentration <-
  function(targeted_table, ref, seq, outloc, missing = 0.3, batch_qstd_missing = 0.4) {
    count <- max(grep("_error", colnames(targeted_table)))

    # summarize the number of batches
    num_batches <- length(unique(seq[, 4]))

    # create list object with each batch in slot
    qstd_sample_mapping <- seq[grepl("qstd", seq[, 3], ignore.case = TRUE), ]
    qstd_int <- targeted_table[, as.character(qstd_sample_mapping[, 1])]

    # show error if number of reference samples is not 6x number of batches

    print(paste("Number of batches: ", length(unique(seq[, 4])), sep = ""))
    write.table(paste("Number of batches: ", length(unique(seq[, 4])), sep = ""), paste(outloc, "step2_summary.txt", sep = "/"), sep = "\t", row.names = FALSE, col.names = FALSE)
    print(paste("Number of reference standards(QSTD samples): ", ncol(qstd_int), paste = ""))
    write.table(paste("Number of reference standards: ", ncol(qstd_int), sep = ""), paste(outloc, "step2_summary.txt", sep = "/"), sep = "\t", append = TRUE, row.names = FALSE, col.names = FALSE)

    # calculating response factor
    # create list of reference sample response factors for targeted, q-standard table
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
      # count number of zeroes in each row
      prop_missing <- rowSums(rf_ls == 0) / num_batches
      # samples with number of missing values above proportion theshold (Qstd) and with no reference concentration
      remove_i <- unique(c(which(prop_missing > missing), which(is.na(targeted_table[, 4]))))

      # updated data after removing missing values
      if (length(remove_i) != 0) {
        rf_ls <- rf_ls[-remove_i, ]
        targeted_table <- targeted_table[-remove_i, ]
      }

      # replace missing values with group average (not including zeroes)
      rf_ls[rf_ls == 0] <- NA
      # calculate means across study
      row_means <- rowMeans(rf_ls, na.rm = TRUE)

      # replace NA with row mean
      rf_ls_final <- rf_ls

      for (ii in 1:nrow(rf_ls)) {
        sub_rf <- rf_ls[ii, ]
        jj <- which(is.na(sub_rf), arr.ind = TRUE)
        if (length(jj) > 0) {
          rf_ls_final[ii, jj] <- row_means[ii]
        }
      }

      # evaluate CV
      cv_res <- apply(rf_ls_final, 1, sd) / rowMeans(rf_ls_final) * 100
      print(paste("Average QSTD CV for all targets: ", round(mean(cv_res), 2), "%", sep = ""))
      write.table(paste("Average QSTD CV for all targets: ", round(mean(cv_res), 2), "%", sep = ""), paste(outloc, "step2_summary.txt", sep = "/"), sep = "\t", append = TRUE, row.names = FALSE, col.names = FALSE)

      pdf(paste(outloc, "CV_distribution_Qstd_intensity.pdf", sep = "/"))
      hist(cv_res, breaks = 40, xlab = "CV", main = "Distribution of QSTD Intensity CV")
      dev.off()

      rf_ls_final <- as.data.frame(rf_ls_final)
      colnames(rf_ls_final) <- paste("Batch", seq(1:dim(rf_ls_final)[2]), sep = "")
      CV <- cv_res
      qstd_avg_table <- cbind(targeted_table[, c(3, 1, 2)], CV, rf_ls_final)
      write.table(qstd_avg_table, paste(outloc, "Batchwise_Qstd_average_intensity.txt", sep = "/"), sep = "\t", row.names = FALSE)
    } else {
      # samples with number of missing values above proportion theshold (Qstd) and with no reference concentration
      remove_i <- unique(c(which(is.na(targeted_table[, 4]))))

      # updated data after removing missing values
      if (length(remove_i) != 0) {
        rf_ls <- rf_ls[-remove_i, ]
        targeted_table <- targeted_table[-remove_i, ]
      }

      # remove all the targets with missing values
      rf_ls_final <- rf_ls[!rf_ls == 0]
      targeted_table <- targeted_table[!rf_ls == 0, ]

      rf_ls_final <- as.data.frame(rf_ls_final)
      colnames(rf_ls_final) <- paste("Batch", seq(1:dim(rf_ls_final)[2]), sep = "")
      qstd_avg_table <- cbind(targeted_table[, c(3, 1, 2)], rf_ls_final)
      write.table(qstd_avg_table, paste(outloc, "Batchwise_Qstd_average_intensity.txt", sep = "/"), sep = "\t", row.names = FALSE)
    }

    # create rf matrix
    rf_final <- {}
    for (ii in 1:nrow(rf_ls_final)) {
      l1 <- targeted_table[ii, 4] / rf_ls_final[ii, ]
      rf_final <- rbind(rf_final, l1)
    }

    rf_table <- cbind.data.frame(targeted_table[, c(3, 1, 2)], rf_final)
    write.table(rf_table, paste(outloc, "Batchwise_response_factors.txt", sep = "/"), sep = "\t", row.names = FALSE)

    # calculate concentrations in each batch

    # includes q-standards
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

    # create sample mapping
    sample_only_concentrations <- cbind(final_concentrations[, c(1:(count + 2))], final_concentrations[, as.character(seq[grepl("study", seq[, 3], ignore.case = TRUE), 1])])
    sample_mean_concentration_batchwise <- final_concentrations[, c(1:(count + 2))]

    for (ii in 1:num_batches) {
      res_tmp <- final_concentrations[, as.character(seq[seq[, 4] == ii & grepl("study", seq[, 3], ignore.case = TRUE), 1])]
      res_tmp[res_tmp == 0] <- NA
      sample_mean_concentration_batchwise <- cbind(sample_mean_concentration_batchwise, apply(res_tmp, 1, mean, na.rm = TRUE))
    }
    colnames(sample_mean_concentration_batchwise)[(count + 3):((count + 2) + num_batches)] <- paste("Batch", seq(1:num_batches), sep = "")
    sample_mean_concentration_batchwise[, (count + 3):((count + 2) + num_batches)][is.na(sample_mean_concentration_batchwise[, (count + 3):((count + 2) + num_batches)])] <- 0

    write.table(final_concentrations, paste(outloc, "Final_concentrations_with_Qstd_and_study.txt", sep = "/"), sep = "\t", row.names = FALSE)
    write.table(sample_only_concentrations, paste(outloc, "Final_concentrations_with_study_only.txt", sep = "/"), sep = "\t", row.names = FALSE)
    write.table(sample_mean_concentration_batchwise, paste(outloc, "Final_average_concentrations_with_study_only.txt", sep = "/"), sep = "\t", row.names = FALSE)

    return(final_concentrations)
  }
