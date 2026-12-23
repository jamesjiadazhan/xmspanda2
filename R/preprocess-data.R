# Preprocessing: replicates, missing values, filters and normalization

# Clean a table with class labels: name the first columns, remove the subject column of paired data
# and keep one row per sample (the first of its replicates).
# Result: column 1 = SampleID, column 2 = Class, other columns = further factors
clean_class_labels <- function(classlabels, pairedanalysis, num_replicates) {
  classlabels <- as.data.frame(classlabels)
  if (pairedanalysis == TRUE) {
    classlabels <- classlabels[, -c(2)]
  }

  cnames1 <- colnames(classlabels)
  cnames1[1] <- c("SampleID")
  cnames1[2] <- c("Class")
  colnames(classlabels) <- cnames1

  classlabels <- as.data.frame(classlabels)
  classlabels[seq(1, dim(classlabels)[1], num_replicates), ]
}

# Names of the classes without empty names
nonempty_levels <- function(x) {
  class_labels_levels <- levels(as.factor(x))
  bad_rows <- which(class_labels_levels == "")
  if (length(bad_rows) > 0) {
    class_labels_levels <- class_labels_levels[-bad_rows]
  }
  class_labels_levels
}

# Replace the missing values (NA) of data_m (features in rows, samples in columns).
# method: value of summary.na.replacement; other values than the ones below keep the missing values.
# summarized: value of summarize.replicates; "featuremean" is only available if it is TRUE.
replace_missing_values <- function(data_m, method, summarized) {
  if (method == "knn" && summarized == TRUE) {
    data_m <- apply(data_m, 2, as.numeric)
  }

  # random forest and QRILC: the imputed values are not used here, the missing values are kept.
  # The calls are still needed because they change the state of the random number generator.
  # (Both methods are applied by getSumreplicates() if there are replicates.)
  if (method == "randomforest") {
    RFimpute(t(data_m))
  } else if (method == "QRILC") {
    QRILCimpute(data_m)
  }

  case_when(
    method == "zeros" ~ replace(data_m, which(is.na(data_m)), 0),
    method == "halfsamplemin" ~ apply(data_m, 2, fill_half_minimum),
    method == "halfdatamin" ~ replace(data_m, which(is.na(data_m)), min(data_m, na.rm = TRUE) * 0.5),
    method == "halffeaturemin" ~ t(apply(data_m, 1, fill_half_minimum)),
    method == "bpca" ~
      t(pcaMethods::completeObs(pcaMethods::pca(t(data_m), method = "bpca", nPcs = 3, scale = "uv"))),
    method == "knn" ~ impute_knn(data.matrix(data_m)),
    method == "featuremean" && summarized == TRUE ~ t(apply(data_m, 1, fill_mean)),
    .default = data_m
  )
}

# Reads the feature table, averages replicates, removes features with many missing values, imputes the
# other missing values and normalizes the data.
# Xmat or feature_table_file: feature table with either Name in column 1 or mz and time in columns 1
# and 2, and one column per sample. Ymat or class_labels_file: class labels, see clean_class_labels().
# all.missing.thresh, group.missing.thresh: minimum proportion of samples with a signal, in all samples
# and in at least one of the groups. missing.val: value that stands for a missing signal.
# Returns the data after and before normalization, the class labels in the order of the samples and the
# table with the names of the features. The same tables are saved in the folder Stage1 or Tables.
data_preprocess <-
  function(Xmat = NA, Ymat = NA, feature_table_file = NA, parentoutput_dir, class_labels_file = NA,
           num_replicates = 3, feat.filt.thresh = NA, summarize.replicates = TRUE, summary.method = "mean",
           all.missing.thresh = 0.1, group.missing.thresh = 0.8, normalization.method = "none",
           log2transform = FALSE, medcenter = FALSE, znormtransform = FALSE, quantile_norm = FALSE,
           lowess_norm = FALSE, rangescaling = FALSE, paretoscaling = FALSE, mstus = FALSE, sva_norm = FALSE,
           TIC_norm = FALSE, eigenms_norm = FALSE, madscaling = FALSE, vsn_norm = FALSE,
           cubicspline_norm = FALSE, missing.val = 0, samplermindex = NA, rep.max.missing.thresh = 0.5,
           summary.na.replacement = "zeros", featselmethod = NA, pairedanalysis = FALSE,
           input.intensity.scale = "raw", create.new.folder = TRUE, log2.transform.constant = 1,
           alphabetical.order = FALSE) {
    check_method_packages(
      normalization = tolower(c(
        normalization.method[length(normalization.method) == 1],
        c("vsn_norm", "sva_norm")[c(isTRUE(vsn_norm), isTRUE(sva_norm))]
      )),
      na.replacement = summary.na.replacement
    )
    old_options <- options(warn = -1)
    on.exit(options(old_options), add = TRUE)

    # ---- Read the feature table and create the output folder ----

    if (is_missing(Xmat)) {
      data_matrix <- read.table(feature_table_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
    } else {
      data_matrix <- Xmat
    }

    dir.create(parentoutput_dir, showWarnings = FALSE)
    setwd(parentoutput_dir)

    if (create.new.folder == TRUE) {
      dir.create("Stage1", showWarnings = FALSE)
      setwd("Stage1")
    } else {
      dir.create("Tables", showWarnings = FALSE)
      setwd("Tables")
    }

    # ---- Translate the name of the normalization method ----
    normalization.method <- tolower(normalization.method)

    if (length(normalization.method) == 1) {
      valid_norm_options <- c(
        "log2quantilenorm", "log2transform", "znormtransform", "lowess_norm", "quantile_norm", "rangescaling",
        "paretoscaling", "mstus", "eigenms_norm", "vsn_norm", "sva_norm", "none", "tic_norm",
        "cubicspline_norm", "mad_norm"
      )

      if (!(normalization.method %in% valid_norm_options)) {
        stop(paste0("Invalid normalization option. Valid options: ", paste(valid_norm_options, collapse = ", ")))
      }

      # switch on the steps of the method; steps that are already switched on stay on
      if (normalization.method %in% c("log2quantilenorm", "log2transform", "sva_norm") ||
        (normalization.method == "eigenms_norm" && input.intensity.scale == "raw")) {
        log2transform <- TRUE
      }
      if (normalization.method %in% c("log2quantilenorm", "quantile_norm")) quantile_norm <- TRUE
      if (normalization.method == "znormtransform") znormtransform <- TRUE
      if (normalization.method == "lowess_norm") lowess_norm <- TRUE
      if (normalization.method == "rangescaling") rangescaling <- TRUE
      if (normalization.method == "paretoscaling") paretoscaling <- TRUE
      if (normalization.method == "mstus") mstus <- TRUE
      if (normalization.method == "sva_norm") sva_norm <- TRUE
      if (normalization.method == "eigenms_norm") eigenms_norm <- TRUE
      if (normalization.method == "vsn_norm") vsn_norm <- TRUE
      if (normalization.method == "tic_norm") TIC_norm <- TRUE
      if (normalization.method == "cubicspline_norm") cubicspline_norm <- TRUE
      if (normalization.method == "mad_norm") madscaling <- TRUE
    }

    # no second log transformation
    if (input.intensity.scale == "log2") {
      log2transform <- FALSE
    }

    # ---- Names of the features ----
    # The following steps need mz and time in columns 1 and 2. If the table has names, they are removed
    # and saved together with mz and time. If mz and time are missing, running numbers are used.

    cnames <- tolower(colnames(data_matrix))
    check_names <- grep(cnames, pattern = "^name$")

    names_with_mz_time <- NA

    X <- data_matrix
    if (length(check_names) > 0) {
      # the names have to be in column 1
      if (check_names == 1) {
        check_names1 <- grep(cnames, pattern = "^mz$")
        check_names2 <- grep(cnames, pattern = "^time$")

        if (length(check_names1) < 1 & length(check_names2) < 1) {
          mz <- seq(1.00001, nrow(X) + 1, 1)
          time <- seq(1.01, nrow(X) + 1, 1.00)
          X <- as.data.frame(X)
          Name <- as.character(X[, 1])

          X <- as.data.frame(cbind(mz, time, X[, -1]))
          names_with_mz_time <- as.data.frame(cbind(Name, mz, time))

          write.table(names_with_mz_time, file = "Name_mz_time_mapping.txt", sep = "\t", row.names = FALSE)
        } else if (length(check_names1) > 0 & length(check_names2) > 0) {
          Name <- as.character(X[, 1])
          X <- X[, -1]
          names_with_mz_time <- cbind(Name, X$mz, X$time)
          colnames(names_with_mz_time) <- c("Name", "mz", "time")
          names_with_mz_time <- as.data.frame(names_with_mz_time)
          X <- as.data.frame(X)

          write.table(names_with_mz_time, file = "Name_mz_time_mapping.txt", sep = "\t", row.names = FALSE)
        }
      }
    } else {
      check_names1 <- grep(cnames[1], pattern = "^mz$")
      check_names2 <- grep(cnames[2], pattern = "^time$")
      if (length(check_names1) < 1 || length(check_names2) < 1) {
        stop(
          "Invalid feature table format. The format should be either Name in column A or mz and time in columns A and B.",
          " Please check example files."
        )
      }
    }

    data_matrix <- X

    # ---- Prepare the feature table ----

    # -1: keep all features
    if (is_missing(all.missing.thresh)) {
      all.missing.thresh <- (-1)
    }

    if (!is_missing(samplermindex)) {
      data_matrix <- data_matrix[, -c(samplermindex)]
    }

    # use only unique records
    data_matrix <- unique(data_matrix)

    if (!is_missing(missing.val)) {
      data_matrix <- replace(as.matrix(data_matrix), which(data_matrix == missing.val), NA)
    }

    dir.create(parentoutput_dir, showWarnings = FALSE)

    # intensities without mz and time
    data_m <- as.matrix(data_matrix[, -c(1:2)])

    # ---- Average the replicates ----

    if (summarize.replicates == TRUE && num_replicates > 1) {
      data_m <- getSumreplicates(data_matrix,
        alignment.tool = "apLCMS", numreplicates = num_replicates, numcluster = 10,
        rep.max.missing.thresh = rep.max.missing.thresh, summary.method = summary.method,
        summary.na.replacement = summary.na.replacement, missing.val = missing.val
      )

      data_m <- replace(data_m, which(is.na(data_m)), missing.val)

      if (summary.method == "mean") {
        print("Replicate averaging done")
        filename <- "Rawdata_averaged.txt"
      } else if (summary.method == "median") {
        print("Replicate median summarization done")
        filename <- "Rawdata_median_summarized.txt"
      }

      write.table(cbind(data_matrix[, c(1:2)], data_m), file = filename, sep = "\t", row.names = FALSE)
    }

    data_matrix <- cbind(data_matrix[, c(1:2)], data_m)

    # ---- Class labels ----

    # number of samples in each class
    num_samps_group <- new("list")

    if (!is_missing(class_labels_file)) {
      if (is_missing(Ymat)) {
        classlabels <- read.table(class_labels_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
      } else {
        classlabels <- Ymat
      }

      classlabels <- clean_class_labels(classlabels, pairedanalysis, num_replicates)
      class_labels_levels <- nonempty_levels(classlabels[, 2])

      # sort the samples by class
      data_matrix_orig <- data_matrix
      data_matrix <- {}
      for (c in 1:length(class_labels_levels)) {
        classlabels_index <- which(classlabels[, 2] == class_labels_levels[c])
        if (c > 1) {
          data_matrix <- cbind(data_matrix, data_m[, classlabels_index])
        } else {
          data_matrix <- data_m[, classlabels_index]
        }

        num_samps_group[[c]] <- length(classlabels_index)
      }

      data_matrix <- cbind(data_matrix_orig[, c(1:2)], data_matrix)
      data_m <- as.matrix(data_matrix[, -c(1:2)])
    } else if (is_missing(Ymat)) {
      # no class labels: all samples are in class A
      classlabels <- data.frame(SampleID = colnames(data_m), Class = "A")

      num_samps_group[[1]] <- dim(data_m)[2]
      class_labels_levels <- c("A")
      data_m <- as.matrix(data_matrix[, -c(1:2)])
    } else {
      classlabels <- clean_class_labels(Ymat, pairedanalysis, num_replicates)

      # without alphabetical order, the classes are in the order of the samples
      if (alphabetical.order == FALSE) {
        classlabels[, 2] <- factor_in_order(classlabels[, 2])
      }
      class_labels_levels <- nonempty_levels(classlabels[, 2])

      for (c in 1:length(class_labels_levels)) {
        num_samps_group[[c]] <- length(which(classlabels[, 2] == class_labels_levels[c]))
      }
    }

    # the samples have to be in the same order in both tables
    rnames_xmat <- colnames(data_matrix[, -c(1:2)])
    rnames_ymat <- as.character(classlabels[, 1])
    if (all(rnames_xmat == rnames_ymat) == FALSE) {
      stop("Sample names do not match between feature table and classlabels. Please try replacing spaces and - with .")
    }

    # ---- Find features with too many missing values ----

    # number of samples with a signal
    count_detected <- function(x) {
      if (!is_missing(missing.val)) {
        length(which(x != missing.val))
      } else {
        length(which(is.na(x) == FALSE))
      }
    }

    # keep features that are detected in more than all.missing.thresh (proportion) of all samples
    total_sigs <- apply(data_m, 1, count_detected)
    total_good_metabs <- which(total_sigs > dim(data_m)[2] * all.missing.thresh)
    if (length(total_good_metabs) > 0) {
      data_m <- data_m[total_good_metabs, ]
      data_matrix <- data_matrix[total_good_metabs, ]
    } else {
      stop(paste0("None of the metabolites have signal in ", all.missing.thresh * 100, "% of samples"))
    }

    # find features that are detected in at least group.missing.thresh (proportion) of the samples of one
    # or more groups. clean_metabs: their row numbers. They are selected after the imputation.
    data_m <- data_matrix[, -c(1:2)]
    clean_metabs <- {}

    if (!is_missing(group.missing.thresh)) {
      if (length(class_labels_levels) > 1) {
        clean_metabs <- lapply(1:dim(data_matrix)[1], function(metab_num) {
          clean_metabs <- NA
          for (c in 1:length(class_labels_levels)) {
            classlabels_index <- which(classlabels[, 2] == class_labels_levels[c])
            num_cursig <- count_detected(data_m[metab_num, classlabels_index])
            sig_thresh_cur <- length(classlabels_index) * group.missing.thresh
            if (num_cursig >= sig_thresh_cur) {
              clean_metabs <- metab_num
              break
            }
          }
          return(clean_metabs)
        })
      } else if (length(class_labels_levels) == 1) {
        sig_thresh_groupA <- group.missing.thresh * num_samps_group[[1]]

        clean_metabs <- lapply(1:dim(data_matrix)[1], function(metab_num) {
          num_sigsA <- count_detected(data_m[metab_num, 1:num_samps_group[[1]]])
          if ((num_sigsA >= sig_thresh_groupA)) {
            return(metab_num)
          } else {
            return(NA)
          }
        })
      }

      clean_metabs <- unlist(clean_metabs)
      clean_metabs <- na.omit(clean_metabs)
    } else {
      clean_metabs <- seq(1, dim(data_matrix)[1])
    }

    # ---- Replace missing values ----

    if (!is_missing(missing.val)) {
      data_m <- replace(as.matrix(data_m), which(data_m == missing.val), NA)
    }
    data_m <- replace_missing_values(data_m, summary.na.replacement, summarize.replicates)

    # keep the features that are detected in at least one group
    if (length(clean_metabs) > 0) {
      data_m <- data_m[clean_metabs, ]
      data_matrix <- data_matrix[clean_metabs, ]
    }

    data_m <- as.data.frame(data_m)
    data_matrix <- as.data.frame(data_matrix)

    data_matrix <- cbind(data_matrix[, c(1:2)], data_m)
    write.table(data_matrix, file = "pretransformation.txt", sep = "\t", row.names = FALSE)

    # ---- Transformation and normalization ----

    data_m_prescaling <- data_m

    if (TIC_norm == TRUE) {
      data_m <- do_TIC_norm(data_m)
    } else if (mstus == TRUE) {
      data_m <- do_MSTUS_norm(data_m, missing.val = missing.val)
    }

    if (cubicspline_norm == TRUE) {
      data_m <- do_cubicspline_norm(data_m)
    }

    if (log2transform == TRUE) {
      data_m <- do_log2transform_norm(data_m, log2.transform.constant)
    }

    if (eigenms_norm == TRUE) {
      feature_id_vector <- paste0(data_matrix[, c(1)], "_", data_matrix[, c(2)])

      # methods for repeated measures
      pairedanalysis <- featselmethod %in% c(
        "limma2wayrepeat", "lm2wayanovarepeat", "spls2wayrepeat",
        "limma1wayrepeat", "lm1wayanovarepeat", "spls1wayrepeat"
      )

      data_m <- do_eigenms_norm(data_m, classlabels, featselmethod, feature_id_vector, pairedanalysis = pairedanalysis)
    }

    if (sva_norm == TRUE) {
      data_m <- do_sva_norm(data_m, classlabels, featselmethod, pairedanalysis = pairedanalysis)
    }

    if (quantile_norm == TRUE) {
      data_m <- do_quantile_norm(data_m)
    }

    if (vsn_norm == TRUE) {
      data_m <- do_vsn_norm(data_m)
    }

    # median absolute deviation (MAD): subtract the median of each sample, divide by its MAD and add the
    # mean of the medians
    if (madscaling == TRUE) {
      colmedians <- apply(data_m, 2, function(x) {
        median(x, na.rm = TRUE)
      })

      Y <- sweep(data_m, 2, colmedians)
      mad <- apply(abs(Y), 2, function(x) {
        median(x, na.rm = TRUE)
      })

      data_m <- sweep(Y, 2, 1 / mad, "*") + mean(colmedians, na.rm = TRUE)
    }

    if (lowess_norm == TRUE) {
      data_m <- do_loess_norm(data_m)
    }

    if (medcenter == TRUE) {
      data_m <- do_medcenter_norm(data_m)
    }
    if (znormtransform == TRUE) {
      data_m <- do_znormtransform_norm(data_m)
    }

    if (paretoscaling == TRUE) {
      data_m <- do_paretoscaling_norm(data_m)
    }

    if (rangescaling == TRUE) {
      data_m <- do_rangescaling_norm(data_m)
    }

    # ---- Save the results ----

    # this step is needed for the row names: some methods return a table with row names
    data_matrix <- cbind(data_matrix[, c(1:2)], data_m)

    data_m <- round(data_m, 5)
    data_m <- as.data.frame(data_m)
    rownames(data_m) <- paste0("mzid_", seq(1, dim(data_m)[1]))

    # class labels in the order of the samples. R adds an X to column names that start with a number;
    # do the same for the sample names of the class labels
    rnames_xmat <- colnames(data_m)
    rnames_ymat <- classlabels[, 1]

    check_ylabel <- regexpr(rnames_ymat[1], pattern = "^[0-9]*", perl = TRUE)
    check_xlabel <- regexpr(rnames_xmat[1], pattern = "^X[0-9]*", perl = TRUE)

    if (length(check_ylabel) > 0 && length(check_xlabel) > 0 &&
      attr(check_ylabel, "match.length") > 0 && attr(check_xlabel, "match.length") > 0) {
      rnames_ymat <- paste0("X", rnames_ymat)
    }
    classlabels <- classlabels[match(rnames_xmat, rnames_ymat), ]

    write.table(classlabels, file = "ordered_classlabels_file.txt", sep = "\t", row.names = FALSE)

    data_matrix <- cbind(data_matrix[, c(1:2)], data_m)
    write.table(data_matrix, file = "Normalized_sigthreshfilt_averaged_data.txt", sep = "\t", row.names = FALSE)
    data_matrix_prescaling <- cbind(data_matrix[, c(1:2)], data_m_prescaling)

    setwd("../")
    return(list(
      data_matrix_afternorm_scaling = data_matrix, data_matrix_prescaling = data_matrix_prescaling,
      classlabels = classlabels, names_with_mz_time = names_with_mz_time
    ))
  }
