# Summary of technical replicates

# Average (or median) of the replicates of each sample for all features.
# curdata: feature table; the replicates of a sample are in neighboring columns. The first col_end
# columns (mz and time) are removed.
# Returns a table with one column per sample, named after its first replicate.
getSumreplicates <-
  function(curdata, alignment.tool, numreplicates, numcluster, rep.max.missing.thresh, summary.method = "mean",
           summary.na.replacement = "zeros", missing.val = 0, col_end = NA) {
    if (!is_missing(alignment.tool) && alignment.tool %in% c("apLCMS", "XCMS")) {
      col_end <- 2
    }

    if (!is_missing(col_end)) {
      curdata <- curdata[, -c(1:col_end)]
    }

    cl <- start_workers(numcluster)

    numsamp <- dim(curdata)[2]

    if (numsamp %% numreplicates > 0) {
      stop("Not all samples have replicates or the numreplicates value is not correct.")
    }

    # ---- Summarize the replicates ----

    # list with the replicates of each sample
    sub_samp_list <- list()
    sampcount <- 1
    for (samp in seq(1, (numsamp), numreplicates)) {
      i <- samp
      j <- i + numreplicates - 1
      if (dim(curdata[, c(i:j)])[1] > 0) {
        sub_samp_list[[sampcount]] <- curdata[, c(i:j)]
      }
      sampcount <- sampcount + 1
    }

    avg.res <- workers_sapply(cl, sub_samp_list, getSumreplicateschild,
      alignment.tool = alignment.tool, numreplicates = numreplicates,
      rep.max.missing.thresh = rep.max.missing.thresh, method = summary.method, missing.val = missing.val
    )

    stop_workers(cl)

    # features in rows, samples in columns
    final_set <- as.data.frame(avg.res)
    colnames_data <- colnames(curdata)
    colnames_data <- colnames_data[seq(1, (numsamp), numreplicates)]
    colnames(final_set) <- colnames_data
    rownames(final_set) <- NULL

    final_set <- apply(final_set, 2, as.numeric)

    # ---- Replace the values that are still missing ----

    final_set <- case_when(
      summary.na.replacement == "zeros" ~ replace(final_set, which(is.na(final_set)), 0),
      summary.na.replacement == "halfsamplemin" ~ apply(final_set, 2, fill_half_minimum),
      summary.na.replacement == "halfdatamin" ~
        replace(final_set, which(is.na(final_set)), min(final_set, na.rm = TRUE) * 0.5),
      summary.na.replacement == "halffeaturemin" ~ t(apply(final_set, 1, fill_half_minimum)),
      summary.na.replacement == "knn" ~ impute_knn(final_set),
      summary.na.replacement == "randomforest" ~ t(RFimpute(t(final_set))$ximp),
      summary.na.replacement == "QRILC" ~ as.data.frame(t(bind_results(QRILCimpute(final_set)))),
      .default = final_set
    )

    # QRILC can give negative values
    if (summary.na.replacement == "QRILC" && length(which(final_set < 0)) > 0) {
      final_set <- replace(as.matrix(final_set), which(final_set < 0), 0)
    }

    final_set <- as.data.frame(final_set)
    return(final_set)
  }

# Mean or median of the replicates of one sample (columns of curdata) for each feature (rows).
# The result is missing.val if more than rep.max.missing.thresh (proportion) of the replicates are missing.
getSumreplicateschild <-
  function(curdata, alignment.tool, numreplicates, rep.max.missing.thresh, method = "mean", missing.val) {
    numfeats <- dim(curdata)[1]

    resvec_1 <- lapply(1:numfeats, function(r) {
      curdata_int <- curdata[r, ]

      missing_replicates <- which(is.na(curdata_int))
      na_thresh <- round(rep.max.missing.thresh * numreplicates)

      # use only the replicates with a signal
      observed <- if (length(missing_replicates) > 0) curdata_int[-missing_replicates] else curdata_int

      meanval <- case_when(
        length(missing_replicates) > na_thresh ~ missing.val,
        method == "mean" ~ mean(t(observed), na.rm = TRUE),
        .default = median(t(observed), na.rm = TRUE)
      )

      return(cbind(meanval))
    })

    return(resvec_1)
  }
