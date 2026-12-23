# Summary of technical replicates

# Average (or median) of the replicates of each sample for all features
getSumreplicates <-
  function(curdata, alignment.tool, numreplicates, numcluster, rep.max.missing.thresh, summary.method = "mean",
           summary.na.replacement = "zeros", missing.val = 0, col_end = NA) {
    mean_replicate_difference <- {}
    sd_range_duplicate_pairs <- {}
    if (!is_missing(alignment.tool)) {
      if (alignment.tool == "apLCMS") {
        col_end <- 2
      } else {
        if (alignment.tool == "XCMS") {
          col_end <- 2
        } else {
        }
      }
    }

    if (!is_missing(col_end)) {
      curdata_mz_rt_info <- curdata[, c(1:col_end)]
      curdata <- curdata[, -c(1:col_end)]
    } else {
      curdata_mz_rt_info <- curdata
    }

    cl <- start_workers(numcluster)
    numfeats <- dim(curdata)[1]
    numsamp <- dim(curdata)[2]

    if (numsamp %% numreplicates > 0) {
      stop("Not all samples have replicates or the numreplicates value is not correct.")
    }

    sub_samp_list <- list()

    sampcount <- 1
    for (samp in seq(1, (numsamp), numreplicates))
    {
      i <- samp
      j <- i + numreplicates - 1
      if (dim(curdata[, c(i:j)])[1] > 0) {
        sub_samp_list[[sampcount]] <- curdata[, c(i:j)]
      }
      sampcount <- sampcount + 1
    }

    avg.res <- workers_sapply(cl, sub_samp_list, getSumreplicateschild, alignment.tool = alignment.tool, numreplicates = numreplicates, rep.max.missing.thresh = rep.max.missing.thresh, method = summary.method, missing.val = missing.val)

    stop_workers(cl)

    final_set <- as.data.frame(avg.res)
    colnames_data <- colnames(curdata)
    colnames_data <- colnames_data[seq(1, (numsamp), numreplicates)]
    colnames(final_set) <- colnames_data
    rownames(final_set) <- NULL

    final_set <- apply(final_set, 2, as.numeric)

    if (summary.na.replacement == "zeros") {
      final_set <- replace(final_set, which(is.na(final_set) == TRUE), 0)
    } else {
      if (summary.na.replacement == "halfsamplemin") {
        final_set <- apply(final_set, 2, function(x) {
          naind <- which(is.na(x) == TRUE)
          if (length(naind) > 0) {
            x[naind] <- min(x, na.rm = TRUE) / 2
          }
          return(x)
        })
      } else {
        if (summary.na.replacement == "halfdatamin") {
          min_val <- min(final_set, na.rm = TRUE) * 0.5
          final_set <- replace(final_set, which(is.na(final_set) == TRUE), min_val)
        } else {
          if (summary.na.replacement == "halffeaturemin") {
            final_set <- apply(final_set, 1, function(x) {
              naind <- which(is.na(x) == TRUE)
              if (length(naind) > 0) {
                x[naind] <- min(x, na.rm = TRUE) / 2
              }
              return(x)
            })
            final_set <- t(final_set)
          } else {
            if (summary.na.replacement == "knn") {
              final_set <- impute::impute.knn(final_set, k = 10, rowmax = 0.5, colmax = 0.8, maxp = 1500, rng.seed = 362436069)

              final_set <- final_set$data
              final_set <- as.data.frame(final_set)
            } else {
              if (summary.na.replacement == "randomforest") {
                final_set <- RFimpute(t(final_set))
                final_set <- t(final_set$ximp)
                final_set <- as.data.frame(final_set)
              } else {
                if (summary.na.replacement == "QRILC") {
                  final_set <- QRILCimpute(final_set) # rows: features; cols: samples
                  final_set <- bind_results(final_set)
                  final_set <- t(final_set)
                  final_set <- as.data.frame(final_set)

                  if (length(which(final_set < 0)) > 0) {
                    final_set <- replace(as.matrix(final_set), which(final_set < 0), 0)
                  }
                }
              }
            }
          }
        }
      }
    }
    final_set <- as.data.frame(final_set)
    return(final_set)
  }

# The same for one feature; NA if too many replicates are missing
getSumreplicateschild <-
  function(curdata, alignment.tool, numreplicates, rep.max.missing.thresh, method = "mean", missing.val) {
    numfeats <- dim(curdata)[1]
    numsamp <- dim(curdata)[2]
    resvec_1 <- lapply(1:numfeats, function(r) {
      newrow <- {}
      finalmat <- {}

      curdata_int <- curdata[r, ]

      check_zeros <- which(is.na(curdata_int) == TRUE)
      na_thresh <- round(rep.max.missing.thresh * numreplicates)

      if (length(check_zeros) > na_thresh) {
        meanval <- missing.val
      } else {
        # temporarily replace the missing intensities, set to 0 in apLCMS,
        # with mean intensity value of the corresponding replicates (with non-zero values)
        if (length(check_zeros) > 0) {
          if (method == "mean") {
            meanval <- mean(t(curdata_int[-check_zeros]), na.rm = TRUE)
          } else {
            meanval <- median(t(curdata_int[-check_zeros]), na.rm = TRUE)
          }
        } else {
          if (method == "mean") {
            meanval <- mean(t(curdata_int), na.rm = TRUE)
          } else {
            meanval <- median(t(curdata_int), na.rm = TRUE)
          }
        }
      }
      newrow <- cbind(newrow, meanval)

      finalmat <- rbind(finalmat, newrow)
      return(finalmat)
    })

    return(resvec_1)
  }
