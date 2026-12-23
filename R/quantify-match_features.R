# Matching of features by m/z and retention time

# Features of table A and B within the m/z (ppm) and time (s) limits
find.Overlapping <-
  function(dataA, dataB, mz.thresh = 10, time.thresh = 30, best_one = FALSE) {
    data_a <- as.data.frame(dataA)
    data_b <- as.data.frame(dataB)
    rm(dataA)
    rm(dataB)

    colnames(data_a)[1] <- "mz"
    colnames(data_b)[1] <- "mz"
    if (!is_missing(time.thresh)) {
      colnames(data_a)[2] <- "time"
      colnames(data_b)[2] <- "time"
      mznames <- c(
        "index.A", "mz.data.A", "time.data.A", "index.B",
        "mz.data.B", "time.data.B", "mz.difference(ppm)", "time.difference(s)"
      )
      print("Using the 1st columns as 'mz' and 2nd columsn as 'retention time'")
    } else {
      mznames <- c("index.A", "mz.data.A", "index.B", "mz.data.B", "mz.difference(ppm)")
      print("Using the 1st columns as 'mz'")
    }

    mz_groups <- mclapply(1:dim(data_a)[1], function(j) {
      commat <- {}

      ppmb <- (mz.thresh) * (data_a$mz[j] / 1e+06)
      getbind_same <- which(abs(data_b$mz - data_a$mz[j]) <= ppmb)
      if (!is_missing(time.thresh)) {
        if (length(getbind_same) > 0) {
          tmp <- suppressWarnings(cbind(cbind(j, data_a[j, c(1, 2)]), cbind(getbind_same, data_b[getbind_same, c(1, 2)])))
          tmp[, "mzdiff"] <- (abs(tmp[, 2] - tmp[, 5]) / tmp[, 2]) * 10^6
          tmp[, "timediff"] <- abs(tmp[, 3] - tmp[, 6])
          colnames(tmp) <- mznames
          tmp <- tmp[tmp$time.difference <= time.thresh, ]
          if (best_one == TRUE) {
            if (dim(tmp)[1] > 0) {
              commat <- tmp[which(tmp$time.difference == min(tmp$time.difference)), ]
            }
          } else {
            commat <- tmp
          }
        }
      } else {
        if (length(getbind_same) > 0) {
          tmp <- suppressWarnings(cbind(as.data.frame(cbind(j, data_a[j, c(1)])), as.data.frame(cbind(getbind_same, data_b[getbind_same, 1]))))
          tmp[, "mzdiff"] <- (abs(tmp[, 2] - tmp[, 4]) / tmp[, 2]) * 10^6
          colnames(tmp) <- mznames
          commat <- tmp
        }
      }
      return(as.data.frame(commat))
    }, mc.cores = worker_count(detectCores()))

    commat <- data.frame()
    if (length(mz_groups) > 0) {
      for (j in 1:length(mz_groups)) {
        if (dim(mz_groups[[j]])[1] > 0) {
          commat <- rbind(commat, mz_groups[[j]])
        }
      }
      if (dim(commat)[1] > 0) {
        rownames(commat) <- 1:dim(commat)[1]
      } else {
      }
      return(commat)
    } else {
      return(commat)
    }
  }

# The same for tables from different alignment tools; can keep only the best match
find.Overlapping.mzs <-
  function(dataA, dataB, mz.thresh = 10, time.thresh = NA, alignment.tool = NA, use.best.match = FALSE) {
    data_a <- as.data.frame(dataA)
    data_b <- as.data.frame(dataB)
    rm(dataA)
    rm(dataB)

    com_mz_num <- 1
    unique_mz <- {}
    ppm_v <- {}
    rt_v <- {}

    commat <- {}

    col.names.dataA <- colnames(data_a)
    col.names.dataB <- colnames(data_b)

    if (!is_missing(alignment.tool)) {
      if (alignment.tool == "apLCMS") {
        sample.col.start <- 5
      } else {
        if (alignment.tool == "XCMS") {
          sample.col.start <- 9
          col.names.dataA[1] <- "mz"
          col.names.dataA[2] <- "time"
          col.names.dataB[1] <- "mz"
          col.names.dataB[2] <- "time"
          colnames(data_a) <- col.names.dataA
          colnames(data_b) <- col.names.dataB
        }
      }
    } else {
      col.names.dataA[1] <- "mz"

      col.names.dataB[1] <- "mz"
      if (!is_missing(time.thresh)) {
        col.names.dataA[2] <- "time"
        col.names.dataB[2] <- "time"
        print("Using the 1st column as \"mz\" and 2nd column as \"retention time\"")
      } else {
        print("Using the 1st column as \"mz\"")
      }
      colnames(data_a) <- col.names.dataA
      colnames(data_b) <- col.names.dataB
    }

    data_a <- as.data.frame(data_a)
    data_b <- as.data.frame(data_b)
    colnames(data_a) <- col.names.dataA
    colnames(data_b) <- col.names.dataB
    # create header for the matrix with common features
    if (!is_missing(time.thresh)) {
      mznames <- c("index.A", "mz.data.A", "time.data.A", "index.B", "mz.data.B", "time.data.B", "time.difference")
    } else {
      mznames <- c("index.A", "mz.data.A", "index.B", "mz.data.B")
    }

    # Step 1 Group features by m/zdim(data_a)[1]
    mz_groups <- lapply(1:dim(data_a)[1], function(j) {
      commat <- {}
      commzA <- new("list")
      commzB <- new("list")
      ppmb <- (mz.thresh) * (data_a$mz[j] / 1000000)

      getbind_same <- which(abs(data_b$mz - data_a$mz[j]) <= ppmb)

      if (!is_missing(time.thresh)) {
        if (length(getbind_same) > 0) {
          nearest_time_diff <- 10000
          bestmatch <- {}
          rnames <- {}
          temp <- {}
          commat <- {}
          for (comindex in 1:length(getbind_same))
          {
            tempA <- cbind(j, data_a[j, c(1, 2)])
            tempB <- cbind(getbind_same[comindex], data_b[getbind_same[comindex], c(1, 2)])
            temp <- cbind(tempA, tempB)

            timediff <- abs(data_a[j, 2] - data_b[getbind_same[comindex], 2])

            temp <- cbind(temp, timediff)

            if (timediff < time.thresh && timediff <= nearest_time_diff) {
              bestmatch <- as.data.frame(temp)
              nearest_time_diff <- timediff
            }

            if (timediff < time.thresh) {
              temp <- as.data.frame(temp)
              commat <- rbind(commat, temp)
              rnamestemp <- paste("mz", j, "_", comindex, sep = "")
              rnames <- c(rnames, rnamestemp)
            }
          }

          if (length(commat) >= 4) {
            rownames(commat) <- rnames
          }
        }
      } else {
        if (length(getbind_same) > 0) {
          temp1 <- {}
          for (comindex in 1:length(getbind_same))
          {
            tempA <- cbind(j, data_a[j, c(1)])
            tempB <- cbind(getbind_same[comindex], data_b[getbind_same[comindex], c(1)])
            temp <- cbind(tempA, tempB)
            temp1 <- rbind(temp1, temp)
          }
          commat <- as.data.frame(temp1)
          rnames <- paste("mz", j, "_", seq(1, length(getbind_same)), sep = "")
          rownames(commat) <- rnames
        }
      }
      return(as.data.frame(commat))
    })

    # Step 2 Sub-group features from Step 1 by Retention time
    # find the features with RT values within the defined range as compared to the query feature

    uniqueinA <- {}
    uniqueinB <- {}
    commat <- data.frame()

    if (length(mz_groups) > 0) {
      for (j in 1:length(mz_groups))
      {
        temp_diff <- {}

        if (is.list(mz_groups) == TRUE) {
          tempdata <- mz_groups[[j]]
        } else {
          tempdata <- mz_groups[j]
        }

        if (length(tempdata) > 1) {
          colnames(tempdata) <- mznames
          tempdata <- as.data.frame(t(tempdata))

          temp <- tempdata

          temp <- as.data.frame(temp)

          if (is.null(commat) == TRUE) {
            commat <- t(temp)
          } else {
            commat <- rbind(commat, t(temp))
          }
        }
      }

      if (is.null(dim(commat)) == FALSE) {
        commat <- as.data.frame(commat)

        if (use.best.match == TRUE) {
          dup_index_A <- which(duplicated(commat$index.A) == TRUE)

          if (length(dup_index_A) > 0) {
            commat <- commat[-dup_index_A, ]
          }

          dup_index_B <- which(duplicated(commat$index.B) == TRUE)

          if (length(dup_index_B) > 0) {
            commat <- commat[-dup_index_B, ]
          }
        }
      }
    }

    return(commat)
  }

# Features of table A without a match in table B
find.Unique.mzs <-
  function(dataA, dataB, mz.thresh = 10, time.thresh = NA, alignment.tool = NA) {
    data_a <- as.data.frame(dataA)
    data_b <- as.data.frame(dataB)
    data_a <- unique(data_a)
    rm(dataA)
    rm(dataB)

    data_b <- unique(data_b)

    com_mz_num <- 1
    unique_mz <- {}
    ppm_v <- {}
    rt_v <- {}

    commat <- {}

    col.names.dataA <- colnames(data_a)
    col.names.dataB <- colnames(data_b)

    if (!is_missing(alignment.tool)) {
      if (alignment.tool == "apLCMS") {
        sample.col.start <- 5
      } else {
        if (alignment.tool == "XCMS") {
          sample.col.start <- 9
          col.names.dataA[1] <- "mz"
          col.names.dataA[2] <- "time"
          col.names.dataB[1] <- "mz"
          col.names.dataB[2] <- "time"
          colnames(data_a) <- col.names.dataA
          colnames(data_b) <- col.names.dataB
        }
      }
    } else {
      col.names.dataA[1] <- "mz"

      col.names.dataB[1] <- "mz"
      if (!is_missing(time.thresh)) {
        col.names.dataA[2] <- "time"
        col.names.dataB[2] <- "time"
        print("Using the 1st column as \"mz\" and 2nd column as \"retention time\"")
      } else {
        print("Using the 1st column as \"mz\"")
      }
      colnames(data_a) <- col.names.dataA
      colnames(data_b) <- col.names.dataB
    }

    data_a <- as.data.frame(data_a)
    data_b <- as.data.frame(data_b)
    colnames(data_a) <- col.names.dataA
    colnames(data_b) <- col.names.dataB

    # create header for the matrix with common features
    if (!is_missing(time.thresh)) {
      mznames <- c("index.A", "mz.data.A", "time.data.A", "index.B", "mz.data.B", "time.data.B", "time.difference")
    } else {
      mznames <- c("index.A", "mz.data.A", "index.B", "mz.data.B")
    }

    overlap_res <- find.Overlapping.mzs(dataA = data_a, dataB = data_b, mz.thresh, time.thresh, alignment.tool)

    if (length(overlap_res$index.A) > 0) {
      uniqueA <- data_a[-c(overlap_res$index.A), ]
    } else {
      uniqueA <- data_a
    }

    if (length(overlap_res$index.B) > 0) {
      uniqueB <- data_b[-c(overlap_res$index.B), ]
    } else {
      uniqueB <- data_b
    }
    return(list("uniqueA" = uniqueA, "uniqueB" = uniqueB))
  }

# Common and unique features of two tables, with Venn diagram
getVenn <-
  function(dataA, name_a, dataB, name_b, mz.thresh = 10, time.thresh = 30, alignment.tool = NA, xMSanalyzer.outloc, use.unique.mz = FALSE, plotvenn = TRUE, use.best.match = FALSE) {
    dir.create(xMSanalyzer.outloc, showWarnings = FALSE)

    data_a <- as.data.frame(dataA)
    data_b <- as.data.frame(dataB)
    rm(dataA)
    rm(dataB)

    if (use.unique.mz == TRUE) {
      data_a <- find.Unique.mzs(dataA = data_a, dataB = data_a, mz.thresh = mz.thresh, time.thresh = time.thresh, alignment.tool = alignment.tool)
      data_a <- data_a$uniqueA

      data_b <- find.Unique.mzs(dataA = data_b, dataB = data_b, mz.thresh = mz.thresh, time.thresh = time.thresh, alignment.tool = alignment.tool)
      data_b <- data_b$uniqueA
    }
    common <- find.Overlapping.mzs(data_a, data_b, mz.thresh, time.thresh = time.thresh, alignment.tool = alignment.tool, use.best.match = use.best.match)

    if (length(common) > 0) {
      commonA <- data_a[c(common$index.A), ]
      commonA <- unique(commonA)

      commonB <- data_b[c(common$index.B), ]
      commonB <- unique(commonB)

      data_a <- data_a[-c(common$index.A), ]
      data_b <- data_b[-c(common$index.B), ]

      rm_index <- which(data_a$mz %in% common$mz.data.A)

      if (length(rm_index) > 0) {
        uniqueA <- data_a[-rm_index, ]
      } else {
        uniqueA <- data_a
      }

      rm_index <- which(data_b$mz %in% common$mz.data.B)

      if (length(rm_index) > 0) {
        uniqueB <- data_b[-rm_index, ]
      } else {
        uniqueB <- data_b
      }

      num_commonA <- length(unique(common$index.A))
      num_commonB <- length(unique(common$index.B))

      num_common <- min(num_commonA, num_commonB)[1]
    } else {
      uniqueA <- data_a
      uniqueB <- data_b
      num_common <- 0
      commonA <- {}
      commonB <- {}
    }
    num_commonA <- num_common
    num_commonB <- num_common
    num_uniqueA <- dim(uniqueA)[1]
    num_uniqueB <- dim(uniqueB)[1]

    g1 <- c(seq(1, (num_commonA + num_uniqueA)))
    g2 <- c(seq(1, (num_commonB + num_uniqueB)))

    g1[1:num_commonA] <- paste("x_", g1[1:num_commonA], sep = "")
    g2[1:num_commonB] <- paste("x_", g2[1:num_commonB], sep = "")

    if (num_uniqueA > 0) {
      g1[(num_commonA + 1):(num_commonA + num_uniqueA)] <- paste("y_", g1[(num_commonA + 1):(num_commonA + num_uniqueA)], sep = "")
    }
    if (num_uniqueA > 0) {
      g2[(num_commonB + 1):(num_commonB + num_uniqueB)] <- paste("z_", g2[(num_commonB + 1):(num_commonB + num_uniqueB)], sep = "")
    }
    set1 <- as.character(g1)
    set2 <- as.character(g2)
    universe <- sort(unique(c(set1, set2)))

    Counts <- matrix(0, nrow = length(universe), ncol = 2)
    colnames(Counts) <- c(name_a, name_b)
    for (i in 1:length(universe))
    {
      Counts[i, 1] <- universe[i] %in% set1
      Counts[i, 2] <- universe[i] %in% set2
    }
    fname <- paste(xMSanalyzer.outloc, "/Venn", name_a, "_", name_b, "_", mz.thresh, "ppm", time.thresh, "s.pdf", sep = "")
    venn_counts <- vennCounts(Counts)
    if (plotvenn == TRUE) {
      pdf(fname)
      vennDiagram(venn_counts)
      try(dev.off(), silent = TRUE)
    }

    return(list("common" = common, "commonA" = commonA, "uniqueA" = uniqueA, "commonB" = commonB, "uniqueB" = uniqueB, "vennCounts" = venn_counts))
  }
