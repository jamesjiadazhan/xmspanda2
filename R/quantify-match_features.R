# Matching of features by m/z and retention time

# Finds the features of table A and B within the m/z (mz.thresh, ppm) and time (time.thresh, s) limits.
# The first column of both tables is m/z, the second one retention time (not used if time.thresh = NA).
# Returns one row per matching pair: row numbers, m/z and time in both tables, and the differences.
# With best_one = TRUE, only the matches with the smallest time difference are kept.
find.Overlapping <-
  function(dataA, dataB, mz.thresh = 10, time.thresh = 30, best_one = FALSE) {
    data_a <- as.data.frame(dataA)
    data_b <- as.data.frame(dataB)
    rm(dataA)
    rm(dataB)

    # name the columns of the input tables and of the result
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

    # matches of feature j of table A
    mz_groups <- mclapply(1:dim(data_a)[1], function(j) {
      commat <- {}

      # m/z limit in Da
      ppmb <- (mz.thresh) * (data_a$mz[j] / 1e+06)
      getbind_same <- which(abs(data_b$mz - data_a$mz[j]) <= ppmb)
      if (!is_missing(time.thresh)) {
        if (length(getbind_same) > 0) {
          tmp <- suppressWarnings(cbind(
            cbind(j, data_a[j, c(1, 2)]),
            cbind(getbind_same, data_b[getbind_same, c(1, 2)])
          ))
          tmp[, "mzdiff"] <- (abs(tmp[, 2] - tmp[, 5]) / tmp[, 2]) * 10^6
          tmp[, "timediff"] <- abs(tmp[, 3] - tmp[, 6])
          colnames(tmp) <- mznames
          # the column is "time.difference(s)"; `$` also finds it with the first part of the name
          tmp <- tmp[tmp$time.difference <= time.thresh, ]
          if (best_one == TRUE) {
            if (dim(tmp)[1] > 0) {
              commat <- tmp[which(tmp$time.difference == min(tmp$time.difference)), ]
            }
          } else {
            commat <- tmp
          }
        }
      } else if (length(getbind_same) > 0) {
        # match by m/z only
        tmp <- suppressWarnings(cbind(
          as.data.frame(cbind(j, data_a[j, c(1)])),
          as.data.frame(cbind(getbind_same, data_b[getbind_same, 1]))
        ))
        tmp[, "mzdiff"] <- (abs(tmp[, 2] - tmp[, 4]) / tmp[, 2]) * 10^6
        colnames(tmp) <- mznames
        commat <- tmp
      }
      return(as.data.frame(commat))
    }, mc.cores = worker_count(detectCores()))

    # one table with the matches of all features
    commat <- data.frame()
    if (length(mz_groups) > 0) {
      for (j in 1:length(mz_groups)) {
        if (dim(mz_groups[[j]])[1] > 0) {
          commat <- rbind(commat, mz_groups[[j]])
        }
      }
      if (dim(commat)[1] > 0) {
        rownames(commat) <- 1:dim(commat)[1]
      }
    }
    return(commat)
  }

# Names the m/z and time columns of the two feature tables; returns a list with both tables.
# For alignment.tool = "XCMS", the first two columns are m/z and time. For other tools (e.g. apLCMS),
# the names are not changed. Without a tool, time is only named if it is used for the matching.
name_mz_time <- function(data_a, data_b, time.thresh, alignment.tool) {
  names_a <- colnames(data_a)
  names_b <- colnames(data_b)

  if (!is_missing(alignment.tool)) {
    if (alignment.tool == "XCMS") {
      names_a[1:2] <- c("mz", "time")
      names_b[1:2] <- c("mz", "time")
    }
  } else {
    names_a[1] <- "mz"
    names_b[1] <- "mz"
    if (!is_missing(time.thresh)) {
      names_a[2] <- "time"
      names_b[2] <- "time"
      print("Using the 1st column as \"mz\" and 2nd column as \"retention time\"")
    } else {
      print("Using the 1st column as \"mz\"")
    }
  }

  colnames(data_a) <- names_a
  colnames(data_b) <- names_b
  list(a = data_a, b = data_b)
}

# Finds the features of table A and B within the m/z (ppm) and time (s) limits, for tables from
# different alignment tools. Returns one row per matching pair with row numbers, m/z and time.
# With use.best.match = TRUE, only the first match of each feature is kept.
find.Overlapping.mzs <-
  function(dataA, dataB, mz.thresh = 10, time.thresh = NA, alignment.tool = NA, use.best.match = FALSE) {
    data_a <- as.data.frame(dataA)
    data_b <- as.data.frame(dataB)
    rm(dataA)
    rm(dataB)

    named_tables <- name_mz_time(data_a, data_b, time.thresh, alignment.tool)
    data_a <- named_tables$a
    data_b <- named_tables$b

    # create header for the matrix with common features
    if (!is_missing(time.thresh)) {
      mznames <- c("index.A", "mz.data.A", "time.data.A", "index.B", "mz.data.B", "time.data.B", "time.difference")
    } else {
      mznames <- c("index.A", "mz.data.A", "index.B", "mz.data.B")
    }

    # ---- Step 1: find the matches of each feature of table A ----

    mz_groups <- lapply(1:dim(data_a)[1], function(j) {
      commat <- {}

      # features of table B within the m/z limit (converted from ppm to Da)
      ppmb <- (mz.thresh) * (data_a$mz[j] / 1000000)
      getbind_same <- which(abs(data_b$mz - data_a$mz[j]) <= ppmb)

      if (!is_missing(time.thresh)) {
        if (length(getbind_same) > 0) {
          # keep the pairs within the time limit
          rnames <- {}
          for (comindex in 1:length(getbind_same)) {
            tempA <- cbind(j, data_a[j, c(1, 2)])
            tempB <- cbind(getbind_same[comindex], data_b[getbind_same[comindex], c(1, 2)])
            temp <- cbind(tempA, tempB)

            timediff <- abs(data_a[j, 2] - data_b[getbind_same[comindex], 2])
            temp <- cbind(temp, timediff)

            if (timediff < time.thresh) {
              temp <- as.data.frame(temp)
              commat <- rbind(commat, temp)
              rnames <- c(rnames, paste0("mz", j, "_", comindex))
            }
          }

          if (length(commat) >= 4) {
            rownames(commat) <- rnames
          }
        }
      } else if (length(getbind_same) > 0) {
        # match by m/z only
        temp1 <- {}
        for (comindex in 1:length(getbind_same)) {
          tempA <- cbind(j, data_a[j, c(1)])
          tempB <- cbind(getbind_same[comindex], data_b[getbind_same[comindex], c(1)])
          temp <- cbind(tempA, tempB)
          temp1 <- rbind(temp1, temp)
        }
        commat <- as.data.frame(temp1)
        rownames(commat) <- paste0("mz", j, "_", seq(1, length(getbind_same)))
      }
      return(as.data.frame(commat))
    })

    # ---- Step 2: combine the matches of all features ----

    commat <- data.frame()
    if (length(mz_groups) > 0) {
      for (j in 1:length(mz_groups)) {
        tempdata <- mz_groups[[j]]
        if (length(tempdata) > 1) {
          colnames(tempdata) <- mznames
          tempdata <- as.data.frame(t(tempdata))
          commat <- rbind(commat, t(tempdata))
        }
      }
      commat <- as.data.frame(commat)

      # keep only the first match of each feature, first for table A, then for table B
      if (use.best.match == TRUE) {
        dup_index_A <- which(duplicated(commat$index.A))
        if (length(dup_index_A) > 0) {
          commat <- commat[-dup_index_A, ]
        }

        dup_index_B <- which(duplicated(commat$index.B))
        if (length(dup_index_B) > 0) {
          commat <- commat[-dup_index_B, ]
        }
      }
    }

    return(commat)
  }

# Features without a match in the other table: list with uniqueA (rows of A) and uniqueB (rows of B)
find.Unique.mzs <-
  function(dataA, dataB, mz.thresh = 10, time.thresh = NA, alignment.tool = NA) {
    data_a <- as.data.frame(dataA)
    data_b <- as.data.frame(dataB)
    data_a <- unique(data_a)
    rm(dataA)
    rm(dataB)
    data_b <- unique(data_b)

    named_tables <- name_mz_time(data_a, data_b, time.thresh, alignment.tool)
    data_a <- named_tables$a
    data_b <- named_tables$b

    overlap_res <- find.Overlapping.mzs(dataA = data_a, dataB = data_b, mz.thresh, time.thresh, alignment.tool)

    # remove the features with a match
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

# Common and unique features of two tables, with a Venn diagram (PDF file in xMSanalyzer.outloc).
# name_a and name_b are the names of the tables in the diagram and in the file name.
# Returns a list with the matching pairs, the common and unique rows of both tables, and the counts.
getVenn <-
  function(dataA, name_a, dataB, name_b, mz.thresh = 10, time.thresh = 30, alignment.tool = NA, xMSanalyzer.outloc,
           use.unique.mz = FALSE, plotvenn = TRUE, use.best.match = FALSE) {
    dir.create(xMSanalyzer.outloc, showWarnings = FALSE)

    data_a <- as.data.frame(dataA)
    data_b <- as.data.frame(dataB)
    rm(dataA)
    rm(dataB)

    # compare each table with itself and keep the features without a match
    if (use.unique.mz == TRUE) {
      data_a <- find.Unique.mzs(
        dataA = data_a, dataB = data_a, mz.thresh = mz.thresh,
        time.thresh = time.thresh, alignment.tool = alignment.tool
      )
      data_a <- data_a$uniqueA

      data_b <- find.Unique.mzs(
        dataA = data_b, dataB = data_b, mz.thresh = mz.thresh,
        time.thresh = time.thresh, alignment.tool = alignment.tool
      )
      data_b <- data_b$uniqueA
    }

    # ---- Common and unique features ----

    common <- find.Overlapping.mzs(data_a, data_b, mz.thresh,
      time.thresh = time.thresh,
      alignment.tool = alignment.tool, use.best.match = use.best.match
    )

    if (length(common) > 0) {
      commonA <- data_a[c(common$index.A), ]
      commonA <- unique(commonA)

      commonB <- data_b[c(common$index.B), ]
      commonB <- unique(commonB)

      data_a <- data_a[-c(common$index.A), ]
      data_b <- data_b[-c(common$index.B), ]

      # also remove other features with the same m/z as a common feature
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

      # a feature can have several matches, so the numbers of table A and B can be different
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

    # ---- Venn diagram ----

    # vennCounts() needs a table with the members of both sets. Labels are used instead of the
    # features: x_ = common, y_ = only in A, z_ = only in B
    g1 <- c(seq(1, (num_commonA + num_uniqueA)))
    g2 <- c(seq(1, (num_commonB + num_uniqueB)))

    g1[1:num_commonA] <- paste0("x_", g1[1:num_commonA])
    g2[1:num_commonB] <- paste0("x_", g2[1:num_commonB])

    if (num_uniqueA > 0) {
      only_a <- (num_commonA + 1):(num_commonA + num_uniqueA)
      g1[only_a] <- paste0("y_", g1[only_a])
    }
    if (num_uniqueA > 0) {
      only_b <- (num_commonB + 1):(num_commonB + num_uniqueB)
      g2[only_b] <- paste0("z_", g2[only_b])
    }
    set1 <- as.character(g1)
    set2 <- as.character(g2)
    universe <- sort(unique(c(set1, set2)))

    # 1 if the label is in the set, otherwise 0
    Counts <- matrix(0, nrow = length(universe), ncol = 2)
    colnames(Counts) <- c(name_a, name_b)
    for (i in 1:length(universe)) {
      Counts[i, 1] <- universe[i] %in% set1
      Counts[i, 2] <- universe[i] %in% set2
    }
    fname <- paste0(xMSanalyzer.outloc, "/Venn", name_a, "_", name_b, "_", mz.thresh, "ppm", time.thresh, "s.pdf")
    venn_counts <- vennCounts(Counts)
    if (plotvenn == TRUE) {
      pdf(fname)
      vennDiagram(venn_counts)
      try(dev.off(), silent = TRUE)
    }

    return(list(
      "common" = common, "commonA" = commonA, "uniqueA" = uniqueA,
      "commonB" = commonB, "uniqueB" = uniqueB, "vennCounts" = venn_counts
    ))
  }
