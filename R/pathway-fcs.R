# Functional class scoring

# Pathway or class enrichment with aggregated statistics and permutation p-values
get_fcs <-
  function(target.data, target.data.annot = NA, kegg_species_code = "hsa", database = "pathway",
           reference_set = NA, type.statistic = c("pvalue", "t-statistic", "fold.change", "VIP"), fcs.min.hits = 2, itrs = 100, numnodes = 2) {
    # metab_data: ID, Statistic
    # reference set: SetID, Name

    count.unique.formula.overlapsize <- TRUE
    dup.feature.check <- TRUE

    type.statistic <- type.statistic[1]

    if (identical(target.data.annot, "none")) {
      target.data.annot <- NA
    }
    if (is_missing(reference_set)) {
      # KEGG pathways are organism specific: hsa (human), mmu (mouse), mcc (rhesus monkey), bta (cow),
      # rno (rat), dre (zebrafish), cel (C. elegans), dme (fruit fly)
      reference_name <- switch(database,
        pathway = paste0("kegg_", kegg_species_code),
        module = "kegg_modules",
        brite = "kegg_brite",
        reactome_compound = "reactome_atlas",
        database
      )
      g1 <- load_reference(reference_name)
      if (database == "reactome_compound") {
        g1 <- g1[which(g1$IDtype == "compound"), ]
      }
    } else {
      # use the column names if they are given, otherwise the order XID, SetID, SetName
      colnames(reference_set)[colnames(reference_set) == "Name"] <- "SetName"
      id_cols <- c("XID", "SetID", "SetName")
      if (all(id_cols %in% colnames(reference_set))) {
        reference_set <- reference_set[, id_cols]
      } else {
        colnames(reference_set)[1:3] <- id_cols
      }

      g1 <- reference_set
    }
    g1 <- as.data.frame(g1)

    if (!is_missing(target.data.annot)) {
      # link the variables to the IDs by m/z and time, m/z, or Name
      colnames(target.data.annot)[colnames(target.data.annot) %in% c("chemical_ID", "KEGGID")] <- "XID"
      key <- Filter(
        function(k) all(k %in% colnames(target.data)) && all(k %in% colnames(target.data.annot)),
        list(c("mz", "time"), "mz", "Name", "XID")
      )
      if (length(key) < 1) {
        stop("The target data and the annotation file should both have the columns mz and time, or Name.")
      }
      target.data_1 <- merge(target.data, target.data.annot, by = key[[1]])
      metab_data <- target.data_1
      rm(target.data_1)
      rm(target.data)

      metab_data <- metab_data[, c("XID", "Statistic")]
    } else {
      colnames(target.data) <- c("XID", "Statistic")
      metab_data <- target.data

      rm(target.data)

      metab_data <- metab_data[, c("XID", "Statistic")]
    }

    if (type.statistic == "pvalue" || type.statistic == "p-value" || type.statistic == "p.value") {
      metab_data$Statistic <- (-1) * log10(metab_data$Statistic)
    }

    cnames_g1 <- colnames(g1)

    check_colnames <- length(which(cnames_g1 %in% c("XID", "SetID", "SetName")))

    if (check_colnames < 3) {
      check_colnames <- length(which(cnames_g1 %in% c("XID", "SetID", "Name")))

      if (check_colnames < 3) {
        stop("The columns in the reference database file should be: XID, SetID, and SetName")
      }
    }

    cnames_g1[1:3] <- c("XID", "SetID", "SetName")

    colnames(g1) <- cnames_g1
    res <- get_fcs_child(metab_data = metab_data, reference_sets = g1, fcs.min.hits = fcs.min.hits, itrs = itrs, numnodes = numnodes)

    if (length(res) < 1) {
      print("Functional class scoring returned no results. Please make sure that the features match between the feature table and the annotation files.")
      return(NULL)
    }

    g2 <- g1[which(g1$XID %in% metab_data$XID), ]

    g1agg <- aggregate(g2$XID, by = list(g2$SetID), function(x) {
      paste(x, sep = "", collapse = ";")
    })
    colnames(g1agg) <- c("SetID", "XID")

    if (length(which(duplicated(g1$SetID) == TRUE)) > 0) {
      path_names_ids <- g1[-which(duplicated(g1$SetID) == TRUE), c("SetID", "SetName")]
    } else {
      path_names_ids <- g1[, c("SetID", "SetName")]
    }

    res[, -c(1)] <- apply(res[, -c(1)], 2, function(x) {
      as.numeric(as.character(x))
    })

    if (length(res) < 1) {
      res <- {}

      print("Functional class scoring returned no rsults. Please make sure that the features match between the feature table and the annotation files.")
    } else {
      res <- merge(res, path_names_ids, by.x = "SetID", by.y = "SetID")

      cnames1 <- colnames(res)
      cnames1[length(cnames1)] <- c("SetName")

      colnames(res) <- cnames1

      res <- res[order(as.numeric(as.character(res$FDR.meta)), decreasing = FALSE), ]

      if (!is_missing(fcs.min.hits)) {
        res <- res[which(res$Num.Hits >= fcs.min.hits), ]
      }

      if (length(res) > 0) {
        res <- merge(res, g1agg, by = "SetID")
        res <- res[order(as.numeric(as.character(res$pval.MaxMean)), decreasing = FALSE), ]

        res <- res[, c("SetID", "Total.Size", "Num.Hits", "Agg.Statistic", "pval.Z.score", "pval.MaxMean", "FDR.Z.score", "FDR.MaxMean", "SetName", "XID")]

        colnames(res) <- c("SetID", "Total.Size", "Num.Hits", "Agg.Statistic", "p.Z.stat", "p.MaxMean", "FDR.Z.stat", "FDR.MaxMean", "SetName", "XID")
      } else {
        res <- {}
      }
    }

    return(res)
  }

# Scores for one permutation
get_fcs_child <-
  function(metab_data, reference_sets, itrs = 1000, fcs.min.hits = 2, numnodes = 2) {
    count.unique.formula.overlapsize <- TRUE
    dup.feature.check <- TRUE

    cnames1 <- colnames(metab_data)

    cnames1[1:2] <- c("XID", "Statistic")

    colnames(metab_data) <- cnames1

    set_size <- table(reference_sets$SetID)
    set_size <- cbind(names(set_size), set_size)
    set_size <- as.data.frame(set_size)
    colnames(set_size) <- c("SetID", "Total.Size")

    metab_data_sets <- merge(metab_data, reference_sets, by = "XID")

    metab_data_sets <- metab_data_sets[order(metab_data_sets$SetID, metab_data_sets$Statistic, decreasing = TRUE), ]

    if (count.unique.formula.overlapsize == TRUE) {
      if (length(grep(colnames(metab_data_sets), pattern = "Formula")) > 0) {
        xid_formula <- paste(metab_data_sets$SetID, "_", metab_data_sets$Formula, sep = "")

        dup_check <- which(duplicated(xid_formula) == TRUE)
        if (length(dup_check) > 0) {
          metab_data_sets <- metab_data_sets[-dup_check, ]
        }
      }
    }
    metab_data_sets <- metab_data_sets[, c(1:4)]

    if (nrow(metab_data_sets) < 1) {
      metabset_res_mat <- {}
    } else {
      sid_list <- metab_data_sets$SetID
      sid_list <- unique(sid_list)

      metab_data_sets$Statistic <- as.numeric(as.character(metab_data_sets$Statistic))

      set_statistic1 <- aggregate(metab_data_sets$Statistic, by = list(metab_data_sets$SetID), FUN = function(x) {
        x <- as.numeric(as.character(x))

        max_mean <- max(c((sum(x[which(x >= 0)], na.rm = TRUE) / length(x)), ((-1) * sum(x[which(x < 0)], na.rm = TRUE) / length(x))), na.rm = TRUE)

        resv <- c(agg.stat = sum(x, na.rm = TRUE) / length(x), zscore = sqrt(length(x)) * sum(x, na.rm = TRUE) / length(x), maxmean = max_mean, numhits = length(x))
        resv <- round(resv, 3)
        return(resv)
      })
      set_statistic1 <- do.call(data.frame, set_statistic1)
      colnames(set_statistic1) <- c("SetID", "Agg.Statistic", "Z.score", "MaxMean", "Num.Hits")

      z.test1 <- function(x = NA, mu = NA, popvar = NA, z.score = NA) {
        one.tail.p <- NULL

        if (is_missing(z.score)) {
          z.score <- round((mean(x) - mu) / (popvar / sqrt(length(x))), 3)
        }
        one.tail.p <- round(pnorm(abs(z.score), lower.tail = FALSE), 3)

        return(one.tail.p)
      }
      if (dup.feature.check == TRUE) {
        if (length(duplicated(paste(metab_data_sets$SetID, "_", metab_data_sets$mz, "_", metab_data_sets$time, sep = "")) == TRUE) > 0) {
          metab_data_sets <- metab_data_sets[-which(duplicated(paste(metab_data_sets$SetID, "_", metab_data_sets$mz, "_", metab_data_sets$time, sep = "")) == TRUE), ]
        }
      }

      metab_data_sets <- merge(metab_data_sets, set_size, by = "SetID")

      cl <- start_workers(max(numnodes, worker_count()))
      randmetabset_res <- workers_lapply(cl, 1:itrs, function(i, metab_data_sets) {
        set.seed(i * 100)

        all <- sample(1:nrow(reference_sets), nrow(reference_sets))

        rand_reference_sets <- reference_sets
        rand_reference_sets$XID <- rand_reference_sets$XID[all]
        randmetab_data_sets <- merge(metab_data, rand_reference_sets, by = "XID")

        randset_statistic1 <- aggregate(randmetab_data_sets$Statistic, by = list(randmetab_data_sets$SetID), FUN = function(x) {
          x <- as.numeric(as.character(x))

          max_mean <- max(c((sum(x[which(x >= 0)], na.rm = TRUE) / length(x)), ((-1) * sum(x[which(x < 0)], na.rm = TRUE) / length(x))), na.rm = TRUE)

          resv <- c(agg.stat = sum(x, na.rm = TRUE) / length(x), zscore = sqrt(length(x)) * sum(x, na.rm = TRUE) / length(x), maxmean = max_mean)

          resv <- round(resv, 3)

          return(resv)
        })

        return(randset_statistic1)
      }, metab_data_sets = metab_data_sets)

      stop_workers(cl)

      randmetabset_res <- do.call(rbind, randmetabset_res)
      randmetabset_res <- do.call(data.frame, randmetabset_res)

      colnames(randmetabset_res) <- c("SetID", "Agg.Statistic", "Z.score", "MaxMean")

      randset_maxmean <- aggregate(randmetabset_res$MaxMean, by = list(randmetabset_res$SetID), FUN = function(x) {
        x <- as.numeric(as.character(x))
        return(c(meanval = round(mean(x, na.rm = TRUE), 3), sdval = round(sd(x, na.rm = TRUE), 3)))
      })

      randset_agg <- aggregate(randmetabset_res$Agg.Statistic, by = list(randmetabset_res$SetID), FUN = function(x) {
        x <- as.numeric(as.character(x))
        return(c(meanval = round(mean(x, na.rm = TRUE), 3), sdval = round(sd(x, na.rm = TRUE), 3)))
      })

      randset_maxmean <- do.call(data.frame, randset_maxmean)

      randset_agg <- do.call(data.frame, randset_agg)

      colnames(randset_maxmean) <- c("SetID", "RandMeanMaxMean", "RandSdMaxMean")

      colnames(randset_agg) <- c("SetID", "RandMeanAgg", "RandSdAgg")

      set_statistic1 <- merge(set_statistic1, randset_maxmean, by = "SetID")

      set_statistic1$Z.score <- round((set_statistic1$Agg.Statistic - mean(set_statistic1$Agg.Statistic, na.rm = TRUE)) / sd(set_statistic1$Agg.Statistic, na.rm = TRUE), 3)

      MaxMean.Std <- round((set_statistic1$MaxMean - mean(set_statistic1$MaxMean, na.rm = TRUE)) / sd(set_statistic1$MaxMean, na.rm = TRUE), 3)
      set_statistic1 <- cbind(set_statistic1, MaxMean.Std)

      randmetabset_res <- merge(randmetabset_res, randset_maxmean, by = "SetID")
      randmetabset_res <- merge(randmetabset_res, randset_agg, by = "SetID")

      RandMaxMean.Std <- (randmetabset_res$MaxMean - mean(randmetabset_res$MaxMean)) / sd(randmetabset_res$MaxMean)
      randmetabset_res <- cbind(randmetabset_res, round(RandMaxMean.Std, 3))

      randmetabset_res$Z.score <- (randmetabset_res$Agg.Statistic - randmetabset_res$RandMeanAgg) / randmetabset_res$RandSdAgg

      metabset_res1 <- lapply(1:length(sid_list), function(c) {
        cur_sid_rand <- randmetabset_res[which(randmetabset_res$SetID == sid_list[c]), ]
        cur_sid_orig <- set_statistic1[which(set_statistic1$SetID == sid_list[c]), ]
        if (nrow(cur_sid_orig) > 0) {
          pval_agg.stat <- length(which(as.numeric(as.character(cur_sid_rand[, 2])) > as.numeric(as.character(cur_sid_orig[2])))) / itrs

          pval_zscore <- round(pnorm(abs(as.numeric(as.character(cur_sid_orig[8]))), lower.tail = FALSE), 3)

          pval_stdmaxmean <- length(which(as.numeric(as.character(cur_sid_rand[, 4])) > as.numeric(as.character(cur_sid_orig[4])))) / itrs

          chisq_stat <- (-2) * sum(c(log(pval_zscore), log(pval_stdmaxmean)))
          pval_meta <- pchisq(chisq_stat, df = 4, lower.tail = FALSE)

          pval_mat <- c(as.character(sid_list[c]), round(pval_agg.stat, 3), round(pval_zscore, 3), round(pval_stdmaxmean, 3), round(pval_meta, 3))
        }
      })

      metabset_res_pvalmat <- bind_results(metabset_res1)

      metabset_res_qvalmat <- apply(metabset_res_pvalmat[, -c(1)], 2, function(x) {
        p.adjust(x, method = "BH")
      })

      metabset_res_pvalmat <- cbind(metabset_res_pvalmat, round(metabset_res_qvalmat, 3))

      colnames(metabset_res_pvalmat) <- c("SetID", "pval.Agg.Statistic", "pval.Z.score", "pval.MaxMean", "pval.meta", "FDR.Agg.Statistic", "FDR.Z.score", "FDR.MaxMean", "FDR.meta")

      res <- merge(set_statistic1, metabset_res_pvalmat, by = "SetID")

      res <- merge(res, set_size, by = "SetID")

      return(res)
    }
  }
