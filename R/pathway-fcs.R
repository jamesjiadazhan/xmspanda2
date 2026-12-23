# Functional class scoring

# Pathway or class enrichment with aggregated statistics and permutation p-values.
# target.data: ID and statistic of each variable, or variables with a Statistic column that are linked to
# the IDs with target.data.annot. reference_set: own sets with XID (compound), SetID and SetName;
# if it is NA, one of the reference databases of the package is used.
# Returns one row per set, sorted by the MaxMean p-value (NULL if nothing matches).
get_fcs <-
  function(target.data, target.data.annot = NA, kegg_species_code = "hsa", database = "pathway",
           reference_set = NA, type.statistic = c("pvalue", "t-statistic", "fold.change", "VIP"),
           fcs.min.hits = 2, itrs = 100, numnodes = 2) {
    type.statistic <- type.statistic[1]

    if (identical(target.data.annot, "none")) {
      target.data.annot <- NA
    }

    # ---- Reference sets ----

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

    # ---- Statistic of each compound ----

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
      metab_data <- merge(target.data, target.data.annot, by = key[[1]])
    } else {
      colnames(target.data) <- c("XID", "Statistic")
      metab_data <- target.data
    }
    metab_data <- metab_data[, c("XID", "Statistic")]

    # small p-values get large scores
    if (type.statistic %in% c("pvalue", "p-value", "p.value")) {
      metab_data$Statistic <- (-1) * log10(metab_data$Statistic)
    }

    cnames_g1 <- colnames(g1)
    # the name of the set can be in the column SetName or Name
    n_columns <- max(
      sum(cnames_g1 %in% c("XID", "SetID", "SetName")),
      sum(cnames_g1 %in% c("XID", "SetID", "Name"))
    )
    if (n_columns < 3) {
      stop("The columns in the reference database file should be: XID, SetID, and SetName")
    }
    cnames_g1[1:3] <- c("XID", "SetID", "SetName")
    colnames(g1) <- cnames_g1

    # ---- Scores and p-values of the sets ----

    res <- get_fcs_child(
      metab_data = metab_data, reference_sets = g1, fcs.min.hits = fcs.min.hits,
      itrs = itrs, numnodes = numnodes
    )

    if (length(res) < 1) {
      print(paste(
        "Functional class scoring returned no results.",
        "Please make sure that the features match between the feature table and the annotation files."
      ))
      return(NULL)
    }

    # ---- Result table ----

    # compounds of the data in each set, separated by ";"
    g2 <- g1[which(g1$XID %in% metab_data$XID), ]
    g1agg <- aggregate(g2$XID, by = list(g2$SetID), function(x) {
      paste0(x, collapse = ";")
    })
    colnames(g1agg) <- c("SetID", "XID")

    # one row per set with ID and name
    path_names_ids <- g1[!duplicated(g1$SetID), c("SetID", "SetName")]

    # all columns except the ID are numbers
    res[, -c(1)] <- apply(res[, -c(1)], 2, function(x) {
      as.numeric(as.character(x))
    })

    # add the names, remove sets with too few hits and add the compounds
    res <- merge(res, path_names_ids, by.x = "SetID", by.y = "SetID")
    res <- res[order(as.numeric(as.character(res$FDR.meta)), decreasing = FALSE), ]
    if (!is_missing(fcs.min.hits)) {
      res <- res[which(res$Num.Hits >= fcs.min.hits), ]
    }
    res <- merge(res, g1agg, by = "SetID")
    res <- res[order(as.numeric(as.character(res$pval.MaxMean)), decreasing = FALSE), ]

    # select and rename the columns of the output
    res <- res[, c(
      "SetID", "Total.Size", "Num.Hits", "Agg.Statistic", "pval.Z.score", "pval.MaxMean",
      "FDR.Z.score", "FDR.MaxMean", "SetName", "XID"
    )]
    colnames(res) <- c(
      "SetID", "Total.Size", "Num.Hits", "Agg.Statistic", "p.Z.stat", "p.MaxMean",
      "FDR.Z.stat", "FDR.MaxMean", "SetName", "XID"
    )

    return(res)
  }

# Scores of all sets and their p-values from `itrs` random permutations of the reference sets.
# metab_data: XID and Statistic; reference_sets: XID, SetID, SetName.
# Returns one row per set with the scores, p-values, FDR and size of the set (NULL without any match).
get_fcs_child <-
  function(metab_data, reference_sets, itrs = 1000, fcs.min.hits = 2, numnodes = 2) {
    colnames(metab_data)[1:2] <- c("XID", "Statistic")

    # number of compounds in each reference set
    set_size <- table(reference_sets$SetID)
    set_size <- cbind(names(set_size), set_size)
    set_size <- as.data.frame(set_size)
    colnames(set_size) <- c("SetID", "Total.Size")

    # one row for each compound of the data in each set
    metab_data_sets <- merge(metab_data, reference_sets, by = "XID")
    metab_data_sets <- metab_data_sets[order(metab_data_sets$SetID, metab_data_sets$Statistic, decreasing = TRUE), ]

    # compounds with the same formula are counted only once per set; the largest statistic is kept
    if (length(grep(colnames(metab_data_sets), pattern = "Formula")) > 0) {
      dup_check <- which(duplicated(paste0(metab_data_sets$SetID, "_", metab_data_sets$Formula)))
      if (length(dup_check) > 0) {
        metab_data_sets <- metab_data_sets[-dup_check, ]
      }
    }
    metab_data_sets <- metab_data_sets[, c(1:4)]

    if (nrow(metab_data_sets) < 1) {
      return(NULL)
    }

    # ---- Scores of the sets ----

    # Scores of one set. agg.stat: mean; zscore: mean * sqrt(n); maxmean: the larger one of the sum of the
    # positive values / n and the absolute sum of the negative values / n; numhits: n
    set_scores <- function(x) {
      x <- as.numeric(as.character(x))
      n <- length(x)
      max_mean <- max(
        c(sum(x[which(x >= 0)], na.rm = TRUE) / n, (-1) * sum(x[which(x < 0)], na.rm = TRUE) / n),
        na.rm = TRUE
      )
      scores <- c(
        agg.stat = sum(x, na.rm = TRUE) / n,
        zscore = sqrt(n) * sum(x, na.rm = TRUE) / n,
        maxmean = max_mean, numhits = n
      )
      round(scores, 3)
    }

    sid_list <- unique(metab_data_sets$SetID)
    metab_data_sets$Statistic <- as.numeric(as.character(metab_data_sets$Statistic))
    set_statistic1 <- aggregate(metab_data_sets$Statistic, by = list(metab_data_sets$SetID), FUN = set_scores)
    set_statistic1 <- do.call(data.frame, set_statistic1)
    colnames(set_statistic1) <- c("SetID", "Agg.Statistic", "Z.score", "MaxMean", "Num.Hits")

    # ---- Scores for random sets ----

    # shuffle the compounds of the reference sets, so that the sizes of the sets do not change
    cl <- start_workers(max(numnodes, worker_count()))
    randmetabset_res <- workers_lapply(cl, 1:itrs, function(i) {
      set.seed(i * 100)
      all <- sample(1:nrow(reference_sets), nrow(reference_sets))
      rand_reference_sets <- reference_sets
      rand_reference_sets$XID <- rand_reference_sets$XID[all]

      # the same scores as above, without the number of hits
      randmetab_data_sets <- merge(metab_data, rand_reference_sets, by = "XID")
      aggregate(randmetab_data_sets$Statistic, by = list(randmetab_data_sets$SetID), FUN = function(x) {
        set_scores(x)[1:3]
      })
    })
    stop_workers(cl)

    # one table for all permutations
    randmetabset_res <- do.call(rbind, randmetabset_res)
    randmetabset_res <- do.call(data.frame, randmetabset_res)
    colnames(randmetabset_res) <- c("SetID", "Agg.Statistic", "Z.score", "MaxMean")

    # mean and standard deviation of the random MaxMean scores of each set
    randset_maxmean <- aggregate(randmetabset_res$MaxMean, by = list(randmetabset_res$SetID), FUN = function(x) {
      x <- as.numeric(as.character(x))
      return(c(meanval = round(mean(x, na.rm = TRUE), 3), sdval = round(sd(x, na.rm = TRUE), 3)))
    })
    randset_maxmean <- do.call(data.frame, randset_maxmean)
    colnames(randset_maxmean) <- c("SetID", "RandMeanMaxMean", "RandSdMaxMean")

    # sets that never had a hit in the permutations are removed here
    set_statistic1 <- merge(set_statistic1, randset_maxmean, by = "SetID")

    # ---- p-values ----

    # standardize the scores with the mean and standard deviation of all sets
    standardize <- function(x) round((x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE), 3)
    set_statistic1$Z.score <- standardize(set_statistic1$Agg.Statistic)
    MaxMean.Std <- standardize(set_statistic1$MaxMean)
    set_statistic1 <- cbind(set_statistic1, MaxMean.Std)

    metabset_res1 <- lapply(1:length(sid_list), function(k) {
      cur_sid_rand <- randmetabset_res[which(randmetabset_res$SetID == sid_list[k]), ]
      cur_sid_orig <- set_statistic1[which(set_statistic1$SetID == sid_list[k]), ]
      if (nrow(cur_sid_orig) > 0) {
        # Permutation p-values: proportion of random scores above the observed one
        # (column 2: Agg.Statistic, column 4: MaxMean)
        random_above <- function(column) {
          random <- as.numeric(as.character(cur_sid_rand[, column]))
          length(which(random > as.numeric(as.character(cur_sid_orig[column])))) / itrs
        }
        pval_agg.stat <- random_above(2)
        pval_stdmaxmean <- random_above(4)

        # one-sided p-value of the normal distribution for the standardized MaxMean score (column 8)
        pval_zscore <- round(pnorm(abs(as.numeric(as.character(cur_sid_orig[8]))), lower.tail = FALSE), 3)

        # combine both p-values with Fisher's method
        chisq_stat <- (-2) * sum(c(log(pval_zscore), log(pval_stdmaxmean)))
        pval_meta <- pchisq(chisq_stat, df = 4, lower.tail = FALSE)

        c(
          as.character(sid_list[k]), round(pval_agg.stat, 3), round(pval_zscore, 3),
          round(pval_stdmaxmean, 3), round(pval_meta, 3)
        )
      }
    })
    metabset_res_pvalmat <- bind_results(metabset_res1)

    # false discovery rates (Benjamini-Hochberg) of the four p-values
    metabset_res_qvalmat <- apply(metabset_res_pvalmat[, -c(1)], 2, function(x) {
      p.adjust(x, method = "BH")
    })
    metabset_res_pvalmat <- cbind(metabset_res_pvalmat, round(metabset_res_qvalmat, 3))
    colnames(metabset_res_pvalmat) <- c(
      "SetID", "pval.Agg.Statistic", "pval.Z.score", "pval.MaxMean", "pval.meta",
      "FDR.Agg.Statistic", "FDR.Z.score", "FDR.MaxMean", "FDR.meta"
    )

    # scores, p-values and size of the sets in one table
    res <- merge(set_statistic1, metabset_res_pvalmat, by = "SetID")
    res <- merge(res, set_size, by = "SetID")
    return(res)
  }
