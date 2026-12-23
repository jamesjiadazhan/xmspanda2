# Correlation networks

# Correlations of the selected features (subindex; NA: all) with all other features, or with the target
# features (targetindex). data_m_fc_withfeats: feature table (mz, time, samples). Correlations below
# abs.cor.thresh or with q-values above cor.fdrthresh are set to 0. Writes the tables, the network plot
# (max.cor.num features at most) and a gml file for Cytoscape. Returns the filtered correlation matrix
# (other features in rows, selected features in columns).
do_cor <-
  function(data_m_fc_withfeats, subindex = NA, targetindex = NA, outloc, networkscope, cor.method, abs.cor.thresh,
           cor.fdrthresh, max.cor.num, net_node_colors, net_legend, netrandseed = 555, num_nodes = 6,
           networktype = "complete", plots.width = 2000, plots.height = 2000, plots.res = 300, cex.plots = 0.8,
           newdevice = FALSE) {
    suppressWarnings(dir.create(outloc, showWarnings = FALSE))
    setwd(outloc)
    suppressWarnings(dir.create("Figures", showWarnings = FALSE))
    suppressWarnings(dir.create("Tables", showWarnings = FALSE))

    # ---- Selected features and features to compare them with ----

    if (dim(data_m_fc_withfeats)[1] > 1) {
      if (!is_missing(subindex[1])) {
        goodfeats <- data_m_fc_withfeats[subindex, ]
      } else {
        goodfeats <- data_m_fc_withfeats
      }

      if (!is_missing(targetindex[1])) {
        data_m_fc_withfeats <- data_m_fc_withfeats[targetindex, ]
      }

      # leave the selected features out of the other features, if enough features remain
      if (!is_missing(subindex[1]) && length(subindex) < (nrow(data_m_fc_withfeats) - 2)) {
        data_m_fc_withfeats <- data_m_fc_withfeats[-subindex, ]
      }

      # samples in rows, features in columns
      m1 <- apply(data_m_fc_withfeats[, -c(1:2)], 2, as.numeric)
      rownames(m1) <- paste0("mzid_", seq(1, dim(data_m_fc_withfeats)[1]))
      data_mt <- t(m1)
    } else {
      m1 <- as.numeric(data_m_fc_withfeats[, -c(1:2)])
      data_mt <- as.matrix(m1)
    }
    goodfeats <- as.data.frame(goodfeats)

    # ---- Correlations and q-values ----

    cat(paste0("Computing ", cor.method, " matrix for correlation analysis between selected and all other features"), sep = "\n")

    # correlations of all features; keep the rows of the selected and the columns of the other features
    temp_mat <- rbind(goodfeats[, -c(1:2)], t(data_mt))
    pearson_res <- cor(t(temp_mat), method = cor.method)
    num_selected <- dim(goodfeats[, -c(1:2)])[1]
    pearson_res <- pearson_res[c(1:num_selected), -c(1:num_selected)]

    # other features in rows, selected features in columns
    cormat <- as.data.frame(pearson_res)
    cormat <- as.matrix(cormat)
    cormat <- t(cormat)

    # q-values for each selected feature; NA if fdrtool fails, e.g. because of too few correlations.
    # Plots of fdrtool go to fdrtoolB.pdf.
    qvalue_mat <- apply(cormat, 2, function(x) {
      x <- as.numeric(x)
      pdf("fdrtoolB.pdf")
      fdr_adjust_pvalue <- try(suppressWarnings(fdrtool(x, statistic = "correlation", verbose = FALSE)), silent = TRUE)
      if (is(fdr_adjust_pvalue, "try-error")) {
        fdr_adjust_pvalue <- NA
      } else {
        fdr_adjust_pvalue <- fdr_adjust_pvalue$qval
      }
      try(dev.off(), silent = TRUE)
      return(fdr_adjust_pvalue)
    })
    qvalue_mat <- as.data.frame(qvalue_mat)
    qvalue_mat <- as.matrix(qvalue_mat)

    setwd(outloc)

    # m/z values as names of the features
    data_m_fc_withfeats <- as.data.frame(data_m_fc_withfeats)
    colnames(cormat) <- as.character(goodfeats$mz)
    rownames(cormat) <- as.character(data_m_fc_withfeats$mz)
    cormat <- round(cormat, 2)
    qvalue_mat <- round(qvalue_mat, 2)

    # ---- Keep the significant correlations ----

    # sig_cor: correlations that do not meet the thresholds are set to 0
    sig_cor <- cormat
    sig_cor[qvalue_mat > cor.fdrthresh] <- 0
    sig_cor[abs(cormat) < abs.cor.thresh] <- 0

    # sig_cor_filt: without the features that have no significant correlations
    sig_cor_filt <- sig_cor
    bad_index <- which(apply(sig_cor, 1, sum) == 0)
    if (length(bad_index) > 0) {
      sig_cor_filt <- sig_cor[-bad_index, ]
    }

    mz_index <- which(data_m_fc_withfeats$mz %in% goodfeats$mz)
    if (length(mz_index) == length(data_m_fc_withfeats$mz)) {
      # all features are compared with each other: keep every pair only once
      sig_cor_filt[lower.tri(sig_cor_filt) == TRUE] <- 0
      diag(sig_cor_filt) <- 0
    } else if (length(mz_index) > 0) {
      # remove the selected features from the rows
      sig_cor_filt <- sig_cor_filt[-mz_index, ]
    }
    sig_cor_filt <- unique(sig_cor_filt)

    if (length(sig_cor_filt) > 0) {
      # only for a table with several columns (not for a vector)
      if (length(sig_cor_filt) > dim(as.data.frame(sig_cor_filt))[1] && (length(sig_cor_filt) > 1)) {
        # ---- Tables ----

        # sort by the largest absolute correlation of each feature
        check_cor <- apply(abs(sig_cor_filt), 1, function(x) {
          max(x, na.rm = TRUE)
        })
        sig_cor_filt <- sig_cor_filt[order(check_cor, decreasing = TRUE), ]
        sig_cor_filt <- na.omit(sig_cor_filt)

        # table with m/z values as names
        fname <- paste0("Tables/cor.matrix_selectedvsallfeaturescorthresh", abs.cor.thresh, networkscope, "_mzlabels.txt")
        write.table(sig_cor_filt, file = fname, sep = "\t", row.names = TRUE)

        if (length(sig_cor_filt) == 0 || nrow(sig_cor_filt) == 0) {
          stop("No correlations found.")
        }

        # the same table with short names for the plot: X1, X2, ... (other features) and Y1, Y2, ...
        # (selected features)
        colnames(sig_cor_filt) <- paste0("Y", seq(1, length(colnames(sig_cor_filt))))
        rownames(sig_cor_filt) <- paste0("X", seq(1, length(rownames(sig_cor_filt))))
        fname <- paste0(
          "Tables/cor.matrix_selectedvsallfeaturescorthresh", abs.cor.thresh, networkscope, "_rowcolnumlabels.txt"
        )
        write.table(sig_cor_filt, file = fname, sep = "\t", row.names = TRUE)

        # ---- Network plot ----

        if (length(which(check_cor >= abs.cor.thresh)) > 0) {
          # only the features with the strongest correlations
          if (!is_missing(max.cor.num)) {
            if (max.cor.num > dim(sig_cor_filt)[1]) {
              max.cor.num <- dim(sig_cor_filt)[1]
            }
            sig_cor_filt <- sig_cor_filt[1:max.cor.num, ]
          }

          if (newdevice == TRUE) {
            pdf(paste0("Figures/Level2_networkplot_selectedvsall", networkscope, "corthresh", abs.cor.thresh, ".pdf"))
          }

          set.seed(netrandseed)
          net_result <- plot_association_network(
            cap_correlations(sig_cor_filt),
            cutoff = abs.cor.thresh, color.node = net_node_colors,
            shape.node = c("rectangle", "circle"),
            color.edge = c("red", "blue"), cex.node.name = 0.3
          )

          cytoscape_fname <- paste0(
            "Figures/Networkplot_selectedvsallfeatures", networkscope, "corthresh", abs.cor.thresh, ".gml"
          )
          write_graph(net_result$gR, file = cytoscape_fname, format = "gml")

          if (net_legend == TRUE) {
            legend("bottomright", c("Selected features", "Other features"),
              pch = c(22, 19), col = net_node_colors, cex = cex.plots, title = "Legend:"
            )
          }

          if (newdevice == TRUE) {
            try(dev.off(), silent = TRUE)
          }
        } else {
          network_name <- if (networkscope == "all") "Metabolome-wide" else "Targeted"
          print(paste0(
            network_name, " correlation network can not be generated as the correlation threshold criteria is not met."
          ))
        }
      }
    } else {
      cat("No significant correlations found.", sep = "\n")
    }

    return(sig_cor_filt)
  }

# Symmetric matrix of partial correlations from the edges found by GeneNet (columns node1, node2 and pcor).
# Pairs without an edge are 0.
edges_to_matrix <- function(net, node_names) {
  net <- net[order(net$node1), ]
  netcormat <- matrix(data = 0, nrow = length(node_names), ncol = length(node_names))
  colnames(netcormat) <- node_names
  rownames(netcormat) <- node_names

  for (i in 1:(dim(net)[1])) {
    netcormat[net$node1[i], net$node2[i]] <- net$pcor[i]
    netcormat[net$node2[i], net$node1[i]] <- net$pcor[i]
  }
  diag(netcormat) <- 1
  netcormat
}

# Partial correlation network (optional packages corpcor and GeneNet). Gaussian graphical model: correlations
# of two features without the influence of the other features. data_m_fc_withfeats: feature table (mz, time,
# samples); sigfeats.index and targeted.index: rows of the selected and the target features (NA: all).
# cor.fdrthresh: threshold for the q-values; NA uses only the raw p-values and -1 keeps all correlations.
# Returns the matrix of the partial correlations (selected features in columns if a plot was made).
get_partial_cornet <-
  function(data_m_fc_withfeats, sigfeats.index = NA, targeted.index = NA, networkscope = "global",
           cor.method = "spearman", abs.cor.thresh = 0.4, cor.fdrthresh = 0.2, outloc, net_node_colors,
           net_legend = FALSE, netrandseed = 555, pcor.method = "pcor.shrink", newdevice = FALSE) {
    check_installed(c("corpcor", "GeneNet"))
    setwd(outloc)

    # ---- Partial correlations ----

    data_m_fc_withfeats <- as.data.frame(data_m_fc_withfeats)

    metab_names <- paste(data_m_fc_withfeats$mz, data_m_fc_withfeats$time, sep = "_")

    if (pcor.method == "cor2pcor") {
      # from the usual correlation matrix
      cormat <- get_full_cormat(data_m_fc_withfeats, cor.method = cor.method)
      p1 <- corpcor::cor2pcor(round(cormat, 2))
    } else {
      # shrinkage estimate, for data with more features than samples
      p1 <- suppressWarnings(corpcor::pcor.shrink(t(data_m_fc_withfeats[, -c(1:2)]), verbose = FALSE))

      p1 <- replace(p1, which(p1 > 1), 1)
      p1 <- replace(p1, which(p1 < (-1)), -1)
    }
    colnames(p1) <- as.character(metab_names)
    rownames(p1) <- as.character(metab_names)

    suppressWarnings(dir.create("Tables", showWarnings = FALSE))
    p1 <- round(p1, 2)
    write.table(p1, file = "Tables/partial_cor.txt", sep = "\t", row.names = TRUE)

    # ---- Significant edges ----

    if (!is_missing(cor.fdrthresh) && cor.fdrthresh == (-1)) {
      # no test: use all partial correlations
      netcormat <- p1
    } else {
      if (is_missing(cor.fdrthresh)) {
        # only raw p-values
        edge.list <- GeneNet::network.test.edges(p1, fdr = FALSE, verbose = FALSE, plot = FALSE)
        net <- GeneNet::extract.network(edge.list, cutoff.ggm = 0.80, verbose = FALSE)
      } else {
        edge.list <- GeneNet::network.test.edges(p1, fdr = TRUE, verbose = FALSE, plot = FALSE)
        net <- GeneNet::extract.network(edge.list,
          method.ggm = "qval", cutoff.ggm = (1 - cor.fdrthresh), verbose = FALSE
        )
      }
      netcormat <- edges_to_matrix(net, colnames(p1))

      if (is_missing(targeted.index)) {
        targeted.index <- seq(1, dim(netcormat)[2])
      }
    }

    # selected features in rows, target features in columns
    if (!is_missing(sigfeats.index)) {
      netcormat <- netcormat[c(sigfeats.index), c(targeted.index)]
    } else {
      netcormat <- netcormat[, c(targeted.index)]
    }

    # ---- Table and network plot ----

    if (length(sigfeats.index) < dim(data_m_fc_withfeats)[1]) {
      dir.create("Tables", showWarnings = FALSE)
      dir.create("Figures", showWarnings = FALSE)
      write.table(netcormat, file = "Tables/significant_correlations_for_network.txt", sep = "\t", row.names = TRUE)

      if (max(abs(netcormat), 0, na.rm = TRUE) >= abs.cor.thresh) {
        # short names for the plot: X1, X2, ... (target features) and Y1, Y2, ... (selected features)
        netcormat <- t(netcormat)
        colnames(netcormat) <- paste0("Y", seq(1, dim(netcormat)[2]))
        rownames(netcormat) <- paste0("X", seq(1, dim(netcormat)[1]))

        if (newdevice == TRUE) {
          pdf(paste0("Figures/partial_corsig", cor.fdrthresh, "network.tiff"), width = 8, height = 10)
        }
        par(mfrow = c(1, 1))
        set.seed(netrandseed)
        net_result <- plot_association_network(
          cap_correlations(netcormat),
          cutoff = abs.cor.thresh, color.node = net_node_colors,
          shape.node = c("rectangle", "circle"),
          color.edge = c("red", "blue"), cex.node.name = 0.6
        )

        if (net_legend == TRUE) {
          legend("bottomright", c("Row #", "Colum #"),
            pch = c(22, 19), col = net_node_colors, cex = 0.8, title = "Network matrix values:"
          )
        }

        write_graph(net_result$gR, file = "Figures/network_cytoscape_format.gml", format = "gml")

        if (newdevice == TRUE) {
          try(dev.off(), silent = TRUE)
        }
      } else {
        print("No significant correlations found.")
      }
    } else {
      print("Network plot can not be generated. Rows and columns need to be exclusive.")
    }

    return(netcormat)
  }

# Correlation matrix of all features, rounded to two digits. data_m_fc_withfeats: feature table (mz, time,
# samples). The correlations and their p-values are written to text files; with targeted.index, only the
# rows of these features are returned (and also written to files).
get_full_cormat <-
  function(data_m_fc_withfeats, targeted.index = NA, cor.method = "spearman", write.files = TRUE) {
    metab_names <- paste(data_m_fc_withfeats$mz, data_m_fc_withfeats$time, sep = "_")

    # samples in rows, features in columns
    if (dim(data_m_fc_withfeats)[1] > 1) {
      m1 <- apply(data_m_fc_withfeats[, -c(1:2)], 2, as.numeric)
      rownames(m1) <- paste0("mzid_", seq(1, dim(data_m_fc_withfeats)[1]))
      data_mt <- t(m1)
    } else {
      data_mt <- as.numeric(data_m_fc_withfeats[, -c(1:2)])
    }
    data_mt <- as.matrix((data_mt))

    print(paste0("Computing ", cor.method, " correlation matrix"))
    cormat <- cor(data_mt, use = "pairwise.complete.obs", method = cor.method)
    colnames(cormat) <- as.character(metab_names)
    rownames(cormat) <- as.character(metab_names)

    # p-value of every correlation
    num_samp <- dim(data_m_fc_withfeats[, -c(1:2)])[2]
    pearson_resvec <- as.vector(cormat)

    cl <- start_workers(3)

    pearson_pvalue <- workers_lapply(cl, 1:length(pearson_resvec), function(x) {
      return(cor_pvalue(pearson_resvec[x], num_samp))
    })

    stop_workers(cl)

    complete_pearsonpvalue_mat <- unlist(pearson_pvalue)
    dim(complete_pearsonpvalue_mat) <- dim(cormat)

    cormat <- as.data.frame(cormat)
    cormat <- as.matrix(cormat)
    cormat <- round(cormat, 2)
    complete_pearsonpvalue_mat <- as.data.frame(complete_pearsonpvalue_mat)
    complete_pearsonpvalue_mat <- round(complete_pearsonpvalue_mat, 2)

    if (write.files == TRUE) {
      write.table(cormat, file = "correlationmatrix.txt", sep = "\t", row.names = TRUE)

      write.table(complete_pearsonpvalue_mat, file = "pvalue_matrix.txt", sep = "\t", row.names = TRUE)

      # rows of the target features
      if (!is_missing(targeted.index)) {
        cormat <- cormat[targeted.index, ]
        complete_pearsonpvalue_mat <- complete_pearsonpvalue_mat[targeted.index, ]

        write.table(cormat, file = "targetcorrelationmatrix.txt", sep = "\t", row.names = TRUE)
        write.table(complete_pearsonpvalue_mat, file = "targetpvalue_matrix.txt", sep = "\t", row.names = TRUE)
      }
    }

    return(cormat)
  }

# Correlations of one feature (cur_mzdata) with all features (columns of data_mt), without missing values.
# Returns the correlations and their p-values.
getCorchild <-
  function(cur_mzdata, data_mt, cor.method) {
    pearson_res <- lapply(1:dim(data_mt)[2], function(j) {
      return(cor(as.numeric(cur_mzdata), data_mt[, j], method = cor.method, use = "pairwise.complete.obs"))
    })

    pearson_list <- {}
    pvalues_list <- {}
    for (i in 1:length(pearson_res)) {
      pearson_list <- c(pearson_list, pearson_res[[i]][1])
      # number of samples that are not missing
      nval <- length(which(is.na(data_mt[, i]) == FALSE))
      pvalues_list <- c(pvalues_list, docortest(nval, pearson_res[[i]][[1]]))
    }

    return(list(cormat = pearson_list, complete_pearsonpvalue_mat = pvalues_list))
  }

# Two-sided p-value of a correlation coefficient r with n samples (t test)
docortest <-
  function(n, r) {
    t <- r * sqrt((n - 2) / (1 - r^2))
    pvalue <- 2 * pt(-abs(t), df = n - 2)

    return(pvalue)
  }

# Correlation network of target features (metabolites) with a feature table. The features in
# target.metab.file and sig.metab.file (selected features; NA: all) are matched to the feature table by m/z
# and time. Without a target file, the selected features are compared with all features.
# networktype: "complete" (correlations) or "GGM" (partial correlations). Results are in the folder metabnet.
# Returns the matrix of the correlations.
metabnet <-
  function(feature_table_file, target.metab.file, sig.metab.file, class_labels_file = NA, parentoutput_dir,
           num_replicates = 1, cor.method = "spearman", abs.cor.thresh = 0.4, cor.fdrthresh = 0.05,
           target.mzmatch.diff = 10, target.rtmatch.diff = NA, max.cor.num = 100, feat.filt.thresh = NA,
           summarize.replicates = TRUE, summary.method = "mean", all.missing.thresh = 0.5, group.missing.thresh = 0.7,
           missing.val = 0, networktype = "complete", samplermindex = NA,
           rep.max.missing.thresh = 0.3, summary.na.replacement = "zeros", net_node_colors = c("pink", "skyblue"),
           net_legend = FALSE, netrandseed = 555, normalization.method = c("none"),
           input.intensity.scale = "raw", log2.transform.constant = 1, ...) {
    check_method_packages(
      normalization = normalization.method[1], na.replacement = summary.na.replacement, networktype = networktype[1]
    )
    # restore the working directory and the options at the end
    old_session <- save_session()
    on.exit(restore_session(old_session), add = TRUE)
    options(warn = -1)
    parentoutput_dir <- make_output_dir(parentoutput_dir)
    feature_table_file <- absolute_path(feature_table_file)
    target.metab.file <- absolute_path(target.metab.file)
    sig.metab.file <- absolute_path(sig.metab.file)

    # ---- Preprocessing ----

    data_matrix <- data_preprocess(
      Xmat = NA, Ymat = NA, feature_table_file = feature_table_file, parentoutput_dir = parentoutput_dir,
      class_labels_file = NA, num_replicates = num_replicates, feat.filt.thresh = NA,
      summarize.replicates = summarize.replicates, summary.method = summary.method,
      all.missing.thresh = all.missing.thresh, group.missing.thresh = group.missing.thresh,
      missing.val = missing.val, samplermindex = samplermindex, rep.max.missing.thresh = rep.max.missing.thresh,
      summary.na.replacement = summary.na.replacement, featselmethod = NA,
      normalization.method = normalization.method, input.intensity.scale = input.intensity.scale,
      log2.transform.constant = log2.transform.constant
    )

    data_matrix <- data_matrix$data_matrix_afternorm_scaling

    setwd(parentoutput_dir)

    # selected features
    if (!is_missing(sig.metab.file)) {
      goodfeats <- read.table(sig.metab.file, sep = "\t", header = TRUE)
    } else {
      goodfeats <- data_matrix
    }

    # ---- Network of the target features ----

    if (!is_missing(target.metab.file)) {
      dataA <- read.table(target.metab.file, sep = "\t", header = TRUE)

      dataA <- as.data.frame(dataA)
      outloc <- paste0(parentoutput_dir, "/metabnet", "/")
      dir.create(outloc, showWarnings = FALSE)

      # match the targets to the feature table by m/z (ppm) and time; index.B: rows of the matched features
      print(paste0("Searching for metabolites matching target list"))
      g1 <- getVenn(
        dataA = dataA, name_a = "TargetSet", name_b = "ExperimentalSet", dataB = data_matrix[, c(1:2)],
        mz.thresh = target.mzmatch.diff, time.thresh = target.rtmatch.diff,
        xMSanalyzer.outloc = outloc, alignment.tool = NA
      )

      if (length(g1$common) > 1) {
        # rows of the selected features
        if (!is_missing(sig.metab.file)) {
          com_mzs <- find.Overlapping.mzs(dataA = data_matrix, dataB = goodfeats, mz.thresh = 1, time.thresh = 1, alignment.tool = NA)

          sigfeats.index <- com_mzs$index.A
          print(paste0(length(unique(sigfeats.index)), " selected features"))
        } else {
          sigfeats.index <- NA
        }

        print(paste0(length(unique(g1$common$index.B)), " metabolites matched the target list"))

        print(paste0("Generating targeted network"))

        if (networktype == "complete") {
          targetedan_fdr <- do_cor(data_matrix,
            subindex = sigfeats.index, targetindex = g1$common$index.B, outloc, networkscope = "targeted", cor.method,
            abs.cor.thresh, cor.fdrthresh, max.cor.num, net_node_colors, net_legend, netrandseed
          )
        } else if (networktype == "GGM") {
          targetedan_fdr <- get_partial_cornet(data_matrix, sigfeats.index,
            targeted.index = g1$common$index.B, networkscope = "targeted", cor.method, abs.cor.thresh,
            cor.fdrthresh, outloc = outloc, net_node_colors, net_legend, netrandseed
          )
        } else {
          print("Invalid option. Please use complete or GGM.")
        }
      } else {
        print(paste0("Targeted metabolites were not found."))
      }
    } else {
      # ---- Network of all features ----

      outloc <- paste0(parentoutput_dir, "/metabnet", "/")
      dir.create(outloc, showWarnings = FALSE)
      setwd(outloc)

      # rows of the selected features
      if (!is_missing(sig.metab.file)) {
        com_mzs <- find.Overlapping.mzs(dataA = data_matrix, dataB = goodfeats, mz.thresh = 1, time.thresh = 1, alignment.tool = NA)

        sigfeats.index <- com_mzs$index.A
      } else {
        sigfeats.index <- NA
      }

      if (networktype == "complete") {
        targetedan_fdr <- do_cor(data_matrix,
          subindex = sigfeats.index, targetindex = NA, outloc, networkscope = "global", cor.method, abs.cor.thresh, cor.fdrthresh,
          max.cor.num, net_node_colors, net_legend, netrandseed
        )
      } else if (networktype == "GGM") {
        targetedan_fdr <- get_partial_cornet(data_matrix, sigfeats.index,
          targeted.index = NA, networkscope = "global", cor.method, abs.cor.thresh,
          cor.fdrthresh, outloc = outloc, net_node_colors, net_legend, netrandseed
        )
      } else {
        print("Invalid option")
      }
    }

    print("Processing complete.")
    return(targetedan_fdr)
  }
