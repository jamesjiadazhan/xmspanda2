# Correlation networks

# Correlations of the selected features with all or with target features; tables and network plot
do_cor <-
  function(data_m_fc_withfeats, subindex = NA, targetindex = NA, outloc, networkscope, cor.method, abs.cor.thresh, cor.fdrthresh,
           max.cor.num, net_node_colors, net_legend, netrandseed = 555, num_nodes = 6, networktype = "complete", plots.width = 2000, plots.height = 2000, plots.res = 300, cex.plots = 0.8, newdevice = FALSE) {
    suppressWarnings(dir.create(outloc, showWarnings = FALSE))
    setwd(outloc)
    allsig_pcornetwork <- {}
    cormat <- {}

    suppressWarnings(dir.create("Figures", showWarnings = FALSE))
    suppressWarnings(dir.create("Tables", showWarnings = FALSE))

    allsig_pcornetwork_fdr0.05 <- {}

    allsig_pcornetwork_fdr0.05 <- {}

    if (dim(data_m_fc_withfeats)[1] > 1) {
      if (!is_missing(subindex[1])) {
        goodfeats <- data_m_fc_withfeats[subindex, ]
      } else {
        goodfeats <- data_m_fc_withfeats
      }

      if (!is_missing(targetindex[1])) {
        data_m_fc_withfeats <- data_m_fc_withfeats[targetindex, ]
      } else {
        data_m_fc_withfeats <- data_m_fc_withfeats
      }

      if (!is_missing(subindex[1])) {
        if (length(subindex) >= (nrow(data_m_fc_withfeats) - 2)) {
          data_m_fc_withfeats <- data_m_fc_withfeats
        } else {
          data_m_fc_withfeats <- data_m_fc_withfeats[-subindex, ]
        }
      }
      m1 <- apply(data_m_fc_withfeats[, -c(1:2)], 2, as.numeric)

      rnames <- paste("mzid_", seq(1, dim(data_m_fc_withfeats)[1]), sep = "")

      rownames(m1) <- rnames

      data_mt <- t(m1)
    } else {
      m1 <- as.numeric(data_m_fc_withfeats[, -c(1:2)])

      data_mt <- (m1)

      data_mt <- as.matrix(data_mt)
    }

    goodfeats_inf <- as.data.frame(goodfeats[, c(1:2)])

    goodfeats <- as.data.frame(goodfeats)

    complete_pearsonpvalue_mat <- {}
    complete_pearsonqvalue_mat <- {}
    l1 <- list.files(".")

    cat(paste("Computing ", cor.method, " matrix for correlation analysis between selected and all other features", sep = ""), sep = "\n")

    temp_mat <- rbind(goodfeats[, -c(1:2)], t(data_mt))

    pearson_res <- cor(t(temp_mat), method = cor.method)

    pearson_res <- pearson_res[c(1:dim(goodfeats[, -c(1:2)])[1]), -c(1:dim(goodfeats[, -c(1:2)])[1])]

    num_samp <- dim(data_mt)[1]

    num_samp <- dim(goodfeats[, -c(1:2)])[2]

    pearson_resmat <- {}

    pearson_resvec <- as.vector(pearson_res)

    pearson_pvalue <- lapply(1:length(pearson_resvec), function(x) {
      return(cor_pvalue(pearson_resvec[x], num_samp))
    })

    complete_pearsonpvalue_mat <- unlist(pearson_pvalue)
    dim(complete_pearsonpvalue_mat) <- dim(pearson_res)

    cormat <- pearson_res

    pearson_Res_all <- {}

    cormat <- as.data.frame(cormat)
    cormat <- as.matrix(cormat)

    pearson_Res_all <- {}

    complete_pearsonpvalue_mat <- as.data.frame(complete_pearsonpvalue_mat)
    complete_pearsonpvalue_mat <- as.matrix(complete_pearsonpvalue_mat)

    complete_pearsonpvalue_mat <- t(complete_pearsonpvalue_mat)
    cormat <- t(cormat)

    pearson_Res_all <- {}

    complete_pearsonqvalue_mat <- apply(cormat, 2, function(x) {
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

    complete_pearsonqvalue_mat <- as.data.frame(complete_pearsonqvalue_mat)
    complete_pearsonqvalue_mat <- as.matrix(complete_pearsonqvalue_mat)

    setwd(outloc)

    goodfeats <- as.data.frame(goodfeats)

    colnames(cormat) <- as.character(goodfeats$mz)

    data_m_fc_withfeats <- as.data.frame(data_m_fc_withfeats)

    rownames(cormat) <- as.character(data_m_fc_withfeats$mz)

    cormat <- round(cormat, 2)

    fname <- paste("Tables/cor.matrix_selectedvsallfeatures.txt", sep = "")

    fname <- paste("Tables/cor.matrix.pvalues_selectedvsallfeatures.txt", sep = "")

    complete_pearsonpvalue_mat <- round(complete_pearsonpvalue_mat, 2)

    fname <- paste("Tables/cor.matrix.qvalues_selectedvsallfeatures.txt", sep = "")

    complete_pearsonqvalue_mat <- round(complete_pearsonqvalue_mat, 2)

    nonsig_vs_fdr0.05_pearson_mat_bool <- cormat

    nonsig_vs_fdr0.05_pearson_mat_bool[complete_pearsonqvalue_mat > cor.fdrthresh] <- 0

    cormat_abs <- abs(cormat)

    nonsig_vs_fdr0.05_pearson_mat_bool[cormat_abs < abs.cor.thresh] <- 0

    rm(cormat_abs)

    sum_mat <- apply(nonsig_vs_fdr0.05_pearson_mat_bool, 1, sum)

    bad_index <- which(sum_mat == 0)

    nonsig_vs_fdr0.05_pearson_mat_bool_filt <- nonsig_vs_fdr0.05_pearson_mat_bool

    mz_index <- which(data_m_fc_withfeats$mz %in% goodfeats$mz)

    if (length(bad_index) > 0) {
      nonsig_vs_fdr0.05_pearson_mat_bool_filt <- nonsig_vs_fdr0.05_pearson_mat_bool[-bad_index, ]
    }

    if (length(mz_index) == length(data_m_fc_withfeats$mz)) {
      nonsig_vs_fdr0.05_pearson_mat_bool_filt[lower.tri(nonsig_vs_fdr0.05_pearson_mat_bool_filt) == TRUE] <- 0
      diag(nonsig_vs_fdr0.05_pearson_mat_bool_filt) <- 0
    } else {
      mz_index <- which(data_m_fc_withfeats$mz %in% goodfeats$mz)

      if (length(mz_index) > 0) {
        nonsig_vs_fdr0.05_pearson_mat_bool_filt <- nonsig_vs_fdr0.05_pearson_mat_bool_filt[-mz_index, ]
      }
    }

    nonsig_vs_fdr0.05_pearson_mat_bool_filt <- unique(nonsig_vs_fdr0.05_pearson_mat_bool_filt)

    if (length(nonsig_vs_fdr0.05_pearson_mat_bool_filt) > 0) {
      nonsig_vs_fdr0.05_pearson_mat_bool_filt_1 <- as.data.frame(nonsig_vs_fdr0.05_pearson_mat_bool_filt)

      if (length(nonsig_vs_fdr0.05_pearson_mat_bool_filt) > dim(nonsig_vs_fdr0.05_pearson_mat_bool_filt_1)[1] && (length(nonsig_vs_fdr0.05_pearson_mat_bool_filt) > 1)) {
        check_cor <- apply(abs(nonsig_vs_fdr0.05_pearson_mat_bool_filt), 1, function(x) {
          max(x, na.rm = TRUE)
        })

        nonsig_vs_fdr0.05_pearson_mat_bool_filt <- nonsig_vs_fdr0.05_pearson_mat_bool_filt[order(check_cor, decreasing = TRUE), ]

        nonsig_vs_fdr0.05_pearson_mat_bool_filt <- na.omit(nonsig_vs_fdr0.05_pearson_mat_bool_filt)
        fname <- paste("Tables/cor.matrix_selectedvsallfeaturescorthresh", abs.cor.thresh, networkscope, "_mzlabels.txt", sep = "")

        write.table(nonsig_vs_fdr0.05_pearson_mat_bool_filt, file = fname, sep = "\t", row.names = TRUE)

        mz_rnames <- rownames(nonsig_vs_fdr0.05_pearson_mat_bool_filt)
        mz_cnames <- colnames(nonsig_vs_fdr0.05_pearson_mat_bool_filt)

        circos_format <- abs(nonsig_vs_fdr0.05_pearson_mat_bool_filt)

        circos_format <- cbind(mz_rnames, circos_format)

        rnames <- mz_rnames
        cnames <- mz_cnames

        cnames <- seq(1, length(cnames))
        rnames <- seq(1, length(rnames))

        id_mapping_mat <- cbind(rnames, mz_rnames)

        if (length(nonsig_vs_fdr0.05_pearson_mat_bool_filt) > 0) {
          if (nrow(nonsig_vs_fdr0.05_pearson_mat_bool_filt) > 0) {
            colnames(nonsig_vs_fdr0.05_pearson_mat_bool_filt) <- paste("Y", cnames, sep = "")
            rownames(nonsig_vs_fdr0.05_pearson_mat_bool_filt) <- paste("X", rnames, sep = "")

            fname <- paste("Tables/cor.matrix_selectedvsallfeaturescorthresh", abs.cor.thresh, networkscope, "_rowcolnumlabels.txt", sep = "")

            write.table(nonsig_vs_fdr0.05_pearson_mat_bool_filt, file = fname, sep = "\t", row.names = TRUE)
          } else {
            stop("No correlations found.")
          }
        } else {
          stop("No correlations found.")
        }
        circos_format <- abs(nonsig_vs_fdr0.05_pearson_mat_bool_filt)

        circos_format <- cbind(rnames, circos_format)

        fname <- paste("Tables/significant_correlations_", networkscope, "CIRCOSformat_rowcolnumlabels.txt", sep = "")

        if (length(which(check_cor >= abs.cor.thresh)) > 0) {
          if (!is_missing(max.cor.num)) {
            if (max.cor.num > dim(nonsig_vs_fdr0.05_pearson_mat_bool_filt)[1]) {
              max.cor.num <- dim(nonsig_vs_fdr0.05_pearson_mat_bool_filt)[1]
            }
            nonsig_vs_fdr0.05_pearson_mat_bool_filt <- nonsig_vs_fdr0.05_pearson_mat_bool_filt[1:max.cor.num, ]

            mz_rnames <- mz_rnames[1:max.cor.num]
            rnames <- rnames[1:max.cor.num]
          }

          if (newdevice == TRUE) {
            pdfname <- paste("Figures/Level2_networkplot_selectedvsall", networkscope, "corthresh", abs.cor.thresh, ".pdf", sep = "")
            pdf(pdfname)
          }

          dup_ind <- which(duplicated(rnames) == TRUE)
          if (length(dup_ind) > 0) {
            nonsig_vs_fdr0.05_pearson_mat_bool_filt_1 <- nonsig_vs_fdr0.05_pearson_mat_bool_filt[-which(duplicated(rnames) == TRUE), ]
            rnames <- rnames[-which(duplicated(rnames) == TRUE)]
            mz_rnames <- mz_rnames[-which(duplicated(rnames) == TRUE)]
          } else {
            nonsig_vs_fdr0.05_pearson_mat_bool_filt_1 <- nonsig_vs_fdr0.05_pearson_mat_bool_filt
          }

          dup_indB <- which(duplicated(cnames) == TRUE)
          if (length(dup_indB) > 0) {
            nonsig_vs_fdr0.05_pearson_mat_bool_filt_1 <- nonsig_vs_fdr0.05_pearson_mat_bool_filt_1[, -which(duplicated(cnames) == TRUE)]
            cnames <- cnames[-which(duplicated(cnames) == TRUE)]
            mz_cnames <- mz_cnames[-which(duplicated(cnames) == TRUE)]
          }

          set.seed(netrandseed)

          net_result <- plot_association_network(
            cap_correlations(nonsig_vs_fdr0.05_pearson_mat_bool_filt_1),
            cutoff = abs.cor.thresh, color.node = net_node_colors,
            shape.node = c("rectangle", "circle"),
            color.edge = c("red", "blue"), cex.node.name = 0.3
          )

          cytoscape_fname <- paste("Figures/Networkplot_selectedvsallfeatures", networkscope, "corthresh", abs.cor.thresh, ".gml", sep = "")
          write_graph(net_result$gR, file = cytoscape_fname, format = "gml")

          if (net_legend == TRUE) {
            (legend("bottomright", c("Selected features", "Other features"), pch = c(22, 19), col = net_node_colors, cex = cex.plots, title = "Legend:"))
          }

          if (newdevice == TRUE) {
            try(dev.off(), silent = TRUE)
          }
        } else {
          if (networkscope == "all") {
            print(paste("Metabolome-wide correlation network can not be generated as the correlation threshold criteria is not met.", sep = ""))
          } else {
            print(paste("Targeted correlation network can not be generated as the correlation threshold criteria is not met.", sep = ""))
          }
        }
      }
    } else {
      if (length(nonsig_vs_fdr0.05_pearson_mat_bool_filt) == dim(goodfeats)[1]) {
        rnames <- rownames(nonsig_vs_fdr0.05_pearson_mat_bool)
        rnames1 <- rnames[-bad_index]
        nonsig_vs_fdr0.05_pearson_mat_bool_filt <- as.matrix(nonsig_vs_fdr0.05_pearson_mat_bool_filt)
        nonsig_vs_fdr0.05_pearson_mat_bool_filt <- t(nonsig_vs_fdr0.05_pearson_mat_bool_filt)
        rownames(nonsig_vs_fdr0.05_pearson_mat_bool_filt) <- as.character(rnames1)
        check_cor <- max(abs(nonsig_vs_fdr0.05_pearson_mat_bool_filt))

        fname <- paste("Tables/cor.matrix_selectedvsallfeaturescorthresh", abs.cor.thresh, networktype, "_mzlabels.txt", sep = "")

        write.table(nonsig_vs_fdr0.05_pearson_mat_bool_filt, file = fname, sep = "\t", row.names = TRUE)

        fname <- paste("Tables/significant_correlations_", networktype, "CIRCOSformat_mzlabels.txt", sep = "")

        mz_rnames <- rownames(nonsig_vs_fdr0.05_pearson_mat_bool_filt)
        mz_cnames <- colnames(nonsig_vs_fdr0.05_pearson_mat_bool_filt)

        circos_format <- abs(nonsig_vs_fdr0.05_pearson_mat_bool_filt)

        circos_format <- cbind(rnames, circos_format)

        rnames <- mz_rnames
        cnames <- mz_cnames

        cnames <- seq(1, length(cnames))
        rnames <- seq(1, length(rnames))

        id_mapping_mat <- cbind(rnames, mz_rnames)

        colnames(nonsig_vs_fdr0.05_pearson_mat_bool_filt) <- paste("Y", cnames, sep = "")
        rownames(nonsig_vs_fdr0.05_pearson_mat_bool_filt) <- paste("X", rnames, sep = "")

        fname <- paste("Tables/significant_correlations_", networktype, "CIRCOS_format_rowcolnumlabels.txt", sep = "")

        circos_format <- abs(nonsig_vs_fdr0.05_pearson_mat_bool_filt)

        circos_format <- cbind(rnames, circos_format)

        fname <- paste("Tables/cor.matrix_selectedvsallfeaturescorthresh", abs.cor.thresh, networktype, "rowcolnumlabels.txt", sep = "")

        write.table(nonsig_vs_fdr0.05_pearson_mat_bool_filt, file = fname, sep = "\t", row.names = TRUE)
      } else {
        cat("No significant correlations found.", sep = "\n")
      }
    }

    return(nonsig_vs_fdr0.05_pearson_mat_bool_filt)
  }

# Partial correlation network (optional packages corpcor and GeneNet)
get_partial_cornet <-
  function(data_m_fc_withfeats, sigfeats.index = NA, targeted.index = NA, networkscope = "global", cor.method = "spearman", abs.cor.thresh = 0.4,
           cor.fdrthresh = 0.2, outloc, net_node_colors, net_legend = FALSE, netrandseed = 555, pcor.method = "pcor.shrink", newdevice = FALSE) {
    check_installed(c("corpcor", "GeneNet"))
    setwd(outloc)
    l1 <- list.files(".")

    data_m_fc_withfeats <- as.data.frame(data_m_fc_withfeats)

    metab_names <- paste(data_m_fc_withfeats$mz, data_m_fc_withfeats$time, sep = "_")

    if (pcor.method == "cor2pcor") {
      cormat <- get_full_cormat(data_m_fc_withfeats, cor.method = cor.method)

      fname <- paste("complete_correlation_matrix.txt", sep = "")

      cormat <- round(cormat, 2)

      p1 <- corpcor::cor2pcor(cormat)
    } else {
      p1 <- suppressWarnings(corpcor::pcor.shrink(t(data_m_fc_withfeats[, -c(1:2)]), verbose = FALSE))

      p1 <- replace(p1, which(p1 > 1), 1)
      p1 <- replace(p1, which(p1 < (-1)), -1)
    }
    colnames(p1) <- as.character(metab_names)
    rownames(p1) <- as.character(metab_names)

    suppressWarnings(dir.create("Tables", showWarnings = FALSE))
    p1 <- round(p1, 2)
    write.table(p1, file = "Tables/partial_cor.txt", sep = "\t", row.names = TRUE)

    colnames(p1) <- as.character(metab_names)
    rownames(p1) <- as.character(metab_names)

    if (!is_missing(targeted.index[1])) {
      networkscope <- "targeted"
    }

    # only raw p-values
    if (is_missing(cor.fdrthresh)) {
      fname <- paste("net3_corpval", cor.fdrthresh, ".Rda", sep = "")

      edge.list <- GeneNet::network.test.edges(p1, fdr = FALSE, verbose = FALSE, plot = FALSE)

      net <- GeneNet::extract.network(edge.list, cutoff.ggm = 0.80, verbose = FALSE)

      net2 <- net[order(net$node1), ]

      net3 <- net2[, c(2, 3, 1, 4)]

      netcormat <- matrix(data = 0, nrow = dim(p1)[2], ncol = dim(p1)[2])
      colnames(netcormat) <- colnames(p1)
      rownames(netcormat) <- rownames(p1)

      for (i in 1:(dim(net3)[1])) {
        r <- net3$node1[i]
        c <- net3$node2[i]
        p <- net3$pcor[i]

        netcormat[r, c] <- p
        netcormat[c, r] <- p
      }
      diag(netcormat) <- 1
      if (is_missing(targeted.index[1])) {
        targeted.index <- seq(1, dim(netcormat)[2])
      }

      if (!is_missing(sigfeats.index[1])) {
        netcormat <- netcormat[c(sigfeats.index), c(targeted.index)]
      } else {
        netcormat <- netcormat[, c(targeted.index)]
      }
    } else {
      if (cor.fdrthresh != (-1) | (is_missing(cor.fdrthresh))) {
        fname <- paste("net3_corpval", cor.fdrthresh, ".Rda", sep = "")

        edge.list <- GeneNet::network.test.edges(p1, fdr = TRUE, verbose = FALSE, plot = FALSE)

        net <- GeneNet::extract.network(edge.list, method.ggm = "qval", cutoff.ggm = (1 - cor.fdrthresh), verbose = FALSE)

        net2 <- net[order(net$node1), ]

        net3 <- net2[, c(2, 3, 1, 4, 5)]

        netcormat <- matrix(data = 0, nrow = dim(p1)[2], ncol = dim(p1)[2])
        colnames(netcormat) <- colnames(p1)
        rownames(netcormat) <- rownames(p1)

        for (i in 1:(dim(net3)[1])) {
          netcormat[net3$node1[i], net3$node2[i]] <- net3$pcor[i]
          netcormat[net3$node2[i], net3$node1[i]] <- net3$pcor[i]
        }
        diag(netcormat) <- 1
        if (is_missing(targeted.index)) {
          targeted.index <- seq(1, dim(netcormat)[2])
        }
        if (!is_missing(sigfeats.index)) {
          netcormat <- netcormat[c(sigfeats.index), c(targeted.index)]
        } else {
          netcormat <- netcormat[, c(targeted.index)]
        }
      } else {
        if (!is_missing(sigfeats.index)) {
          netcormat <- p1[c(sigfeats.index), c(targeted.index)]
        } else {
          netcormat <- p1[, c(targeted.index)]
        }
      }
    }

    if (length(sigfeats.index) < dim(data_m_fc_withfeats)[1]) {
      dir.create("Tables", showWarnings = FALSE)
      dir.create("Figures", showWarnings = FALSE)
      fname <- paste("Tables/significant_correlations_for_network.txt", sep = "")

      write.table(netcormat, file = fname, sep = "\t", row.names = TRUE)

      net_fname <- paste("Figures/partial_corsig", cor.fdrthresh, "network.tiff", sep = "")

      max_cor_check <- max(abs(netcormat), na.rm = TRUE, warnings = FALSE)

      if (max_cor_check >= abs.cor.thresh) {
        netcormat <- t(netcormat)
        colnames(netcormat) <- paste("Y", seq(1, dim(netcormat)[2]), sep = "")
        rownames(netcormat) <- paste("X", seq(1, dim(netcormat)[1]), sep = "")

        if (newdevice == TRUE) {
          pdf(net_fname, width = 8, height = 10)
        }
        par_rows <- 1
        par(mfrow = c(par_rows, 1))
        set.seed(netrandseed)
        net_result <- plot_association_network(
          cap_correlations(netcormat),
          cutoff = abs.cor.thresh, color.node = net_node_colors,
          shape.node = c("rectangle", "circle"),
          color.edge = c("red", "blue"), cex.node.name = 0.6
        )

        if (net_legend == TRUE) {
          (legend("bottomright", c("Row #", "Colum #"), pch = c(22, 19), col = net_node_colors, cex = 0.8, title = "Network matrix values:"))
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
    net4 <- netcormat

    return(net4)
  }

# Correlation matrix of all features
get_full_cormat <-
  function(data_m_fc_withfeats, targeted.index = NA, cor.method = "spearman", write.files = TRUE) {
    Sys.sleep(0.2)

    allsig_pcornetwork <- {}
    cormat <- {}

    allsig_pcornetwork_fdr0.05 <- {}

    metab_names <- paste(data_m_fc_withfeats$mz, data_m_fc_withfeats$time, sep = "_")
    rnames <- paste("mzid_", seq(1, dim(data_m_fc_withfeats)[1]), sep = "")

    if (dim(data_m_fc_withfeats)[1] > 1) {
      m1 <- apply(data_m_fc_withfeats[, -c(1:2)], 2, as.numeric)

      rownames(m1) <- rnames

      data_mt <- t(m1)
    } else {
      m1 <- as.numeric(data_m_fc_withfeats[, -c(1:2)])

      data_mt <- (m1)
    }
    data_mt <- as.matrix((data_mt))

    print(paste("Computing ", cor.method, " correlation matrix", sep = ""))
    cormat <- cor(data_mt, use = "pairwise.complete.obs", method = cor.method)
    colnames(cormat) <- as.character(metab_names)
    rownames(cormat) <- as.character(metab_names)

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
    pearson_Res_all <- {}

    cormat <- round(cormat, 2)

    complete_pearsonpvalue_mat <- as.data.frame(complete_pearsonpvalue_mat)

    complete_pearsonpvalue_mat <- round(complete_pearsonpvalue_mat, 2)

    if (write.files == TRUE) {
      write.table(cormat, file = "correlationmatrix.txt", sep = "\t", row.names = TRUE)

      write.table(complete_pearsonpvalue_mat, file = "pvalue_matrix.txt", sep = "\t", row.names = TRUE)

      if (!is_missing(targeted.index)) {
        cormat <- cormat[targeted.index, ]
        complete_pearsonpvalue_mat <- complete_pearsonpvalue_mat[targeted.index, ]

        write.table(cormat, file = "targetcorrelationmatrix.txt", sep = "\t", row.names = TRUE)
        write.table(complete_pearsonpvalue_mat, file = "targetpvalue_matrix.txt", sep = "\t", row.names = TRUE)
      }
    }

    return(cormat)
  }

# Correlation of one feature with all others
getCorchild <-
  function(cur_mzdata, data_mt, cor.method) {
    pearson_res <- lapply(1:dim(data_mt)[2], function(j) {
      return(cor(as.numeric(cur_mzdata), data_mt[, j], method = cor.method, use = "pairwise.complete.obs"))
    })

    pvalues_list <- {}
    pearson_resmat <- {}
    pearson_list <- {}

    for (i in 1:length(pearson_res))
    {
      pearson_list <- c(pearson_list, pearson_res[[i]][1])
      nval <- length(which(is.na(data_mt[, i]) == FALSE))

      pvalues_list <- c(pvalues_list, docortest(nval, pearson_res[[i]][[1]]))
    }

    return(list(cormat = pearson_list, complete_pearsonpvalue_mat = pvalues_list))
  }

# p-value of a correlation coefficient
docortest <-
  function(n, r) {
    t <- r * sqrt((n - 2) / (1 - r^2))
    pvalue <- 2 * pt(-abs(t), df = n - 2)

    return(pvalue)
  }

# Correlation network of target features (metabolites) with a feature table
metabnet <-
  function(feature_table_file, target.metab.file, sig.metab.file, class_labels_file = NA, parentoutput_dir, num_replicates = 1, cor.method = "spearman", abs.cor.thresh = 0.4, cor.fdrthresh = 0.05,
           target.mzmatch.diff = 10, target.rtmatch.diff = NA, max.cor.num = 100, feat.filt.thresh = NA, summarize.replicates = TRUE, summary.method = "mean", all.missing.thresh = 0.5, group.missing.thresh = 0.7,
           missing.val = 0, networktype = "complete", samplermindex = NA,
           rep.max.missing.thresh = 0.3, summary.na.replacement = "zeros", net_node_colors = c("pink", "skyblue"), net_legend = FALSE, netrandseed = 555, normalization.method = c("none"),
           input.intensity.scale = "raw", log2.transform.constant = 1, ...) {
    check_method_packages(
      normalization = normalization.method[1], na.replacement = summary.na.replacement, networktype = networktype[1]
    )
    old_session <- save_session()
    on.exit(restore_session(old_session), add = TRUE)
    options(warn = -1)
    parentoutput_dir <- make_output_dir(parentoutput_dir)
    feature_table_file <- absolute_path(feature_table_file)
    target.metab.file <- absolute_path(target.metab.file)
    sig.metab.file <- absolute_path(sig.metab.file)

    data_matrix <- data_preprocess(
      Xmat = NA, Ymat = NA, feature_table_file = feature_table_file, parentoutput_dir = parentoutput_dir, class_labels_file = NA, num_replicates = num_replicates, feat.filt.thresh = NA,
      summarize.replicates = summarize.replicates, summary.method = summary.method,
      all.missing.thresh = all.missing.thresh, group.missing.thresh = group.missing.thresh,
      missing.val = missing.val, samplermindex = samplermindex, rep.max.missing.thresh = rep.max.missing.thresh, summary.na.replacement = summary.na.replacement, featselmethod = NA,
      normalization.method = normalization.method, input.intensity.scale = input.intensity.scale, log2.transform.constant = log2.transform.constant
    )

    data_matrix <- data_matrix$data_matrix_afternorm_scaling

    setwd(parentoutput_dir)

    data_m <- data_matrix[, -c(1:2)]

    if (!is_missing(sig.metab.file)) {
      goodfeats <- read.table(sig.metab.file, sep = "\t", header = TRUE)
    } else {
      goodfeats <- data_matrix
    }

    if (!is_missing(target.metab.file)) {
      dataA <- read.table(target.metab.file, sep = "\t", header = TRUE)

      dataA <- as.data.frame(dataA)
      outloc <- paste(parentoutput_dir, "/metabnet", "/", sep = "")
      dir.create(outloc, showWarnings = FALSE)
      print(paste("Searching for metabolites matching target list", sep = ""))

      g1 <- getVenn(
        dataA = dataA, name_a = "TargetSet", name_b = "ExperimentalSet", dataB = data_matrix[, c(1:2)], mz.thresh = target.mzmatch.diff, time.thresh = target.rtmatch.diff,
        xMSanalyzer.outloc = outloc, alignment.tool = NA
      )

      if (length(g1$common) > 1) {
        if (!is_missing(sig.metab.file)) {
          com_mzs <- find.Overlapping.mzs(dataA = data_matrix, dataB = goodfeats, mz.thresh = 1, time.thresh = 1, alignment.tool = NA)

          sigfeats.index <- com_mzs$index.A
          print(paste(length(unique(sigfeats.index)), " selected features", sep = ""))
        } else {
          sigfeats.index <- NA
        }

        print(paste(length(unique(g1$common$index.B)), " metabolites matched the target list", sep = ""))

        print(paste("Generating targeted network", sep = ""))

        if (networktype == "complete") {
          targetedan_fdr <- do_cor(data_matrix,
            subindex = sigfeats.index, targetindex = g1$common$index.B, outloc, networkscope = "targeted", cor.method,
            abs.cor.thresh, cor.fdrthresh, max.cor.num, net_node_colors, net_legend, netrandseed
          )
        } else {
          if (networktype == "GGM") {
            targetedan_fdr <- get_partial_cornet(data_matrix, sigfeats.index,
              targeted.index = g1$common$index.B, networkscope = "targeted", cor.method, abs.cor.thresh,
              cor.fdrthresh, outloc = outloc, net_node_colors, net_legend, netrandseed
            )
          } else {
            print("Invalid option. Please use complete or GGM.")
          }
        }
      } else {
        print(paste("Targeted metabolites were not found.", sep = ""))
      }
    } else {
      outloc <- paste(parentoutput_dir, "/metabnet", "/", sep = "")
      dir.create(outloc, showWarnings = FALSE)
      setwd(outloc)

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
      } else {
        if (networktype == "GGM") {
          targetedan_fdr <- get_partial_cornet(data_matrix, sigfeats.index,
            targeted.index = NA, networkscope = "global", cor.method, abs.cor.thresh,
            cor.fdrthresh, outloc = outloc, net_node_colors, net_legend, netrandseed
          )
        } else {
          print("Invalid option")
        }
      }
    }

    print("Processing complete.")
    return(targetedan_fdr)
  }
