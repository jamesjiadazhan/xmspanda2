# Main function: complete analysis with one or several feature selection methods
# Runs diffexp.child() for each feature selection method, writes a log file, combines the
# rankings of the methods (consensus or rank aggregation) and draws the plots of the combined result
diffexp <-
  function(Xmat = NA, Ymat = NA, feature_table_file, parentoutput_dir = NA, class_labels_file, num_replicates = 1,
           summarize.replicates = TRUE, summary.method = "mean", summary.na.replacement = "zeros", missing.val = 0,
           rep.max.missing.thresh = 0.3, all.missing.thresh = 0.1, group.missing.thresh = 0.7,
           input.intensity.scale = "raw", log2transform = FALSE, medcenter = FALSE, znormtransform = FALSE,
           quantile_norm = FALSE, lowess_norm = FALSE, madscaling = FALSE, TIC_norm = FALSE, rangescaling = FALSE,
           mstus = FALSE, paretoscaling = FALSE, sva_norm = FALSE, eigenms_norm = FALSE, vsn_norm = FALSE,
           normalization.method = c(
             "log2transform", "znormtransform", "log2quantilenorm", "lowess_norm", "quantile_norm",
             "rangescaling", "paretoscaling", "mstus", "eigenms_norm", "vsn_norm", "sva_norm", "tic_norm",
             "cubicspline_norm", "mad_norm", "none"
           ),
           rsd.filt.list = 1, pairedanalysis = FALSE, featselmethod = c("limma", "pls"), fdrthresh = 0.05,
           fdrmethod = "BH", cor.method = "spearman", networktype = c("complete", "GGM"), abs.cor.thresh = 0.4,
           cor.fdrthresh = 0.05, kfold = 10, pred.eval.method = "BER", globalcor = TRUE, target.metab.file = NA,
           target.mzmatch.diff = 10, target.rtmatch.diff = NA, max.cor.num = 100, numtrees = 20000,
           analysismode = "classification", net_node_colors = c("green", "red"), net_legend = TRUE,
           network.label.cex = 0.6, svm_kernel = "radial", heatmap.col.opt = "brewer.RdBu",
           manhattanplot.col.opt = c("darkblue", "red3"), hca_type = "two-way", pls_vip_thresh = 2,
           max_varsel = 100, pls_ncomp = 5, pca.stage2.eval = FALSE, scoreplot_legend = TRUE,
           pca.global.eval = TRUE, rocfeatlist = seq(1, 5, 1), rocfeatincrement = TRUE, rocclassifier = "svm",
           foldchangethresh = 1, wgcnarsdthresh = 20, WGCNAmodules = FALSE, optselect = TRUE, max_comp_sel = 2,
           saveRda = FALSE, legendlocation = "topleft", pcacenter = TRUE, pcascale = TRUE, pca.cex.val = 6,
           pca.ellipse = FALSE, ellipse.conf.level = 0.95, pls.permut.count = NA, svm.acc.tolerance = 5,
           limmadecideTests = FALSE, pls.vip.selection = "max", globalclustering = FALSE, plots.res = 600,
           plots.width = 10, plots.height = 8, plots.type = "cairo", output.device.type = "pdf",
           pvalue.thresh = 0.05, pamr.threshold.select.max = FALSE, aggregation.method = "RankAggreg",
           aggregation.max.iter = 1000, mars.gcv.thresh = 10, error.bar = TRUE, cex.plots = 1,
           lme.modeltype = "lme.RI", barplot.xaxis = "Factor1",
           lineplot.lty.option = c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash"),
           match_class_dist = TRUE, timeseries.lineplots = FALSE, alphabetical.order = FALSE,
           kegg_species_code = "hsa", database = "pathway", reference_set = NA, target.data.annot = NA,
           add.pvalues = FALSE, add.jitter = FALSE, fcs.permutation.type = 1, fcs.method = "zscore",
           fcs.min.hits = 2, names_with_mz_time = NA, ylab_text = "Abundance", xlab_text = NA,
           boxplot.type = "ggplot", samplermindex = NA, differential.network.analysis = FALSE,
           degree.centrality.method = "hybrid.DEC", log2.transform.constant = 1, balance.classes = FALSE,
           balance.classes.sizefactor = 10, balance.classes.seed = 1, cv.perm.count = NA,
           multiple.figures.perpanel = FALSE, hca.labRow.value = FALSE, hca.labCol.value = FALSE, alpha.col = 1,
           similarity.matrix = "correlation", outlier.method = c("pcout", "sumtukey", "pcatukey", "MDchisq"),
           removeRda = TRUE,
           color.palette = c(
             "journal", "npg", "nejm", "jco", "lancet", "custom1", "brewer.RdYlBu", "brewer.RdBu",
             "brewer.PuOr", "brewer.PRGn", "brewer.PiYG", "brewer.BrBG", "brewer.Set2", "brewer.Paired",
             "brewer.Dark2", "brewer.YlGnBu", "brewer.YlGn", "brewer.YlOrRd", "brewer.YlOrBr", "brewer.PuBuGn",
             "brewer.PuRd", "brewer.PuBu", "brewer.OrRd", "brewer.GnBu", "brewer.BuPu", "brewer.BuGn",
             "brewer.blues", "black", "grey65", "terrain", "rainbow", "heat", "topo"
           ),
           plot_DiNa_graph = FALSE, limma.contrasts.type = c("contr.sum", "contr.treatment"), hca.cex.legend = 0.7,
           plot.boxplots.raw = FALSE, vcovHC.type = "HC3", ggplot.type1 = TRUE, facet.nrow = 1,
           pairwise.correlation.analysis = FALSE, generate.boxplots = TRUE, pvalue.dist.plot = TRUE, ...) {
    check_method_packages(featselmethod, analysismode, pairedanalysis,
      normalization = c(normalization.method[length(normalization.method) == 1], c("vsn_norm", "sva_norm")[c(isTRUE(vsn_norm), isTRUE(sva_norm))]),
      na.replacement = summary.na.replacement, networktype = networktype[1], similarity.matrix = similarity.matrix[1],
      WGCNAmodules = WGCNAmodules, differential.network = differential.network.analysis, globalclustering = globalclustering,
      balance.classes = balance.classes, pca.diagnostics = pca.stage2.eval
    )

    # leave the working directory, warnings and output of the session as they were
    old_session <- save_session()
    on.exit(restore_session(old_session), add = TRUE)
    options(warn = -1)
    time_start <- Sys.time()
    print("**")
    print("**")

    # ---- Prepare the options ----
    # options with several choices: the first one is used
    modeltype <- get_lme_modeltype(lme.modeltype)
    limma.contrasts.type <- limma.contrasts.type[1]
    outlier.method <- outlier.method[1]
    lineplot.lty.option <- lineplot.lty.option[1]
    networktype <- networktype[1]
    normalization.method <- normalization.method[1]

    # fixed options of diffexp.child()
    num_nodes <- worker_count()
    balance.classes.method <- "ROSE"
    differential.network.analysis.method <- "degree.centrality"
    degree_rank_method <- if (differential.network.analysis == TRUE) "diffrank" else "none"
    feat.filt.thresh <- NA
    feat_weight <- 1
    samplermindex <- NA
    alphacol <- 0.3
    labRow.value <- hca.labRow.value
    labCol.value <- hca.labCol.value

    # all plots use the same colors
    color.palette <- get_study_colors(color.palette, alpha.col)
    boxplot.col.opt <- color.palette
    barplot.col.opt <- color.palette
    sample.col.opt <- color.palette
    lineplot.col.opt <- color.palette
    scatterplot.col.opt <- color.palette
    individualsampleplot.col.opt <- color.palette
    heatmap.col.opt <- gsub(heatmap.col.opt, pattern = "brewer.", replacement = "")

    # input tables given as objects are used instead of files
    if (!is_missing(Xmat)) {
      feature_table_file <- NA
    }
    if (!is_missing(Ymat)) {
      class_labels_file <- NA
    }

    # absolute paths, because the working directory changes during the analysis
    if (is_missing(parentoutput_dir)) {
      parentoutput_dir <- getwd()
    }
    parentoutput_dir <- make_output_dir(parentoutput_dir)
    feature_table_file <- absolute_path(feature_table_file)
    class_labels_file <- absolute_path(class_labels_file)

    # ---- Check the input and prepare the log file ----
    if (input.intensity.scale %in% c("raw", "log2")) {
      print("##################################################################################")
      cat("The order of samples should be the same in the feature table and classlabels files", sep = "\n")
      cat(paste0("Treating input intensities as ", input.intensity.scale, " values"), sep = "\n")
    } else {
      stop("Input intensities should either be at raw or log2 scale")
    }

    # the messages of the analysis are written to this file
    setwd(parentoutput_dir)
    fname <- paste0(parentoutput_dir, "/Log.txt")

    # fold changes can not be calculated from z-scores of log2 values
    if (!is_missing(foldchangethresh) && log2transform == TRUE && znormtransform == TRUE) {
      stop("Both log2transform and znormtransform can not be true if foldchangethresh is not equal to NA.")
    }

    # columns that the class labels file needs for repeated measures
    if (featselmethod[1] %in% c("lm1wayanovarepeat", "spls1wayrepeat", "limma1wayrepeat")) {
      cat(
        "Class labels format should be: Sample ID, Subject, Time. lm1wayanovarepeat is based on the nlme::lme() function with post-hoc Tukey HSD test.",
        sep = "\n"
      )
    } else if (featselmethod[1] %in% c("lm2wayanovarepeat", "spls2wayrepeat", "limma2wayrepeat")) {
      cat(
        "Class labels format should be: Sample ID, Subject, Factor, Time. lm2wayanovarepeat is based on the nlme::lme() funciton with post-hoc Tukey HSD test. ",
        sep = "\n"
      )
    }
    print("##############################Starting processing now################################")
    print(paste0("**Program is running. Please check the logfile for runtime status: ", fname, "**"))

    # save the input parameters
    write_input_parameters(
      c(
        "feature_table_file:", "parentoutput_dir:", "class_labels_file:", "num_replicates:",
        "summarize.replicates:", "summary.method:", "summary.na.replacement:", "rep.max.missing.thresh:",
        "all.missing.thresh:", "group.missing.thresh:", "input.intensity.scale:", "normalization.method:",
        "log2transform:", "medcenter:", "znormtransform:", "quantile_norm:", "TIC_norm:", "lowess_norm:",
        "madscaling:", "rsd.filt.list:", "pairedanalysis:", "featselmethod:", "pvalue.thresh:", "fdrthresh:",
        "fdrmethod:", "cor.method:", "abs.cor.thresh:", "cor.fdrthresh:", "kfold:", "globalcor:",
        "target.metab.file:", "target.mzmatch.diff:", "target.rtmatch.diff:", "max.cor.num:", "missing.val:",
        "networktype:", "samplermindex:", "numtrees:", "analysismode:", "net_node_colors:", "net_legend:",
        "heatmap.col.opt:", "manhattanplot.col.opt:", "boxplot.col.opt:", "barplot.col.opt:", "sample.col.opt:",
        "alphacol:", "pls_vip_thresh:", "alphacol:", "max_varsel:", "pls_ncomp:", "pcacenter:", "pcascale:",
        "pred.eval.method:", "rocfeatlist:", "rocfeatincrement:", "rocclassifier:", "foldchangethresh:",
        "wgcnarsdthresh:", "WGCNAmodules:", "optselect:", "max_comp_sel:", "saveRda:", "pca.cex.val:",
        "pls.permut.count:", "pca.ellipse:", "ellipse.conf.level:", "legendlocation:", "svm.acc.tolerance:",
        "limmadecideTests:", "pls.vip.selection:", "globalclustering:", "plots.res:", "plots.width:",
        "plots.height:", "plots.type:", "output.device.type:", "pamr.threshold.select.max:",
        "aggregation.method:", "mars.gcv.thresh", "error.bar", "timeseries.lineplots", "alphabetical.order",
        "kegg_species_code", "database", "reference_set", "target.data.annot", "add.pvalues", "add.jitter",
        "fcs.permutation.type", "fcs.method", "fcs.min.hits", "names_with_mz_time", "ylab_text", "xlab_text",
        "boxplot.type", "samplermindex", "differential.network.analysis", "degree.centrality.method",
        "log2.transform.constant", "balance.classes", "balance.classes.sizefactor", "balance.classes.seed",
        "cv.perm.count", "multiple.figures.perpanel", "hca.labRow.value", "hca.labCol.value", "alpha.col",
        "similarity.matrix", "outlier.method", "removeRda", "color.palette", "plot_DiNa_graph",
        "limma.contrasts.type", "hca.cex.legend", "differential.network.analysis.method", "plot.boxplots.raw",
        "facet.nrow"
      ),
      file = paste0(parentoutput_dir, "/InputParameters.csv")
    )

    # from here on the messages go to the log file
    sink(fname)
    print(sessionInfo())

    # study design; repeated measures are always analyzed as paired samples
    analysistype <- get_study_design(featselmethod[1])
    if (analysistype %in% c("onewayrepeat", "twowayrepeat")) {
      pairedanalysis <- TRUE
    }

    # ---- Run the analysis for each method ----
    if (length(featselmethod) > 1) {
      if (length(rsd.filt.list) > 1) {
        print("Warning: only one RSD threshold allowed for multiple feature selection methods. Only the first RSD threshold will be used.")
        rsd.filt.list <- rsd.filt.list[1]
      }
      diffexp.res <- new("list")
      consensus_analysis <- TRUE
      ranked_list <- {}
      common_feats <- {}
      pass_method_list <- {}
      for (i in seq_along(featselmethod)) {
        # support vector machine recursive feature elimination needs classes
        if (featselmethod[i] == "rfesvm" && analysismode == "regression") {
          try(dev.off(), silent = TRUE)
          next
        }
        outloc <- paste(parentoutput_dir, featselmethod[i], sep = "/")
        diffexp.res[[i]] <- run_diffexp_child(featselmethod[i])
        if (is(diffexp.res[[i]], "try-error")) {
          print(paste0("Error processing option ", featselmethod[i]))
          print(paste0("Error message: ", diffexp.res[[i]]))
        } else {
          pass_method_list <- c(pass_method_list, i)
        }
        try(unlink(paste0(outloc, "/Rplots.pdf")), silent = TRUE)
      }

      # largest number of features in the results
      n_features <- unlist(lapply(pass_method_list, function(j) nrow(diffexp.res[[j]]$all_metabs)))
      max_num_feats <- max(n_features, 0)
      if (max_num_feats < 1) {
        return("No features selected.")
      }

      # sel_feat_matrix: 1 if a feature (row) was selected by a method (column)
      # ranked_list: names of the features sorted by their rank, one row per method
      sel_feat_matrix <- matrix(0, nrow = max_num_feats, ncol = length(featselmethod))
      ranked_list <- {}
      for (i in seq_along(featselmethod)) {
        consensus_analysis <- case_when(
          is_missing(aggregation.method) ~ FALSE,
          aggregation.method == "none" ~ FALSE,
          aggregation.method == "consensus" ~ TRUE,
          .default = consensus_analysis
        )
        if (length(diffexp.res[[i]]$all_metabs) > 0 && consensus_analysis == TRUE) {
          tvec <- diffexp.res[[i]]$all_metabs$diffexp_rank
          if (length(tvec) < 1) {
            try(dev.off(), silent = TRUE)
            next
          }
          cur_data_res <- diffexp.res[[i]]$all_metabs
          diffexp.res[[i]]$all_metabs <- diffexp.res[[i]]$all_metabs[order(diffexp.res[[i]]$all_metabs$mz), ]
          mz_rt_all <- paste0(diffexp.res[[i]]$all_metabs$mz, "_", diffexp.res[[i]]$all_metabs$time)
          mz_rt_selected <- paste0(diffexp.res[[i]]$diffexp_metabs$mz, "_", diffexp.res[[i]]$diffexp_metabs$time)
          sel_feat_matrix[which(mz_rt_all %in% mz_rt_selected), i] <- 1
          rownames(sel_feat_matrix) <- mz_rt_all
          cur_ranking <- mz_rt_all[sort(tvec, index.return = TRUE)$ix]
          ranked_list <- if (length(ranked_list) > 0) rbind(ranked_list, cur_ranking) else cur_ranking
        }
      }

      # rankings from at least two methods are needed for the aggregation
      if (!is.matrix(ranked_list)) {
        consensus_analysis <- FALSE
      }

      # ---- Combine the results of the methods ----
      if (consensus_analysis == TRUE) {
        print("################")
        print(paste0("Aggregating results from different methods using ", aggregation.method, " aggregation method."))
        print("################")
        if (aggregation.method %in% c("RankAggreg", "RankAggregGA")) {
          if (max_varsel > dim(ranked_list)[2]) {
            max_varsel <- round(dim(ranked_list)[2] * 0.3)
          }

          # "CE": cross-entropy method, "GA": genetic algorithm
          r1 <- RankAggreg(
            x = ranked_list, k = max_varsel, verbose = TRUE, distance = "Spearman",
            method = if (aggregation.method == "RankAggreg") "CE" else "GA", maxIter = aggregation.max.iter
          )
          common_row_index <- which(mz_rt_all %in% r1$top.list)
          common_feats <- cur_data_res[common_row_index, ]
        } else if (length(featselmethod) >= 1) {
          # "consensus": features that were selected by all methods
          check_sel_status <- apply(sel_feat_matrix, 1, sum)
          common_row_index <- which(check_sel_status == length(featselmethod))
          if (length(common_row_index) > 0) {
            common_feats <- cur_data_res[common_row_index, ]
          } else {
            print("No features selected by all methods.")
          }
        }
        cnames_1 <- try(colnames(common_feats), silent = TRUE)
        if (consensus_analysis == FALSE | is(cnames_1, "try-error") | length(common_feats) < 1) {
          print("Skipping aggregation.")
        } else {
          # remove the ranks and all fold change columns except the first
          bad_colind <- grep(tolower(cnames_1), pattern = "rank")
          bad_colind_2 <- grep(tolower(cnames_1), pattern = "fold.change.log2")
          if (length(bad_colind_2) > 1) {
            bad_colind_2 <- bad_colind_2[-c(1)]
          }
          bad_colind <- c(bad_colind, bad_colind_2)
          if (nrow(common_feats) > 0 && length(bad_colind) > 0) {
            common_feats <- common_feats[, -c(bad_colind)]
          }
          common_feats <- unique(common_feats)
          print("Dimension of aggregated feature table of selected features:")
          print(dim(common_feats))
          num_common_feats <- dim(common_feats)[1]
          if (num_common_feats < 1) {
            stop("No common features found.")
          }

          # feature table with the aggregated features: mz, time and the intensities
          mz <- common_feats$mz
          time <- common_feats$time
          Xmat <- cbind(mz, time, common_feats[, -c(1:which(colnames(common_feats) == "time"))])
          rownames(Xmat) <- paste(mz, time, sep = "_")
          if (max_varsel > nrow(Xmat)) {
            max_varsel <- nrow(Xmat)
          }
          Ymat <- diffexp.res[[i]]$classlabels
          input.intensity.scale <- if (log2transform == TRUE) "log2" else "raw"
          outloc <- paste(parentoutput_dir, "AggregatedResults/", sep = "/")
          suppressWarnings(dir.create(outloc, showWarnings = FALSE))
          setwd(outloc)
          dir.create("Tables", showWarnings = FALSE)
          write.table(Xmat, file = "Tables/Aggregated_selected_features.txt", sep = "\t", row.names = FALSE)
          if (nrow(Xmat) > 2) {
            dir.create("Figures", showWarnings = FALSE)

            # ---- Cross-validation with the aggregated features ----
            subdata <- t(Xmat[, -c(1:2)])
            classlabels <- Ymat[, 2]
            classlabels <- as.data.frame(classlabels)

            # accuracy (classification) or mean squared error (regression) of a support vector machine
            svm_performance <- function(x, y) {
              if (analysismode == "classification") {
                model <- try(svm_cv(
                  v = kfold, x = x, y = y, kname = svm_kernel,
                  errortype = pred.eval.method, conflevel = 95, match_class_dist = match_class_dist
                ), silent = TRUE)
                if (is(model, "try-error")) NA else model$avg_acc
              } else {
                model <- try(svm(x = x, y = y[, 1], type = "eps", cross = kfold), silent = TRUE)
                if (is(model, "try-error")) NA else model$tot.MSE
              }
            }
            kfold_acc <- svm_performance(subdata, classlabels)

            # mean of 100 repetitions with shuffled class labels (the labels are not shuffled for regression)
            cl <- start_workers(num_nodes)
            kfold_acc_rand <- workers_lapply(cl, 1:100, function(p1) {
              sample_ind <- sample(1:dim(classlabels)[1], size = dim(classlabels)[1])
              classlabels_rand <- as.data.frame(classlabels[sample_ind, ])
              svm_performance(subdata, if (analysismode == "classification") classlabels_rand else classlabels)
            })
            stop_workers(cl)
            kfold_acc_rand <- mean(unlist(kfold_acc_rand), na.rm = TRUE)
            num_common_feats <- dim(common_feats)[1]
            summary_res <- cbind(num_common_feats, kfold_acc, kfold_acc_rand)
            colnames(summary_res) <- c(
              "Number of selected features after aggregation",
              paste0(pred.eval.method, "-accuracy"),
              paste0(pred.eval.method, " permuted accuracy")
            )
            write.table(summary_res, file = "../Results_summary_aggregated.txt", sep = "\t", row.names = FALSE)

            # ---- Plots of the aggregated features ----
            if (output.device.type == "pdf") {
              pdf("Figures/Aggregatedresults.pdf")
            }
            open_figure("Figures/HCA_aggregated_selectedfeats.png")
            try(get_hca(
              feature_table_file = NA, parentoutput_dir = outloc, class_labels_file = NA, X = Xmat, Y = Ymat,
              heatmap.col.opt = heatmap.col.opt, cor.method = cor.method, is.data.znorm = FALSE,
              analysismode = analysismode,
              sample.col.opt = sample.col.opt, plots.width = plots.width, plots.height = plots.height, plots.res = plots.res,
              plots.type = plots.type, alphacol = 0.3, hca_type = hca_type, newdevice = FALSE,
              input.type = "intensity", mainlab = "", alphabetical.order = alphabetical.order, study.design = analysistype,
              similarity.matrix = similarity.matrix,
              cexRow = cex.plots, cexCol = cex.plots
            ), silent = TRUE)
            close_figure()
            if (analysismode == "classification") {
              # accuracy with the first i features; stops when it is more than 50 below the best accuracy
              best_acc <- 0
              xvec <- {}
              yvec <- {}
              for (i in 2:max_varsel) {
                subdata <- t(Xmat[1:i, -c(1:2)])
                cur_acc <- svm_performance(subdata, classlabels)
                if (!is.na(cur_acc)) {
                  xvec <- c(xvec, i)
                  yvec <- c(yvec, cur_acc)
                  best_acc <- max(best_acc, cur_acc)
                  if (best_acc - cur_acc > 50) {
                    break
                  }
                }
              }
              ylab_text <- case_when(
                pred.eval.method == "CV" ~ "CV accuracy (%)",
                pred.eval.method == "BER" ~ "Balanced accuracy (%)",
                .default = "AUC (%)"
              )
              if (length(yvec) > 0) {
                msg1 <- paste0("k-fold CV classification accuracy based on forward selection of\n aggregated features ordered by ", featselmethod[1])
                open_figure("Figures/kfold_forward_selection_aggregated_selectedfeats.png")
                plot(x = xvec, y = yvec, main = msg1, xlab = "Feature index", ylab = ylab_text, type = "b", col = "brown")
                close_figure()
                cv_mat <- cbind(xvec, yvec)
                colnames(cv_mat) <- c("Feature Index", ylab_text)
                write.table(cv_mat, file = "Tables/aggregated_kfold_cv_mat.txt", sep = "\t")
              }

              # box plots, bar plots and line plots
              open_figure("Figures/Boxplots_aggregated_selectedfeats.png", device = "pdf")
              ylab_text_2 <- case_when(
                znormtransform == TRUE ~ "scale normalized",
                quantile_norm == TRUE ~ "quantile normalized",
                .default = ""
              )
              is_log2 <- log2transform == TRUE || input.intensity.scale == "log2"
              ylab_text <- paste0(if (is_log2) "log2" else "Raw", " intensity ", ylab_text_2)
              par(mfrow = c(1, 1), family = "sans", cex = cex.plots)
              get_boxplots(
                X = Xmat, Y = Ymat, parentoutput_dir = outloc, sample.col.opt = sample.col.opt,
                boxplot.col.opt = boxplot.col.opt, newdevice = FALSE,
                cex.plots = cex.plots, ylabel = ylab_text, alphabetical.order = alphabetical.order,
                boxplot.type = boxplot.type, study.design = analysistype, multiple.figures.perpanel = multiple.figures.perpanel,
                ggplot.type1 = ggplot.type1, facet.nrow = facet.nrow
              )
              close_figure()
              open_figure("Figures/Barplots_aggregated_selectedfeats.pdf", device = "pdf")
              par(mfrow = c(1, 1), family = "sans", cex = cex.plots)
              get_barplots(
                feature_table_file = NA, class_labels_file = NA, X = Xmat, Y = Ymat,
                parentoutput_dir = outloc, newdevice = FALSE, ylabel = ylab_text,
                cex.plots = cex.plots, barplot.col.opt = barplot.col.opt, error.bar = error.bar,
                barplot.xaxis = barplot.xaxis, study.design = analysistype
              )
              close_figure()
              if (pairedanalysis == TRUE || timeseries.lineplots == TRUE) {
                open_figure("Figures/Lineplots_aggregated_selectedfeats.png")
                par(mfrow = c(1, 1), family = "sans", cex = cex.plots)
                classlabels_orig <- read.table(
                  "../Stage2/classlabels_orig.txt",
                  sep = "\t", header = TRUE,
                  stringsAsFactors = FALSE, check.names = FALSE, quote = ""
                )
                classlabels_orig <- classlabels_orig[, -c(1)]
                get_lineplots(
                  X = Xmat, Y = classlabels_orig, feature_table_file = NA, parentoutput_dir = getwd(),
                  class_labels_file = NA, lineplot.col.opt = lineplot.col.opt,
                  alphacol = 0.3, col_vec = NA, pairedanalysis = pairedanalysis,
                  point.cex.val = pca.cex.val, legendlocation = legendlocation,
                  pca.ellipse = pca.ellipse, ellipse.conf.level = ellipse.conf.level,
                  filename = "selected", ylabel = ylab_text, error.bar = error.bar, cex.plots = cex.plots,
                  lineplot.lty.option = lineplot.lty.option, timeseries.lineplots = timeseries.lineplots,
                  study.design = analysistype, multiple.figures.perpanel = multiple.figures.perpanel
                )
              }
              close_figure()
            }
            if (output.device.type == "pdf") {
              try(dev.off(), silent = TRUE)
            }
          }
        }
        aggregated <- list("aggregated.res" = common_feats)
      } else {
        aggregated <- list()
      }
      close_sinks(old_session)
      finish_analysis(time_start, parentoutput_dir, hint = " Please see the ReadMe.txt file for description of output files and folders.")
      return(c(list("individual.featsel.res" = diffexp.res), aggregated))
    } else {
      # a single method
      diffexp.res <- run_diffexp_child(featselmethod)
      close_sinks(old_session)
      finish_analysis(time_start, parentoutput_dir, hint = " Please see the ReadMe.txt file for description of output files and folders.")
      return(diffexp.res)
    }
  }
