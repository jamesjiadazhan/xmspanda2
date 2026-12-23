# Main function with fewer arguments

# Same analysis as diffexp() with defaults for most options
diffexp.lite <-
  function(Xmat = NA, Ymat = NA, outloc = NA,
           summary.na.replacement = "halffeaturemin", missing.val = 0,
           all.missing.thresh = 0.1, group.missing.thresh = 0.8,
           input.intensity.scale = "raw",
           normalization.method = c(
             "log2transform", "znormtransform", "lowess_norm", "log2quantilenorm", "quantile_norm", "rangescaling",
             "paretoscaling", "mstus", "eigenms_norm", "vsn_norm", "sva_norm", "tic_norm", "cubicspline_norm", "mad_norm", "none"
           ),
           rsd.filt.list = 1,
           pca.global.eval = TRUE,
           pairedanalysis = FALSE, featselmethod = c("limma"),
           pvalue.thresh = 0.05, fdrthresh = 0.05, fdrmethod = "BH",
           foldchangethresh = 0,
           analysismode = "classification",
           pls_vip_thresh = 2, optselect = TRUE, max_comp_sel = 2,
           hca_type = "two-way",
           timeseries.lineplots = FALSE, alphabetical.order = FALSE,
           ylab_text = "Abundance", boxplot.type = "ggplot",
           color.palette = c(
             "journal", "npg", "nejm", "jco", "lancet", "custom1", "brewer.RdYlBu", "brewer.RdBu", "brewer.PuOr", "brewer.PRGn", "brewer.PiYG", "brewer.BrBG",
             "brewer.Set2", "brewer.Paired", "brewer.Dark2", "brewer.YlGnBu", "brewer.YlGn", "brewer.YlOrRd", "brewer.YlOrBr", "brewer.PuBuGn",
             "brewer.PuRd", "brewer.PuBu",
             "brewer.OrRd", "brewer.GnBu", "brewer.BuPu", "brewer.BuGn", "brewer.blues", "black", "grey65", "terrain", "rainbow", "heat", "topo"
           ),
           generate.boxplots = TRUE,
           hca.cex.legend = 0.7, lme.modeltype = "lme.RI", globalcor = FALSE, abs.cor.thresh = 0.4, cor.fdrthresh = NA, net_legend = TRUE, evaluate.classification.accuracy = FALSE,
           limma.contrasts.type = c("contr.sum", "contr.treatment"), limmadecideTests = FALSE, cex.plots = 0.9, parentoutput_dir = NA, hca.labRow.value = TRUE, hca.labCol.value = TRUE,
           vcovHC.type = c("HC0", "HC3"), ...) {
    check_method_packages(featselmethod, analysismode, pairedanalysis,
      normalization = normalization.method[length(normalization.method) == 1], na.replacement = summary.na.replacement
    )
    old_session <- save_session()
    on.exit(restore_session(old_session), add = TRUE)
    options(warn = -1)
    time_start <- Sys.time()

    if (!is_missing(evaluate.classification.accuracy)) {
      if (evaluate.classification.accuracy == TRUE) {
        rocclassifier <- "svm"
      } else {
        rocclassifier <- NA
      }
    } else {
      rocclassifier <- NA
    }

    if (is_missing(outloc)) {
      if (!is_missing(parentoutput_dir)) {
        outloc <- parentoutput_dir
      }
    }
    outloc <- make_output_dir(outloc)
    setwd(outloc)

    if (globalcor == TRUE) {
    }
    if (!is_missing(rocclassifier)) {
    }
    num_nodes <- worker_count()

    if (length(which(featselmethod %in% c("limma", "limma1way", "limma2way", "limma2wayrepeat", "limma1wayrepeat"))) > 0) {
    } else {
      if (length(which(featselmethod %in% c("pls", "spls", "spls2way", "spls2wayrepeat", "spls1wayrepeat", "o1pls", "o2pls"))) > 0) {
      } else {
        if (length(which(featselmethod %in% c("lm1wayanova", "lm2wayanova", "lm2wayanovarepeat", "lm1wayanovarepeat", "lm1wayrepeat"))) > 0) {
        } else {
          if (length(which(featselmethod %in% c("RF", "rf"))) > 0) {
          } else {
            if (length(which(featselmethod %in% c("svmrfe", "rfesvm"))) > 0) {
            } else {
              if (length(which(featselmethod %in% c("pamr"))) > 0) {
              } else {
                if (length(which(featselmethod %in% c("MARS"))) > 0) {
                }
              }
            }
          }
        }
      }
    }

    pvalue.dist.plot <- FALSE
    lme.modeltype <- lme.modeltype[1]

    if (lme.modeltype == "RI") {
      lme.modeltype <- "lme.RI"
    } else {
      if (lme.modeltype == "RIRS") {
        lme.modeltype <- "lme.RIRS"
      }
    }
    kfold <- 10
    output.device.type <- "png"
    feature_table_file <- NA
    parentoutput_dir <- outloc
    class_labels_file <- NA
    num_replicates <- 1
    summarize.replicates <- TRUE
    summary.method <- "mean"
    rep.max.missing.thresh <- 0.3

    log2transform <- FALSE
    medcenter <- FALSE
    znormtransform <- FALSE
    quantile_norm <- FALSE
    lowess_norm <- FALSE
    madscaling <- FALSE
    TIC_norm <- FALSE
    rangescaling <- FALSE
    mstus <- FALSE
    paretoscaling <- FALSE
    sva_norm <- FALSE
    eigenms_norm <- FALSE
    vsn_norm <- FALSE
    normalization.method <- normalization.method[1]
    cor.method <- "spearman"
    networktype <- c("complete", "GGM")

    pred.eval.method <- "BER"

    target.metab.file <- NA
    target.mzmatch.diff <- 10
    target.rtmatch.diff <- NA
    max.cor.num <- 100
    numtrees <- 20000

    net_node_colors <- c("green", "red")

    network.label.cex <- 0.6
    svm_kernel <- "radial"

    pca.stage2.eval <- FALSE
    scoreplot_legend <- TRUE

    rocfeatlist <- seq(1, 5, 1)
    rocfeatincrement <- TRUE

    wgcnarsdthresh <- 20
    WGCNAmodules <- FALSE

    max_varsel <- 100
    pls_ncomp <- 5

    saveRda <- FALSE
    legendlocation <- "topleft"
    pcacenter <- TRUE
    pcascale <- TRUE
    pca.cex.val <- 6

    pca.ellipse <- FALSE
    ellipse.conf.level <- 0.95
    pls.permut.count <- NA
    svm.acc.tolerance <- 5

    pls.vip.selection <- "max"
    globalclustering <- FALSE

    plots.res <- 600
    plots.width <- 10
    plots.height <- 8
    plots.type <- "cairo"
    xlab_text <- NA

    pamr.threshold.select.max <- FALSE
    aggregation.method <- "RankAggreg"
    aggregation.max.iter <- 1000
    mars.gcv.thresh <- 10

    error.bar <- TRUE

    barplot.xaxis <- "Factor1"
    lineplot.lty.option <- c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash")
    match_class_dist <- TRUE

    kegg_species_code <- "hsa"
    database <- "pathway"
    reference_set <- NA
    target.data.annot <- NA
    add.pvalues <- FALSE
    add.jitter <- FALSE
    fcs.permutation.type <- 1
    fcs.method <- "zscore"
    fcs.min.hits <- 2
    names_with_mz_time <- NA

    samplermindex <- NA
    differential.network.analysis <- FALSE
    degree.centrality.method <- "hybrid.DEC"
    log2.transform.constant <- 1
    balance.classes <- FALSE
    balance.classes.sizefactor <- 10
    balance.classes.seed <- 1
    cv.perm.count <- NA
    multiple.figures.perpanel <- FALSE

    heatmap.col.opt <- "brewer.RdBu"
    manhattanplot.col.opt <- c("red3", "darkblue")

    modeltype <- lme.modeltype[1]
    balance.classes.method <- "ROSE"

    alpha.col <- 1
    similarity.matrix <- "correlation"
    outlier.method <- NA
    removeRda <- TRUE

    plot_DiNa_graph <- FALSE

    plot.boxplots.raw <- FALSE
    vcovHC.type <- vcovHC.type[1]
    ggplot.type1 <- TRUE
    facet.nrow <- 1
    pairwise.correlation.analysis <- globalcor

    match_col.opt <- match(color.palette, c(
      "journal", "npg", "nejm", "jco", "lancet", "custom1", "brewer.RdYlBu", "brewer.RdBu", "brewer.PuOr", "brewer.PRGn", "brewer.PiYG", "brewer.BrBG",
      "brewer.Set2", "brewer.Paired", "brewer.Dark2", "brewer.YlGnBu", "brewer.YlGn", "brewer.YlOrRd", "brewer.YlOrBr", "brewer.PuBuGn",
      "brewer.PuRd", "brewer.PuBu",
      "brewer.OrRd", "brewer.GnBu", "brewer.BuPu", "brewer.BuGn", "brewer.blues", "black", "grey65", "terrain", "rainbow", "heat", "topo"
    ))

    match_col.opt <- length(which(is.na(match_col.opt) == TRUE))

    # all colors match
    if (length(match_col.opt) < 1) {
      color.palette <- color.palette[1]
    } else {
      if (length(grep(color.palette, pattern = "brewer.")) > 1) {
        color.palette <- color.palette[1]
      }
    }

    color.palette <- get_hexcolors_for_palettes(color.palette = color.palette, alpha.col = alpha.col[1])

    limma.contrasts.type <- limma.contrasts.type[1]
    outlier.method <- outlier.method[1]
    lineplot.lty.option <- lineplot.lty.option[1]
    networktype <- networktype[1]
    differential.network.analysis.method <- c("degree.centrality")
    differential.network.analysis.method <- differential.network.analysis.method[1]

    boxplot.col.opt <- color.palette
    barplot.col.opt <- color.palette
    sample.col.opt <- color.palette
    lineplot.col.opt <- color.palette
    scatterplot.col.opt <- color.palette
    individualsampleplot.col.opt <- color.palette

    if (length(grep(heatmap.col.opt, pattern = "brewer.")) > 0) {
      heatmap.col.opt <- gsub(heatmap.col.opt, pattern = "brewer.", replacement = "")
    }

    labRow.value <- hca.labRow.value
    labCol.value <- hca.labCol.value

    if (is_missing(parentoutput_dir)) {
      parentoutput_dir <- getwd()
    }

    if (!is_missing(Xmat)) {
      feature_table_file <- NA
    }
    if (!is_missing(Ymat)) {
      class_labels_file <- NA
    }
    if (differential.network.analysis == TRUE) {
      degree_rank_method <- "diffrank"
    } else {
      degree_rank_method <- "none"
    }

    feat.filt.thresh <- NA
    feat_weight <- 1
    samplermindex <- NA
    alphacol <- 0.3

    dir.create(parentoutput_dir, showWarnings = FALSE)

    if (!is_missing(group.missing.thresh)) {
      if (group.missing.thresh < 0.8) {
      }
    }

    # ---- Check the input and prepare the log file ----
    if (input.intensity.scale == "raw" || input.intensity.scale == "log2") {
    } else {
      stop("Input intensities should either be at raw or log2 scale")
    }

    x <- date()
    x <- strsplit(x, split = " ")

    targeted_feat_raw <- {}
    logistic_reg <- FALSE
    x1 <- unlist(x)
    x1 <- gsub(x1, pattern = ":", replacement = "_")

    fname <- paste(x1[2:3], collapse = "")

    x1[4] <- gsub(x1[4], pattern = ":", replacement = "_")
    fname <- paste(fname, x1[5], sep = "")
    fname <- paste(fname, x1[4], sep = "_")

    suppressWarnings(dir.create(parentoutput_dir, showWarnings = FALSE))
    setwd(parentoutput_dir)

    fname <- paste(parentoutput_dir, "/Log.txt", sep = "")

    if (!is_missing(foldchangethresh)) {
      if (log2transform == TRUE && znormtransform == TRUE) {
        stop("Both log2transform and znormtransform can not be true if foldchangethresh is not equal to NA.")
      }
    }

    if (featselmethod[1] == "limma2way") {
    }

    if (featselmethod[1] == "lm1wayanovarepeat" | featselmethod[1] == "spls1wayrepeat" | featselmethod[1] == "limma1wayrepeat") {
    } else {
      if (featselmethod[1] == "lm2wayanovarepeat" | featselmethod[1] == "spls2wayrepeat" | featselmethod[1] == "limma2wayrepeat") {
      }
    }

    cat("", "\n")
    cat("Starting processing...")
    cat("", "\n")

    fname_params <- paste(parentoutput_dir, "/InputParameters.csv", sep = "")
    c1 <- {}
    c2 <- {}
    c1 <- rbind(c1, "parentoutput_dir:")
    c2 <- rbind(c2, format_argument(parentoutput_dir))

    c1 <- rbind(c1, "summary.na.replacement:")
    c2 <- rbind(c2, format_argument(summary.na.replacement))

    c1 <- rbind(c1, "all.missing.thresh:")
    c2 <- rbind(c2, format_argument(all.missing.thresh))
    c1 <- rbind(c1, "group.missing.thresh:")
    c2 <- rbind(c2, format_argument(group.missing.thresh))
    c1 <- rbind(c1, "input.intensity.scale:")
    c2 <- rbind(c2, format_argument(input.intensity.scale))

    c1 <- rbind(c1, "normalization.method:")
    c2 <- rbind(c2, normalization.method[1])

    c1 <- rbind(c1, "rsd.filt.list:")
    c2 <- rbind(c2, format_argument(rsd.filt.list))
    c1 <- rbind(c1, "pairedanalysis:")
    c2 <- rbind(c2, format_argument(pairedanalysis))
    c1 <- rbind(c1, "featselmethod:")

    c2 <- rbind(c2, paste(featselmethod, collapse = ";"))

    c1 <- rbind(c1, "pvalue.thresh:")
    c2 <- rbind(c2, format_argument(pvalue.thresh))
    c1 <- rbind(c1, "fdrthresh:")
    c2 <- rbind(c2, format_argument(fdrthresh))
    c1 <- rbind(c1, "fdrmethod:")
    c2 <- rbind(c2, format_argument(fdrmethod))
    c1 <- rbind(c1, "cor.method:")
    c2 <- rbind(c2, format_argument(cor.method))
    c1 <- rbind(c1, "abs.cor.thresh:")
    c2 <- rbind(c2, format_argument(abs.cor.thresh))
    c1 <- rbind(c1, "cor.fdrthresh:")
    c2 <- rbind(c2, format_argument(cor.fdrthresh))

    c1 <- rbind(c1, "globalcor:")
    c2 <- rbind(c2, format_argument(globalcor))

    c1 <- rbind(c1, "missing.val:")
    c2 <- rbind(c2, format_argument(missing.val))

    c1 <- rbind(c1, "analysismode:")
    c2 <- rbind(c2, format_argument(analysismode))
    c1 <- rbind(c1, "net_node_colors:")
    c2 <- rbind(c2, format_argument(net_node_colors))
    c1 <- rbind(c1, "net_legend:")
    c2 <- rbind(c2, format_argument(net_legend))

    c1 <- rbind(c1, "pls_vip_thresh:")
    c2 <- rbind(c2, format_argument(pls_vip_thresh))

    c1 <- rbind(c1, "pls_ncomp:")
    c2 <- rbind(c2, format_argument(pls_ncomp))

    c1 <- rbind(c1, "foldchangethresh:")
    c2 <- rbind(c2, format_argument(foldchangethresh))

    c1 <- rbind(c1, "max_comp_sel:")
    c2 <- rbind(c2, format_argument(max_comp_sel))

    c1 <- rbind(c1, "limmadecideTests:")
    c2 <- rbind(c2, format_argument(limmadecideTests))
    c1 <- rbind(c1, "pls.vip.selection:")
    c2 <- rbind(c2, format_argument(pls.vip.selection))

    c1 <- rbind(c1, "timeseries.lineplots")
    c2 <- rbind(c2, format_argument(timeseries.lineplots))

    c1 <- rbind(c1, "alphabetical.order")
    c2 <- rbind(c2, format_argument(alphabetical.order))

    c1 <- rbind(c1, "ylab_text")
    c2 <- rbind(c2, format_argument(ylab_text))

    c1 <- rbind(c1, "boxplot.type")
    c2 <- rbind(c2, format_argument(boxplot.type))

    c1 <- rbind(c1, "color.palette:")
    c2 <- rbind(c2, paste(color.palette, collapse = ";"))

    c1 <- rbind(c1, "limma.contrasts.type")
    c2 <- rbind(c2, format_argument(limma.contrasts.type))

    c1 <- rbind(c1, "hca.cex.legend")
    c2 <- rbind(c2, format_argument(hca.cex.legend))

    c1 <- cbind(c1, c2)
    c1 <- as.data.frame(c1)

    colnames(c1) <- c("InputParameter:", "Value")
    write.csv(c1, file = fname_params, row.names = FALSE)
    rm(c1)
    rm(c2)

    analysistype <- "oneway"

    if (featselmethod[1] == "limma2way" | featselmethod[1] == "lm2wayanova" | featselmethod[1] == "spls2way") {
      analysistype <- "twowayanova"
    } else {
      if (featselmethod[1] == "limma2wayrepeat" | featselmethod[1] == "lm2wayanovarepeat" | featselmethod[1] == "spls2wayrepeat") {
        analysistype <- "twowayrepeat"
        pairedanalysis <- TRUE
      } else {
        if (featselmethod[1] == "limma1wayrepeat" | featselmethod[1] == "lm1wayanovarepeat" | featselmethod[1] == "spls1wayrepeat") {
          analysistype <- "onewayrepeat"
          pairedanalysis <- TRUE
        }
      }
    }

    # ---- Run the analysis for each method ----
    if (length(featselmethod) > 1) {
      if (length(rsd.filt.list) > 1) {
        rsd.filt.list <- rsd.filt.list[1]
      }

      consensus_res <- {}
      diffexp.res <- new("list")
      consensus_analysis <- TRUE
      ranked_list <- {}
      common_feats <- {}

      pass_method_list <- {}

      for (i in 1:length(featselmethod))
      {
        if (featselmethod[i] == "rfesvm" && analysismode == "regression") {
          try(dev.off(), silent = TRUE)
          next
        }

        outloc <- paste(parentoutput_dir, featselmethod[i], sep = "/")

        diffexp.res[[i]] <- diffexp.child(Xmat, Ymat, feature_table_file, parentoutput_dir, class_labels_file, num_replicates, feat.filt.thresh, summarize.replicates, summary.method, summary.na.replacement, missing.val, rep.max.missing.thresh,
          all.missing.thresh, group.missing.thresh, input.intensity.scale,
          log2transform, medcenter, znormtransform, quantile_norm, lowess_norm, madscaling, TIC_norm, rangescaling, mstus, paretoscaling, sva_norm, eigenms_norm, vsn_norm,
          normalization.method[1], rsd.filt.list,
          pairedanalysis, featselmethod[i], fdrthresh, fdrmethod, cor.method, networktype, network.label.cex, abs.cor.thresh, cor.fdrthresh, kfold, pred.eval.method, feat_weight, globalcor,
          target.metab.file, target.mzmatch.diff, target.rtmatch.diff, max.cor.num, samplermindex, pcacenter, pcascale,
          numtrees, analysismode, net_node_colors, net_legend, svm_kernel, heatmap.col.opt, manhattanplot.col.opt, boxplot.col.opt, barplot.col.opt, sample.col.opt, lineplot.col.opt, scatterplot.col.opt, hca_type, alphacol, pls_vip_thresh, num_nodes, max_varsel,
          pls_ncomp = pls_ncomp, pca.stage2.eval = pca.stage2.eval, scoreplot_legend = scoreplot_legend, pca.global.eval = pca.global.eval, rocfeatlist = rocfeatlist, rocfeatincrement = rocfeatincrement, rocclassifier = rocclassifier, foldchangethresh = foldchangethresh, wgcnarsdthresh = wgcnarsdthresh, WGCNAmodules = WGCNAmodules,
          optselect = optselect, max_comp_sel = max_comp_sel, saveRda = saveRda, legendlocation = legendlocation, degree_rank_method = degree_rank_method, pca.cex.val = pca.cex.val, pca.ellipse = pca.ellipse, ellipse.conf.level = ellipse.conf.level, pls.permut.count = pls.permut.count,
          svm.acc.tolerance = svm.acc.tolerance, limmadecideTests = limmadecideTests, pls.vip.selection = pls.vip.selection, globalclustering = globalclustering, plots.res = plots.res, plots.width = plots.width, plots.height = plots.height, plots.type = plots.type,
          output.device.type = output.device.type, pvalue.thresh, individualsampleplot.col.opt, pamr.threshold.select.max, mars.gcv.thresh, error.bar, cex.plots, modeltype, barplot.xaxis, lineplot.lty.option, match_class_dist = match_class_dist,
          timeseries.lineplots = timeseries.lineplots, alphabetical.order = alphabetical.order, kegg_species_code = kegg_species_code, database = database, reference_set = reference_set, target.data.annot = target.data.annot, add.pvalues = add.pvalues,
          add.jitter = add.jitter, fcs.permutation.type = fcs.permutation.type, fcs.method = fcs.method, fcs.min.hits = fcs.min.hits, names_with_mz_time = names_with_mz_time, ylab_text = ylab_text, xlab_text = xlab_text, boxplot.type = boxplot.type,
          degree.centrality.method = degree.centrality.method, log2.transform.constant = log2.transform.constant,
          balance.classes = balance.classes, balance.classes.sizefactor = balance.classes.sizefactor,
          balance.classes.method = balance.classes.method, balance.classes.seed = balance.classes.seed,
          cv.perm.count = cv.perm.count,
          multiple.figures.perpanel = multiple.figures.perpanel, labRow.value = labRow.value,
          labCol.value = labCol.value, alpha.col = alpha.col,
          similarity.matrix = similarity.matrix, outlier.method = outlier.method[1], removeRda = removeRda, color.palette = color.palette, plot_DiNa_graph = plot_DiNa_graph,
          limma.contrasts.type = limma.contrasts.type, hca.cex.legend = hca.cex.legend,
          differential.network.analysis.method = differential.network.analysis.method, plot.boxplots.raw = plot.boxplots.raw, vcovHC.type = vcovHC.type,
          ggplot.type1 = ggplot.type1, facet.nrow = facet.nrow,
          pairwise.correlation.analysis = pairwise.correlation.analysis, generate.boxplots = generate.boxplots, pvalue.dist.plot = pvalue.dist.plot
        )

        if (is(diffexp.res[[i]], "try-error")) {
          print(paste("Error processing option ", featselmethod[i], sep = ""))
          print(paste("Error message: ", diffexp.res[[i]], sep = ""))
        } else {
          pass_method_list <- c(pass_method_list, i)
        }

        fname_del <- paste(outloc, "/Rplots.pdf", sep = "")
        try(unlink(fname_del), silent = TRUE)
      }

      alphacol <- alpha.col

      max_num_feats <- max(c(unlist(lapply(1:length(diffexp.res), function(j) {
        if (j %in% pass_method_list) {
          return(dim(diffexp.res[[j]]$all_metabs)[1])
        }
      }))), 0)

      if (max_num_feats < 1) {
        return("No features selected.")
      }

      {
        time_end <- Sys.time()

        time_taken_panda <- round(time_end - time_start, 2)

        cat(paste("**Program ended successfully in ", time_taken_panda, " ", units(time_taken_panda), ".**", sep = ""), sep = "\n")
        cat("", sep = "\n")

        s1 <- "Stage 1 results: Includes raw (original) and preprocessed (filtered,normalized, and imputed) data tables"
        s2 <- "Stage 2 results: Feature selection & evaluation results for each method. The following files and folders are generated for each method:: A) *selected.features.final.txt file includes final table of selected features; B) Figures subfolder: includes Manhattan plots, boxplots, HCA heatmap, and other figures, and C) Tables sub-folder: includes data files with feature selection results for all features, PCA (and PLS) scores and loadings, HCA clusters, k-fold CV results, and other tables.."

        sm <- rbind(s1, s2)

        setwd(parentoutput_dir)
        write.table(sm, file = "ReadMe.txt", sep = "\t", row.names = FALSE)
        return(list("individual.featsel.res" = diffexp.res))
      }
    } else {
      diffexp.res <- diffexp.child(Xmat, Ymat, feature_table_file, parentoutput_dir, class_labels_file, num_replicates, feat.filt.thresh, summarize.replicates, summary.method, summary.na.replacement, missing.val, rep.max.missing.thresh,
        all.missing.thresh, group.missing.thresh, input.intensity.scale,
        log2transform, medcenter, znormtransform, quantile_norm, lowess_norm, madscaling, TIC_norm, rangescaling, mstus, paretoscaling, sva_norm, eigenms_norm, vsn_norm,
        normalization.method, rsd.filt.list,
        pairedanalysis, featselmethod, fdrthresh, fdrmethod, cor.method, networktype, network.label.cex, abs.cor.thresh, cor.fdrthresh, kfold, pred.eval.method, feat_weight, globalcor,
        target.metab.file, target.mzmatch.diff, target.rtmatch.diff, max.cor.num, samplermindex, pcacenter, pcascale,
        numtrees, analysismode, net_node_colors, net_legend, svm_kernel, heatmap.col.opt, manhattanplot.col.opt, boxplot.col.opt, barplot.col.opt, sample.col.opt, lineplot.col.opt, scatterplot.col.opt, hca_type, alphacol, pls_vip_thresh, num_nodes, max_varsel,
        pls_ncomp, pca.stage2.eval, scoreplot_legend, pca.global.eval, rocfeatlist, rocfeatincrement,
        rocclassifier = rocclassifier, foldchangethresh, wgcnarsdthresh, WGCNAmodules,
        optselect, max_comp_sel, saveRda, legendlocation, degree_rank_method, pca.cex.val, pca.ellipse, ellipse.conf.level, pls.permut.count, svm.acc.tolerance, limmadecideTests, pls.vip.selection, globalclustering, plots.res, plots.width, plots.height,
        plots.type, output.device.type, pvalue.thresh, individualsampleplot.col.opt, pamr.threshold.select.max, mars.gcv.thresh, error.bar, cex.plots, modeltype, barplot.xaxis, lineplot.lty.option, match_class_dist = match_class_dist,
        timeseries.lineplots = timeseries.lineplots, alphabetical.order = alphabetical.order, kegg_species_code = kegg_species_code, database = database, reference_set = reference_set, target.data.annot = target.data.annot, add.pvalues = add.pvalues,
        add.jitter = add.jitter, fcs.permutation.type = fcs.permutation.type,
        fcs.method = fcs.method, fcs.min.hits = fcs.min.hits,
        names_with_mz_time = names_with_mz_time, ylab_text = ylab_text,
        xlab_text = xlab_text, boxplot.type = boxplot.type,
        degree.centrality.method = degree.centrality.method,
        log2.transform.constant = log2.transform.constant,
        balance.classes = balance.classes,
        balance.classes.sizefactor = balance.classes.sizefactor,
        balance.classes.method = balance.classes.method,
        balance.classes.seed = balance.classes.seed, cv.perm.count = cv.perm.count,
        multiple.figures.perpanel = multiple.figures.perpanel,
        labRow.value = labRow.value, labCol.value = labCol.value, alpha.col = alpha.col,
        similarity.matrix = similarity.matrix, outlier.method = outlier.method[1], removeRda = removeRda, color.palette = color.palette,
        plot_DiNa_graph = plot_DiNa_graph, limma.contrasts.type = limma.contrasts.type, hca.cex.legend = hca.cex.legend,
        differential.network.analysis.method = differential.network.analysis.method, plot.boxplots.raw = plot.boxplots.raw,
        vcovHC.type = vcovHC.type, ggplot.type1 = ggplot.type1, facet.nrow = facet.nrow,
        pairwise.correlation.analysis = pairwise.correlation.analysis, generate.boxplots = generate.boxplots, pvalue.dist.plot = pvalue.dist.plot
      )

      time_end <- Sys.time()

      time_taken_panda <- round(time_end - time_start, 2)

      cat(paste("**Program ended successfully in ", time_taken_panda, " ", units(time_taken_panda), ".**", sep = ""), sep = "\n")
      cat("", sep = "\n")

      s1 <- "Stage 1 results: Includes raw (original) and preprocessed (filtered,normalized, and imputed) data tables"
      s2 <- "Stage 2 results: Feature selection & evaluation results for each method. The following files and folders are generated for each method:: A) *selected.features.final.txt file includes final table of selected features; B) Figures subfolder: includes Manhattan plots, boxplots, HCA heatmap, and other figures, and C) Tables sub-folder: includes data files with feature selection results for all features, PCA (and PLS) scores and loadings, HCA clusters, k-fold CV results, and other tables.."

      sm <- rbind(s1, s2)

      setwd(parentoutput_dir)
      write.table(sm, file = "ReadMe.txt", sep = "\t", row.names = FALSE)
      return(diffexp.res)
    }
  }
