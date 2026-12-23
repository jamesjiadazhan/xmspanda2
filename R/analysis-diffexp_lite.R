# Main function with fewer arguments

# Same analysis as diffexp() with defaults for most options.
# Xmat: feature table; Ymat: class labels; outloc: output folder. Several methods in featselmethod are
# analyzed one after the other, each in its own subfolder.
# Returns the result of diffexp.child(), or for several methods a list with one result per method.
diffexp.lite <-
  function(Xmat = NA, Ymat = NA, outloc = NA,
           summary.na.replacement = "halffeaturemin", missing.val = 0,
           all.missing.thresh = 0.1, group.missing.thresh = 0.8,
           input.intensity.scale = "raw",
           normalization.method = c(
             "log2transform", "znormtransform", "lowess_norm", "log2quantilenorm", "quantile_norm",
             "rangescaling", "paretoscaling", "mstus", "eigenms_norm", "vsn_norm", "sva_norm", "tic_norm",
             "cubicspline_norm", "mad_norm", "none"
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
             "journal", "npg", "nejm", "jco", "lancet", "custom1", "brewer.RdYlBu", "brewer.RdBu",
             "brewer.PuOr", "brewer.PRGn", "brewer.PiYG", "brewer.BrBG", "brewer.Set2", "brewer.Paired",
             "brewer.Dark2", "brewer.YlGnBu", "brewer.YlGn", "brewer.YlOrRd", "brewer.YlOrBr",
             "brewer.PuBuGn", "brewer.PuRd", "brewer.PuBu", "brewer.OrRd", "brewer.GnBu", "brewer.BuPu",
             "brewer.BuGn", "brewer.blues", "black", "grey65", "terrain", "rainbow", "heat", "topo"
           ),
           generate.boxplots = TRUE,
           hca.cex.legend = 0.7, lme.modeltype = "lme.RI", globalcor = FALSE,
           abs.cor.thresh = 0.4, cor.fdrthresh = NA, net_legend = TRUE,
           evaluate.classification.accuracy = FALSE,
           limma.contrasts.type = c("contr.sum", "contr.treatment"), limmadecideTests = FALSE,
           cex.plots = 0.9, parentoutput_dir = NA, hca.labRow.value = TRUE, hca.labCol.value = TRUE,
           vcovHC.type = c("HC0", "HC3"), ...) {
    check_method_packages(featselmethod, analysismode, pairedanalysis,
      normalization = normalization.method[length(normalization.method) == 1], na.replacement = summary.na.replacement
    )

    # restore the working directory and the options at the end
    old_session <- save_session()
    on.exit(restore_session(old_session), add = TRUE)
    options(warn = -1)
    time_start <- Sys.time()

    # ---- Output folder ----
    if (is_missing(outloc) && !is_missing(parentoutput_dir)) {
      outloc <- parentoutput_dir
    }
    outloc <- make_output_dir(outloc)
    parentoutput_dir <- outloc
    setwd(outloc)

    # ---- Options that can only be changed in diffexp() ----
    # Do not delete variables that look unused: run_diffexp_child() passes all variables of this function
    # that are arguments of diffexp.child().

    # input tables: Xmat and Ymat are used instead of files
    feature_table_file <- NA
    class_labels_file <- NA
    names_with_mz_time <- NA
    num_replicates <- 1
    summarize.replicates <- TRUE
    summary.method <- "mean"
    rep.max.missing.thresh <- 0.3
    samplermindex <- NA
    feat.filt.thresh <- NA

    # normalization: only normalization.method is used
    normalization.method <- normalization.method[1]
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
    log2.transform.constant <- 1
    outlier.method <- NA

    # feature selection
    modeltype <- get_lme_modeltype(lme.modeltype)
    limma.contrasts.type <- limma.contrasts.type[1]
    vcovHC.type <- vcovHC.type[1]
    feat_weight <- 1
    numtrees <- 20000
    max_varsel <- 100
    mars.gcv.thresh <- 10
    pamr.threshold.select.max <- FALSE
    pls_ncomp <- 5
    pls.permut.count <- NA
    pls.vip.selection <- "max"

    # evaluation of the selected features
    kfold <- 10
    pred.eval.method <- "BER"
    svm_kernel <- "radial"
    svm.acc.tolerance <- 5
    match_class_dist <- TRUE
    cv.perm.count <- NA
    rocfeatlist <- seq(1, 5, 1)
    rocfeatincrement <- TRUE
    rocclassifier <- if (isTRUE(evaluate.classification.accuracy)) "svm" else NA
    balance.classes <- FALSE
    balance.classes.sizefactor <- 10
    balance.classes.method <- "ROSE"
    balance.classes.seed <- 1

    # correlation, network and cluster analysis
    cor.method <- "spearman"
    networktype <- "complete"
    similarity.matrix <- "correlation"
    max.cor.num <- 100
    target.metab.file <- NA
    target.mzmatch.diff <- 10
    target.rtmatch.diff <- NA
    globalclustering <- FALSE
    pairwise.correlation.analysis <- globalcor
    WGCNAmodules <- FALSE
    wgcnarsdthresh <- 20

    differential.network.analysis.method <- "degree.centrality"
    degree.centrality.method <- "hybrid.DEC"
    degree_rank_method <- "none"
    plot_DiNa_graph <- FALSE
    net_node_colors <- c("green", "red")
    network.label.cex <- 0.6

    # pathway analysis
    kegg_species_code <- "hsa"
    database <- "pathway"
    reference_set <- NA
    target.data.annot <- NA
    fcs.permutation.type <- 1
    fcs.method <- "zscore"
    fcs.min.hits <- 2

    # PCA
    pca.stage2.eval <- FALSE
    pcacenter <- TRUE
    pcascale <- TRUE
    pca.cex.val <- 6
    pca.ellipse <- FALSE
    ellipse.conf.level <- 0.95
    scoreplot_legend <- TRUE

    # plots
    output.device.type <- "png"
    plots.res <- 600
    plots.width <- 10
    plots.height <- 8
    plots.type <- "cairo"
    legendlocation <- "topleft"
    xlab_text <- NA
    pvalue.dist.plot <- FALSE
    plot.boxplots.raw <- FALSE
    multiple.figures.perpanel <- FALSE
    ggplot.type1 <- TRUE
    facet.nrow <- 1
    add.pvalues <- FALSE
    add.jitter <- FALSE
    error.bar <- TRUE
    barplot.xaxis <- "Factor1"
    lineplot.lty.option <- "solid"
    labRow.value <- hca.labRow.value
    labCol.value <- hca.labCol.value

    # colors; all plots of the samples use the same ones
    alpha.col <- 1
    alphacol <- 0.3
    manhattanplot.col.opt <- c("red3", "darkblue")
    heatmap.col.opt <- "RdBu"
    color.palette <- get_study_colors(color.palette, alpha.col)
    boxplot.col.opt <- color.palette
    barplot.col.opt <- color.palette
    sample.col.opt <- color.palette
    lineplot.col.opt <- color.palette
    scatterplot.col.opt <- color.palette
    individualsampleplot.col.opt <- color.palette

    # other
    num_nodes <- worker_count()
    saveRda <- FALSE
    removeRda <- TRUE

    # ---- Check the input and save the parameters ----
    if (!(input.intensity.scale %in% c("raw", "log2"))) {
      stop("Input intensities should either be at raw or log2 scale")
    }

    cat("", "\n")
    cat("Starting processing...")
    cat("", "\n")

    write_input_parameters(
      c(
        "parentoutput_dir:", "summary.na.replacement:", "all.missing.thresh:", "group.missing.thresh:",
        "input.intensity.scale:", "normalization.method:", "rsd.filt.list:", "pairedanalysis:",
        "featselmethod:", "pvalue.thresh:", "fdrthresh:", "fdrmethod:", "cor.method:", "abs.cor.thresh:",
        "cor.fdrthresh:", "globalcor:", "missing.val:", "analysismode:", "net_node_colors:", "net_legend:",
        "pls_vip_thresh:", "pls_ncomp:", "foldchangethresh:", "max_comp_sel:", "limmadecideTests:",
        "pls.vip.selection:", "timeseries.lineplots", "alphabetical.order", "ylab_text", "boxplot.type",
        "color.palette:", "limma.contrasts.type", "hca.cex.legend"
      ),
      file = paste0(parentoutput_dir, "/InputParameters.csv")
    )

    # study design; repeated measures are always analyzed as paired samples
    analysistype <- get_study_design(featselmethod[1])
    if (analysistype %in% c("onewayrepeat", "twowayrepeat")) {
      pairedanalysis <- TRUE
    }

    # ---- Run the analysis for each method ----
    if (length(featselmethod) > 1) {
      # several methods: only one RSD threshold is possible
      if (length(rsd.filt.list) > 1) {
        rsd.filt.list <- rsd.filt.list[1]
      }

      # pass_method_list: numbers of the methods that finished without an error
      diffexp.res <- new("list")
      pass_method_list <- {}

      for (i in 1:length(featselmethod)) {
        # SVM-RFE needs classes
        if (featselmethod[i] == "rfesvm" && analysismode == "regression") {
          try(dev.off(), silent = TRUE)
          next
        }

        # results are written to a subfolder with the name of the method
        outloc <- paste(parentoutput_dir, featselmethod[i], sep = "/")

        diffexp.res[[i]] <- run_diffexp_child(featselmethod[i])

        if (is(diffexp.res[[i]], "try-error")) {
          print(paste0("Error processing option ", featselmethod[i]))
          print(paste0("Error message: ", diffexp.res[[i]]))
        } else {
          pass_method_list <- c(pass_method_list, i)
        }

        # empty file made by R when a plot is drawn without an open figure
        try(unlink(paste0(outloc, "/Rplots.pdf")), silent = TRUE)
      }

      # largest number of features in the results of the methods
      max_num_feats <- max(c(unlist(lapply(1:length(diffexp.res), function(j) {
        if (j %in% pass_method_list) {
          return(dim(diffexp.res[[j]]$all_metabs)[1])
        }
      }))), 0)

      if (max_num_feats < 1) {
        return("No features selected.")
      }

      finish_analysis(time_start, parentoutput_dir)
      cat("", sep = "\n")
      return(list("individual.featsel.res" = diffexp.res))
    } else {
      # a single method
      diffexp.res <- run_diffexp_child(featselmethod)

      finish_analysis(time_start, parentoutput_dir)
      cat("", sep = "\n")
      return(diffexp.res)
    }
  }
