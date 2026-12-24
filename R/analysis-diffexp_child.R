# The analysis for one feature selection method
# Preprocessing, feature selection, plots, classification, network analysis and functional class
# scoring for one method. Called by diffexp() and diffexp.lite()
diffexp.child <-
  function(Xmat, Ymat, feature_table_file, parentoutput_dir, class_labels_file, num_replicates, feat.filt.thresh,
           summarize.replicates, summary.method, summary.na.replacement, missing.val, rep.max.missing.thresh,
           all.missing.thresh, group.missing.thresh, input.intensity.scale, log2transform, medcenter,
           znormtransform, quantile_norm, lowess_norm, madscaling, TIC_norm, rangescaling, mstus, paretoscaling,
           sva_norm, eigenms_norm, vsn_norm, normalization.method, rsd.filt.list, pairedanalysis, featselmethod,
           fdrthresh, fdrmethod, cor.method, networktype, network.label.cex, abs.cor.thresh, cor.fdrthresh, kfold,
           pred.eval.method, feat_weight, globalcor, target.metab.file, target.mzmatch.diff, target.rtmatch.diff,
           max.cor.num, samplermindex, pcacenter, pcascale, numtrees, analysismode, net_node_colors, net_legend,
           svm_kernel, heatmap.col.opt, manhattanplot.col.opt, boxplot.col.opt, barplot.col.opt, sample.col.opt,
           lineplot.col.opt, scatterplot.col.opt, hca_type, alphacol, pls_vip_thresh, num_nodes, max_varsel,
           pls_ncomp, pca.stage2.eval, scoreplot_legend, pca.global.eval, rocfeatlist, rocfeatincrement,
           rocclassifier, foldchangethresh, wgcnarsdthresh, WGCNAmodules, optselect, max_comp_sel, saveRda,
           legendlocation, degree_rank_method, pca.cex.val, pca.ellipse, ellipse.conf.level, pls.permut.count,
           svm.acc.tolerance, limmadecideTests, pls.vip.selection, globalclustering, plots.res, plots.width,
           plots.height, plots.type, output.device.type, pvalue.thresh, individualsampleplot.col.opt,
           pamr.threshold.select.max, mars.gcv.thresh, error.bar, cex.plots, modeltype, barplot.xaxis,
           lineplot.lty.option, match_class_dist, timeseries.lineplots, alphabetical.order, kegg_species_code,
           database, reference_set, target.data.annot, add.pvalues = TRUE, add.jitter = TRUE, fcs.permutation.type,
           fcs.method, fcs.min.hits, names_with_mz_time, ylab_text, xlab_text, boxplot.type,
           degree.centrality.method, log2.transform.constant, balance.classes, balance.classes.sizefactor,
           balance.classes.method, balance.classes.seed, cv.perm.count = 100, multiple.figures.perpanel = TRUE,
           labRow.value = TRUE, labCol.value = TRUE, alpha.col = 1, similarity.matrix, outlier.method, removeRda =
             TRUE, color.palette = c("journal"), plot_DiNa_graph = FALSE, limma.contrasts.type = c(
             "contr.sum",
             "contr.treatment"
           ), hca.cex.legend = 0.7, differential.network.analysis.method, plot.boxplots.raw =
             FALSE, vcovHC.type, ggplot.type1, facet.nrow, facet.ncol, pairwise.correlation.analysis = FALSE,
           generate.boxplots = FALSE, pvalue.dist.plot = TRUE, ...) {
    check_method_packages(featselmethod, analysismode, pairedanalysis,
      normalization = c(normalization.method[length(normalization.method) == 1], c("vsn_norm", "sva_norm")[c(isTRUE(vsn_norm), isTRUE(sva_norm))]),
      na.replacement = summary.na.replacement, networktype = networktype[1], similarity.matrix = similarity.matrix[1],
      WGCNAmodules = WGCNAmodules, differential.network = identical(degree_rank_method, "diffrank"), globalclustering = globalclustering,
      balance.classes = balance.classes, pca.diagnostics = pca.stage2.eval
    )
    old_options <- options(warn = -1)
    on.exit(options(old_options), add = TRUE)
    limma.contrasts.type <- limma.contrasts.type[1]
    featselmethod <- unique(featselmethod)
    alphacol <- alpha.col
    hca.labRow.value <- labRow.value
    hca.labCol.value <- labCol.value
    plot.ylab_text <- ylab_text

    # results that stay empty if a step is not run
    roc_res <- NA
    factor1_msg <- NA
    factor2_msg <- NA
    goodfeats_allfields <- {}
    mwan_fdr <- {}
    targetedan_fdr <- {}
    data_m_fc_withfeats <- {}
    classlabels_orig <- {}
    analysistype <- "oneway"

    # ---- Settings: feature selection method ----

    if (featselmethod == "rf") {
      featselmethod <- "RF"
    }

    # name of the method in the names of the output files
    parentfeatselmethod <- featselmethod
    cat(paste0("Running feature selection method: ", featselmethod), sep = "\n")

    # robust versions of limma and of the regression models: remove "robust" from the name
    limmarobust <- featselmethod %in% c("limmarobust", "limma1wayrobust", "limma2wayrobust", "limma1wayrepeatrobust", "limma2wayrepeatrobust")
    robust.estimate <- featselmethod %in% c("lmregrobust", "logitregrobust", "poissonregrobust")
    if (limmarobust || robust.estimate) {
      featselmethod <- sub("robust$", "", featselmethod)
    }

    # PLS with repeated measurements
    if (featselmethod %in% c("plsrepeat", "splsrepeat", "o1plsrepeat", "o1splsrepeat")) {
      featselmethod <- sub("repeat$", "", featselmethod)
      pairedanalysis <- TRUE
    }

    # the other names of random forest and MARS
    rfconditional <- featselmethod %in% c("rfconditional", "RFconditional", "RFcond", "rfcond")
    featselmethod <- case_when(
      rfconditional ~ "RF",
      featselmethod == "mars" ~ "MARS",
      .default = featselmethod
    )

    if (featselmethod %in% c("limma", "limma2way", "limma2wayrepeat", "limma1wayrepeat")) {
      if (analysismode == "regression") {
        stop("Invalid analysis mode. Please set analysismode=\"classification\".")
      }
    } else if (!(featselmethod %in% c(
      "RF", "MARS", "rfesvm", "pamr",
      "lmreg", "logitreg", "poissonreg", "lmregrepeat",
      "lm1wayanova", "lm2wayanova", "lm1wayanovarepeat", "lm2wayanovarepeat",
      "ttest", "ttestrepeat", "wilcox", "wilcoxrepeat",
      "pls", "o1pls", "o2pls", "pls2way", "spls", "o1spls", "o2spls", "spls1wayrepeat", "spls2way", "spls2wayrepeat"
    ))) {
      stop("Invalid featselmethod specified.")
    }

    # logistic and Poisson regression use the code of the linear regression
    logistic_reg <- featselmethod == "logitreg"
    poisson_reg <- featselmethod == "poissonreg"
    if (logistic_reg || poisson_reg) {
      featselmethod <- "lmreg"
    }

    # ---- Settings: normalization ----

    normalization_message <- case_when(
      normalization.method %in% c("log2quantilenorm", "log2quantnorm") ~ "Performing log2 transformation and quantile normalization",
      normalization.method == "log2transform" ~ "Performing log2 transformation",
      normalization.method == "znormtransform" ~ "Performing autoscaling",
      normalization.method == "quantile_norm" ~ "Performing quantile normalization",
      normalization.method == "lowess_norm" ~ "Performing Cyclic Lowess normalization",
      normalization.method == "rangescaling" ~ "Performing Range scaling",
      normalization.method == "paretoscaling" ~ "Performing Pareto scaling",
      normalization.method == "mstus" ~ "Performing MS Total Useful Signal (MSTUS) normalization",
      normalization.method == "sva_norm" ~ "Performing Surrogate Variable Analysis (SVA) normalization",
      normalization.method == "eigenms_norm" ~ "Performing EigenMS normalization",
      normalization.method == "vsn_norm" ~ "Performing variance stabilizing normalization",
      .default = NA
    )
    if (!is.na(normalization_message)) {
      cat(normalization_message, sep = "\n")
    }

    # Switch on the steps that belong to the normalization method
    if (normalization.method %in% c("log2quantilenorm", "log2quantnorm")) {
      log2transform <- TRUE
      quantile_norm <- TRUE
    } else if (normalization.method %in% c(
      "log2transform", "znormtransform", "quantile_norm", "lowess_norm", "rangescaling",
      "paretoscaling", "mstus", "sva_norm", "eigenms_norm", "vsn_norm"
    )) {
      # the argument has the same name as the method, e.g. quantile_norm <- TRUE
      assign(normalization.method, TRUE)
    }

    # SVA and EigenMS work with log2 intensities
    if (normalization.method == "sva_norm" || (normalization.method == "eigenms_norm" && input.intensity.scale == "raw")) {
      log2transform <- TRUE
    }
    if (input.intensity.scale == "log2") {
      log2transform <- FALSE
    }
    log2.fold.change.thresh_list <- rsd.filt.list

    # ---- Feature table ----
    dir.create(parentoutput_dir, showWarnings = FALSE)
    parentoutput_dir1 <- paste0(parentoutput_dir, "/Stage1/")
    dir.create(parentoutput_dir1, showWarnings = FALSE)
    setwd(parentoutput_dir1)
    if (is_missing(Xmat[1])) {
      X <- read.table(feature_table_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
      features <- split_feature_names(X, time_digits = 2, unique_names = TRUE)
      features$table[, 1] <- round(features$table[, 1], 5)
      features$table[, 2] <- round(features$table[, 2], 2)
    } else {
      features <- split_feature_names(Xmat, time_digits = 3)
    }
    X <- features$table
    if (!is.null(features$names_with_mz_time)) {
      names_with_mz_time <- features$names_with_mz_time
    }

    # Sort the features by mz and time. The result tables have this order, so row numbers mean the same
    # feature in all tables.
    row_order <- order(as.numeric(as.character(X[, 1])), as.numeric(as.character(X[, 2])))
    X <- X[row_order, ]
    names_with_mz_time <- names_with_mz_time[row_order, ]

    # TRUE if the feature table has a column with names; the result tables then have names
    # instead of mz and time
    has_names <- length(features$name_column) > 0

    # samples in rows, features in columns
    Xmat <- t(X[, -c(1:2)])
    rownames(Xmat) <- colnames(X[, -c(1:2)])
    Xmat <- as.data.frame(Xmat)
    colnames(Xmat) <- names_with_mz_time$Name

    # ---- Class labels ----

    if (!(analysismode %in% c("regression", "classification"))) {
      stop("Invalid value for analysismode parameter. Please use regression or classification.")
    }
    if (is_missing(if (analysismode == "regression") Ymat[1] else Ymat)) {
      classlabels <- read.table(class_labels_file, sep = "\t", header = TRUE)
    } else {
      classlabels <- Ymat
    }
    classlabels[, 1] <- clean_names(classlabels[, 1])

    pls_methods <- c("pls", "o1pls", "o2pls", "spls", "o1spls", "o2spls")

    if (analysismode == "regression") {
      # ---- Class labels: regression ----
      classlabels_orig <- classlabels
      classlabels_sub <- classlabels
      class_labels_levels <- c("A")

      # repeated measurements: the second column has the subject IDs
      if (featselmethod %in% c("lmregrepeat", pls_methods) && pairedanalysis == TRUE) {
        colnames(classlabels) <- c("SampleID", "SubjectNum", "Response")
        samples <- split_samples(cbind(classlabels, Xmat), label = "^Response")
        Xmat <- samples$data
        subject_inf <- samples$labels[, 2]
        classlabels <- samples$labels[, -c(2)]
      }

      classlabels <- as.data.frame(classlabels)
      classlabels_response_mat <- classlabels[, -c(1)]
      classlabels_response_mat <- as.data.frame(classlabels_response_mat)
      Ymat <- classlabels
    } else {
      # ---- Class labels: classification designs ----
      Ymat <- classlabels
      Ymat[, 1] <- gsub(Ymat[, 1], pattern = " |-", replacement = ".")
      if (nrow(Ymat) != nrow(Xmat)) {
        stop("Number of samples are different in feature table and class labels file.")
      }
      if (fdrmethod == "none") {
        fdrthresh <- pvalue.thresh
      }
      classlabels_sub <- NA

      analysistype <- case_when(
        featselmethod %in% c("limma2way", "lm2wayanova", "spls2way") ~ "twoway",
        featselmethod %in% c("limma2wayrepeat", "lm2wayanovarepeat", "spls2wayrepeat") ~ "twowayrepeat",
        featselmethod %in% c("limma1wayrepeat", "lm1wayanovarepeat", "spls1wayrepeat", "lmregrepeat") ~ "onewayrepeat",
        featselmethod %in% pls_methods && pairedanalysis == TRUE ~ "onewayrepeat",
        .default = "oneway"
      )
      paired_pls <- featselmethod %in% pls_methods && pairedanalysis == TRUE
      if (analysistype %in% c("twowayrepeat", "onewayrepeat")) {
        pairedanalysis <- TRUE
      }

      # keep the groups in the order of the input file
      if (alphabetical.order == FALSE) {
        factor_columns <- case_when(
          featselmethod == "lmreg" ~ 2,
          featselmethod == "lmregrepeat" ~ 3,
          .default = 2:ncol(classlabels)
        )
        classlabels <- arrange_samples(classlabels, factor_columns, alphabetical = FALSE)
      }
      classlabels_orig <- classlabels

      # All designs: sort the samples, split the table into class labels and intensities, and define
      # - classlabels: sample ID and group (combination of the groups for two factors)
      # - classlabels_response_mat: factors and covariates for the statistical models
      # - classlabels_sub: class labels without the sample IDs
      # - subject_inf: subject IDs of the repeated measurements

      if (!paired_pls && featselmethod %in% c(
        "limma", "MARS", "RF", "lmreg", pls_methods, "rfesvm", "pamr", "ttest", "wilcox", "lm1wayanova"
      )) {
        # one factor
        if (featselmethod != "lmreg" && ncol(classlabels) > 2 && pairedanalysis == FALSE) {
          print("Using the first column as sample ID and second column as Class. Ignoring additional columns.")
          classlabels <- classlabels[, c(1:2)]
        }
        colnames(classlabels) <- c("SampleID", paste0("Factor", seq_len(ncol(classlabels) - 1)))
        samples <- split_samples(arrange_samples(cbind(classlabels, Xmat), 2, alphabetical.order))
        classlabels <- samples$labels
        factor1_msg <- factor_message(1, classlabels[, 2])

        classlabels_class <- as.factor(classlabels[, 2])
        classlabels <- cbind(as.data.frame(classlabels[, 1]), as.data.frame(classlabels_class))
        if (featselmethod != "lmreg") {
          classlabels_sub <- classlabels[, -c(1)]
        }
        classlabels_response_mat <- classlabels[, -c(1)]
        classlabels_response_mat <- as.data.frame(classlabels_response_mat)
        classlabels_orig <- classlabels
      } else if (featselmethod == "limma1wayrepeat") {
        # one factor, repeated measurements
        colnames(classlabels) <- c("SampleID", "SubjectNum", paste0("Factor", seq_len(ncol(classlabels) - 2)))
        samples <- split_samples(arrange_samples(cbind(classlabels, Xmat), 3, alphabetical.order, subject = 2))
        classlabels <- samples$labels
        subject_inf <- classlabels[seq(1, nrow(classlabels), num_replicates), 2]
        classlabels_sub <- classlabels[, -c(1)]
        factor1_msg <- factor_message(1, classlabels[, 3])

        classlabels_class <- as.factor(classlabels[, 3])
        classlabels <- cbind(as.data.frame(classlabels[, 1]), as.data.frame(classlabels_class))
        classlabels_response_mat <- classlabels[, -c(1)]
        classlabels_response_mat <- as.data.frame(classlabels_response_mat)
        featselmethod <- "limma"
      } else if (featselmethod == "limma2way") {
        # two factors
        if (ncol(classlabels) < 3) {
          stop("Only one factor specificied in the class labels file.")
        }
        colnames(classlabels) <- c("SampleID", paste0("Factor", seq_len(ncol(classlabels) - 1)))
        samples <- split_samples(arrange_samples(cbind(classlabels, Xmat), c(2, 3), alphabetical.order))
        classlabels <- samples$labels
        classlabels_sub <- classlabels[, -c(1)]
        classlabels_response_mat <- as.data.frame(classlabels[, -c(1)])
        factor1_msg <- factor_message(1, classlabels[, 2])
        factor2_msg <- factor_message(2, classlabels[, 3])

        classlabels_class <- as.factor(classlabels[, 2]):as.factor(classlabels[, 3])
        classlabels <- cbind(as.data.frame(classlabels[, 1]), as.data.frame(classlabels_class))
      } else if (featselmethod == "limma2wayrepeat") {
        # two factors, repeated measurements
        if (length(levels(factor(classlabels[, 3]))) > 2) {
          stop(
            "Factor 1 can only have two levels/categories. Factor 2 can have upto 6 levels. ",
            "\nPlease rearrange the factors in your classlabels file. Or use lm2wayanova option."
          )
        }
        if (length(levels(factor(classlabels[, 4]))) > 7) {
          stop("Please select lm2wayanovarepeat option for greater than 2x7 designs.")
        }
        colnames(classlabels) <- c("SampleID", "SubjectNum", paste0("Factor", seq_len(ncol(classlabels) - 2)))
        samples <- split_samples(arrange_samples(cbind(classlabels, Xmat), c(3, 4), alphabetical.order, subject = 2))
        classlabels <- samples$labels
        subject_inf <- classlabels[seq(1, nrow(classlabels), num_replicates), 2]
        classlabels_sub <- classlabels[, -c(1)]
        classlabels <- classlabels[, -c(2)]
        classlabels_response_mat <- as.data.frame(classlabels[, -c(1)])
        factor1_msg <- factor_message(1, classlabels[, 2])
        factor2_msg <- factor_message(2, classlabels[, 3])

        classlabels_class <- as.factor(classlabels[, 2]):as.factor(classlabels[, 3])
        classlabels <- cbind(as.data.frame(classlabels[, 1]), as.data.frame(classlabels_class))
        featselmethod <- "limma2way"
      } else if (featselmethod %in% c("lm2wayanova", "pls2way", "spls2way")) {
        # two factors: ANOVA and PLS
        classlabels <- Ymat
        colnames(classlabels) <- c("SampleID", paste0("Factor", seq_len(ncol(classlabels) - 1)))
        samples <- split_samples(arrange_samples(cbind(classlabels, Xmat), c(2, 3), alphabetical.order))
        classlabels <- samples$labels
        classlabels_orig <- classlabels
        classlabels_sub <- classlabels[, -c(1)]
        classlabels_response_mat <- classlabels[, -c(1)]
        factor1_msg <- factor_message(1, classlabels[, 2])
        factor2_msg <- factor_message(2, classlabels[, 3])

        classlabels_class <- as.factor(classlabels[, 2]):as.factor(classlabels[, 3])
        classlabels <- cbind(as.data.frame(classlabels[, 1]), as.data.frame(classlabels_class))
        featselmethod <- sub("2way$", "", featselmethod)
      } else {
        # repeated measurements: ANOVA, regression, sparse PLS, t and Wilcoxon tests
        pairedanalysis <- TRUE
        classlabels <- Ymat
        colnames(classlabels) <- c("SampleID", "SubjectNum", paste0("Factor", seq_len(ncol(classlabels) - 2)))
        classlabels_orig <- classlabels

        two_factors <- featselmethod %in% c("lm2wayanovarepeat", "spls2wayrepeat")
        factor_columns <- if (two_factors) c(3, 4) else 3
        samples <- split_samples(arrange_samples(cbind(classlabels, Xmat), factor_columns, alphabetical.order, subject = 2))
        classlabels <- samples$labels
        subject_inf <- classlabels[seq(1, nrow(classlabels), num_replicates), 2]
        classlabels_sub <- classlabels[, -c(1)]
        classlabels_response_mat <- classlabels[, -c(1:2)]
        factor1_msg <- factor_message(1, classlabels[, 3])

        if (two_factors) {
          factor2_msg <- factor_message(2, classlabels[, 4])
          classlabels_class <- paste0(classlabels[, 3], ":", classlabels[, 4])
        } else {
          classlabels_class <- classlabels[, 3]
        }
        classlabels <- cbind(as.data.frame(classlabels[, 1]), as.data.frame(classlabels_class))
        if (featselmethod %in% c("spls1wayrepeat", "spls2wayrepeat")) {
          featselmethod <- "spls"
        }
      }

      Ymat <- classlabels
      Xmat <- samples$data
      rownames(Xmat) <- as.character(classlabels[, 1])
    }

    # ---- Preprocessing ----

    check_sample_names(rownames(Xmat), as.character(Ymat[, 1]))

    # back to features in rows, with mz and time in the first columns
    Xmat <- t(Xmat)
    if (analysismode == "classification") {
      colnames(Xmat) <- as.character(Ymat[, 1])
    }
    Xmat <- as.data.frame(cbind(X[, c(1:2)], Xmat))
    rownames(Xmat) <- names_with_mz_time$Name
    num_features_total <- nrow(Xmat)

    setwd("../")
    data_matrix <- data_preprocess(
      Xmat = Xmat, Ymat = Ymat, feature_table_file = feature_table_file, parentoutput_dir = parentoutput_dir, class_labels_file = NA,
      num_replicates = num_replicates, feat.filt.thresh = NA, summarize.replicates = summarize.replicates, summary.method = summary.method,
      all.missing.thresh = all.missing.thresh, group.missing.thresh = if (analysismode == "regression") NA else group.missing.thresh,
      log2transform = log2transform, medcenter = medcenter, znormtransform = znormtransform, quantile_norm = quantile_norm, lowess_norm = lowess_norm,
      rangescaling = rangescaling, paretoscaling = paretoscaling, mstus = mstus, sva_norm = sva_norm, eigenms_norm = eigenms_norm,
      vsn_norm = vsn_norm, madscaling = madscaling, missing.val = if (analysismode == "regression") 0 else missing.val,
      rep.max.missing.thresh = rep.max.missing.thresh, summary.na.replacement = summary.na.replacement, featselmethod = featselmethod,
      TIC_norm = TIC_norm, normalization.method = normalization.method, input.intensity.scale = input.intensity.scale,
      log2.transform.constant = log2.transform.constant, alphabetical.order = alphabetical.order
    )
    if (is_missing(names_with_mz_time)) {
      names_with_mz_time <- data_matrix$names_with_mz_time
    }
    data_matrix_beforescaling <- data_matrix$data_matrix_prescaling
    data_matrix_beforescaling <- as.data.frame(data_matrix_beforescaling)
    data_matrix <- data_matrix$data_matrix_afternorm_scaling
    if (dim(classlabels)[2] < 2) {
      stop("The class labels/response matrix should have two columns: SampleID, Class/Response. Please see the example.")
    }

    # one label per sample if there are replicates
    data_m <- data_matrix[, -c(1:2)]
    classlabels <- classlabels[seq(1, dim(classlabels)[1], num_replicates), ]
    if (length(dim(classlabels_sub)) == 2) {
      classlabels_sub <- classlabels_sub[seq(1, nrow(classlabels_sub), num_replicates), ]
    }
    if (dim(classlabels)[2] == 2 && length(levels(as.factor(classlabels[, 2]))) == 2) {
      # ---- Balance the classes with synthetic samples (ROSE) ----
      if (balance.classes == TRUE) {
        table_classes <- table(classlabels[, 2])
        Ytrain <- classlabels[, 2]
        data1 <- cbind(Ytrain, t(data_matrix[, -c(1:2)]))
        data1 <- as.data.frame(data1)
        colnames(data1) <- c("Ytrain", paste0("var", seq(1, ncol(data1) - 1)))
        data1$Ytrain <- classlabels[, 2]
        if (table_classes[1] != table_classes[2] && balance.classes.method != "ROSE") {
          stop("Invalid balance.classes.method. Only \"ROSE\" is supported.")
        }
        set.seed(balance.classes.seed)
        data1[, -c(1)] <- apply(data1[, -c(1)], 2, as.numeric)
        if (table_classes[1] == table_classes[2]) {
          # add the mean of the first class, so that the class sizes are different
          new_sample <- aggregate(x = data1[, -c(1)], by = list(as.factor(data1$Ytrain)), mean)
          colnames(new_sample) <- colnames(data1)
          data1 <- rbind(data1, new_sample[1, ])
          set.seed(balance.classes.seed)
        }
        newData <- ROSE::ROSE((Ytrain) ~ ., data1, seed = balance.classes.seed, N = nrow(data1) * balance.classes.sizefactor)$data
        newData <- na.omit(newData)
        Xtrain <- newData[, -c(1)]
        Xtrain <- as.matrix(Xtrain)
        Ytrain <- newData[, c(1)]
        Ytrain_mat <- cbind((rownames(Xtrain)), (Ytrain))
        Ytrain_mat <- as.data.frame(Ytrain_mat)
        print("new data")
        print(dim(Xtrain))
        print(dim(Ytrain_mat))
        print(table(newData$Ytrain))
        data_m <- t(Xtrain)
        data_matrix <- cbind(data_matrix[, c(1:2)], data_m)
        classlabels <- cbind(paste0("S", seq(1, nrow(newData))), Ytrain)
        classlabels <- as.data.frame(classlabels)
        print(dim(classlabels))
        classlabels_orig <- classlabels
        classlabels_sub <- classlabels[, -c(1)]
        Ymat <- classlabels
      }
    }

    # ---- Groups ----
    classlabels_orig <- classlabels_orig[seq(1, dim(classlabels_orig)[1], num_replicates), ]
    classlabels_response_mat <- as.data.frame(classlabels_response_mat)
    classlabels_response_mat <- classlabels_response_mat[seq(1, dim(classlabels_response_mat)[1], num_replicates), ]
    class_labels_levels_main <- c("S")
    Ymat <- classlabels

    # original class labels in the order of the samples
    rnames1 <- as.character(Ymat[, 1])
    rnames2 <- as.character(classlabels_orig[, 1])
    sorted_index <- {}
    for (i in 1:length(rnames1)) {
      sorted_index <- c(sorted_index, grep(x = rnames2, pattern = paste0("^", rnames1[i], "$")))
    }
    classlabels_orig <- classlabels_orig[sorted_index, ]
    if (anyDuplicated(classlabels) > 0) {
      rownames(classlabels) <- paste0("S", seq(1, dim(classlabels)[1]))
    } else {
      rownames(classlabels) <- as.character(classlabels[, 1])
    }
    if (analysismode == "classification") {
      class_labels_levels <- levels(as.factor(classlabels[, 2]))
      class_labels_levels_main <- class_labels_levels
      class_labels_levels <- unique(class_labels_levels)
      bad_rows <- which(class_labels_levels == "")
      if (length(bad_rows) > 0) {
        class_labels_levels <- class_labels_levels[-bad_rows]
      }
      ordered_labels <- unlist(lapply(class_labels_levels, function(group) {
        as.character(classlabels[which(classlabels[, 2] == group), 2])
      }))
      classlabels_dataframe <- classlabels
      classlabels <- classlabels_dataframe[, 2]

      # IDs for the features (mzid_1, mzid_2, ...)
      rnames <- paste0("mzid_", seq(1, nrow(data_matrix)))
      rownames(data_m) <- rnames
      mzid_mzrt <- data_matrix[, c(1:2)]
      colnames(mzid_mzrt) <- c("mz", "time")
      rownames(mzid_mzrt) <- rnames
      write.table(mzid_mzrt, file = "Stage1/mzid_mzrt.txt", sep = "\t", row.names = TRUE)

      # remove the features with a mean of zero
      mean_overall <- apply(data_matrix_beforescaling[, -c(1:2)], 1, do_mean)
      bad_feat <- which(mean_overall == 0)
      if (length(bad_feat) > 0) {
        data_matrix_beforescaling <- data_matrix_beforescaling[-bad_feat, ]
        data_m <- data_m[-bad_feat, ]
        data_matrix <- data_matrix[-bad_feat, ]
      }
    } else {
      classlabels <- (classlabels[, -c(1)])
    }

    # ---- Checks and group sizes ----
    if (featselmethod %in% c("ttest", "wilcox") && length(class_labels_levels) > 2) {
      print("#######################")
      print(paste0(
        "Warning: More than two classes detected. Invalid feature selection option. ",
        "Skipping the feature selection for option ", featselmethod
      ))
      print("#######################")
      return("More than two classes detected. Invalid feature selection option.")
    }
    if (featselmethod == "lmreg" && length(class_labels_levels) > 2) {
      stop("lmreg  feature selection option is only available for 2 class comparisons.")
    }

    # one value for every RSD threshold
    n_thresholds <- length(log2.fold.change.thresh_list)
    feat_eval <- {}
    feat_sigfdrthresh <- rep(0, n_thresholds)
    feat_sigfdrthresh_cv <- rep(NA, n_thresholds)
    feat_sigfdrthresh_permut <- rep(NA, n_thresholds)
    res_score_vec <- rep(0, n_thresholds)

    # best result: highest score for classification, lowest score for regression
    best_cv_res <- if (analysismode == "classification") -10^30 else 10^30
    best_feats <- {}
    best_limma_res <- {}
    goodfeats <- {}
    termA <- {}
    col_vec <- palette_colors(sample.col.opt, n_colors = length(class_labels_levels), alphacol = alphacol, custom = "ramp")

    # ---- Remove constant features, relative standard deviations ----
    feat_sds <- apply(data_m, 1, function(x) {
      sd(x, na.rm = TRUE)
    })
    bad_sd_ind <- c(which(feat_sds == 0), which(is.na(feat_sds)))
    bad_sd_ind <- unique(bad_sd_ind)
    if (length(bad_sd_ind) > 0) {
      data_matrix <- data_matrix[-c(bad_sd_ind), ]
      data_m <- data_m[-c(bad_sd_ind), ]
      data_matrix_beforescaling <- data_matrix_beforescaling[-c(bad_sd_ind), ]
    }
    feat_rsds <- apply(data_matrix_beforescaling[, -c(1:2)], 1, do_rsd)
    max_rsd <- max(feat_rsds, na.rm = TRUE)
    max_rsd <- round(max_rsd, 2)
    if (log2.fold.change.thresh_list[length(log2.fold.change.thresh_list)] > max_rsd) {
      stop(paste0("The maximum relative standard deviation threshold in rsd.filt.list should be below ", max_rsd))
    }

    # copies that are restored for every RSD threshold
    classlabels_sub_parent <- classlabels_sub
    classlabels_orig_parent <- classlabels_orig
    classlabels_response_mat_parent <- classlabels_response_mat
    parent_data_m <- round(data_m, 5)
    output_dir1 <- paste0(parentoutput_dir, "/Stage2/")
    dir.create(output_dir1, showWarnings = FALSE)
    setwd(output_dir1)
    if (pairedanalysis == TRUE) {
      write.table(subject_inf, file = "subject_inf.txt", sep = "\t")
      paireddesign <- subject_inf
    } else {
      paireddesign <- NA
    }

    # number of features to select; default: all
    if (is_missing(max_varsel)) {
      max_varsel <- dim(data_m)[1]
    }

    # ---- Plots and models that are used several times below ----
    # (they use the settings and data of this function)

    # PCA score plots of a feature table
    plot_pca_pages <- function(X, Y, filename) {
      get_pcascoredistplots(
        X = X, Y = Y, feature_table_file = NA, parentoutput_dir = getwd(), class_labels_file = NA,
        sample.col.opt = sample.col.opt, plots.width = 2000, plots.height = 2000, plots.res = 300, alphacol = 0.3, col_vec = col_vec,
        pairedanalysis = pairedanalysis, pca.cex.val = pca.cex.val, legendlocation = legendlocation, pca.ellipse = pca.ellipse,
        ellipse.conf.level = ellipse.conf.level, filename = filename, paireddesign = paireddesign, lineplot.col.opt = lineplot.col.opt,
        lineplot.lty.option = lineplot.lty.option, timeseries.lineplots = timeseries.lineplots, pcacenter = pcacenter, pcascale = pcascale,
        alphabetical.order = alphabetical.order, study.design = analysistype, lme.modeltype = modeltype
      )
    }

    # Heatmap (hierarchical clustering analysis) of a feature table
    plot_hca <- function(X, Y, mainlab = "", study.design = analysistype, alphacol = 0.3) {
      get_hca(
        feature_table_file = NA, parentoutput_dir = output_dir, class_labels_file = NA, X = X, Y = Y, heatmap.col.opt = heatmap.col.opt,
        cor.method = cor.method, is.data.znorm = FALSE, analysismode = "classification", sample.col.opt = sample.col.opt,
        plots.width = 2000, plots.height = 2000, plots.res = 300, alphacol = alphacol, hca_type = hca_type, newdevice = FALSE,
        input.type = "intensity", mainlab = mainlab, alphabetical.order = alphabetical.order, study.design = study.design,
        labRow.value = labRow.value, labCol.value = labCol.value, similarity.matrix = similarity.matrix, cexLegend = hca.cex.legend,
        cexRow = cex.plots, cexCol = cex.plots
      )
    }

    # Box plots of the selected features
    plot_selected_boxplots <- function(X, ylabel, filename) {
      get_boxplots(
        X = X, Y = classlabels_orig, parentoutput_dir = output_dir, boxplot.col.opt = boxplot.col.opt, newdevice = FALSE,
        cex.plots = cex.plots, ylabel = ylabel, name = goodfeats_name, add.pvalues = add.pvalues, add.jitter = add.jitter,
        alphabetical.order = alphabetical.order, boxplot.type = boxplot.type,
        study.design = if (pairedanalysis == TRUE) gsub(analysistype, pattern = "repeat", replacement = "") else analysistype,
        multiple.figures.perpanel = multiple.figures.perpanel, numnodes = num_nodes, plot.height = plots.height, plot.width = plots.width,
        filename = filename, alphacol = alpha.col, ggplot.type1 = ggplot.type1, facet.nrow = facet.nrow
      )
    }

    # Explanation of the two colors in the Manhattan and volcano plots, added to their titles
    color_legend <- function() {
      meaning <- if (analysismode == "classification") {
        paste0(c("lower", "higher"), " in class ", class_labels_levels_main[1])
      } else {
        c("negative association ", "positive association ")
      }
      paste0("\n", manhattanplot.col.opt[2], ": ", meaning[1], " & ", manhattanplot.col.opt[1], ": ", meaning[2])
    }

    # Manhattan plots: statistic of every feature against m/z (type 1) and retention time (type 2)
    draw_manhattan_plots <- function(statistic, criterion, yvec, ythresh, yincrement, ylab, ylab_time = ylab, ...) {
      titles <- paste0(
        "Type ", 1:2, " manhattan plot (", statistic, " vs ", c("mz", "time"), ") \n m/z features ", criterion,
        " meet the selection criteria", if (!is_missing(zvec[1])) color_legend()
      )
      open_figure("Figures/ManhattanPlot_Type1.png")
      try(get_manhattanplots(
        xvec = d4$mz, yvec = yvec, ythresh = ythresh, up_or_down = zvec, xlab = "mass-to-charge (m/z)", ylab = ylab,
        xincrement = x1increment, yincrement = yincrement, maintext = titles[1], col_seq = c("black"), colorvec = manhattanplot.col.opt, ...
      ), silent = TRUE)
      close_figure()

      open_figure("Figures/ManhattanPlot_Type2.png")
      try(get_manhattanplots(
        xvec = d4$time, yvec = yvec, ythresh = ythresh, up_or_down = zvec, xlab = "Retention time", ylab = ylab_time,
        xincrement = x2increment, yincrement = yincrement, maintext = titles[2], col_seq = c("black"), colorvec = manhattanplot.col.opt, ...
      ), silent = TRUE)
      close_figure()
    }

    # Volcano plot: statistic of every feature against the fold change (two groups only)
    draw_volcano_plot <- function(file, statistic, yvec, ythresh, up_or_down, ylab, ...) {
      if (length(class_labels_levels) != 2) {
        return(invisible())
      }
      title <- paste0("Volcano plot (", statistic, " vs log2(fold change)) \n colored m/z features meet the selection criteria", color_legend())
      open_figure(file)
      try(get_volcanoplots(
        xvec = maxfoldchange, yvec = yvec, up_or_down = up_or_down, ythresh = ythresh, xthresh = foldchangethresh,
        maintext = title, ylab = ylab, xlab = "log2(fold change)", colorvec = manhattanplot.col.opt, ...
      ), silent = TRUE)
      close_figure()
    }

    # name of the PLS method without "s" (sparse), e.g. "o1spls" -> "o1pls"
    pls_mode <- sub("spls", "pls", featselmethod)

    # PLS or sparse PLS model, with its plots
    run_plsda <- function(labels, sparse) {
      do_plsda(
        X = data_m_fc, Y = labels, oscmode = pls_mode, numcomp = pls_ncomp, kfold = kfold, evalmethod = pred.eval.method,
        keepX = max_varsel, sparseselect = sparse, analysismode = analysismode, vip.thresh = if (sparse) 1 else pls_vip_thresh,
        sample.col.opt = sample.col.opt, sample.col.vec = col_vec, scoreplot_legend = scoreplot_legend, pairedanalysis = pairedanalysis,
        optselect = optselect, class_labels_levels_main = class_labels_levels_main, legendlocation = legendlocation,
        pls.vip.selection = if (sparse && pairedanalysis) "max" else pls.vip.selection, output.device.type = output.device.type,
        plots.res = plots.res, plots.width = plots.width, plots.height = plots.height, plots.type = plots.type,
        pls.ellipse = pca.ellipse, alphabetical.order = alphabetical.order
      )
    }

    # VIP scores (or loadings) of PLS models with shuffled class labels, one element per permutation
    permute_plsda <- function(labels, sparse) {
      set.seed(999)
      seedvec <- runif(pls.permut.count, 10, 10 * pls.permut.count)
      cl <- start_workers(num_nodes)
      on.exit(stop_workers(cl))
      workers_lapply(cl, 1:pls.permut.count, function(x) {
        set.seed(seedvec[x])
        if (!sparse) {
          print(paste0("PLSDA permutation number: ", x))
        }
        model <- do_plsda_rand(
          X = data_m_fc, Y = labels[sample(x = seq(1, dim(labels)[1]), size = dim(labels)[1]), ], oscmode = pls_mode,
          numcomp = opt_comp, kfold = kfold, evalmethod = pred.eval.method, keepX = max_varsel, sparseselect = sparse,
          analysismode = analysismode, sample.col.vec = col_vec, scoreplot_legend = scoreplot_legend, pairedanalysis = pairedanalysis,
          optselect = FALSE, class_labels_levels_main = class_labels_levels_main, legendlocation = legendlocation, plotindiv = FALSE,
          alphabetical.order = alphabetical.order
        )
        if (is(model, "try-error")) {
          return(if (sparse) rep(0, dim(data_m_fc)[1]) else 1)
        }
        model$vip_res[, 1]
      })
    }

    # Table with p-values, comparisons between the groups and intensities of all features
    write_posthoc_table <- function(statistics, statistic_names, file) {
      if (has_names) {
        feature_table <- cbind(data_m_fc_with_names, data_m_fc_withfeats[, -c(1:2)])
      } else {
        feature_table <- data_m_fc_withfeats
      }
      table <- as.data.frame(cbind(statistics, feature_table))
      colnames(table) <- as.character(c(statistic_names, colnames(feature_table)))
      write_named_table(table, file, has_names)
    }

    # Cross-validated accuracy of a support vector machine (object with class "try-error" if it fails)
    svm_accuracy <- function(x, y) {
      try(svm_cv(
        v = kfold, x = x, y = y, kname = svm_kernel, errortype = pred.eval.method, conflevel = 95, match_class_dist = match_class_dist
      ), silent = TRUE)
    }

    # ==== Analysis for every RSD threshold ====
    for (lf in seq_along(log2.fold.change.thresh_list)) {
      allmetabs_res <- {}
      classlabels_response_mat <- classlabels_response_mat_parent
      classlabels_sub <- classlabels_sub_parent
      classlabels_orig <- classlabels_orig_parent
      setwd(parentoutput_dir)
      log2.fold.change.thresh <- log2.fold.change.thresh_list[lf]

      # output folder, e.g. Stage2/limmasignalthresh0.8RSD1/
      method_label <- case_when(
        logistic_reg == TRUE ~ "logitreg",
        poisson_reg == TRUE ~ "poissonreg",
        featselmethod == "lmreg" ~ "lmreg",
        .default = parentfeatselmethod
      )
      output_dir <- paste0(
        output_dir1, method_label, if (robust.estimate) "robust",
        "signalthresh", group.missing.thresh, "RSD", log2.fold.change.thresh, "/"
      )
      dir.create(output_dir, showWarnings = FALSE)
      setwd(output_dir)
      dir.create("Figures", showWarnings = FALSE)
      dir.create("Tables", showWarnings = FALSE)
      data_m <- parent_data_m
      if (output.device.type == "pdf") {
        pdf(paste0("Figures/Results_RSD", log2.fold.change.thresh, ".pdf"), width = 10, height = 10)
      }

      # keep the features with a relative standard deviation above the threshold
      if (log2.fold.change.thresh >= 0) {
        if (log2.fold.change.thresh == 0) {
          log2.fold.change.thresh <- 0.001
        }
        abs_feat_rsds <- abs(feat_rsds)
        good_metabs <- which(abs_feat_rsds > log2.fold.change.thresh)
      } else {
        good_metabs <- seq(1, dim(data_m)[1])
      }
      if (length(good_metabs) == 0) {
        stop("Please decrease the maximum relative standard deviation (rsd.filt.thresh) threshold to ", max_rsd)
      }
      data_m_fc <- data_m[good_metabs, ]
      data_m_fc_withfeats <- data_matrix[good_metabs, c(1:2)]
      data_matrix <- data_matrix[good_metabs, ]

      # label of the intensity axis
      ylab_text_raw <- ylab_text
      ylab_text_2 <- case_when(
        znormtransform == TRUE ~ "scale normalized",
        quantile_norm == TRUE ~ "quantile normalized",
        .default = ""
      )
      intensity_scale <- if (log2transform == TRUE || input.intensity.scale == "log2") "log2 " else "Raw "
      ylab_text <- paste0(intensity_scale, ylab_text, " ", ylab_text_2)

      # names of the features that are left
      if (!is_missing(names_with_mz_time)) {
        data_m_fc_with_names <- merge(names_with_mz_time, data_m_fc_withfeats, by = c("mz", "time"))
        data_m_fc_with_names <- data_m_fc_with_names[match(feature_id(data_m_fc_withfeats), feature_id(data_m_fc_with_names)), ]
      }

      # ---- Plots before feature selection: intensities, outliers and PCA ----

      # box plots of at most 100 samples
      open_figure("Figures/SampleIntensityDistribution.png")
      par(mfrow = c(1, 1), family = "sans", cex = cex.plots)
      samples_to_plot <- seq_len(ncol(data_m_fc))
      if (ncol(data_m_fc) > 50) {
        samples_to_plot <- sample(x = samples_to_plot, size = min(100, ncol(data_m_fc)))
      }
      try(boxplot(data_m_fc[, samples_to_plot, drop = FALSE],
        main = "Intensity distribution across samples after preprocessing",
        xlab = "Samples", ylab = ylab_text, col = "white"
      ), silent = TRUE)
      close_figure()
      if (!is_missing(outlier.method)) {
        open_figure(paste0("Figures/OutlierDetection", outlier.method, ".png"))
        par(mfrow = c(1, 1), family = "sans", cex = cex.plots)
        outlier_detect(data_matrix = data_matrix, ncomp = 2, column.rm.index = c(1, 2), outlier.method = outlier.method[1])
        close_figure()
      }
      data_m_fc_withfeats <- cbind(data_m_fc_withfeats, data_m_fc)
      allmetabs_res_withnames <- {}
      feat_eval[lf] <- 0
      res_score_vec[lf] <- 0
      if (length(data_m_fc) >= dim(parent_data_m)[2]) {
        if (ncol(data_m_fc) < 30) {
          kfold <- ncol(data_m_fc)
        }
        feat_eval[lf] <- dim(data_m_fc)[1]

        # colors of the samples, ordered by group
        if (analysismode == "classification") {
          classlabels <- as.data.frame(classlabels)
          group_sizes <- vapply(class_labels_levels, function(group) sum(ordered_labels == group), numeric(1))
          patientcolors <- rep(col_vec[seq_along(class_labels_levels)], group_sizes)
        } else {
          analysistype <- "regression"
        }

        # remove features with the same name
        is_duplicate <- duplicated(data_m_fc_with_names$Name)
        if (any(is_duplicate)) {
          print("Duplicate features detected")
          print("Removing duplicate entries for the following features:")
          print(data_m_fc_with_names$Name[is_duplicate])
          data_m_fc_withfeats <- data_m_fc_withfeats[!is_duplicate, ]
          data_m_fc <- data_m_fc[!is_duplicate, ]
          data_matrix <- data_matrix[!is_duplicate, ]
          data_m <- data_m[!is_duplicate, ]
          data_m_fc_with_names <- data_m_fc_with_names[!is_duplicate, ]
        }

        # class labels for the PCA plots
        classlabels_orig_pca <- classlabels_orig
        if (analysismode == "classification") {
          if (pairedanalysis != TRUE && featselmethod == "lmreg") {
            classlabels_orig_pca <- as.data.frame(classlabels_orig_pca[, c(1:2)])
          }
          if (alphabetical.order == FALSE) {
            # the groups are in column 2 (and 3); after the subject IDs for repeated measurements
            n_columns <- ncol(classlabels_orig_pca)
            group_columns <- case_when(
              n_columns == 2 ~ 2,
              n_columns == 3 && pairedanalysis == TRUE ~ 3,
              n_columns == 3 ~ c(2, 3),
              n_columns == 4 && pairedanalysis == TRUE ~ c(3, 4),
              .default = NULL
            )
            classlabels_orig_pca <- arrange_samples(classlabels_orig_pca, group_columns, alphabetical = FALSE)
          }
        }

        # PCA with all features
        if (analysismode == "regression" || pca.global.eval == TRUE) {
          rownames(data_m_fc_withfeats) <- data_m_fc_with_names$Name
        }
        if (pca.global.eval == TRUE) {
          open_figure("Figures/PCAplots_allfeats.pdf", device = "pdf")
          plot_pca_intro("PCA using all features left after pre-processing")
          try(plot_pca_pages(data_m_fc_withfeats, classlabels_orig_pca, filename = "all"), silent = TRUE)
          close_figure()
        }

        # Every feature selection method below defines
        # - data_limma_fdrall_withfeats: table with the statistics of all features and the intensities
        # - goodip, sel.diffdrthresh: row numbers of the selected features, and TRUE/FALSE for every feature
        # - pvalues, fdr_adjust_pvalue, final.pvalues: for the methods that use p-values
        # ---- Feature selection: nearest shrunken centroids ----
        if (featselmethod == "pamr") {
          pamrthresh <- if (is_missing(fdrthresh) || fdrthresh > 0.5) pvalue.thresh else fdrthresh
          pamr.res <- do_pamr(
            X = data_m_fc, Y = classlabels, fdrthresh = pamrthresh, nperms = 1000,
            pamr.threshold.select.max = pamr.threshold.select.max, kfold = kfold
          )
          goodip <- pamr.res$feature.list
          if (length(goodip) < 1) {
            goodip <- NA
          }
          feature_rowindex <- seq(1, nrow(data_m_fc))
          discore_all <- pamr.res$max.discore.allfeats
          if (!is_missing(goodip)) {
            sel.diffdrthresh <- feature_rowindex %in% goodip
            max_absolute_standardized_centroids_thresh0 <- pamr.res$max.discore.allfeats[goodip]
            selected_id_withmztime <- cbind(data_m_fc_withfeats[goodip, c(1:2)], pamr.res$pam_toplist, max_absolute_standardized_centroids_thresh0)
            write.csv(selected_id_withmztime, file = "dscores.selectedfeats.csv", row.names = FALSE)
            rank_vec <- rank(-discore_all)
            max_absolute_standardized_centroids_thresh0 <- pamr.res$max.discore.allfeats
            data_limma_fdrall_withfeats <- cbind(max_absolute_standardized_centroids_thresh0, data_m_fc_withfeats)
            write.table(data_limma_fdrall_withfeats, file = "Tables/pamr_ranked_feature_table.txt", sep = "\t", row.names = FALSE)
          } else {
            goodip <- {}
            sel.diffdrthresh <- rep(FALSE, length(feature_rowindex))
          }
          rank_vec <- rank(-discore_all)
          pamr_ythresh <- pamr.res$max.discore.all.thresh - 0.00000001
        }

        # ---- Feature selection: SVM recursive feature elimination ----
        if (featselmethod == "rfesvm") {
          svm_classlabels <- classlabels[, 1]
          if (analysismode == "classification") {
            svm_classlabels <- as.data.frame(svm_classlabels)
          }
          run_rfe <- if (length(class_labels_levels) < 3) diffexpsvmrfe else diffexpsvmrfemulticlass
          rfesvmres <- run_rfe(x = t(data_m_fc), y = svm_classlabels, svmkernel = svm_kernel)
          featureRankedList <- rfesvmres$featureRankedList
          featureWeights <- as.numeric(rfesvmres$featureWeights)
          rank_vec <- seq(1, dim(data_m_fc_withfeats)[1])
          goodip <- featureRankedList[1:max_varsel]
          sel.diffdrthresh <- rank_vec %in% goodip
          # place of every feature in the ranking (1 = eliminated last)
          rank_vec <- order(featureRankedList)
          data_limma_fdrall_withfeats <- cbind(featureWeights, data_m_fc_withfeats)
        }

        # ---- Feature selection: limma, one factor ----

        if (featselmethod == "limma") {
          if (alphabetical.order == FALSE) {
            Factor1 <- factor_in_order(classlabels_dataframe[, 2])
          } else {
            Factor1 <- factor(classlabels_dataframe[, 2])
          }
          contrasts(Factor1) <- limma_contrasts(Factor1, limma.contrasts.type)
          design <- model.matrix(~Factor1)

          # linear model for every feature; the intercept is not needed afterwards
          if (pairedanalysis == TRUE) {
            corfit <- duplicateCorrelation(data_m_fc, design = design, block = subject_inf, ndups = 1)
            fit <- fit_limma(data_m_fc, design, limmarobust, subjects = subject_inf, correlation = corfit$consensus)
          } else {
            fit <- fit_limma(data_m_fc, design, limmarobust)
          }
          fit2 <- eBayes(fit[, -1])

          # two groups: moderated t test; more groups: F test
          p.value <- if (ncol(design) > 2) fit2$F.p.value else fit2$p.value
          adjusted.P.value <- adjust_pvalues(p.value, fdrmethod)

          # comparisons between the groups
          if (ncol(design) > 2) {
            if (limmadecideTests == TRUE) {
              results2 <- decideTests(fit2, method = "nestedF", adjust.method = "BH", p.value = fdrthresh)
              if (ncol(results2) < 5) {
                open_figure("Figures/LIMMA_venn_diagram.png")
                vennDiagram(results2, cex = 0.8)
                close_figure()
              }
            } else {
              results2 <- fit2$p.value
            }
            if (has_names) {
              posthoc_table <- cbind(p.value, adjusted.P.value, results2, data_m_fc_with_names, data_m_fc_withfeats[, -c(1:2)])
            } else {
              posthoc_table <- cbind(p.value, adjusted.P.value, results2, data_m_fc_withfeats)
              colnames(posthoc_table) <- c("P.value", "adjusted.P.value", colnames(results2), colnames(data_m_fc_withfeats))
            }
            filename <- paste0("Tables/limma", if (limmarobust) "robust", "_posthoc1wayanova_results.txt")
            write.table(as.data.frame(posthoc_table), file = filename, sep = "\t", row.names = FALSE)
          }

          pvalues <- p.value
          final.pvalues <- pvalues
          fdr_adjust_pvalue <- adjusted.P.value
          data_limma_fdrall_withfeats <- cbind(pvalues, fdr_adjust_pvalue, data_m_fc_withfeats)
          colnames(data_limma_fdrall_withfeats) <- c("P.value", "adjusted.P.value", colnames(data_m_fc_withfeats))
        }

        # ---- Feature selection: limma, two factors ----

        if (featselmethod == "limma2way") {
          # with repeated measurements, the second column has the subject IDs
          repeated <- analysistype == "twowayrepeat"
          colnames(classlabels_orig) <- c("SampleID", if (repeated) "SubjectNum", "Factor1", "Factor2")
          if (alphabetical.order == FALSE) {
            Factor1 <- factor_in_order(classlabels_orig$Factor1)
            Factor2 <- factor_in_order(classlabels_orig$Factor2)
          } else {
            Factor1 <- factor(classlabels_orig$Factor1)
            Factor2 <- factor(classlabels_orig$Factor2)
          }
          contrasts(Factor1) <- limma_contrasts(Factor1, limma.contrasts.type)
          contrasts(Factor2) <- limma_contrasts(Factor2, limma.contrasts.type)
          design <- model.matrix(~ Factor1 * Factor2)

          if (pairedanalysis == TRUE) {
            subjects <- subject_inf
            correlation <- duplicateCorrelation(data_m_fc, design = design, block = subject_inf, ndups = 1)$consensus
          } else {
            subjects <- NULL
            correlation <- NULL
          }
          fit <- fit_limma(data_m_fc, design, limmarobust, subjects, correlation)

          # fit again without the coefficients that could not be estimated for any feature
          missing_share <- apply(fit$coefficients, 2, function(x) mean(is.na(x)))
          if (any(missing_share == 1)) {
            design <- design[, -which(missing_share == 1)]
            fit <- fit_limma(data_m_fc, design, limmarobust, subjects, correlation)
          }
          fit2 <- eBayes(fit[, -1])

          p.value <- if (ncol(design) > 2) fit2$F.p.value else fit2$p.value
          adjusted.p.value <- adjust_pvalues(p.value, fdrmethod)

          # effects of the factors and of their interaction
          if (limmadecideTests == TRUE) {
            results2 <- decideTests(fit2, adjust.method = "BH", method = "nestedF", p.value = fdrthresh)
            if (ncol(results2) < 6) {
              open_figure("Figures/LIMMA_venn_diagram.png")
              vennDiagram(results2, cex = 0.8)
              close_figure()
            }
          } else {
            results2 <- fit2$p.value
          }
          if (has_names) {
            posthoc_table <- cbind(p.value, adjusted.p.value, results2, data_m_fc_with_names, data_m_fc_withfeats[, -c(1:2)])
          } else {
            posthoc_table <- cbind(p.value, adjusted.p.value, results2, data_m_fc_withfeats)
            colnames(posthoc_table) <- c("P.value", "adjusted.P.value", colnames(results2), colnames(data_m_fc_withfeats))
          }
          filename <- paste0("Tables/limma", if (limmarobust) "robust", "_2wayposthoc_pvalues.txt")
          write_named_table(posthoc_table, filename, has_names)

          classlabels_orig <- as.data.frame(classlabels_orig)
          pvalues <- p.value
          final.pvalues <- pvalues
          fdr_adjust_pvalue <- adjusted.p.value
          data_limma_fdrall_withfeats <- cbind(pvalues, fdr_adjust_pvalue, data_m_fc_withfeats)
          colnames(data_limma_fdrall_withfeats) <- c("P.value", "adjusted.P.value", colnames(data_m_fc_withfeats))
        }

        # ---- Feature selection: random forest ----
        if (featselmethod == "RF") {
          # variable importance (VIM) of all features, and the smallest importance that is selected
          data_m_fc_withfeats <- as.data.frame(data_m_fc_withfeats)
          data_m_fc <- as.data.frame(data_m_fc)
          if (rfconditional == TRUE) {
            cat("Performing random forest analysis using the cforest", sep = "\n")
            filename <- "RFconditional_VIM_allfeats.txt"
            rf_classlabels <- if (analysismode == "classification") classlabels[, 1] else as.numeric(as.data.frame(classlabels)[, 1])
            varimp_res2 <- do_rf_conditional(X = data_m_fc, classlabels = rf_classlabels, ntrees = numtrees, analysismode = analysismode)$rf_varimp
            varimp_rf_thresh <- max(0, min(varimp_res2[order(varimp_res2, decreasing = TRUE)[1:(max_varsel + 1)]], na.rm = TRUE))
          } else if (analysismode == "classification") {
            rf_classlabels <- classlabels[, 1]
            varimp_res2 <- do_rf_boruta(X = data_m_fc, classlabels = rf_classlabels)
            filename <- "RF_VIM_Boruta_allfeats.txt"
            varimp_rf_thresh <- 0
          } else {
            rf_classlabels <- classlabels
            varimp_res2 <- do_rf(X = data_m_fc, classlabels = rf_classlabels, ntrees = numtrees, analysismode)
            filename <- "RF_VIM_regression_allfeats.txt"
            varimp_res2 <- varimp_res2$rf_varimp

            # find the lowest value within the top max_varsel features to use as threshold
            varimp_rf_thresh <- min(varimp_res2[order(varimp_res2, decreasing = TRUE)[1:(max_varsel + 1)]], na.rm = TRUE)
          }
          names(varimp_res2) <- rownames(data_m_fc)
          varimp_res3 <- cbind(data_m_fc_withfeats[, c(1:2)], varimp_res2)
          rownames(varimp_res3) <- rownames(data_m_fc)
          filename <- paste0("Tables/", filename)
          write.table(varimp_res3, file = filename, sep = "\t", row.names = TRUE)
          sel.diffdrthresh <- varimp_res2 > varimp_rf_thresh
          goodip <- which(sel.diffdrthresh == TRUE)
          if (length(goodip) < 1) {
            print("No features were selected using the selection criteria.")
          }

          # bar plot of the top 10 selected features
          num_var_rf <- min(10, length(goodip))
          sorted_varimp_res <- varimp_res2[order(varimp_res2, decreasing = TRUE)[1:(num_var_rf)]]
          sorted_varimp_res <- rev(sort(sorted_varimp_res))
          open_figure("Figures/RF_selectfeats_VIMbarplot.png")
          plot_importance(sorted_varimp_res,
            main = paste0("Variable Importance Measure (VIM) \n(top ", length(sorted_varimp_res), " shown)\n"), ylab = "VIM"
          )
          close_figure()
          par(mfrow = c(1, 1))
          rank_num <- rank(-varimp_res2)
          data_limma_fdrall_withfeats <- cbind(varimp_res2, rank_num, data_m_fc_withfeats)
          colnames(data_limma_fdrall_withfeats) <- c("VIM", "Rank", colnames(data_m_fc_withfeats))
        }

        # ---- Feature selection: MARS ----
        if (featselmethod == "MARS") {
          marsres1 <- do_mars(X = data_m_fc, classlabels, analysismode, kfold)
          varimp_marsres1 <- marsres1$mars_varimp
          rownames(varimp_marsres1) <- rownames(data_m_fc)

          # column 4: importance by generalized cross validation (GCV)
          varimp_res2 <- varimp_marsres1[, 4]
          if (!is_missing(max_varsel)) {
            # select the top max_varsel features among those above mars.gcv.thresh
            max_varsel <- min(max_varsel, nrow(data_m_fc))
            sorted_varimp_res <- varimp_res2[order(varimp_res2, decreasing = TRUE)[1:(max_varsel)]]
            min_thresh <- min(sorted_varimp_res[which(sorted_varimp_res >= mars.gcv.thresh)], na.rm = TRUE)
          } else {
            min_thresh <- mars.gcv.thresh
          }
          sel.diffdrthresh <- varimp_res2 >= min_thresh
          goodip <- which(sel.diffdrthresh == TRUE)

          # bar plot of the top 10 selected features
          num_var_rf <- min(10, length(goodip))
          sorted_varimp_res <- varimp_res2[order(varimp_res2, decreasing = TRUE)[1:(num_var_rf)]]
          sorted_varimp_res <- sort(sorted_varimp_res)
          open_figure("Figures/MARS_selectfeats_GCVbarplot.png")
          plot_importance(sorted_varimp_res,
            main = paste0("Generalized cross validation (top ", length(sorted_varimp_res), " shown)\n"), ylab = "GCV"
          )
          close_figure()

          data_limma_fdrall_withfeats <- cbind(varimp_marsres1[, c(4, 6)], data_m_fc_withfeats)
          colnames(data_limma_fdrall_withfeats) <- c("GCV importance", "RSS importance", colnames(data_m_fc_withfeats))
        }

        # ---- Feature selection: PLS and sparse PLS ----
        if (featselmethod %in% c("pls", "o1pls", "o2pls", "spls", "o1spls", "o2spls")) {
          cat(paste0("Performing ", featselmethod, " analysis"), sep = "\n")
          classlabels <- as.data.frame(classlabels)
          if (is_missing(max_comp_sel)) {
            max_comp_sel <- pls_ncomp
          }
          rand_pls_sel <- {}

          # sparse PLS selects a fixed number of features (max_varsel); o1/o2: with orthogonal signal correction
          is_sparse <- featselmethod %in% c("spls", "o1spls", "o2spls")

          # Repeated measurements: the subject IDs are the first column of the labels. In a sparse
          # regression model they are the second column, after the sample IDs.
          pls_labels <- if (pairedanalysis == FALSE) {
            classlabels
          } else if (is_sparse || analysismode == "classification") {
            classlabels_sub
          } else {
            cbind(classlabels_sub[, 2], classlabels)
          }

          if (is_sparse) {
            set.seed(999)
          }
          plsres1 <- run_plsda(pls_labels, sparse = is_sparse)
          if (is(plsres1, "try-error")) {
            print(paste0(if (is_sparse) "sPLS" else "PLS", " could not be performed at RSD threshold: ", log2.fold.change.thresh))
            break
          }
          opt_comp <- plsres1$opt_comp

          # permutation test
          if (!is_missing(pls.permut.count) && pls.permut.count > 0) {
            rand_pls_sel <- permute_plsda(pls_labels, sparse = is_sparse)
          }
          if (is_sparse) {
            pls_vip_thresh <- 0
          }
          if (length(plsres1$bad_variables) > 0) {
            data_m_fc_withfeats <- data_m_fc_withfeats[-c(plsres1$bad_variables), ]
            data_m_fc <- data_m_fc[-c(plsres1$bad_variables), ]
          }
          if (!is_missing(pls.permut.count) && pls.permut.count > 0) {
            # how often was each feature selected with shuffled class labels?
            rand_pls_sel <- as.data.frame(t(as.data.frame(rand_pls_sel)))
            if (is_sparse) {
              rand_pls_sel[rand_pls_sel != 0] <- 1
            } else {
              rand_pls_sel[rand_pls_sel < pls_vip_thresh] <- 0
              rand_pls_sel[rand_pls_sel >= pls_vip_thresh] <- 1
            }
            rand_pls_sel_prob <- apply(rand_pls_sel, 2, sum) / pls.permut.count
            rand_pls_sel_fdr <- adjust_pvalues(rand_pls_sel_prob, fdrmethod)
            vip_res <- cbind(data_m_fc_withfeats[, c(1:2)], plsres1$vip_res, rand_pls_sel_prob, rand_pls_sel_fdr)
          } else {
            rand_pls_sel_fdr <- rep(0, nrow(data_m_fc_withfeats))
            rand_pls_sel_prob <- rep(0, nrow(data_m_fc_withfeats))
            vip_res <- cbind(data_m_fc_withfeats[, c(1:2)], plsres1$vip_res)
          }
          write.table(vip_res, file = "Tables/vip_res.txt", sep = "\t", row.names = FALSE)

          # one value per feature: maximum (or mean) of the VIP scores of the components.
          # Sparse PLS uses the absolute loadings; all features with a loading other than 0 are selected.
          max_comp_sel <- min(max_comp_sel, opt_comp)
          use_loadings <- is_sparse
          pls_vip <- if (use_loadings) abs(plsres1$vip_res) else plsres1$vip_res
          if (opt_comp > 1) {
            if (max_comp_sel > 1) {
              combine_components <- if (!use_loadings && pls.vip.selection == "mean") mean else max
              pls_vip <- apply(pls_vip[, c(1:max_comp_sel)], 1, combine_components)
            } else {
              pls_vip <- pls_vip[, c(1)]
            }
          }
          passes_threshold <- if (use_loadings) pls_vip != 0 else pls_vip >= pls_vip_thresh
          sel.diffdrthresh <- passes_threshold & rand_pls_sel_fdr < fdrthresh & rand_pls_sel_prob < pvalue.thresh
          goodip <- which(sel.diffdrthresh == TRUE)
          rank_vec <- order(pls_vip, decreasing = TRUE)
          ranked_vec <- pls_vip[rank_vec]
          rank_num <- match(pls_vip, ranked_vec)
          data_limma_fdrall_withfeats <- cbind(pls_vip, rank_num, data_m_fc_withfeats)
          colnames(data_limma_fdrall_withfeats) <- c(if (use_loadings) "Loading (absolute)" else "VIP", "Rank", colnames(data_m_fc_withfeats))
          write.table(data_limma_fdrall_withfeats,
            file = paste0("Tables/", parentfeatselmethod, "_variable_importance.txt"), sep = "\t", row.names = FALSE
          )
        }

        # ---- Feature selection: t and Wilcoxon tests ----

        classlabels_response_mat <- as.data.frame(classlabels_response_mat)

        if (featselmethod %in% c("ttestrepeat", "wilcoxrepeat")) {
          featselmethod <- sub("repeat$", "", featselmethod)
          pairedanalysis <- TRUE
        }

        if (featselmethod %in% c("ttest", "wilcox")) {
          groups <- as.factor(classlabels_response_mat[, 1])
          if (featselmethod == "ttest" && pairedanalysis == TRUE) {
            pvalues <- two_group_pvalues(data_m_fc, groups, class_labels_levels, t.test, num_nodes, paired = TRUE)
          } else if (featselmethod == "ttest") {
            pvalues <- two_group_pvalues(data_m_fc, groups, class_labels_levels, t.test, num_nodes)
          } else {
            pvalues <- two_group_pvalues(data_m_fc, groups, class_labels_levels, wilcox.test, num_nodes)
          }
          fdr_adjust_pvalue <- adjust_pvalues(pvalues, fdrmethod)
          pvalues <- as.data.frame(pvalues)
          final.pvalues <- pvalues
          data_limma_fdrall_withfeats <- cbind(pvalues, fdr_adjust_pvalue, data_m_fc_withfeats)
        }

        # ---- Feature selection: one-way ANOVA ----

        if (featselmethod == "lm1wayanova") {
          res1 <- fit_each_feature(data_m_fc, classlabels_response_mat, function(dataA) {
            dataA$Factor1 <- as.factor(dataA$Factor1)
            diffexponewayanova(dataA = dataA)
          }, num_nodes)
          anova_results <- collect_anova_results(res1, posthoc = "posthocfactor1")
          pvalues <- unlist(lapply(unname(res1), function(x) x$mainpvalues[1]))
          fdr_adjust_pvalue <- adjust_pvalues(pvalues, fdrmethod)
          pvalues <- as.data.frame(pvalues)
          final.pvalues <- pvalues

          # p-values with Tukey post hoc comparisons
          posthoc_names <- colnames(anova_results$posthoc)
          if (length(posthoc_names) < 1) {
            posthoc_names <- c("Factor1vs2")
          }
          write_posthoc_table(
            cbind(pvalues, fdr_adjust_pvalue, anova_results$posthoc), c("P.value", "adjusted.P.value", posthoc_names),
            file = paste0("Tables/lm1wayanova_", if (fdrmethod == "none") "pvalall" else "fdrall", "_posthoc.txt")
          )
          data_limma_fdrall_withfeats <- cbind(pvalues, fdr_adjust_pvalue, data_m_fc_withfeats)
        }

        # ---- Feature selection: linear, logistic and Poisson regression ----

        if (featselmethod == "lmreg") {
          if (logistic_reg == TRUE) {
            if (length(levels(classlabels_response_mat[, 1])) > 2) {
              print("More than 2 classes found. Skipping logistic regression analysis.")
              next
            }

            # 0 and 1
            classlabels_response_mat[, 1] <- as.numeric((classlabels_response_mat[, 1])) - 1
            fileheader <- "logitreg"
          } else if (poisson_reg == TRUE) {
            fileheader <- "poissonreg"
            classlabels_response_mat[, 1] <- as.numeric((classlabels_response_mat[, 1]))
          } else {
            fileheader <- "lmreg"
          }

          cl <- start_workers(num_nodes)
          res1 <- workers_apply(cl, data_m_fc, 1, function(x, classlabels_response_mat, logistic_reg, poisson_reg, robust.estimate, vcovHC.type) {
            diffexplmreg(dataA = response_table(x, classlabels_response_mat), logistic_reg, poisson_reg, robust.estimate, vcovHC.type)
          }, classlabels_response_mat, logistic_reg, poisson_reg, robust.estimate, vcovHC.type)
          stop_workers(cl)
          res1 <- unname(res1)

          # p-value of the first term (the class or the response) is used for the selection
          pvalues <- unlist(lapply(res1, function(x) x$mainpvalues[1]))
          fdr_adjust_pvalue <- adjust_pvalues(pvalues, fdrmethod)
          pvalues <- as.data.frame(pvalues)
          final.pvalues <- pvalues
          data_limma_fdrall_withfeats <- cbind(pvalues, fdr_adjust_pvalue, data_m_fc_withfeats)
          colnames(data_limma_fdrall_withfeats) <- c("P.value", "adjusted.P.value", colnames(data_m_fc_withfeats))

          # table with p-value, estimate, standard error and statistic of all terms (also covariates)
          all_inf_mat <- do.call(rbind, lapply(res1, function(x) {
            cbind(t(x$mainpvalues), t(x$estimates), t(x$stderr), t(x$statistic))
          }))
          terms <- colnames(t(res1[[length(res1)]]$mainpvalues))
          data_allinf_withfeats <- cbind(all_inf_mat, data_m_fc_withfeats)
          colnames(data_allinf_withfeats) <- c(
            paste0("P.value_", terms), paste0("Estimate_", terms), paste0("StdError_var_", terms), paste0("t-statistic_", terms),
            colnames(data_m_fc_withfeats)
          )

          # add the adjusted p-values and put the p-values first
          pval_columns <- grep(colnames(data_allinf_withfeats), pattern = "P.value")
          fdr_adjusted_pvalue <- get_fdr_adjusted_pvalue(data_matrix = data_allinf_withfeats, fdrmethod = fdrmethod)
          column_names <- c(
            colnames(data_allinf_withfeats)[pval_columns], colnames(fdr_adjusted_pvalue), colnames(data_allinf_withfeats)[-pval_columns]
          )
          data_allinf_withfeats <- cbind(data_allinf_withfeats[, pval_columns], fdr_adjusted_pvalue, data_allinf_withfeats[, -c(pval_columns)])
          colnames(data_allinf_withfeats) <- column_names
          write.table(data_allinf_withfeats, file = paste0("Tables/", fileheader, "_pval_coef_stderr.txt"), sep = "\t", row.names = FALSE)
        }

        # ---- Feature selection: mixed models for repeated measurements, one factor ----

        if (featselmethod == "lm1wayanovarepeat") {
          cat("Performing one-way ANOVA with repeated measurements analysis using nlme::lme()", sep = "\n")
          res1 <- fit_each_feature(data_m_fc, classlabels_response_mat, diffexplmonewayanovarepeat, num_nodes,
            subject_inf = subject_inf, modeltype = modeltype
          )
          anova_results <- collect_anova_results(res1, drop_failed = TRUE)
          if (length(anova_results$failed) > 0) {
            data_m_fc_withfeats <- data_m_fc_withfeats[-anova_results$failed, ]
            data_m_fc <- data_m_fc[-anova_results$failed, ]
          }
          pvalues1 <- anova_results$main[, 1]
          fdr_adjust_pvalue1 <- adjust_pvalues(pvalues1, fdrmethod)

          statistics <- cbind(pvalues1, fdr_adjust_pvalue1, anova_results$posthoc)
          statistic_names <- c("Factor1.P.value", "Factor1.adjusted.P.value", colnames(anova_results$posthoc))
          write_posthoc_table(statistics, statistic_names, file = "Tables/onewayanovarepeat_with_posthoc_comparisons.txt")

          fdr_adjust_pvalue <- fdr_adjust_pvalue1
          final.pvalues <- pvalues1
          data_limma_fdrall_withfeats <- cbind(statistics, data_m_fc_withfeats)
          colnames(data_limma_fdrall_withfeats) <- c(statistic_names, colnames(data_m_fc_withfeats))
        }

        if (featselmethod == "lmregrepeat") {
          cat("Performing linear regression with repeated measurements analysis using nlme::lme()", sep = "\n")

          # the first column is the response, the other columns are covariates
          covariates <- classlabels_response_mat
          colnames(covariates) <- paste0("Factor", seq_len(ncol(covariates)))
          res1 <- fit_each_feature(data_m_fc, covariates, diffexplmregrepeat, num_nodes,
            subject_inf = subject_inf, modeltype = modeltype, covar.matrix = if (ncol(covariates) > 1) covariates[, -c(1)] else NA
          )
          res2 <- as.data.frame(t(res1))
          colnames(res2) <- c("pvalue", "coefficient", "std.error", "t.value")

          # leave out the features without a result because the model did not converge
          failed <- which(is.na(res2$pvalue))
          if (length(failed) == nrow(res2)) {
            stop("The mixed model could not be fitted for any feature. Please try another lme.modeltype, e.g. \"lme.RI\".")
          }
          if (length(failed) > 0) {
            print(paste0("Features left out because the mixed model could not be fitted: ", length(failed)))
            data_m_fc_withfeats <- data_m_fc_withfeats[-failed, ]
            data_m_fc <- data_m_fc[-failed, ]
            res2 <- res2[-failed, ]
          }
          pvalues <- res2$pvalue
          fdr_adjust_pvalue <- adjust_pvalues(pvalues, fdrmethod)
          pvalues <- as.data.frame(pvalues)
          final.pvalues <- pvalues
          data_limma_fdrall_withfeats <- cbind(pvalues, fdr_adjust_pvalue, data_m_fc_withfeats)
        }

        # ---- Feature selection: two-way ANOVA, also for repeated measurements ----

        if (featselmethod %in% c("lm2wayanova", "lm2wayanovarepeat")) {
          repeated <- featselmethod == "lm2wayanovarepeat"
          if (repeated) {
            cat("Performing two-way ANOVA with repeated measurements analysis using nlme::lme()", sep = "\n")
            res1 <- fit_each_feature(data_m_fc, classlabels_response_mat, diffexplmtwowayanovarepeat, num_nodes,
              subject_inf = subject_inf, modeltype = modeltype
            )
          } else {
            cat("Performing two-way ANOVA analysis with Tukey post hoc comparisons", sep = "\n")
            res1 <- fit_each_feature(data_m_fc, classlabels_response_mat, diffexplmtwowayanova, num_nodes)
            save(res1, file = "tukeyhsd_plots.Rda")
          }
          anova_results <- collect_anova_results(res1, drop_failed = repeated)
          if (length(anova_results$failed) > 0) {
            data_m_fc_withfeats <- data_m_fc_withfeats[-anova_results$failed, ]
            data_m_fc <- data_m_fc[-anova_results$failed, ]
          }

          # columns: factor 1, factor 2 and interaction
          main_pval_mat <- anova_results$main[, 1:3, drop = FALSE]
          main_fdr_mat <- do.call(cbind, lapply(1:3, function(i) adjust_pvalues(main_pval_mat[, i], fdrmethod)))
          write_posthoc_table(
            cbind(
              main_pval_mat[, 1], main_fdr_mat[, 1], main_pval_mat[, 2], main_fdr_mat[, 2], main_pval_mat[, 3], main_fdr_mat[, 3],
              anova_results$posthoc
            ),
            c(
              "Factor1.P.value", "Factor1.adjusted.P.value", "Factor2.P.value", "Factor2.adjusted.P.value",
              "Interact.P.value", "Interact.adjusted.P.value", colnames(anova_results$posthoc)
            ),
            file = paste0("Tables/twowayanova", if (repeated) "repeat", "_with_posthoc_comparisons.txt")
          )

          # heatmaps of the features that are significant for a factor or for the interaction
          effect_groups <- list(
            as.character(classlabels_response_mat[, 1]),
            as.character(classlabels_response_mat[, 2]),
            paste0(classlabels_response_mat[, 1], ":", classlabels_response_mat[, 2])
          )
          effect_names <- c("Factor1", "Factor2", "Factor1xFactor2")
          effect_titles <- if (repeated) c("Factor 1", "Factor 2", "Factor 1 x Factor 2") else c("Factor1", "Factor2", "Factor1 x Factor2")
          for (i in 1:3) {
            significant <- which(main_fdr_mat[, i] < fdrthresh)
            if (length(significant) > 0) {
              open_figure(paste0("Figures/HCA_", effect_names[i], "selectedfeats.png"))
              plot_hca(
                data_m_fc_withfeats[significant, ], as.data.frame(cbind(classlabels_orig[, 1], effect_groups[[i]])),
                mainlab = effect_titles[i], study.design = if (repeated) "oneway" else analysistype,
                alphacol = if (repeated && i == 2) alphacol else 0.3
              )
              close_figure()
            } else {
              print(paste0("No significant features for ", effect_titles[i], "."))
            }
          }

          # features are selected by their smallest p-value
          pvalues <- row_min(main_pval_mat)
          final.pvalues <- pvalues
          fdr_adjust_pvalue <- row_min(main_fdr_mat)
          data_limma_fdrall_withfeats <- cbind(final.pvalues, fdr_adjust_pvalue, data_m_fc_withfeats)
          colnames(data_limma_fdrall_withfeats) <- c(
            "P.value.Min(Factor1,Factor2,Interaction)", "adjusted.P.value.Min(Factor1,Factor2,Interaction)", colnames(data_m_fc_withfeats)
          )
        }

        # ---- Selected features ----

        if (uses_pvalues(featselmethod)) {
          sel.diffdrthresh <- fdr_adjust_pvalue < fdrthresh & final.pvalues < pvalue.thresh
          goodip <- which(sel.diffdrthresh == TRUE)
          classlabels <- as.data.frame(classlabels)
          if (length(goodip) < 1 && featselmethod %in% c("limma", "limma2way")) {
            print("No features selected.")
          }
        }
        pred_acc <- 0
        feat_sigfdrthresh[lf] <- length(goodip)
        if (kfold > dim(data_m_fc)[2]) {
          kfold <- dim(data_m_fc)[2]
        }

        # ---- Fold changes, Manhattan and volcano plots, heatmap ----
        if (analysismode == "classification") {
          if (length(goodip) > 0 & dim(data_m_fc)[2] >= kfold) {
            if (alphabetical.order == FALSE) {
              Targetvar <- factor_in_order(classlabels[, 1])
            } else {
              Targetvar <- factor(classlabels[, 1])
            }

            # mean and standard deviation of every group
            dataA <- cbind(Targetvar, t(data_m_fc))
            dataA <- as.data.frame(dataA)
            dataA$Targetvar <- factor(Targetvar)
            dataA[, -c(1)] <- apply(dataA[, -c(1)], 2, function(x) {
              as.numeric(as.character(x))
            })
            df.summary <- aggregate(x = dataA, by = list(as.factor(dataA$Targetvar)), function(x) {
              mean(x, na.rm = TRUE)
            })
            df.summary.sd <- aggregate(x = dataA[, -c(1)], by = list(as.factor(dataA$Targetvar)), function(x) {
              sd(x, na.rm = TRUE)
            })
            df2 <- as.data.frame(df.summary[, -c(1:2)])
            group_means <- t(df.summary)
            colnames(group_means) <- paste0("mean", levels(as.factor(dataA$Targetvar)))
            group_means <- cbind(data_m_fc_withfeats[, c(1:2)], group_means[-c(1:2), ])
            group_sd <- t(df.summary.sd)
            colnames(group_sd) <- paste0("std.dev", levels(as.factor(dataA$Targetvar)))
            group_sd <- cbind(data_m_fc_withfeats[, c(1:2)], group_sd[-c(1), ])

            # Fold change: largest difference between two group means on the log2 scale
            if (log2transform == FALSE && input.intensity.scale != "log2" && znormtransform == FALSE) {
              df2 <- log2(df2 + 0.0000001)
            }
            cl <- start_workers(num_nodes)
            maxfoldchange <- workers_apply(cl, df2, 2, largest_difference)
            stop_workers(cl)
            if (log2transform == FALSE && input.intensity.scale != "log2" && znormtransform == TRUE) {
              print("Using Z-score change threshold of")
              print(foldchangethresh)
            }
            goodipfoldchange <- which(abs(maxfoldchange) > foldchangethresh)

            # direction of the change, for the colors in the plots
            zvec <- if (length(class_labels_levels) == 2) maxfoldchange else NA

            # distances between the axis labels of the Manhattan plots
            d4 <- as.data.frame(data_limma_fdrall_withfeats)
            x1increment <- 10 * floor(round_up_nice(max(d4$mz)[1]) / 10 / 10)
            x2increment <- 10 * floor(round_up_nice(max(d4$time)[1]) / 10 / 10)
            if (x2increment < 1) {
              x2increment <- 0.5
            }
            if (x1increment < 1) {
              x1increment <- 0.5
            }

            # Manhattan and volcano plots. The y axis depends on the feature selection method.
            if (uses_pvalues(featselmethod)) {
              logp <- minus_log10(d4[, 1])
              y2thresh <- (-1) * log10(pvalue.thresh)
              ythresh <- if (fdrmethod == "none") y2thresh else min(logp[goodip], na.rm = TRUE)
              draw_manhattan_plots("-logp", "above the dashed horizontal line",
                yvec = logp, ythresh = ythresh, yincrement = 1,
                ylab = "(-)log10p", ylab_time = "-log10p", y2thresh = y2thresh
              )
              draw_volcano_plot("Figures/VolcanoPlot.png", "-logp",
                yvec = logp, ythresh = ythresh, up_or_down = zvec, ylab = "-log10(p-value)", y2thresh = y2thresh
              )
            } else if (featselmethod %in% pls_methods) {
              yvec_val <- data_limma_fdrall_withfeats[, 1]

              # features that were also selected with shuffled class labels
              bad.feature.index <- {}
              if (!is_missing(pls.permut.count)) {
                vip_res <- as.data.frame(vip_res)
                bad.feature.index <- which(vip_res$rand_pls_sel_prob >= pvalue.thresh | vip_res$rand_pls_sel_fdr >= fdrthresh)
              }
              if (!is_sparse) {
                draw_manhattan_plots("VIP", "above the dashed horizontal line",
                  yvec = yvec_val, ythresh = pls_vip_thresh, yincrement = 0.5, ylab = "VIP", bad.feature.index = bad.feature.index
                )
                draw_volcano_plot("Figures/VolcanoPlot_VIP_vs_foldchange.png", "VIP",
                  yvec = yvec_val, ythresh = pls_vip_thresh, up_or_down = maxfoldchange, ylab = "VIP", bad.feature.index = bad.feature.index
                )
              } else {
                draw_manhattan_plots("|loading|", "with non-zero loadings",
                  yvec = yvec_val, ythresh = 0, yincrement = 0.1, ylab = "Loading (absolute)", bad.feature.index = bad.feature.index
                )
                draw_volcano_plot("Figures/VolcanoPlot_Loading_vs_foldchange.png", "(absolute) Loading",
                  yvec = yvec_val, ythresh = 0, up_or_down = maxfoldchange, ylab = "(absolute) Loading", yincrement = 0.1,
                  bad.feature.index = bad.feature.index
                )
              }
            } else if (featselmethod == "pamr") {
              yvec_val <- data_limma_fdrall_withfeats[, 1]
              draw_manhattan_plots("max |standardized centroids (d-statistic)|", "with above the horizontal line",
                yvec = yvec_val, ythresh = pamr_ythresh, yincrement = 0.1, ylab = "d-statistic (absolute) at threshold=0", bad.feature.index = NA
              )
              draw_volcano_plot("Figures/VolcanoPlot_Dstatistic_vs_foldchange.png", "(absolute) max standardized centroid (d-statistic)",
                yvec = yvec_val, ythresh = pamr_ythresh, up_or_down = maxfoldchange, ylab = "(absolute) d-statistic at threshold=0",
                yincrement = 0.1, bad.feature.index = NA
              )
            }

            # the selected features also have to pass the fold change threshold
            goodip <- intersect(goodip, goodipfoldchange)
            if (length(goodip) > 0) {
              feat_sigfdrthresh[lf] <- length(goodip)
              best_feats <- goodip
            } else {
              print("No features meet the fold change criteria.")
            }
          } else if (dim(data_m_fc)[2] < kfold) {
            print("Number of samples is too small to calculate cross-validation accuracy.")
          }
          if (length(goodip) < 1) {
            print(paste0("Number of features left after RSD filtering: ", dim(data_m_fc)[1]))
            print(paste0("Number of selected features: ", length(goodip)))
            try(dev.off(), silent = TRUE)
            next
          }

          # feature names as row names
          if (!is_missing(names_with_mz_time)) {
            data_m_fc_withfeats_A1 <- merge(names_with_mz_time, data_m_fc_withfeats, by = c("mz", "time"))
            same_order <- match(feature_id(data_m_fc_withfeats), feature_id(data_m_fc_withfeats_A1))
            rownames(data_m_fc_withfeats) <- as.character(data_m_fc_withfeats_A1$Name[same_order])
          } else {
            rownames(data_m_fc_withfeats) <- as.character(paste(data_m_fc_withfeats[, 1], data_m_fc_withfeats[, 2], sep = "_"))
          }

          # ---- Heatmap of the selected features ----
          if (length(goodip) > 2) {
            goodfeats <- unique(as.data.frame(data_m_fc_withfeats[goodip, ]))
            if (anyDuplicated(rownames(goodfeats)) > 0) {
              print("WARNING: Duplicated features found. Removing duplicate entries.")
              goodfeats <- goodfeats[!duplicated(rownames(goodfeats)), ]
            }
            data_m <- as.matrix(goodfeats[, -c(1:2)])
            rownames(data_m) <- rownames(goodfeats)
            data_m <- unique(data_m)
            X <- t(data_m)
            if (!is_missing(names_with_mz_time)) {
              goodfeats_with_names <- merge(names_with_mz_time, goodfeats, by = c("mz", "time"))
              same_order <- match(paste0(goodfeats$mz, "_", goodfeats$time), paste0(goodfeats_with_names$mz, "_", goodfeats_with_names$time))
              goodfeats_with_names <- goodfeats_with_names[same_order, ]
              goodfeats_name <- goodfeats_with_names$Name
              rownames(goodfeats) <- goodfeats_name
            }
            open_figure("Figures/HCA_All_selectedfeats.png", type = "cairo")
            plot_hca(goodfeats, classlabels_orig)
            close_figure()
          }
        } else {
          # ---- The same for regression ----
          cat("Analysis summary:", sep = "\n")
          cat(paste0("Number of samples: ", dim(data_m_fc)[2]), sep = "\n")
          cat(paste0("Number of features in the original dataset: ", num_features_total), sep = "\n")
          cat(paste0("Number of features left after preprocessing: ", dim(data_m_fc)[1]), sep = "\n")
          cat(paste0("Number of selected features: ", length(goodip)), sep = "\n")
          if (length(goodip) >= 1) {
            # direction of the association, for the colors in the plots
            zvec <- NA
            if (featselmethod == "lmreg") {
              estimates <- read.table(paste0("Tables/", fileheader, "_pval_coef_stderr.txt"), sep = "\t", header = TRUE)
              zvec <- estimates[, grep("Estimate_", colnames(estimates))[1]]
            }

            # distances between the axis labels
            d4 <- as.data.frame(data_limma_fdrall_withfeats)
            x1increment <- (10 * floor(max(d4$mz) / 10 / 10))
            x2increment <- (10 * floor(max(d4$time) / 10 / 10))

            if (uses_pvalues(featselmethod)) {
              sel.diffdrthresh <- fdr_adjust_pvalue < fdrthresh & final.pvalues < pvalue.thresh
              goodip <- which(sel.diffdrthresh == TRUE)
              classlabels <- as.data.frame(classlabels)
              logp <- minus_log10(d4[, 1])
              draw_manhattan_plots("-logp", "above the dashed horizontal line",
                yvec = logp, ythresh = min(logp[goodip], na.rm = TRUE), yincrement = 1, ylab = "-logP", y2thresh = (-1) * log10(pvalue.thresh)
              )
            } else if (featselmethod %in% c("pls", "o1pls", "o2pls")) {
              draw_manhattan_plots("VIP", "above the dashed horizontal line",
                yvec = data_limma_fdrall_withfeats[, 1], ythresh = pls_vip_thresh, yincrement = 0.5, ylab = "VIP"
              )
            } else if (featselmethod %in% c("spls", "o1spls", "o2spls")) {
              draw_manhattan_plots("|loading|", "with non-zero loadings",
                yvec = data_limma_fdrall_withfeats[, 1], ythresh = 0, yincrement = 0.1, ylab = "Loading"
              )
            }

            # cross-validation is only used for classification
            termA <- (-1)
            pred_acc <- termA
          }

          # ---- Selected features of this RSD threshold ----
          goodfeats <- as.data.frame(data_m_fc_withfeats[sel.diffdrthresh == TRUE, ])
          goodip <- which(sel.diffdrthresh == TRUE)

          # regression: the first threshold with selected features is the best one
          res_score <- termA
          if (length(which(sel.diffdrthresh == TRUE)) > 0) {
            if (res_score < best_cv_res) {
              best_feats <- goodip
              best_cv_res <- res_score
              best_limma_res <- data_limma_fdrall_withfeats[sel.diffdrthresh == TRUE, ]
            }
          } else {
            res_score <- (9999999)
          }
          res_score_vec[lf] <- res_score
          goodfeats <- unique(goodfeats)
          if (length(which(is.na(goodfeats$mz))) > 0) {
            goodfeats <- goodfeats[-which(is.na(goodfeats$mz)), ]
          }
          if (!is_missing(names_with_mz_time)) {
            goodfeats_with_names <- merge(names_with_mz_time, goodfeats, by = c("mz", "time"))
            goodfeats_with_names <- goodfeats_with_names[match(feature_id(goodfeats), feature_id(goodfeats_with_names)), ]
            goodfeats_name <- goodfeats_with_names$Name
          } else {
            goodfeats_name <- as.character(paste(goodfeats[, 1], goodfeats[, 2], sep = "_"))
          }

          # ---- Clusters of samples and features, based on the selected features ----
          if (length(which(sel.diffdrthresh == TRUE)) > 2) {
            rownames(goodfeats) <- goodfeats_name
            data_m <- as.matrix(goodfeats[, -c(1:2)])
            rownames(data_m) <- rownames(goodfeats)
            X <- t(data_m)

            # cluster the rows (features) and columns (samples)
            hr <- try(hclust(as.dist(1 - cor(t(data_m), method = cor.method, use = "pairwise.complete.obs"))), silent = TRUE)
            hc <- try(hclust(as.dist(1 - cor(data_m, method = cor.method, use = "pairwise.complete.obs"))), silent = TRUE)
            if (heatmap.col.opt[1] == "RdBu") {
              heatmap.col.opt <- "redblue"
            }
            heatmap_cols <- heatmap_palette(heatmap.col.opt, other = "brewer")
            if (is(hr, "try-error") || is(hc, "try-error")) {
              print("Hierarchical clustering can not be performed. ")
            } else {
              # clusters: cut the trees at half of their height
              mycl_samples <- cutree(hc, h = max(hc$height) / 2)
              mycl_metabs <- cutree(hr, h = max(hr$height) / 2)
              cluster_sizes <- table(mycl_samples)
              patientcolors <- rep(topo.colors(length(cluster_sizes)), cluster_sizes)
              open_figure("Figures/HCA_all_selectedfeats.png")
              h73 <- heatmap.2(data_m,
                Rowv = as.dendrogram(hr), Colv = as.dendrogram(hc), col = heatmap_cols, scale = if (znormtransform == FALSE) "row" else "none",
                key = TRUE, symkey = FALSE, density.info = "none", trace = "none", cexRow = 1, cexCol = 1, xlab = "", ylab = "",
                main = "Using all selected features", labRow = hca.labRow.value, labCol = hca.labCol.value
              )
              close_figure()

              # table in the order of the heatmap
              ord_data <- cbind(mycl_metabs[rev(h73$rowInd)], goodfeats[rev(h73$rowInd), c(1:2)], data_m[rev(h73$rowInd), h73$colInd])
              colnames(ord_data)[1] <- "mz_cluster_label"
              write.table(ord_data, file = "Tables/Clustering_based_sorted_intensity_data.txt", sep = "\t", row.names = FALSE)

              # clusters of the samples
              sample_clust_num <- mycl_samples[h73$colInd]
              classlabels <- as.data.frame(classlabels)
              temp1 <- classlabels[h73$colInd, ]
              temp3 <- cbind(temp1, sample_clust_num)
              rnames1 <- rownames(temp3)
              temp4 <- cbind(rnames1, temp3)
              temp4 <- as.data.frame(temp4)
              if (analysismode == "regression") {
                temp3 <- temp4[, -c(1)]
                temp3 <- as.data.frame(temp3)
                temp3 <- apply(temp3, 2, as.numeric)
                temp_vec <- as.vector(temp3[, 1])
                names(temp_vec) <- as.character(temp4[, 1])
                open_figure("Figures/Barplot_dependent_variable_ordered_by_HCA.png")
                barplot(
                  temp_vec,
                  col = "brown", ylab = "Y", cex.axis = 0.5, cex.names = 0.5,
                  main = "Dependent variable levels in samples; \n ordered based on hierarchical clustering"
                )
                close_figure()
              }
              write.table(temp4, file = "Tables/Sample_clusterlabels.txt", sep = "\t", row.names = FALSE)
            }
          }
        }

        # class labels without the subject IDs (or without the covariates)
        classlabels_orig <- classlabels_orig_parent
        if (pairedanalysis == TRUE) {
          classlabels_orig <- classlabels_orig[, -c(2)]
        } else if (featselmethod == "lmreg") {
          classlabels_orig <- classlabels_orig[, c(1:2)]
          classlabels_orig <- as.data.frame(classlabels_orig)
        }

        # ---- Differential network analysis ----

        # rank of the features by the change of their connections between the groups
        degree_rank <- rep(1, nrow(data_m_fc_withfeats))
        if (analysismode == "classification" && degree_rank_method == "diffrank") {
          degree_eval_res <- diffrank_eval(
            X = data_m_fc_withfeats, Y = classlabels_orig, sigfeats = data_m_fc_withfeats[goodip, c(1:2)], sigfeatsind = goodip,
            num_nodes = num_nodes, abs.cor.thresh = abs.cor.thresh, cor.fdrthresh = cor.fdrthresh, alphabetical.order = alphabetical.order,
            node_names = rownames(data_m_fc_withfeats), plot_graph_bool = plot_DiNa_graph,
            degree.centrality.method = degree.centrality.method, networktype = networktype
          )
          if (!is(degree_eval_res, "try-error")) {
            degree_rank <- degree_eval_res$all$DiffRank
          }
        }

        # ---- Tables with the results of all features and of the selected features ----
        sample_names_vec <- colnames(data_m_fc_withfeats[, -c(1:2)])
        results_label <- case_when(
          logistic_reg == TRUE ~ "logitreg",
          poisson_reg == TRUE ~ "poissonreg",
          .default = parentfeatselmethod
        )

        # rank of the features by their importance (1 = best for p-values)
        if (analysismode == "classification") {
          diffexp_rank <- case_when(
            featselmethod %in% c("pamr", "rfesvm") ~ rank_vec,
            featselmethod == "MARS" ~ rank((-1) * data_limma_fdrall_withfeats[, 2]),
            .default = rank(data_limma_fdrall_withfeats[, 2])
          )
        } else {
          diffexp_rank <- case_when(
            featselmethod %in% c("pamr", "rfesvm") ~ rank_vec,
            featselmethod == "MARS" ~ rank((-1) * data_limma_fdrall_withfeats[, 1]),
            uses_pvalues(featselmethod) && featselmethod != "lmregrepeat" ~ rank(data_limma_fdrall_withfeats[, 1]),
            .default = rank(data_limma_fdrall_withfeats[, 2])
          )
        }

        if (analysismode == "classification") {
          if (uses_pvalues(featselmethod)) {
            if (pvalue.dist.plot == TRUE) {
              if (output.device.type != "pdf") {
                pdf("Figures/pvalue.distribution.pdf", width = 10, height = 8)
              }
              plot_pvalue_distribution(data_limma_fdrall_withfeats[, 2])
              if (output.device.type != "pdf") {
                dev.off()
              }
            }
            par(mfrow = c(1, 1))
          }

          # add the fold change, the ranks, and the mean and standard deviation of every group
          fold.change.log2 <- maxfoldchange
          allmetabs_res <- cbind(fold.change.log2, degree_rank, diffexp_rank, data_limma_fdrall_withfeats)
          allmetabs_res_withnames <- merge(group_means, group_sd, by = c("mz", "time"))
          allmetabs_res_withnames <- merge(allmetabs_res_withnames, allmetabs_res, by = c("mz", "time"))
        } else {
          allmetabs_res <- cbind(diffexp_rank, data_limma_fdrall_withfeats)
          allmetabs_res_withnames <- allmetabs_res
        }

        # add the names of the features, and sort by mz and time
        if (!is_missing(names_with_mz_time)) {
          allmetabs_res_withnames <- merge(names_with_mz_time, allmetabs_res_withnames, by = c("mz", "time"))
          allmetabs_res_withnames <- sort_by_mz_time(allmetabs_res_withnames)
        } else if (analysismode == "classification") {
          Name <- paste(allmetabs_res_withnames$mz, allmetabs_res_withnames$time, sep = "_")
          allmetabs_res_withnames <- sort_by_mz_time(as.data.frame(cbind(Name, allmetabs_res_withnames)))
        }
        write_named_table(allmetabs_res_withnames, paste0("Tables/", results_label, "results_allfeatures.txt"), has_names)

        if (analysismode == "regression" || length(goodip) >= 1) {
          selected_rows <- match(feature_id(data_m_fc_withfeats[goodip, ]), feature_id(allmetabs_res_withnames))
          goodfeats <- as.data.frame(allmetabs_res_withnames[selected_rows, ])
          goodfeats_allfields <- goodfeats
          selected_label <- if (logistic_reg || poisson_reg) results_label else featselmethod
          write.table(goodfeats, file = paste0(selected_label, "results_selectedfeatures.txt"), sep = "\t", row.names = FALSE)
        }
        if (analysismode == "classification" && length(rocfeatlist) > length(goodip)) {
          rocfeatlist <- rocfeatlist[-which(rocfeatlist > length(goodip))]
        }

        # selected features, best first: mz, time and intensities
        if (length(goodip) > 1) {
          if (analysismode == "regression") {
            try(dev.off(), silent = TRUE)
          }
          if (analysismode == "classification" || featselmethod %in% c("lmreg", pls_methods, "RF", "MARS")) {
            goodfeats <- goodfeats[order(goodfeats$diffexp_rank, decreasing = FALSE), ]
          }
          goodfeats_name <- goodfeats$Name
          sample_columns <- which(colnames(goodfeats) %in% sample_names_vec)
          column_names <- c("mz", "time", colnames(goodfeats)[sample_columns])
          goodfeats <- goodfeats[, c(which(colnames(goodfeats) == "mz"), which(colnames(goodfeats) == "time"), sample_columns)]
          colnames(goodfeats) <- column_names

          if (analysismode == "regression" && nrow(goodfeats) >= 3 && pca.stage2.eval == TRUE) {
            open_figure("Figures/PCAplots_selectedfeats.pdf", device = "pdf")
            plot_pca_intro("PCA using selected features after feature selection")
            par(mfrow = c(1, 1), family = "sans", cex = cex.plots)
            rownames(goodfeats) <- NULL
            plot_pca_pages(goodfeats, classlabels_orig, filename = "selected")
            close_figure()
          }
          goodfeats_temp <- goodfeats

          # ---- Classification: ROC curves and cross-validated accuracy ----
          if (analysismode == "classification" && nrow(goodfeats) >= 1 && length(goodip) >= 1) {
            # defaults if the accuracy is not calculated
            pred_acc <- (-1)
            permut_acc <- (-1)
            if (!is_missing(rocclassifier)) {
              # ROC curve for two classes
              if (length(class_labels_levels) == 2) {
                roc_res <- try(get_roc(
                  dataA = goodfeats_temp, classlabels = classlabels, classifier = rocclassifier, kname = "radial",
                  rocfeatlist = rocfeatlist, rocfeatincrement = rocfeatincrement,
                  mainlabel = "Training set ROC curve using top features", newdevice = output.device.type != "pdf"
                ), silent = TRUE)
              }

              # cross-validated accuracy with all selected features
              subdata <- t(goodfeats[, -c(1:2)])
              svm_model <- svm_accuracy(subdata, classlabels)
              if (is(svm_model, "try-error")) {
                print("SVM could not be performed. Please try lowering the kfold or set kfold=total number of samples for Leave-one-out CV. Skipping to the next step.")
                print(svm_model)
              } else {
                pred_acc <- svm_model$avg_acc

                # mean accuracy with shuffled class labels
                if (!is_missing(cv.perm.count)) {
                  print("Calculating permuted CV accuracy")
                  cl <- start_workers(num_nodes)
                  permut_acc <- workers_lapply(cl, 1:cv.perm.count, function(p1) {
                    rand_order <- sample(1:dim(classlabels)[1], size = dim(classlabels)[1])
                    classlabels_permut <- as.data.frame(classlabels[rand_order, ])
                    svm_permut_res <- svm_accuracy(subdata, classlabels_permut)
                    if (is(svm_permut_res, "try-error")) NA else svm_permut_res$avg_acc
                  })
                  stop_workers(cl)
                  permut_acc <- round(mean(unlist(permut_acc), na.rm = TRUE), 2)
                  print("mean Permuted accuracy is:")
                  print(permut_acc)
                }
              }
            }

            # Score of this RSD threshold: accuracy above the permuted accuracy, with a penalty for the
            # expected number of false positives
            termA <- 100 * pred_acc
            exp_fp <- 1
            if (uses_pvalues(featselmethod)) {
              n_tested <- if (fdrmethod == "none") nrow(data_m_fc) else feat_sigfdrthresh[lf]
              exp_fp <- (n_tested * fdrthresh) + 1
            }
            termB <- (dim(parent_data_m)[1] * dim(parent_data_m)[1]) / (dim(data_m_fc)[1] * dim(data_m_fc)[1] * 100)
            res_score <- (100 * (termA - permut_acc)) - (feat_weight * termB * exp_fp)
            res_score <- round(res_score, 2)
            if (res_score > best_cv_res) {
              best_feats <- goodip
              best_cv_res <- res_score
              best_limma_res <- data_limma_fdrall_withfeats[goodip, ]
            }
            pred_acc <- round(pred_acc, 2)
            res_score_vec[lf] <- res_score
            if (pred.eval.method %in% c("CV", "AUC", "BER")) {
              feat_sigfdrthresh_cv[lf] <- pred_acc
              feat_sigfdrthresh_permut[lf] <- permut_acc
            }

            # summary on the screen
            cat("Analysis summary:", sep = "\n")
            if (!is_missing(factor1_msg)) {
              cat(factor1_msg, sep = "\n")
            }
            if (!is_missing(factor2_msg)) {
              cat(factor2_msg, sep = "\n")
            }
            cat(paste0("Number of samples: ", dim(data_m_fc)[2]), sep = "\n")
            cat(paste0("Number of features in the original dataset: ", num_features_total), sep = "\n")
            cat(paste0("Number of features left after preprocessing: ", dim(data_m_fc)[1]), sep = "\n")
            cat(paste0("Number of selected features: ", length(goodip)), sep = "\n")
            if (!is_missing(rocclassifier)) {
              cat(case_when(
                pred.eval.method == "CV" ~ paste0(kfold, "-fold CV accuracy: ", pred_acc),
                pred.eval.method == "AUC" ~ paste0("ROC area under the curve (AUC) is : ", pred_acc),
                pred.eval.method == "BER" ~ paste0(kfold, "-fold CV balanced accuracy rate is: ", pred_acc)
              ), sep = "\n")
              if (!is_missing(cv.perm.count)) {
                cat(case_when(
                  pred.eval.method == "CV" ~ paste0("Permuted ", kfold, "-fold CV accuracy: ", permut_acc),
                  pred.eval.method == "AUC" ~ paste0("Permuted ROC area under the curve (AUC) is : ", permut_acc),
                  pred.eval.method == "BER" ~ paste0("Permuted balanced accuracy rate is : ", permut_acc)
                ), sep = "\n")
              }
            }

            # accuracy with the best feature, the best two features, and so on
            if (!is_missing(rocclassifier)) {
              xvec <- if (nrow(goodfeats_temp) < length(rocfeatlist)) 1:nrow(goodfeats_temp) else rocfeatlist
              yvec <- unlist(lapply(xvec, function(i) {
                svm_model <- svm_accuracy(t(goodfeats_temp[1:i, -c(1:2)]), classlabels)
                if (is(svm_model, "try-error")) NA else svm_model$avg_acc
              }))
              ylab_text <- case_when(
                pred.eval.method == "CV" ~ paste0(pred.eval.method, " accuracy (%)"),
                pred.eval.method == "BER" ~ paste0("Balanced accuracy", " (%)"),
                .default = paste0("AUC", " (%)")
              )
              if (length(yvec) > 0) {
                open_figure("Figures/kfoldCV_forward_selection.png")
                try(plot(
                  x = xvec, y = yvec,
                  main = "k-fold CV classification accuracy based on forward selection of top features",
                  xlab = "Feature index", ylab = ylab_text, type = "b",
                  col = "#0072B2", cex.main = 0.7
                ), silent = TRUE)
                close_figure()
                cv_mat <- cbind(xvec, yvec)
                colnames(cv_mat) <- c("Feature Index", ylab_text)
                write.table(cv_mat, file = "Tables/kfold_cv_mat.txt", sep = "\t")
              }
            }

            # ---- PCA with the selected features ----
            num_sig_feats <- nrow(goodfeats)
            if (num_sig_feats < 3) {
              pca.stage2.eval <- FALSE
            }
            if (pca.stage2.eval == TRUE) {
              pca_comp <- min(10, dim(X)[2])
              p1 <- pcaMethods::pca(X, method = "rnipals", center = TRUE, scale = "uv", cv = "q2", nPcs = pca_comp)
              open_figure("Figures/PCAdiagnostics_selectedfeats.png")
              p2 <- plot(p1, col = c("darkgrey", "grey"), main = "PCA diagnostics after variable selection")
              print(p2)
              close_figure()
            }

            # names of the features as row names
            goodfeats_temp_with_names <- merge(names_with_mz_time, goodfeats_temp, by = c("mz", "time"))
            same_order <- match(paste0(goodfeats_temp$mz, "_", goodfeats_temp$time), paste0(goodfeats_temp_with_names$mz, "_", goodfeats_temp_with_names$time))
            goodfeats_temp_with_names <- goodfeats_temp_with_names[same_order, ]
            rownames(goodfeats_temp) <- goodfeats_temp_with_names$Name
            if (num_sig_feats >= 3 & pca.stage2.eval == TRUE) {
              open_figure("Figures/PCAplots_selectedfeats.pdf", device = "pdf")
              plot_pca_intro("PCA using selected features after feature selection")
              par(mfrow = c(1, 1), family = "sans", cex = cex.plots)
              plot_pca_pages(goodfeats_temp, classlabels_orig_pca, filename = "selected")
              close_figure()
            }

            # ---- Line plots and summary statistics of the selected features ----

            # label of the intensity axis, depending on the normalization
            if (log2transform == TRUE || input.intensity.scale == "log2") {
              ylab_text_2 <- case_when(
                znormtransform == TRUE ~ "scale normalized",
                quantile_norm == TRUE ~ "quantile normalized",
                eigenms_norm == TRUE ~ "EigenMS normalized",
                sva_norm == TRUE ~ "SVA normalized",
                .default = ""
              )
              ylab_text <- paste0("log2 intensity ", ylab_text_2)
            } else {
              ylab_text_2 <- case_when(
                znormtransform == TRUE ~ "scale normalized",
                quantile_norm == TRUE ~ "quantile normalized",
                medcenter == TRUE ~ "median centered",
                lowess_norm == TRUE ~ "LOWESS normalized",
                rangescaling == TRUE ~ "range scaling normalized",
                paretoscaling == TRUE ~ "pareto scaling normalized",
                mstus == TRUE ~ "MSTUS normalized",
                vsn_norm == TRUE ~ "VSN normalized",
                .default = ""
              )
              ylab_text <- paste0("Intensity ", ylab_text_2)
            }
            par(mfrow = c(1, 1), family = "sans", cex = cex.plots)

            # line plots and the summary table have the same arguments
            summarize_selected <- function(summary_function) {
              summary_function(
                X = goodfeats_temp, Y = classlabels_orig, feature_table_file = NA, parentoutput_dir = getwd(), class_labels_file = NA,
                lineplot.col.opt = lineplot.col.opt, alphacol = alphacol, col_vec = col_vec, pairedanalysis = pairedanalysis,
                point.cex.val = pca.cex.val, legendlocation = legendlocation, pca.ellipse = pca.ellipse,
                ellipse.conf.level = ellipse.conf.level, filename = "selected", ylabel = plot.ylab_text, error.bar = error.bar,
                cex.plots = cex.plots, lineplot.lty.option = lineplot.lty.option, timeseries.lineplots = timeseries.lineplots,
                name = goodfeats_name, study.design = analysistype, alphabetical.order = alphabetical.order,
                multiple.figures.perpanel = multiple.figures.perpanel, plot.height = plots.height, plot.width = plots.width
              )
            }
            if (pairedanalysis == TRUE || timeseries.lineplots == TRUE) {
              if (output.device.type != "pdf") {
                open_figure("Figures/Lineplots_selectedfeats.pdf", device = "pdf")
                par(mfrow = c(1, 1), family = "sans", cex = cex.plots)
              }
              summarize_selected(get_lineplots)
              close_figure()
            }
            summarize_selected(get_data_summary)
            if (nrow(goodfeats) < 1) {
              print(paste0("No features selected for ", featselmethod))
            }
            goodfeats <- goodfeats[, -c(1:2)]

            # intensities before normalization
            goodfeats_raw <- data_matrix_beforescaling
            same_order <- match(paste0(goodfeats_temp$mz, "_", goodfeats_temp$time), paste0(goodfeats_raw$mz, "_", goodfeats_raw$time))
            goodfeats_raw <- goodfeats_raw[same_order, ]
            goodfeats_name <- as.character(goodfeats_name)

            # ---- Correlations between the selected features ----
            if (pairwise.correlation.analysis == TRUE) {
              close_figure()
              open_figure("Figures/Pairwise.correlation.plots.pdf", device = "pdf")
              par(mfrow = c(1, 1), family = "sans", cex = cex.plots, cex.main = 0.7)
              rownames(goodfeats_temp) <- goodfeats_name

              # Pairwise correlations between selected features
              cor1 <- cor(t(goodfeats_temp[, -c(1:2)]), method = cor.method, use = "p")
              fdr_adjust_pvalue <- try(suppressWarnings(fdrtool(
                as.vector(cor1[upper.tri(cor1)]),
                statistic = "correlation", verbose = FALSE, plot = FALSE
              )), silent = TRUE)
              if (is(fdr_adjust_pvalue, "try-error")) {
                print(fdr_adjust_pvalue)
              }

              # keep the correlations above the threshold with a small q-value
              cor1[(abs(cor1) < abs.cor.thresh)] <- 0
              newnet <- cor1
              newnet[upper.tri(newnet)][fdr_adjust_pvalue$qval > cor.fdrthresh] <- 0
              newnet[lower.tri(newnet)] <- t(newnet)[lower.tri(newnet)]
              newnet <- as.matrix(newnet)
              cor1 <- newnet
              heatmap.2(cor1,
                col = rev(brewer.pal(11, "RdBu")), Rowv = TRUE, Colv = TRUE, scale = "none", key = TRUE, symkey = FALSE, density.info = "none",
                trace = "none", main = "Pairwise correlations between selected features", cexRow = 0.5, cexCol = 0.5, cex.main = 0.7
              )

              # table with one row per pair of features (upper triangle only), also used for the network plots
              cor1.upperTriangle <- cor1
              cor1.upperTriangle[!upper.tri(cor1, diag = FALSE)] <- NA
              correlations_melted <- na.omit(melt_matrix(cor1.upperTriangle, value.name = "correlationCoef"))
              colnames(correlations_melted) <- c("from", "to", "weight")
              correlations_melted <- as.data.frame(correlations_melted)
              correlations_melted$from <- paste0("X", correlations_melted$from)
              correlations_melted$to <- paste0("Y", correlations_melted$to)
              write.table(correlations_melted, file = "Tables/pairwise.correlations.selectedfeatures.linkmatrix.txt", sep = "\t", row.names = FALSE)
              if (ncol(cor1) > 1000) {
                plot_graph(correlations_melted,
                  filename = "sigfeats_top1000pairwisecor", interactive = FALSE, maxnodesperclass = 1000, label.cex = network.label.cex,
                  mtext.val = "Top 1000 pairwise correlations between selected features"
                )
              }
              try(plot_graph(correlations_melted,
                filename = "sigfeats_pairwisecorrelations", interactive = FALSE, maxnodesperclass = NA, label.cex = network.label.cex,
                mtext.val = "Pairwise correlations between selected features"
              ), silent = TRUE)
              close_figure()
            }

            # ---- Box plots of the selected features ----

            close_figure()
            if (boxplot.type == "simple") {
              open_figure("Figures/Boxplots.selectedfeats.normalized.pdf", device = "pdf")
            }
            par(mfrow = c(1, 1), family = "sans", cex = cex.plots)
            if (generate.boxplots == TRUE) {
              if (normalization.method != "none") {
                plot_selected_boxplots(goodfeats_temp,
                  ylabel = paste0("(Normalized) ", ylab_text), filename = "Figures/Boxplots.selectedfeats.normalized"
                )
              } else {
                plot.boxplots.raw <- TRUE
                goodfeats_raw <- goodfeats_temp
              }
              close_figure()

              if (plot.boxplots.raw == TRUE) {
                if (boxplot.type == "simple") {
                  open_figure("Figures/Boxplots.selectedfeats.raw.pdf", device = "pdf")
                }
                par(mfrow = c(1, 1), family = "sans", cex = cex.plots)
                plot_selected_boxplots(goodfeats_raw, ylabel = ylab_text_raw, filename = "Figures/Boxplots.selectedfeats.raw")
                close_figure()
              }
            }

            # ---- Global clustering of the samples with all features ----
            if (globalclustering == TRUE) {
              print("Performing global clustering using EM")
              open_figure("Figures/GlobalclusteringEM.png")

              # Mclust() looks for this function in the calling environment
              mclustBIC <- mclust::mclustBIC
              m1 <- mclust::Mclust(t(data_m_fc_withfeats[, -c(1:2)]))
              EMcluster <- m1$classification
              col_vec <- colorRampPalette(brewer.pal(10, "RdBu"))(length(levels(as.factor(classlabels_orig[, 2]))))
              t1 <- table(EMcluster, classlabels_orig[, 2])
              par(mfrow = c(1, 1))
              plot(t1, col = col_vec, main = "EM cluster labels\n using all features", cex.axis = 1, ylab = "Class", xlab = "Cluster number")
              par(xpd = TRUE)
              try(legend("bottomright", legend = levels(classlabels_orig[, 2]), text.col = col_vec, pch = 13, cex = 0.4), silent = TRUE)
              par(xpd = FALSE)
              t1 <- cbind(EMcluster, classlabels_orig[, 2])
              write.table(t1, file = "Tables/EM_clustering_labels_using_allfeatures.txt", sep = "\t")
              close_figure()
              print("Performing global clustering using HCA")
              open_figure("Figures/GlobalclusteringHCA.png")
              if (heatmap.col.opt[1] == "RdBu") {
                heatmap.col.opt <- "redblue"
              }
              heatmap_cols <- heatmap_palette(heatmap.col.opt, other = "brewer")
              c1 <- cor(as.matrix(data_m_fc_withfeats[, -c(1:2)]), method = cor.method, use = "pairwise.complete.obs")
              d2 <- as.dist(1 - c1)
              clust1 <- hclust(d2)
              hr <- try(hclust(as.dist(1 - cor(t(data_m_fc_withfeats), method = cor.method, use = "pairwise.complete.obs"))), silent = TRUE)
              h73 <- heatmap.2(as.matrix(data_m_fc_withfeats[, -c(1:2)]),
                Rowv = as.dendrogram(hr), Colv = as.dendrogram(clust1),
                col = heatmap_cols, scale = "row", key = TRUE, symkey = FALSE, density.info = "none", trace = "none",
                cexRow = 1, cexCol = 1, xlab = "", ylab = "", main = "Global clustering\n using all features",
                ColSideColors = patientcolors, labRow = FALSE, labCol = FALSE
              )
              clust_res <- cutreeDynamic(distM = as.matrix(d2), dendro = clust1, cutHeight = 0.95, minClusterSize = 2, deepSplit = 4, verbose = FALSE)
              HCAcluster <- clust_res
              t1 <- table(HCAcluster, classlabels_orig[, 2])
              plot(t1,
                col = col_vec, main = "HCA (Cutree Dynamic) cluster labels\n using all features",
                cex.axis = 1, ylab = "Class", xlab = "Cluster number"
              )
              par(xpd = TRUE)
              try(legend("bottomright", legend = levels(classlabels_orig[, 2]), text.col = col_vec, pch = 13, cex = 0.4), silent = TRUE)
              par(xpd = FALSE)
              t1 <- cbind(HCAcluster, classlabels_orig[, 2])
              write.table(t1, file = "Tables/HCA_clustering_labels_using_allfeatures.txt", sep = "\t")
              close_figure()
            }
          } else {
            goodfeats <- goodfeats[, -c(1:2)]
          }
        }
        if (length(goodip) > 0) {
          try(dev.off(), silent = TRUE)
        }
      } else {
        try(dev.off(), silent = TRUE)
        break
      }

      # ---- WGCNA module preservation ----
      if (analysismode == "classification" & WGCNAmodules == TRUE) {
        open_figure("Figures/WGCNA_preservation_plot.png")
        print("Performing WGCNA: generating preservation plot")
        pres <- try(do_wgcna(X = data_m_fc_withfeats, Y = classlabels_orig, sigfeats = data_m_fc_withfeats[goodip, c(1:2)]), silent = TRUE)
        if (is(pres, "try-error")) {
          print("WGCNA could not be performed. Error: ")
          print(pres)
        }
        close_figure()
      }
    }

    # ---- Summary table with one row per RSD threshold ----
    setwd(parentoutput_dir)
    summary_res <- cbind(log2.fold.change.thresh_list, feat_eval, feat_sigfdrthresh, feat_sigfdrthresh_cv, feat_sigfdrthresh_permut, res_score_vec)
    exp_fp <- case_when(
      !uses_pvalues(featselmethod) ~ rep(NA, nrow(summary_res)),
      fdrmethod == "none" ~ round(fdrthresh * feat_eval),
      .default = round(fdrthresh * feat_sigfdrthresh)
    )
    summary_res <- cbind(summary_res, exp_fp)
    colnames(summary_res) <- c(
      "RSD.thresh", "Number of features left after RSD filtering", "Number of features selected",
      paste0(pred.eval.method, "-accuracy"), paste0(pred.eval.method, " permuted accuracy"), "Score", "Expected_False_Positives"
    )

    # statistic for the functional class scoring
    type.statistic <- if (uses_pvalues(featselmethod)) "pvalue" else "other"
    if (length(allmetabs_res) > 0) {
      stat_val <- allmetabs_res[, 4]
    }
    featselmethod <- parentfeatselmethod
    file_name <- paste0(parentoutput_dir, "/Results_summary_", featselmethod, ".txt")
    write.table(summary_res, file = file_name, sep = "\t", row.names = FALSE)
    if (output.device.type == "pdf") {
      try(dev.off(), silent = TRUE)
    }

    # ---- Scatter plots (regression) ----

    if (length(best_feats) > 1) {
      if (analysismode == "regression") {
        setwd(output_dir)
        pdf("Figures/Scatterplots.pdf")
        if (is_missing(xlab_text)) {
          xlab_text <- ""
        }
        get_scatter_plots(
          X = goodfeats_temp, Y = classlabels_orig, parentoutput_dir = output_dir, newdevice = FALSE, ylabel = ylab_text, xlabel = xlab_text,
          name = goodfeats_name, cex.plots = cex.plots, scatterplot.col.opt = scatterplot.col.opt
        )
        dev.off()
      }
      setwd(parentoutput_dir)
      if (analysismode == "classification") {
        data_m_fc_withfeats <- cbind(data_matrix[, c(1:2)], data_m_fc)
        goodfeats <- best_limma_res[order(best_limma_res$mz), -c(1:2)]
      }
      try(unlink("Rplots.pdf"), silent = TRUE)

      # ---- Correlation network of the selected features ----

      if (globalcor == TRUE) {
        if (length(best_feats) <= 2) {
          cat("Can not perform network analysis. Too few metabolites.", sep = "\n")
        } else if (!is_missing(abs.cor.thresh)) {
          setwd(output_dir)
          data_m_fc_withfeats <- as.data.frame(data_m_fc_withfeats)
          goodfeats <- as.data.frame(goodfeats)
          sigfeats_index <- which(feature_id(data_m_fc_withfeats) %in% feature_id(goodfeats))
          if (networktype == "complete") {
            mwan_fdr <- try(do_cor(data_matrix,
              subindex = sigfeats_index, targetindex = NA, outloc = output_dir, networkscope = "global", cor.method, abs.cor.thresh, cor.fdrthresh,
              max.cor.num, net_node_colors, net_legend, newdevice = TRUE
            ), silent = TRUE)
          } else if (networktype == "GGM") {
            mwan_fdr <- try(get_partial_cornet(data_matrix,
              sigfeats.index = sigfeats_index, targeted.index = NA, networkscope = "global",
              cor.method, abs.cor.thresh, cor.fdrthresh, outloc = output_dir, net_node_colors, net_legend, newdevice = TRUE
            ), silent = TRUE)
          } else {
            print("Invalid option. Please use complete or GGM.")
          }
        }
      }
    }

    # ---- Functional class scoring ----

    setwd(output_dir)
    unlink("fdrtoolB.pdf", force = TRUE)
    if (!is_missing(target.data.annot)) {
      if (has_names) {
        metab_data <- data.frame(Name = allmetabs_res_withnames$Name, Statistic = stat_val)
      } else {
        metab_data <- cbind(allmetabs_res[, c("mz", "time")], Statistic = stat_val)
      }
      fcs_res <- get_fcs(
        kegg_species_code = kegg_species_code, database = database, target.data = metab_data,
        target.data.annot = target.data.annot, reference_set = reference_set,
        type.statistic = type.statistic, fcs.min.hits = fcs.min.hits
      )
      write.table(fcs_res, file = "Tables/functional_class_scoring.txt", sep = "\t", row.names = TRUE)
      if (length(fcs_res) > 0) {
        # plot the 10 classes with the smallest p-values
        fcs_res_filt <- fcs_res[which(fcs_res$p.MaxMean < pvalue.thresh), ]
        fcs_res_filt <- head(fcs_res_filt[order(fcs_res_filt$p.MaxMean), ], 10)
        fcs_res_filt$Name <- gsub(as.character(fcs_res_filt$SetName), pattern = " - Homo sapiens \\(human\\)", replacement = "")

        # the permutation p-values can be 0
        fcs_res_filt$pvalue <- (-1) * log10(pmax(fcs_res_filt$p.MaxMean, 0.001))
        fcs_res_filt <- fcs_res_filt[order(fcs_res_filt$pvalue, decreasing = FALSE), ]
      } else {
        fcs_res_filt <- fcs_res
      }
      if (length(fcs_res_filt) > 0 && nrow(fcs_res_filt) > 0) {
        fcs_res_filt$Name <- factor_in_order(fcs_res_filt$Name)
        p <- ggplot(fcs_res_filt, aes(x = Name, y = pvalue)) +
          geom_col(color = "orange", fill = "orange", width = 0.7) +
          coord_flip() +
          labs(x = "", y = "(-)log10pvalue", title = paste0("Functional classes significant at p<", pvalue.thresh, " threshold")) +
          theme_simple() +
          theme(plot.title = element_text(size = 10), axis.text = element_text(size = 10))
        p <- p + geom_hline(yintercept = (-1) * log10(pvalue.thresh), linetype = "dotted", linewidth = 0.7)
        pdf("Figures/Functional_Class_Scoring.pdf")
        print(p)
        dev.off()
      }
      print(paste0(featselmethod, " processing done."))
    }

    # ---- Clean up and return the results ----
    setwd(parentoutput_dir)
    try(unlink(paste0(output_dir, "/Rplots.pdf")), silent = TRUE)
    if (removeRda == TRUE) {
      unlink("*.Rda", force = TRUE, recursive = TRUE)
    }
    cat("", sep = "\n")
    return(list(
      "diffexp_metabs" = goodfeats_allfields, "mw.an.fdr" = mwan_fdr, "targeted.an.fdr" = targetedan_fdr,
      "classlabels" = classlabels_orig, "all_metabs" = allmetabs_res_withnames, "roc_res" = roc_res
    ))
  }
