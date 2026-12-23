# Comparison of normalization methods

# Runs several normalization methods and compares clustering, silhouettes and PCA
compare.normalization <-
  function(Xmat = NA, Ymat = NA, Zmat = NA, feature_table_file = NA, parentoutput_dir, class_labels_file = NA, num_replicates = 3, feat.filt.thresh = NA, summarize.replicates = TRUE, summary.method = "mean",
           all.missing.thresh = 0.5, group.missing.thresh = 0.7,
           missing.val = 0, samplermindex = NA, rep.max.missing.thresh = 0.5, summary.na.replacement = "zeros", pairedanalysis = FALSE,
           normalization.method = c(
             "all", "log2quantilenorm", "log2transform", "znormtransform", "lowess_norm", "quantile_norm", "rangescaling",
             "paretoscaling", "mstus", "eigenms_norm", "vsn_norm", "sva_norm", "tic_norm", "cubicspline_norm", "mad_norm"
           ), input.intensity.scale = "raw",
           abs.cor.thresh = 0.4, pvalue.thresh = 0.05, cor.fdrthresh = 0.2, cex.plots = 0.7, plots.width = 8, plots.height = 8, plots.res = 600,
           plots.type = "cairo", heatmap.col.opt = "RdBu", cor.method = "pearson", pca.ellipse = FALSE, ground_truth_file = NA, cutree.method = "dynamic", rsd.filt.thresh = 1, alphabetical.order = TRUE, analysistype = "classification", lme.modeltype = "RI",
           study.design = c("multiclass", "onewayanova", "twowayanova", "onewayanovarepeat", "twowayanovarepeat"), log2.transform.constant = 1,
           featselmethod = "limma", similarity.matrix = "correlation", ...) {
    old_session <- save_session()
    on.exit(restore_session(old_session), add = TRUE)
    study.design <- study.design[1]
    parentoutput_dir <- make_output_dir(parentoutput_dir)

    if (is_missing(Xmat)) {
      Xmat <- read.table(feature_table_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
    }

    if (is_missing(Ymat)) {
      Ymat <- read.table(class_labels_file, sep = "\t", header = TRUE)
    }

    if (!is_missing(ground_truth_file)) {
      Zmat <- read.table(ground_truth_file, sep = "\t", header = TRUE)
    }

    study.design <- study.design[1]
    if (study.design == "multiclass" | study.design == "onewayanova") {
      print("Treating column B as class labels")
      cnames <- colnames(Ymat)
      cnames[2] <- c("Class")
      colnames(Ymat) <- cnames
    } else {
      if (study.design == "onewayanovarepeat") {
        print("Treating column B as subject IDs, column C as class labels")
        Ymat <- Ymat[, -c(2)]
        cnames <- colnames(Ymat)
        cnames[2] <- c("Class")
        colnames(Ymat) <- cnames
      } else {
        if (study.design == "twowayanovarepeat") {
          print("Treating column B as subject IDs, column C as factor 1, and column D as factor 2")
          Ymat <- Ymat[, -c(2)]
          Ymat[, 2] <- as.factor(Ymat[, 2]):as.factor(Ymat[, 3])
          Ymat <- Ymat[, -3]
          cnames <- colnames(Ymat)
          cnames[2] <- c("Class")
          colnames(Ymat) <- cnames
        } else {
          if (study.design == "twowayanova") {
            print("Treating column B as factor 1 and column C as factor 2")

            Ymat[, 2] <- as.factor(Ymat[, 2]):as.factor(Ymat[, 3])
            Ymat <- Ymat[, -3]
            cnames <- colnames(Ymat)
            cnames[2] <- c("Class")
            colnames(Ymat) <- cnames
          }
        }
      }
    }

    normalization.method <- tolower(normalization.method)

    if (normalization.method[1] == c("all")) {
      normalization.method <- c("log2quantilenorm", "log2transform", "znormtransform", "lowess_norm", "quantile_norm", "rangescaling", "paretoscaling", "mstus", "eigenms_norm", "vsn_norm", "sva_norm", "tic_norm", "cubicspline_norm", "mad_norm")
    }

    if (normalization.method[1] == c("none")) {
      print("Using raw data")
    }
    valid_norm_options <- c(
      "log2quantilenorm", "log2transform", "znormtransform", "lowess_norm", "quantile_norm", "rangescaling", "paretoscaling", "mstus",
      "eigenms_norm", "vsn_norm", "sva_norm", "none", "tic_norm", "cubicspline_norm", "mad_norm"
    )

    data_matrix_list <- new("list")

    rnames_xmat <- colnames(Xmat)
    rnames_xmat <- tolower(rnames_xmat)

    rnames_ymat <- colnames(Ymat)
    rnames_ymat <- tolower(rnames_ymat)

    check_ylabel <- regexpr(rnames_ymat, pattern = "^((class)|(factor))", perl = TRUE)

    if (length(which(check_ylabel > 0)) < 1) {
      stop("No column named Class found in the class labels file. Please use the name Class for the column with the main outcome.")
    }

    colnames(Ymat) <- rnames_ymat

    check_xlabel <- regexpr(rnames_xmat[1], pattern = "^(name|Name)", perl = TRUE)
    if (check_xlabel > 0) {
      cnames1 <- colnames(Xmat)
      cnames1[1] <- "Name"

      colnames(Xmat) <- cnames1

      rnames_xmat <- colnames(Xmat[, -c(1)])
      rnames_ymat <- Ymat[, 1]
    } else {
      rnames_xmat <- colnames(Xmat[, -c(1:2)])
      rnames_ymat <- Ymat[, 1]
    }

    # ---- Normalize and cluster with each method ----
    data_matrix_list <- lapply(1:length(normalization.method), function(i) {
      if (normalization.method[i] %in% valid_norm_options) {
        print("###################")

        print("          ")

        dir.create(parentoutput_dir, showWarnings = FALSE)
        setwd(parentoutput_dir)
        dir.create(normalization.method[i], showWarnings = FALSE)
        setwd(normalization.method[i])
        outloc <- paste(parentoutput_dir, "/", normalization.method[i], sep = "")

        print(outloc)
        fname1 <- paste(normalization.method[i], ".pdf", sep = "")

        pdf(fname1)
        par(mfrow = c(1, 1), family = "sans", cex = cex.plots)

        if (!is_missing(featselmethod)) {
          if (featselmethod == "lmreg" | featselmethod == "logitreg" | featselmethod == "poissonreg" | featselmethod == "lmregrobust" | featselmethod == "logitregrobust" | featselmethod == "poissonregrobust" | featselmethod == "limma" | featselmethod == "limma1way" | featselmethod == "MARS" | featselmethod == "RF" | featselmethod == "pls" | featselmethod == "o1pls" | featselmethod == "o2pls" | featselmethod == "lmreg" | featselmethod == "logitreg" | featselmethod == "spls" | featselmethod == "o1spls" | featselmethod == "o2spls" | featselmethod == "rfesvm" | featselmethod == "pamr" | featselmethod == "poissonreg" | featselmethod == "ttest" | featselmethod == "wilcox" | featselmethod == "lm1wayanova") {
            Ymat <- Ymat[, c(1:2)]
          }
        } else {
          print("Treating the second column as the class label.")
          Ymat <- Ymat[, c(1:2)]
        }

        if (length(which(duplicated(rnames_ymat) == TRUE)) > 0) {
          stop("Duplicate sample IDs are not allowed. Please represent replicates by _1,_2,_3.")
        }

        check_ylabel <- regexpr(rnames_ymat[1], pattern = "^[0-9]*", perl = TRUE)
        check_xlabel <- regexpr(rnames_xmat[1], pattern = "^X[0-9]*", perl = TRUE)

        check_ylabel <- regexpr(rnames_ymat[1], pattern = "^ ", perl = TRUE)
        check_xlabel <- regexpr(rnames_xmat[1], pattern = "^ ", perl = TRUE)
        if (length(check_ylabel) > 0 && length(check_xlabel) > 0) {
          if (attr(check_ylabel, "match.length") > 0 && attr(check_xlabel, "match.length") > 0) {
            rnames_ymat <- paste("X", rnames_ymat, sep = "")
          }
        }

        match_names <- match(rnames_xmat, rnames_ymat)

        bad_colnames <- length(which(is.na(match_names) == TRUE))

        if (bad_colnames > 0) {
          print("Sample names do not match between feature table and class labels files.\n Please try replacing any \"-\" with \".\" in sample names.")
          print("Sample names in feature table")
          print(head(rnames_xmat))
          print("Sample names in classlabels file")

          print(head(rnames_ymat))
        }

        if (!is_missing(all(diff(match(rnames_xmat, rnames_ymat))))) {
          if (all(diff(match(rnames_xmat, rnames_ymat)) > 0) == FALSE) {
            print(head(rnames_xmat))
            print("Sample names in classlabels file")

            print(head(rnames_ymat))

            stop("Sample names do not match between feature table and class labels files.\n Please try replacing any \"-\" with \".\" in sample names. Please try again.")
          }
        } else {
          print(head(rnames_xmat))
          print("Sample names in classlabels file")

          print(head(rnames_ymat))
          stop("Sample names do not match between feature table and class labels files.\n Please try replacing any \"-\" with \".\" in sample names. Please try again.")
        }

        data_matrix_list <- data_preprocess(
          Xmat = Xmat, Ymat = Ymat, feature_table_file = feature_table_file, parentoutput_dir = outloc, class_labels_file = class_labels_file, num_replicates = num_replicates, feat.filt.thresh = NA, summarize.replicates = summarize.replicates,
          summary.method = summary.method,
          all.missing.thresh = all.missing.thresh, group.missing.thresh = group.missing.thresh, log2transform = FALSE, quantile_norm = FALSE, missing.val = missing.val, samplermindex = samplermindex, rep.max.missing.thresh = rep.max.missing.thresh,
          summary.na.replacement = summary.na.replacement,
          featselmethod = featselmethod, pairedanalysis = pairedanalysis, normalization.method = normalization.method[i], input.intensity.scale = input.intensity.scale, log2.transform.constant = log2.transform.constant
        )

        if (is(data_matrix_list, "try-error")) {
          return(list("data_matrix_list" = NA, "Silhouette.sample" = NA, "Silhouette.feature" = NA, "ari_val" = NA, "feat.cor.mat" = NA))
        } else {
          feature_names <- data_matrix_list$names_with_mz_time

          X <- data_matrix_list$data_matrix_afternorm_scaling

          sd_check <- apply(X[, -c(1:2)], 1, sd)

          if (length(which(sd_check == 0)) > 0) {
            X <- X[-which(sd_check == 0), ]
          }

          feat_rsds <- apply(X[, -c(1:2)], 1, do_rsd)

          sum_rsd <- summary(feat_rsds, na.rm = TRUE)
          max_rsd <- max(feat_rsds, na.rm = TRUE)
          max_rsd <- round(max_rsd, 2)

          abs_feat_rsds <- abs(feat_rsds)

          if (normalization.method[i] %in% c("znormtransform", "rangescaling", "paretoscaling", "mad_norm")) {
            # the RSD is not meaningful after centering
            good_metabs <- seq_len(nrow(X))
          } else {
            good_metabs <- which(abs_feat_rsds > rsd.filt.thresh)
          }

          if (length(good_metabs) > 0) {
            X <- X[good_metabs, ]
          } else {
            stop(paste("Please decrease the maximum relative standard deviation (rsd.filt.thresh) threshold to ", max_rsd, sep = ""))
          }

          setwd(parentoutput_dir)

          setwd(normalization.method[i])

          if (!is_missing(feature_names)) {
            feature_names <- merge(feature_names, X[, c(1:2)], by = c("mz", "time"))
            feature_names <- feature_names[order(as.numeric(as.character(feature_names$mz)), feature_names$time), ]

            dup_name_check <- which(duplicated(feature_names$Name) == TRUE)
            if (length(dup_name_check) > 0) {
              feature_names <- feature_names[-dup_name_check, ]

              X <- X[-dup_name_check, ]
            }
            rownames(X) <- feature_names$Name
          }
          Y <- data_matrix_list$classlabels

          size_num <- min(100, dim(X[, -c(1:2)])[2])

          data_m_fc <- X[, -c(1:2)]

          par(mfrow = c(1, 1), family = "sans", cex = cex.plots)
          samp_index <- sample(x = 1:dim(data_m_fc)[2], size = size_num)
          samp_index <- samp_index[order(samp_index)]

          if (normalization.method[i] == "none") {
            boxplot(data_m_fc[, samp_index], main = paste("Intensity distribution across samples after no normalization", sep = ""), xlab = "Samples", ylab = "Intensity", col = "white", cex = 0.8)
          } else {
            boxplot(data_m_fc[, samp_index], main = paste("Intensity distribution across samples after ", normalization.method[i], sep = ""), xlab = "Samples", ylab = "Intensity", col = "white", cex = 0.8)
          }

          if (pairedanalysis == TRUE) {
            Y1 <- Y[, -c(2)]
          }

          cat("Starting PCA", sep = "\n")
          pcares <- get_pcascoredistplots(
            X = X, Y = Y, feature_table_file = NA, parentoutput_dir = outloc, class_labels_file = NA, sample.col.opt = "journal",
            plots.width = 2000, plots.height = 2000, plots.res = 300, alphacol = 0.3, col_vec = NA, pairedanalysis = pairedanalysis, pca.cex.val = 2, legendlocation = "topright",
            pca.ellipse = pca.ellipse, ellipse.conf.level = 0.95, filename = paste(normalization.method[i], "data ", sep = ""), paireddesign = NA,
            lineplot.col.opt = "black", lineplot.lty.option = c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash"), timeseries.lineplots = FALSE, pcacenter = TRUE, pcascale = TRUE, alphabetical.order = alphabetical.order, study.design = analysistype, lme.modeltype = lme.modeltype
          )

          setwd(parentoutput_dir)

          classgroup <- Y[, 2]
          classgroup <- as.data.frame(classgroup)

          setwd(normalization.method[i])
          cat("Starting HCA")
          st1 <- Sys.time()

          # cluster features
          x <- pcares$X
          # row samples; column: features
          dist1 <- as.dist(1 - cor(x))
          f1 <- fastcluster::hclust(dist1, method = "complete")

          mycl_metabs <- cutreeDynamic(f1,
            distM = as.matrix((1 - cor(x))), method = "hybrid", cutHeight = 0.95,
            deepSplit = 4, minClusterSize = 2, verbose = FALSE
          )
          names(mycl_metabs) <- f1$labels

          Silhouette.features <- silhouette(mycl_metabs, dmatrix = as.matrix(dist1))

          Silhouette.features <- round(mean(Silhouette.features[, 3]), 3)

          # transpose for W.k: row: features; col: samples

          # cluster samples
          x <- t(pcares$X)
          # row samples; column: features
          dist1 <- as.dist(1 - cor(x))
          f1 <- fastcluster::hclust(dist1, method = "complete")

          mycl_samples <- cutreeDynamic(f1,
            distM = as.matrix((1 - cor(x))), method = "hybrid", cutHeight = 0.95,
            deepSplit = 2, minClusterSize = 2, verbose = FALSE
          )
          names(mycl_samples) <- f1$labels

          Silhouette.samples <- silhouette(mycl_samples, dmatrix = as.matrix(dist1))
          Silhouette.samples <- round(mean(Silhouette.samples[, 3]), 3)

          ari_val <- try(round(adjusted_rand_index(classgroup[, 1], mycl_samples), 2), silent = TRUE)

          plot_dendrogram_clusters(f1, mycl_samples,
            main = paste("Cluster dendrogram for samples\n Adjusted Rand Index:", ari_val, sep = "")
          )

          # transpose for W.k: row: features; col: samples

          setwd(outloc)

          feat.cor.mat <- NA

          if (!is_missing(abs.cor.thresh)) {
            feat.cor.mat <- plot.pairwise.correlation(data_matrix = X, newdevice = FALSE, abs.cor.thresh = abs.cor.thresh, pvalue.thresh = pvalue.thresh, cor.fdrthresh = cor.fdrthresh, cex.plots = cex.plots, plots.width = plots.width, plots.height = plots.height, plots.res = plots.res, plots.type = plots.type, Y = classgroup, cor.method = cor.method)

            if (!is_missing(Zmat)) {
              plot.pairwise.correlation.bipartite(data_matrix = X, newdevice = FALSE, abs.cor.thresh = abs.cor.thresh, pvalue.thresh = pvalue.thresh, cor.fdrthresh = cor.fdrthresh, cex.plots = cex.plots, plots.width = plots.width, plots.height = plots.height, plots.res = plots.res, plots.type = plots.type, data_matrixB = Zmat, cor.method = cor.method)
            }
          }

          dev.off()

          return(list(
            "data_matrix_list" = data_matrix_list, "Silhouette.sample" = Silhouette.samples,
            "Silhouette.feature" = Silhouette.features, "ari_val" = ari_val,
            "feat.cor.mat" = feat.cor.mat
          ))
        }
      } else {
        print(paste("Invalid option: ", normalization.method[i], sep = ""))
      }
    })

    Silhouette.sample <- lapply(1:length(data_matrix_list), function(j) {
      return(data_matrix_list[[j]]$Silhouette.sample)
    })

    Silhouette.feature <- lapply(1:length(data_matrix_list), function(j) {
      return(data_matrix_list[[j]]$Silhouette.feature)
    })

    ari_val <- lapply(1:length(data_matrix_list), function(j) {
      return(data_matrix_list[[j]]$ari_val)
    })

    feat.cor.mat <- lapply(1:length(data_matrix_list), function(j) {
      return(data_matrix_list[[j]]$feat.cor.mat)
    })

    data_matrix_list <- lapply(1:length(data_matrix_list), function(j) {
      return(data_matrix_list[[j]]$data_matrix_list)
    })

    norm_method_names <- (normalization.method)
    norm_method_names <- gsub(norm_method_names, pattern = "_norm|norm", replacement = "")

    setwd(parentoutput_dir)

    # ---- Compare the methods ----
    pdf("Compare.HCA.performance.pdf", height = 8, width = 12)

    par(mfrow = c(1, 3))
    par(mar = c(10, 3, 4, 3))

    cval1 <- unlist(Silhouette.feature)
    names(cval1) <- norm_method_names
    x <- barplot(cval1, ylab = "", main = "mean Silhouette coefficient \n for clustering of features", cex.axis = 0.9, cex.names = 0.9, xlab = "", las = 2, ylim = c(0, 1))

    cval1 <- unlist(Silhouette.sample)
    names(cval1) <- norm_method_names
    x <- barplot(cval1, ylab = "", main = "mean Silhouette coefficient \n for clustering of samples", cex.axis = 0.9, cex.names = 0.9, xlab = "", las = 2, ylim = c(0, 1))

    cval1 <- unlist(ari_val)
    print(cval1)
    names(cval1) <- norm_method_names
    x <- barplot(cval1,
      ylab = "", main = "Adjusted rand index \n for comparing sample clustering \nwith the ground truth (class labels)", cex.axis = 0.9,
      cex.names = 0.9, xlab = "", las = 2, ylim = c(0, 1)
    )

    dev.off()
    resmat <- cbind(normalization.method, unlist(Silhouette.feature), unlist(Silhouette.sample), unlist(ari_val))
    colnames(resmat) <- c("Normalization.method", "Silhouette.feature", "Silhouette.sample", "Adjusted_Rand_Index")
    write.csv(resmat, file = "comparison.HCA.performance.csv", row.names = FALSE)
    return(list(
      data_matrix_list = data_matrix_list, normalization.methods = normalization.method,
      Silhouette.sample = Silhouette.sample, Silhouette.feature = Silhouette.feature,
      ari_val = ari_val, feat.cor.mat = feat.cor.mat
    ))
  }
