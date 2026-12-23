# Comparison of normalization methods

# Hierarchical clustering of the columns of x with the distance 1 - correlation and dynamic tree cut.
# deepSplit: larger values give more and smaller clusters.
# Returns the tree, the cluster of each column and the mean silhouette coefficient.
cluster_columns <- function(x, deepSplit) {
  dist1 <- as.dist(1 - cor(x))
  tree <- fastcluster::hclust(dist1, method = "complete")

  clusters <- cutreeDynamic(tree,
    distM = as.matrix((1 - cor(x))), method = "hybrid", cutHeight = 0.95,
    deepSplit = deepSplit, minClusterSize = 2, verbose = FALSE
  )
  names(clusters) <- tree$labels

  # column 3 = silhouette coefficient
  silhouettes <- silhouette(clusters, dmatrix = as.matrix(dist1))
  list(tree = tree, clusters = clusters, silhouette = round(mean(silhouettes[, 3]), 3))
}

# Runs several normalization methods and compares clustering, silhouettes and PCA.
# Xmat or feature_table_file: feature table. Ymat or class_labels_file: class labels; the columns depend
# on study.design. Zmat or ground_truth_file: optional second table for a correlation analysis with the
# features. The other arguments are passed to data_preprocess() and to the plot functions.
# Each method has its own folder with a pdf file. Returns lists with one element per method: normalized
# data, silhouette coefficients, adjusted Rand index and correlation results.
compare.normalization <-
  function(Xmat = NA, Ymat = NA, Zmat = NA, feature_table_file = NA, parentoutput_dir, class_labels_file = NA,
           num_replicates = 3, feat.filt.thresh = NA, summarize.replicates = TRUE, summary.method = "mean",
           all.missing.thresh = 0.5, group.missing.thresh = 0.7, missing.val = 0, samplermindex = NA,
           rep.max.missing.thresh = 0.5, summary.na.replacement = "zeros", pairedanalysis = FALSE,
           normalization.method = c(
             "all", "log2quantilenorm", "log2transform", "znormtransform", "lowess_norm", "quantile_norm", "rangescaling",
             "paretoscaling", "mstus", "eigenms_norm", "vsn_norm", "sva_norm", "tic_norm", "cubicspline_norm", "mad_norm"
           ),
           input.intensity.scale = "raw", abs.cor.thresh = 0.4, pvalue.thresh = 0.05, cor.fdrthresh = 0.2,
           cex.plots = 0.7, plots.width = 8, plots.height = 8, plots.res = 600, plots.type = "cairo",
           heatmap.col.opt = "RdBu", cor.method = "pearson", pca.ellipse = FALSE, ground_truth_file = NA,
           cutree.method = "dynamic", rsd.filt.thresh = 1, alphabetical.order = TRUE,
           analysistype = "classification", lme.modeltype = "RI",
           study.design = c("multiclass", "onewayanova", "twowayanova", "onewayanovarepeat", "twowayanovarepeat"),
           log2.transform.constant = 1, featselmethod = "limma", similarity.matrix = "correlation", ...) {
    old_session <- save_session()
    on.exit(restore_session(old_session), add = TRUE)
    parentoutput_dir <- make_output_dir(parentoutput_dir)

    # ---- Read the input tables ----

    if (is_missing(Xmat)) {
      Xmat <- read.table(feature_table_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
    }

    if (is_missing(Ymat)) {
      Ymat <- read.table(class_labels_file, sep = "\t", header = TRUE)
    }

    if (!is_missing(ground_truth_file)) {
      Zmat <- read.table(ground_truth_file, sep = "\t", header = TRUE)
    }

    # ---- Class labels: column 1 = sample, column 2 = Class ----

    study.design <- study.design[1]
    if (study.design %in% c("multiclass", "onewayanova", "onewayanovarepeat", "twowayanovarepeat", "twowayanova")) {
      print(case_when(
        study.design %in% c("multiclass", "onewayanova") ~ "Treating column B as class labels",
        study.design == "onewayanovarepeat" ~ "Treating column B as subject IDs, column C as class labels",
        study.design == "twowayanovarepeat" ~
          "Treating column B as subject IDs, column C as factor 1, and column D as factor 2",
        .default = "Treating column B as factor 1 and column C as factor 2"
      ))

      # repeated measures: remove the subject IDs
      if (study.design %in% c("onewayanovarepeat", "twowayanovarepeat")) {
        Ymat <- Ymat[, -c(2)]
      }

      # two factors: combine them into one class
      if (study.design %in% c("twowayanova", "twowayanovarepeat")) {
        Ymat[, 2] <- as.factor(Ymat[, 2]):as.factor(Ymat[, 3])
        Ymat <- Ymat[, -3]
      }

      cnames <- colnames(Ymat)
      cnames[2] <- c("Class")
      colnames(Ymat) <- cnames
    }

    # ---- Normalization methods ----

    normalization.method <- tolower(normalization.method)
    valid_norm_options <- c(
      "log2quantilenorm", "log2transform", "znormtransform", "lowess_norm", "quantile_norm", "rangescaling", "paretoscaling", "mstus",
      "eigenms_norm", "vsn_norm", "sva_norm", "none", "tic_norm", "cubicspline_norm", "mad_norm"
    )

    if (normalization.method[1] == c("all")) {
      normalization.method <- setdiff(valid_norm_options, "none")
    }

    if (normalization.method[1] == c("none")) {
      print("Using raw data")
    }

    # ---- Check the column names of the input tables ----

    rnames_xmat <- colnames(Xmat)
    rnames_xmat <- tolower(rnames_xmat)

    rnames_ymat <- colnames(Ymat)
    rnames_ymat <- tolower(rnames_ymat)

    check_ylabel <- regexpr(rnames_ymat, pattern = "^((class)|(factor))", perl = TRUE)

    if (length(which(check_ylabel > 0)) < 1) {
      stop("No column named Class found in the class labels file. Please use the name Class for the column with the main outcome.")
    }

    colnames(Ymat) <- rnames_ymat

    # sample names of the feature table: without the column Name, or without mz and time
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

        # one folder and one pdf file per method
        dir.create(parentoutput_dir, showWarnings = FALSE)
        setwd(parentoutput_dir)
        dir.create(normalization.method[i], showWarnings = FALSE)
        setwd(normalization.method[i])
        outloc <- paste0(parentoutput_dir, "/", normalization.method[i])

        print(outloc)
        fname1 <- paste0(normalization.method[i], ".pdf")

        pdf(fname1)
        par(mfrow = c(1, 1), family = "sans", cex = cex.plots)

        # methods for one factor: only the sample names and the first factor are used
        if (!is_missing(featselmethod)) {
          if (featselmethod %in% c(
            "lmreg", "logitreg", "poissonreg", "lmregrobust", "logitregrobust", "poissonregrobust",
            "limma", "limma1way", "MARS", "RF", "pls", "o1pls", "o2pls", "spls", "o1spls", "o2spls",
            "rfesvm", "pamr", "ttest", "wilcox", "lm1wayanova"
          )) {
            Ymat <- Ymat[, c(1:2)]
          }
        } else {
          print("Treating the second column as the class label.")
          Ymat <- Ymat[, c(1:2)]
        }

        # ---- Compare the sample names of both tables ----

        if (anyDuplicated(rnames_ymat) > 0) {
          stop("Duplicate sample IDs are not allowed. Please represent replicates by _1,_2,_3.")
        }

        check_ylabel <- regexpr(rnames_ymat[1], pattern = "^ ", perl = TRUE)
        check_xlabel <- regexpr(rnames_xmat[1], pattern = "^ ", perl = TRUE)
        if (length(check_ylabel) > 0 && length(check_xlabel) > 0 &&
          attr(check_ylabel, "match.length") > 0 && attr(check_xlabel, "match.length") > 0) {
          rnames_ymat <- paste0("X", rnames_ymat)
        }

        match_names <- match(rnames_xmat, rnames_ymat)

        if (length(which(is.na(match_names))) > 0) {
          print(paste0(
            "Sample names do not match between feature table and class labels files.\n",
            " Please try replacing any \"-\" with \".\" in sample names."
          ))
          print("Sample names in feature table")
          print(head(rnames_xmat))
          print("Sample names in classlabels file")

          print(head(rnames_ymat))
        }

        # all samples have to be found, in the same order
        if (is_missing(all(diff(match_names))) || all(diff(match_names) > 0) == FALSE) {
          print(head(rnames_xmat))
          print("Sample names in classlabels file")

          print(head(rnames_ymat))
          stop(
            "Sample names do not match between feature table and class labels files.\n",
            " Please try replacing any \"-\" with \".\" in sample names. Please try again."
          )
        }

        # ---- Normalize the data ----

        data_matrix_list <- data_preprocess(
          Xmat = Xmat, Ymat = Ymat, feature_table_file = feature_table_file, parentoutput_dir = outloc,
          class_labels_file = class_labels_file, num_replicates = num_replicates, feat.filt.thresh = NA,
          summarize.replicates = summarize.replicates, summary.method = summary.method,
          all.missing.thresh = all.missing.thresh, group.missing.thresh = group.missing.thresh,
          log2transform = FALSE, quantile_norm = FALSE, missing.val = missing.val, samplermindex = samplermindex,
          rep.max.missing.thresh = rep.max.missing.thresh, summary.na.replacement = summary.na.replacement,
          featselmethod = featselmethod, pairedanalysis = pairedanalysis,
          normalization.method = normalization.method[i], input.intensity.scale = input.intensity.scale,
          log2.transform.constant = log2.transform.constant
        )

        if (is(data_matrix_list, "try-error")) {
          return(list(
            "data_matrix_list" = NA, "Silhouette.sample" = NA, "Silhouette.feature" = NA,
            "ari_val" = NA, "feat.cor.mat" = NA
          ))
        } else {
          feature_names <- data_matrix_list$names_with_mz_time

          X <- data_matrix_list$data_matrix_afternorm_scaling

          # ---- Filter the features ----

          # remove features with constant values
          sd_check <- apply(X[, -c(1:2)], 1, sd)

          if (length(which(sd_check == 0)) > 0) {
            X <- X[-which(sd_check == 0), ]
          }

          # keep features with a relative standard deviation (RSD) above the threshold
          feat_rsds <- apply(X[, -c(1:2)], 1, do_rsd)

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
            stop(paste0("Please decrease the maximum relative standard deviation (rsd.filt.thresh) threshold to ", max_rsd))
          }

          setwd(parentoutput_dir)
          setwd(normalization.method[i])

          # use the names of the features as row names; only the first feature of each name is kept
          if (!is_missing(feature_names)) {
            feature_names <- merge(feature_names, X[, c(1:2)], by = c("mz", "time"))
            feature_names <- feature_names[order(as.numeric(as.character(feature_names$mz)), feature_names$time), ]

            dup_name_check <- which(duplicated(feature_names$Name))
            if (length(dup_name_check) > 0) {
              feature_names <- feature_names[-dup_name_check, ]

              X <- X[-dup_name_check, ]
            }
            rownames(X) <- feature_names$Name
          }
          Y <- data_matrix_list$classlabels

          # ---- Boxplots of the intensities of up to 100 random samples ----

          size_num <- min(100, dim(X[, -c(1:2)])[2])

          data_m_fc <- X[, -c(1:2)]

          par(mfrow = c(1, 1), family = "sans", cex = cex.plots)
          samp_index <- sample(x = 1:dim(data_m_fc)[2], size = size_num)
          samp_index <- samp_index[order(samp_index)]

          method_label <- if (normalization.method[i] == "none") "no normalization" else normalization.method[i]
          boxplot(data_m_fc[, samp_index],
            main = paste0("Intensity distribution across samples after ", method_label),
            xlab = "Samples", ylab = "Intensity", col = "white", cex = 0.8
          )

          # ---- Principal component analysis ----

          cat("Starting PCA", sep = "\n")
          pcares <- get_pcascoredistplots(
            X = X, Y = Y, feature_table_file = NA, parentoutput_dir = outloc, class_labels_file = NA,
            sample.col.opt = "journal", plots.width = 2000, plots.height = 2000, plots.res = 300,
            alphacol = 0.3, col_vec = NA, pairedanalysis = pairedanalysis, pca.cex.val = 2,
            legendlocation = "topright", pca.ellipse = pca.ellipse, ellipse.conf.level = 0.95,
            filename = paste0(normalization.method[i], "data "), paireddesign = NA, lineplot.col.opt = "black",
            lineplot.lty.option = c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash"),
            timeseries.lineplots = FALSE, pcacenter = TRUE, pcascale = TRUE,
            alphabetical.order = alphabetical.order, study.design = analysistype, lme.modeltype = lme.modeltype
          )

          # ---- Clustering of the features and of the samples ----

          setwd(parentoutput_dir)

          classgroup <- Y[, 2]
          classgroup <- as.data.frame(classgroup)

          setwd(normalization.method[i])
          cat("Starting HCA")

          # pcares$X: samples in rows, features in columns
          feature_clusters <- cluster_columns(pcares$X, deepSplit = 4)
          sample_clusters <- cluster_columns(t(pcares$X), deepSplit = 2)

          # agreement between the clusters of the samples and the classes
          ari_val <- try(round(adjusted_rand_index(classgroup[, 1], sample_clusters$clusters), 2), silent = TRUE)

          plot_dendrogram_clusters(sample_clusters$tree, sample_clusters$clusters,
            main = paste0("Cluster dendrogram for samples\n Adjusted Rand Index:", ari_val)
          )

          # ---- Correlation networks ----

          setwd(outloc)

          feat.cor.mat <- NA

          if (!is_missing(abs.cor.thresh)) {
            feat.cor.mat <- plot.pairwise.correlation(
              data_matrix = X, newdevice = FALSE, abs.cor.thresh = abs.cor.thresh, pvalue.thresh = pvalue.thresh,
              cor.fdrthresh = cor.fdrthresh, cex.plots = cex.plots, plots.width = plots.width,
              plots.height = plots.height, plots.res = plots.res, plots.type = plots.type, Y = classgroup,
              cor.method = cor.method
            )

            # correlation of the features with the second table
            if (!is_missing(Zmat)) {
              plot.pairwise.correlation.bipartite(
                data_matrix = X, newdevice = FALSE, abs.cor.thresh = abs.cor.thresh, pvalue.thresh = pvalue.thresh,
                cor.fdrthresh = cor.fdrthresh, cex.plots = cex.plots, plots.width = plots.width,
                plots.height = plots.height, plots.res = plots.res, plots.type = plots.type, data_matrixB = Zmat,
                cor.method = cor.method
              )
            }
          }

          dev.off()

          return(list(
            "data_matrix_list" = data_matrix_list, "Silhouette.sample" = sample_clusters$silhouette,
            "Silhouette.feature" = feature_clusters$silhouette, "ari_val" = ari_val,
            "feat.cor.mat" = feat.cor.mat
          ))
        }
      } else {
        print(paste0("Invalid option: ", normalization.method[i]))
      }
    })

    # one list per type of result, with one element per method
    Silhouette.sample <- lapply(data_matrix_list, function(res) res$Silhouette.sample)
    Silhouette.feature <- lapply(data_matrix_list, function(res) res$Silhouette.feature)
    ari_val <- lapply(data_matrix_list, function(res) res$ari_val)
    feat.cor.mat <- lapply(data_matrix_list, function(res) res$feat.cor.mat)
    data_matrix_list <- lapply(data_matrix_list, function(res) res$data_matrix_list)

    setwd(parentoutput_dir)

    # ---- Compare the methods ----
    pdf("Compare.HCA.performance.pdf", height = 8, width = 12)
    par(mfrow = c(1, 3))
    par(mar = c(10, 3, 4, 3))

    # barplot with one bar per method
    norm_method_names <- gsub(normalization.method, pattern = "_norm|norm", replacement = "")
    plot_method_values <- function(values, title) {
      names(values) <- norm_method_names
      barplot(values,
        ylab = "", main = title, cex.axis = 0.9, cex.names = 0.9, xlab = "", las = 2, ylim = c(0, 1)
      )
    }

    plot_method_values(unlist(Silhouette.feature), "mean Silhouette coefficient \n for clustering of features")
    plot_method_values(unlist(Silhouette.sample), "mean Silhouette coefficient \n for clustering of samples")
    print(unlist(ari_val))
    plot_method_values(
      unlist(ari_val),
      "Adjusted rand index \n for comparing sample clustering \nwith the ground truth (class labels)"
    )
    dev.off()

    # table with the same values
    resmat <- cbind(normalization.method, unlist(Silhouette.feature), unlist(Silhouette.sample), unlist(ari_val))
    colnames(resmat) <- c("Normalization.method", "Silhouette.feature", "Silhouette.sample", "Adjusted_Rand_Index")
    write.csv(resmat, file = "comparison.HCA.performance.csv", row.names = FALSE)
    return(list(
      data_matrix_list = data_matrix_list, normalization.methods = normalization.method,
      Silhouette.sample = Silhouette.sample, Silhouette.feature = Silhouette.feature,
      ari_val = ari_val, feat.cor.mat = feat.cor.mat
    ))
  }
