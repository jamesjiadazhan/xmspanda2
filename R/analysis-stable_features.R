# Stable feature selection across resampled training sets

# Network and ensemble based feature selection: features selected repeatedly by one or more methods.
# The helper functions are in analysis-feature_selection_cv.R.
# Returns the column numbers of the selected features, the training and test data of these features, the
# proportion of training sets in which every feature was selected, and the class labels.
nefs <-
  function(X = NA, Y = NA, feature_table_file = NA, class_labels_file = NA,
           feat.sel.methods = c("rf", "rfe", "pls", "limma", "lasso"), num.var.sel = 10,
           prop.select.thresh = 0.7, split.train.test = FALSE, train.pct = 0.7, outloc, kfold = 10,
           pca.ellipse = TRUE, Xtest = NA, Ytest = NA, rsdthresh = 1, pls_vip_thresh = 2, seedvalue = 27611,
           learningsetmethod = "CV", confounder.matrix = NA, fdrmethod = "BH", fdrthresh = 0.05,
           num.methods.sel = 1, globalcor = FALSE, cor.method = "spearman", networktype = "complete",
           abs.cor.thresh = 0.4, cor.fdrthresh = 0.05, max.cor.num = 100, net_node_colors = c("green", "red"),
           net_legend = TRUE, niter = 10, output.device.type = "pdf", heatmap.col.opt = "RdBu",
           boxplot.col.opt = c("white"), barplot.col.opt = c("grey57", "grey90"), sample.col.opt = "rainbow",
           mz.thresh = 1, time.thresh = 10, svm_kernel = "radial", good_feats_index = NA, pvalue.thresh = 0.05,
           plots.width = 8, plots.height = 8, plots.res = 600, plots.type = "cairo", num_nodes = 2,
           ylabel = "Intensity", cex.plots = 0.7, tune_classifiers = FALSE, find.common.features = FALSE,
           aggregation.method = "consensus", aggregation.max.iter = 1000, add.pvalues = TRUE, add.jitter = TRUE,
           alphabetical.order = FALSE, boxplot.type = "ggplot", balance.classes = FALSE, deeplearning = FALSE) {
    check_installed(c("CMA", "ROSE", "randomForest", "Boruta"))
    old_options <- options(warn = -1)
    on.exit(options(old_options), add = TRUE)

    # ---- Read the feature table and the class labels ----
    if (typeof(X) == "logical") {
      X <- read.table(feature_table_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
    }
    if (typeof(Y) == "logical") {
      Y <- read.table(class_labels_file, sep = "\t", header = TRUE)
    }

    Xorig <- as.data.frame(X)
    features <- split_feature_table(Xorig)
    has_names <- features$has_names
    X <- features$X

    # not more features than available
    if (num.var.sel > dim(Xorig)[1]) {
      num.var.sel <- dim(Xorig)[1]
    }

    # ---- Output folder ----
    suppressWarnings(dir.create(outloc, showWarnings = FALSE))
    setwd(outloc)
    if (output.device.type != "pdf") {
      dir.create("Figures", showWarnings = FALSE)
    }

    # ---- Training and test set ----
    Xtrain <- X
    # columns of X that are used (all features, or the features that are also in the test set)
    train_columns <- seq_len(ncol(X))
    Ytrain_mat <- Y
    Ytest_mat <- NA

    if (split.train.test == TRUE && dim(X)[1] < 30) {
      print("N is too small for train/test analysis. Continuing using all data as training set.")
      Y <- as.factor(Y[, 2])
      Ytrain_mat <- Y
    } else if (split.train.test == TRUE) {
      # random split of the samples
      sets <- split_train_test(X, Y, train.pct, kfold, seedvalue, balance.classes)
      Xtrain <- sets$Xtrain
      Y <- sets$Ytrain
      Ytrain_mat <- sets$Ytrain_mat
      Xtest <- sets$Xtest
      Ytest_mat <- sets$Ytest_mat
      if (!is_missing(confounder.matrix)) {
        confounder.matrix <- confounder.matrix[sets$train_index, ]
      }
    } else {
      Y <- as.factor(Y[, 2])
      if (!is_missing(Xtest)) {
        # test set of the user
        sets <- match_test_set(Xtrain, features$mzrt, Xtest, Ytest, mz.thresh, time.thresh)
        Xtrain <- sets$Xtrain
        Xtest <- sets$Xtest
        train_columns <- sets$train_columns
        features$mzrt <- if (has_names) features$mzrt[train_columns] else features$mzrt[train_columns, ]
        features$mzrt_id <- features$mzrt_id[train_columns]
      } else {
        print("Using the training set as the test set")
        Xtest <- Xtrain
      }
    }
    X <- Xtrain

    if (!is_missing(Xtest) && ncol(Xtrain) != ncol(Xtest)) {
      stop("The train and test sets should have same number of variables.")
    }

    # ---- Resampled training sets ----
    if (learningsetmethod == "bootstrap") {
      niter <- 1000
    }
    set.seed(seedvalue)
    fiveCV10iter <- CMA::GenerateLearningsets(
      y = Y, method = learningsetmethod, fold = kfold,
      niter = niter, strat = TRUE
    )

    # ---- Select the features ----
    stability_matrix_1 <- NULL
    feat_sel_matrix <- NULL
    if (!is_missing(good_feats_index)) {
      # selected by the user: column numbers of the features that are left
      good_feats_index <- which(train_columns %in% good_feats_index)
    } else {
      if (!is_missing(feat.sel.methods)) {
        selection <- select_stable_features(
          X = X, Y = Y, methods = feat.sel.methods, learningsets = fiveCV10iter,
          mzrt = features$mzrt, mzrt_id = features$mzrt_id,
          num.var.sel = num.var.sel, kfold = kfold,
          pvalue.thresh = pvalue.thresh, fdrmethod = fdrmethod, fdrthresh = fdrthresh, seedvalue = seedvalue,
          prop.select.thresh = prop.select.thresh,
          aggregation.method = aggregation.method, aggregation.max.iter = aggregation.max.iter
        )
        feat_sel_matrix <- selection$selected
        stability_matrix_1 <- selection$stability
      } else {
        # no method: keep all features
        feat.sel.methods <- "all_features"
        feat_sel_matrix <- matrix(nrow = ncol(Xtrain), ncol = 1, 1)
        stability_matrix_1 <- cbind(features$mzrt, 1)
      }

      # number of methods that selected each feature
      if (length(feat.sel.methods) > 1) {
        feat_sel_matrix <- apply(feat_sel_matrix, 1, sum)
      }
      if (num.methods.sel > length(feat.sel.methods)) {
        num.methods.sel <- length(feat.sel.methods)
      }

      colnames(stability_matrix_1) <- c(if (has_names) "mzrt" else c("mz", "time"), feat.sel.methods)
      write.table(stability_matrix_1, file = "stability_matrix.txt", sep = "\t", row.names = FALSE)

      # features that were selected by enough methods
      good_feats_index <- which(feat_sel_matrix >= num.methods.sel)
    }
    if (is_missing(Xtest)) {
      Ytest_mat <- NA
    }

    print("Number of features selected")
    print(length(good_feats_index))

    # ---- Results (NULL if less than two features were selected) ----
    if (length(good_feats_index) > 1) {
      X <- X[, good_feats_index]
      if (!is_missing(Xtest)) {
        Xtest <- Xtest[, good_feats_index]
      }

      return(list(
        "selected.features.index" = train_columns[good_feats_index], "train.select" = X, "test.select" = Xtest,
        "stability_matrix" = stability_matrix_1, "feat.sel.matrix" = feat_sel_matrix,
        train.class = Ytrain_mat, test.class = Ytest_mat
      ))
    }
  }
