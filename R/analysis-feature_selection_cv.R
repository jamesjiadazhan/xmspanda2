# Feature selection and classifier evaluation by resampling (optional package CMA)
#
# diffexp.biomarkers1() and nefs() (analysis-stable_features.R) use the same steps: read the feature
# table, define the training and test sets, and select features in resampled training sets.

# ---- Helpers shared with nefs() ----

# Bring a feature table into the format of the classifiers (samples in rows, features in columns).
# The table has either a "Name" column, or mz and time in the first two columns.
# mzrt: columns that identify the features; mzrt_id: the same as one text per feature.
split_feature_table <- function(feature_table) {
  has_names <- length(grep(tolower(colnames(feature_table)), pattern = "name|Name")) > 0
  if (has_names) {
    id_columns <- 1
    mzrt <- feature_table$Name
    mzrt_id <- feature_table$Name
  } else {
    id_columns <- 1:2
    mzrt <- feature_table[, c(1:2)]
    mzrt_id <- paste0(feature_table$mz, "_", feature_table$time)
  }
  list(
    has_names = has_names, mzrt = mzrt, mzrt_id = mzrt_id,
    sampnames = colnames(feature_table[, -id_columns]),
    X = t(feature_table[, -id_columns])
  )
}

# Split the samples at random into a training and a test set, with the same class proportions in both.
# Y is the table with class labels (second column). With balance.classes = TRUE, the training set is
# replaced by twice as many artificial samples (ROSE), so that all classes have a similar size.
split_train_test <- function(X, Y, train.pct, kfold, seedvalue, balance.classes) {
  nsamp <- dim(X)[1]
  numtrain <- round(train.pct * nsamp)
  set.seed(seedvalue)
  train_test_sets <- CMA::GenerateLearningsets(
    y = Y[, 2], method = "MCCV", ntrain = numtrain,
    niter = 1, strat = TRUE, fold = kfold
  )
  set.seed(seedvalue)

  # CMA fills up the rows of the learning matrix with zeros
  train_index <- train_test_sets@learnmatrix[1, ]
  check_index <- which(train_index == 0)
  if (length(check_index) > 0) {
    train_index <- train_index[-check_index]
  }
  test_index <- (1:nsamp)[-train_index]

  Ytrain_mat <- Y[train_index, ]
  Ytest_mat <- Y[test_index, ]
  Xtest <- X[test_index, ]
  Ytest <- as.factor(Y[test_index, 2])
  Ytrain <- as.factor(Y[train_index, 2])
  Xtrain <- X[train_index, ]
  print("Dim of train set")
  print(dim(Xtrain))
  print("Dim of test set")
  print(dim(Xtest))

  if (balance.classes == TRUE) {
    data1 <- as.data.frame(cbind(Ytrain, Xtrain))
    data1$Ytrain <- as.factor(data1$Ytrain)

    # simple column names, because ROSE() needs a formula
    colnames(data1) <- c("Ytrain", paste0("var", seq(1, ncol(data1) - 1)))
    newData <- ROSE::ROSE(Ytrain ~ ., data1, seed = 1, N = nrow(data1) * 2)$data
    print(table(newData$Ytrain))

    Xtrain <- as.matrix(newData[, -c(1)])
    Ytrain <- newData[, c(1)]
    Ytrain_mat <- as.data.frame(cbind((rownames(Xtrain)), (Ytrain)))
    print("new data")
    print(dim(Xtrain))
    print(dim(Ytrain_mat))
    print(length(Ytrain))
  }

  list(
    Xtrain = Xtrain, Ytrain = Ytrain, Ytrain_mat = Ytrain_mat, train_index = train_index,
    Xtest = Xtest, Ytest = Ytest, Ytest_mat = Ytest_mat, test_index = test_index
  )
}

# Keep only the features that are present in the training set and in the test set of the user: the same
# name, or the same mz and time within the thresholds. Xtest is a feature table like the training data.
match_test_set <- function(Xtrain, mzrt, Xtest, Ytest, mz.thresh, time.thresh) {
  test <- split_feature_table(as.data.frame(Xtest))
  if (is.null(dim(mzrt)) != test$has_names) {
    stop("The training and test sets need the same columns: either Name, or mz and time.")
  }
  Xtest <- test$X
  Ytest <- as.factor(Ytest[, 2])

  matches <- if (test$has_names) {
    common_names <- intersect(mzrt, test$mzrt)
    list(common = data.frame(index.A = match(common_names, mzrt), index.B = match(common_names, test$mzrt)))
  } else {
    getVenn(
      dataA = mzrt, dataB = test$mzrt, name_a = "train", name_b = "test",
      time.thresh = time.thresh, mz.thresh = mz.thresh, xMSanalyzer.outloc = getwd(), use.best.match = TRUE
    )
  }
  if (nrow(matches$common) < 1) {
    stop("No common features found.")
  }
  # each feature of the training set has one feature of the test set; train_columns: columns that are kept
  list(
    Xtrain = Xtrain[, matches$common$index.A, drop = FALSE],
    Xtest = Xtest[, matches$common$index.B, drop = FALSE],
    Ytest = Ytest, train_columns = matches$common$index.A
  )
}

# Select features with every method in every resampled training set.
# X: samples in rows, features in columns; Y: classes; learningsets: training sets made by CMA.
# Returns two tables with one row per feature and one column per method:
#   selected:  1 if the feature is stable, i.e. selected in enough training sets, otherwise 0
#   stability: proportion of the training sets in which the feature was selected (after the mzrt columns)
select_stable_features <- function(X, Y, methods, learningsets, mzrt, mzrt_id, num.var.sel, kfold,
                                   pvalue.thresh, fdrmethod, fdrthresh, seedvalue, prop.select.thresh,
                                   aggregation.method, aggregation.max.iter) {
  learnmatrix <- learningsets@learnmatrix
  feat_sel_matrix <- matrix(nrow = dim(X)[2], ncol = length(methods), 0)

  for (m in 1:length(methods)) {
    method <- methods[m]

    if (method %in% c(
      "pls", "spls", "opls", "ospls", "rfboruta", "rferadial", "lmreg", "lmregrobust",
      "logitreg", "logitregrobust", "poissonregrobust", "poissonreg"
    )) {
      # ---- Methods of this package ----

      # v1: 1 if the feature (row) was selected in the training set (column)
      # rank_matrix: features (as column numbers of X) from best to worst, one row per training set
      v1 <- matrix(ncol = dim(learnmatrix)[1], nrow = dim(X)[2], 0)
      rank_matrix <- matrix(nrow = dim(learnmatrix)[1], ncol = dim(X)[2], 0)

      for (i in 1:dim(learnmatrix)[1]) {
        temptrain <- t(X[learnmatrix[i, ], ])
        tempclass <- Y[learnmatrix[i, ]]

        # random forest, support vector machine or regression
        if (method == "rfboruta") {
          varimp_res <- do_rf_boruta(X = temptrain, classlabels = tempclass, maxRuns = 1000)
          rank_matrix[i, ] <- order(varimp_res, decreasing = TRUE)
          v1[which(varimp_res > 0), i] <- 1
        } else if (method == "rferadial") {
          rank_matrix[i, ] <- diffexpsvmrfe(x = t(temptrain), y = tempclass, svmkernel = "radial")$featureRankedList
          v1[rank_matrix[i, 1:num.var.sel], i] <- 1
        } else if (grepl("reg", method)) {
          # runlmreg() needs a feature table with mz and time in the first two columns
          lmregres <- runlmreg(
            X = data.frame(mz = seq_len(nrow(temptrain)), time = 1, temptrain), Y = tempclass, pvalue.thresh = pvalue.thresh, fdrmethod = fdrmethod, fdrthresh = fdrthresh,
            robust.estimate = grepl("robust", method),
            logistic_reg = method %in% c("logitreg", "logitregrobust"),
            poisson_reg = method %in% c("poissonreg", "poissonregrobust")
          )
          # the p-values are in the first column
          rank_matrix[i, ] <- order(lmregres$all[, 1])
          v1[lmregres$selected.index, i] <- 1
        } else {
          # PLS
          train_x <- t(temptrain)
          rownames(train_x) <- seq(1, nrow(train_x))

          # best number of components (1 to 5) by cross-validation
          set.seed(123)
          opt_comp <- choose_pls_lda_ncomp(
            Xtrain = train_x, Ytrain = tempclass, ncomp = c(1:5),
            nruncv = kfold, alpha = 2 / 3
          )

          # orthogonal PLS: remove the variation that is not related to the classes, then use (s)PLS
          if (method %in% c("ospls", "opls")) {
            train_x <- remove_orthogonal_variation(train_x, as.numeric(tempclass))
          }

          if (method %in% c("spls", "ospls")) {
            # sparse PLS: features with a loading that is not zero
            linn.pls <- fit_plsda(train_x, tempclass, ncomp = opt_comp, keepX = rep(num.var.sel, opt_comp))
            pls_vip <- abs(linn.pls$loadings$X)
            if (opt_comp > 1) {
              pls_vip <- apply(pls_vip, 1, mean)
            }
            rank_matrix[i, ] <- order(pls_vip, decreasing = TRUE)
            v1[which(pls_vip != 0), i] <- 1
          } else {
            # PLS: the num.var.sel features with the highest VIP (mean of the components)
            linn.pls <- fit_plsda(train_x, tempclass, ncomp = opt_comp)
            pls_vip <- vip_scores(linn.pls)
            if (opt_comp > 1) {
              pls_vip <- apply(pls_vip, 1, mean)
            }
            vip_order <- order(pls_vip, decreasing = TRUE)
            rank_matrix[i, ] <- vip_order
            v1[which(pls_vip >= min(pls_vip[vip_order][1:num.var.sel])), i] <- 1
          }
        }
      }
    } else {
      # ---- Methods of the package CMA ----
      set.seed(seedvalue)
      if (method == "rf") {
        g1 <- CMA::GeneSelection(X = X, y = Y, learningsets = learningsets, method = method, trace = FALSE, seed = 100)
      } else {
        g1 <- CMA::GeneSelection(X = X, y = Y, learningsets = learningsets, method = method, trace = FALSE)
      }
      # features from best to worst, one row per training set. With more than two classes there is one ranking
      # for each comparison of the classes: sort the features by their best rank in any comparison.
      rank_matrix <- g1@rankings[[1]]
      if (length(g1@rankings) > 1) {
        for (i in 1:nrow(rank_matrix)) {
          ranks <- vapply(g1@rankings, function(r) order(r[i, ]), numeric(ncol(rank_matrix)))
          rank_matrix[i, ] <- order(apply(ranks, 1, min), rowMeans(ranks))
        }
      }

      # the num.var.sel best features of every training set
      v1 <- matrix(nrow = dim(X)[2], ncol = dim(rank_matrix)[1], 0)
      for (i in 1:dim(rank_matrix)[1]) {
        if (length(g1@rankings) > 1) {
          varindex <- rank_matrix[i, 1:num.var.sel]
        } else {
          varindex <- CMA::toplist(g1, iter = i, k = num.var.sel, show = FALSE)[, 1]
        }
        v1[varindex, i] <- 1
      }
    }

    # names of the features from best to worst, one row per training set
    ranked_list_2 <- {}
    for (rnum in 1:nrow(rank_matrix)) {
      ranked_list_2 <- rbind(ranked_list_2, t(mzrt_id[rank_matrix[rnum, ]]))
    }

    # ---- Combine the training sets ----

    # proportion of the training sets in which the feature was selected
    stability_measure <- apply(v1, 1, function(x) {
      length(which(x == 1)) / length(x)
    })
    if (m == 1) {
      stability_matrix_1 <- cbind(mzrt, stability_measure)
    } else {
      stability_matrix_1 <- cbind(stability_matrix_1, stability_measure)
    }

    if (aggregation.method == "consensus") {
      # selected in at least prop.select.thresh of the training sets
      feat_sel_matrix[which(stability_measure >= prop.select.thresh), m] <- 1
    } else if (aggregation.method %in% c("RankAggreg", "RankAggregGA")) {
      # combine the ranked lists with the cross-entropy ("CE") or the genetic algorithm ("GA")
      r1 <- RankAggreg(
        x = ranked_list_2, k = num.var.sel, verbose = TRUE, distance = "Spearman",
        method = if (aggregation.method == "RankAggreg") "CE" else "GA", maxIter = aggregation.max.iter
      )
      feat_sel_matrix[which(mzrt_id %in% r1$top.list), m] <- 1
    } else {
      # other values: features that were selected in all training sets
      feat_sel_matrix[which(stability_measure == 1), m] <- 1
    }
  }

  list(selected = feat_sel_matrix, stability = stability_matrix_1)
}

# Selects features that are stable across resampled training sets, i.e. selected in at least
# prop.select.thresh of the sets by at least num.methods.sel methods. X is the feature table (features in
# rows) and Y the class labels (second column); both can also be read from files.
# Returns the column numbers of the selected features, or NULL if less than two were selected.
diffexp.biomarkers1 <-
  function(X = NA, Y = NA, feature_table_file = NA, class_labels_file = NA,
           feat.sel.methods = c("rf", "rfe", "pls", "limma", "lasso"), num.var.sel = 10, prop.select.thresh = 0.7,
           split.train.test = FALSE, train.pct = 0.7, outloc, kfold = 10, pca.ellipse = TRUE, Xtest = NA, Ytest = NA,
           rsdthresh = 1, pls_vip_thresh = 2, seedvalue = 27611, learningsetmethod = "CV", confounder.matrix = NA,
           fdrmethod = "BH", fdrthresh = 0.05, num.methods.sel = 1, globalcor = FALSE,
           cor.method = "spearman", networktype = "complete", abs.cor.thresh = 0.4,
           cor.fdrthresh = 0.05, max.cor.num = 100, net_node_colors = c("green", "red"),
           net_legend = TRUE, niter = 10, output.device.type = "pdf",
           heatmap.col.opt = "RdBu", boxplot.col.opt = c("white"),
           barplot.col.opt = c("grey57", "grey90"), sample.col.opt = "rainbow",
           mz.thresh = 1, time.thresh = 10, svm_kernel = "radial",
           good_feats_index = NA, pvalue.thresh = 0.05, plots.width = 8,
           plots.height = 8, plots.res = 600, plots.type = "cairo",
           num_nodes = 2, ylabel = "Intensity", cex.plots = 0.7, tune_classifiers = FALSE,
           find.common.features = FALSE, aggregation.method = "consensus",
           aggregation.max.iter = 1000, add.pvalues = TRUE, add.jitter = TRUE,
           alphabetical.order = FALSE, boxplot.type = "ggplot", balance.classes = FALSE,
           deeplearning = FALSE, alpha.col = 1, ggplot.type1 = NA) {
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
    outloc <- getwd()
    if (output.device.type != "pdf") {
      dir.create("Figures", showWarnings = FALSE)
    }

    # ---- Training and test set ----
    Xtrain <- X
    # columns of X that are used (all features, or the features that are also in the test set)
    train_columns <- seq_len(ncol(X))

    if (split.train.test == TRUE && dim(X)[1] < 30) {
      print("N is too small for train/test analysis. Continuing using all data as training set.")
      Y <- as.factor(Y[, 2])
    } else if (split.train.test == TRUE) {
      # random split of the samples
      sets <- split_train_test(X, Y, train.pct, kfold, seedvalue, balance.classes)
      Xtrain <- sets$Xtrain
      Y <- sets$Ytrain
      Xtest <- sets$Xtest
      Ytest <- sets$Ytest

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
        Ytest <- sets$Ytest
      } else {
        print("Using the training set as the test set")
        Xtest <- Xtrain
        Ytest <- Y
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
    if (!is_missing(good_feats_index)) {
      # selected by the user: column numbers of the features that are left
      good_feats_index <- which(train_columns %in% good_feats_index)
    } else {
      if (!is_missing(feat.sel.methods)) {
        selection <- select_stable_features(
          X = X, Y = Y, methods = feat.sel.methods, learningsets = fiveCV10iter,
          mzrt = features$mzrt, mzrt_id = features$mzrt_id, num.var.sel = num.var.sel, kfold = kfold,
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

    print("Number of features selected")
    print(length(good_feats_index))

    if (length(good_feats_index) > 1) {
      return(train_columns[good_feats_index])
    }
  }
