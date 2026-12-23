# Feature selection with machine learning methods

# Random forest importance (optional package randomForest).
# X: features in rows, samples in columns. classlabels: classes or numeric outcome.
# Returns the model and the permutation importance of the features, unscaled and scaled.
do_rf <-
  function(X, classlabels, ntrees = 1000, analysismode = "classification") {
    check_installed("randomForest")

    # samples in rows; column 1 = outcome, other columns = features (mz1, mz2, ...)
    dataA <- as.data.frame(t(X))
    classlabels <- as.data.frame(classlabels)
    dataA <- cbind(classlabels, dataA)
    colnames(dataA) <- c("Targetvar", paste0("mz", seq(1, dim(X)[1])))

    set.seed(290875)
    if (analysismode == "classification") {
      rf2 <- randomForest::randomForest(as.factor(Targetvar) ~ .,
        data = dataA, importance = TRUE,
        proximity = FALSE, ntree = ntrees, keep.forest = FALSE
      )
    } else {
      rf2 <- randomForest::randomForest(Targetvar ~ .,
        data = dataA, importance = TRUE,
        proximity = FALSE, ntree = ntrees, keep.forest = FALSE
      )
    }

    # type = 1: permutation importance
    varimp_res <- randomForest::importance(rf2, type = 1, scale = FALSE)
    varimp_res_scaled <- randomForest::importance(rf2, type = 1, scale = TRUE)
    rm(dataA)

    return(list("rf_model" = rf2, "rf_varimp" = varimp_res, "rf_varimp_scaled" = varimp_res_scaled))
  }

# Boruta algorithm (optional package Boruta): random forest importance compared with shuffled features.
# Returns the mean importance of each feature; 0 for the features that are not confirmed.
do_rf_boruta <-
  function(X, classlabels, maxRuns = 1000) {
    check_installed("Boruta")
    temp1 <- cbind(classlabels, t(X))
    temp1 <- as.data.frame(temp1)

    set.seed(290875)
    Bor.test <- Boruta::Boruta(classlabels ~ ., data = temp1, maxRuns = maxRuns)

    # mean importance over all runs; the last three columns are the maximum, mean
    # and minimum of the shuffled features
    mean_imphistory <- apply(Bor.test$ImpHistory, 2, mean)
    varimp_res2 <- mean_imphistory[1:(length(mean_imphistory) - 3)]

    not_confirmed <- which(as.character(Bor.test$finalDecision) %in% c("Rejected", "Tentative"))
    if (length(not_confirmed) > 0) {
      varimp_res2[not_confirmed] <- 0
    }
    return(varimp_res2)
  }

# Conditional random forest importance (optional package party).
# Returns the model and the conditional permutation importance of the features.
do_rf_conditional <-
  function(X, classlabels, ntrees = 1000, analysismode = "classification") {
    check_installed("party")
    # samples in rows; column 1 = outcome, other columns = features (mz1, mz2, ...)
    dataA <- as.data.frame(t(X))
    colnames(dataA) <- paste0("mz", seq_len(ncol(dataA)))

    if (analysismode == "classification") {
      dataA <- cbind(Targetvar = as.factor(classlabels), dataA)
    } else {
      dataA <- cbind(Targetvar = as.numeric(classlabels), dataA)
    }

    set.seed(290875)
    rf1 <- party::cforest(Targetvar ~ .,
      data = dataA,
      controls = party::cforest_control(
        teststat = "quad", testtype = "Univ", mincriterion = 0, savesplitstats = FALSE,
        ntree = ntrees, mtry = ceiling(sqrt(nrow(X))), replace = TRUE, fraction = 0.632, trace = FALSE
      )
    )

    set.seed(290875)
    varimp_res <- party::varimp(rf1, conditional = TRUE)

    return(list("rf_model" = rf1, "rf_varimp" = varimp_res))
  }

# Multivariate adaptive regression splines (optional package earth).
# Models with interactions of up to 1, 2 and 3 features are compared.
# Returns the best model and the importance of the features (columns of earth::evimp()).
do_mars <-
  function(X, classlabels, analysismode = "classification", kfold = 10) {
    check_installed("earth")
    if (!(analysismode %in% c("classification", "regression"))) {
      stop("Invalid analysismode entered. Please use classification or regression.")
    }

    dataA <- as.data.frame(t(X))
    rnames1 <- rownames(X)

    # regression: the outcome is the first column of classlabels
    if (analysismode == "regression") {
      classlabels <- as.data.frame(classlabels)
      if (dim(classlabels)[2] > 1) {
        classlabels <- apply(classlabels, 2, as.numeric)
      }
      classlabels <- as.numeric(classlabels[, 1])
    }

    # samples in rows; column 1 = outcome, other columns = features (mz1, mz2, ...)
    dataA <- cbind(classlabels, dataA)
    dataA <- as.data.frame(dataA)
    colnames(dataA) <- c("Targetvar", paste0("mz", seq(1, dim(X)[1])))

    # no cross-validation for less than 20 samples
    if (dim(dataA)[1] < 20) {
      kfold <- 1
    }

    # model with interactions of up to `degree` features
    fit_mars <- function(degree) {
      if (analysismode == "classification") {
        earth::earth(
          formula = factor(Targetvar) ~ ., data = dataA, Use.beta.cache = FALSE,
          degree = degree, ncross = kfold, nfold = kfold
        )
      } else {
        earth::earth(
          formula = as.numeric(Targetvar) ~ ., data = dataA, Use.beta.cache = FALSE,
          degree = degree, ncross = kfold, nfold = kfold
        )
      }
    }

    # fit the model again with the degree that has the largest GCV value
    mars_res <- lapply(1:3, function(degree) fit_mars(degree))
    gcv_list <- c(mars_res[[1]]$gcv, mars_res[[2]]$gcv, mars_res[[3]]$gcv)
    max_gcv <- which(gcv_list == max(gcv_list, na.rm = TRUE))
    mars_res <- fit_mars(max_gcv[1])

    # ---- Importance of the features ----

    # sorted by the column number of the feature, so that the row names of X can be used
    varimp_res <- earth::evimp(mars_res, trim = FALSE)
    varimp_res <- varimp_res[order(varimp_res[, 1]), ]
    rownames(varimp_res) <- rnames1

    # remove features without a name
    varimp_marsres1 <- varimp_res
    g1 <- grep(pattern = "NA", x = rownames(varimp_marsres1))
    if (length(g1) > 0) {
      varimp_marsres1 <- varimp_marsres1[-g1, ]
    }

    return(list("mars_model" = mars_res, "mars_varimp" = varimp_marsres1))
  }

# Nearest shrunken centroids (optional package pamr).
# X: features in rows, samples in columns. Y: table with the class labels in column 1.
# The threshold for the shrinkage has the lowest cross-validation error. If possible, only thresholds
# with a median FDR below fdrthresh are used; pamr.threshold.select.max = TRUE then takes the largest one.
# Returns the row numbers of the selected features, the largest absolute score (over all classes) of
# the selected and of all features, the model and the threshold.
do_pamr <-
  function(X, Y, fdrthresh = 0.1, nperms = 100, pamr.threshold.select.max = FALSE, kfold = 10) {
    check_installed("pamr")

    # thresholds with the lowest error; column 1 = threshold, column 2 = error
    best_thresholds <- function(tab) tab[which(tab[, 2] == min(tab[, 2])), 1]

    # largest absolute score of each feature (row) over all classes (columns)
    max_abs_score <- function(tab) {
      if (nrow(tab) > 1) {
        apply(abs(apply(tab, 2, as.numeric)), 1, max)
      } else {
        max(abs(as.numeric(as.character(unlist(tab)))))
      }
    }

    # ---- Train the model ----

    d1 <- list(
      x = as.matrix(X), y = factor(Y[, 1]), geneid = as.character(1:nrow(X)),
      genenames = paste0("g", as.character(1:nrow(X)))
    )

    p1 <- pamr::pamr.train(d1)

    # ---- Choose the threshold ----

    # cross-validation error of each threshold
    set.seed(999)
    p2 <- pamr::pamr.cv(data = d1, fit = p1, nfold = kfold)
    threshold_CVerror_matrix <- as.data.frame(cbind(p2$threshold, p2$error))
    colnames(threshold_CVerror_matrix) <- c("Threshold", "error")

    threshold_value <- max(best_thresholds(threshold_CVerror_matrix))[1]

    # permutation estimate of the FDR; column 4 = median FDR
    set.seed(999)
    p3 <- pamr::pamr.fdr(data = d1, p1, nperms = nperms)

    if (length(which(p3$results[, 4] < fdrthresh)) > 0) {
      pamr_fdr_filt <- p3$results[which(p3$results[, 4] < fdrthresh), ]

      if (length((pamr_fdr_filt)) > 0) {
        threshold_CVerror_fdrmatrix <- merge(threshold_CVerror_matrix, pamr_fdr_filt, by = "Threshold")

        if (pamr.threshold.select.max == TRUE) {
          threshold_value <- max(best_thresholds(threshold_CVerror_fdrmatrix))[1]
        } else {
          threshold_value <- min(best_thresholds(threshold_CVerror_fdrmatrix))[1]
        }
      }
    } else {
      print("pamr: no features meet the fdr criteria")
    }

    # ---- Selected features ----

    # column 1 = row number of the feature, other columns = scores of the classes
    p4 <- pamr::pamr.listgenes(fit = p1, data = d1, threshold = threshold_value)
    p4 <- as.data.frame(p4)
    selected_feature_index <- as.numeric(as.character(p4$id))
    max.discore <- max_abs_score(p4[, -c(1)])

    # ---- Scores of all features ----

    # threshold 0 lists all features; sort them as in X
    pall <- pamr::pamr.listgenes(fit = p1, data = d1, threshold = 0)
    pall <- as.data.frame(pall)
    discore_matrix_all <- as.data.frame(apply(pall, 2, as.numeric))
    discore_matrix_all <- discore_matrix_all[order(discore_matrix_all$id), ]
    max.discore.all <- max_abs_score(discore_matrix_all[, -c(1)])

    # smallest score of the selected features
    max.discore.all.thresh <- min(max.discore.all[selected_feature_index], na.rm = TRUE)

    return(list(
      "feature.list" = selected_feature_index, "max.discore.sigfeats" = max.discore,
      "pam_train_model" = p1, "pam_toplist" = p4, "max.discore.allfeats" = max.discore.all,
      "threshold_value" = threshold_value, "max.discore.all.thresh" = max.discore.all.thresh
    ))
  }

# Penalized regression (optional package glmnet).
# alpha.val: 1 = lasso, 0 = ridge, values between 0 and 1 = elastic net.
# Returns the coefficients of all features for the penalty with the lowest cross-validation error.
do_ridge_lasso_elasticnet <-
  function(X, classlabels, alpha.val = 1) {
    check_installed("glmnet")
    x <- t(X)
    x <- as.matrix(x)
    # the classes are used as numbers (1, 2, ...)
    classlabels <- as.numeric(as.factor(classlabels))
    cvfit <- glmnet::cv.glmnet(x, classlabels, alpha = alpha.val)

    plot(cvfit)
    res <- coef(cvfit, s = "lambda.min")

    # remove the intercept
    res <- res[-c(1), ]

    return(res)
  }

# SVM recursive feature elimination, two classes.
# The feature with the smallest squared weight is removed until no feature is left.
# x: samples in rows, features in columns. y: class labels.
# Returns the column numbers of the features, the best one first, and the squared weights of the
# first model (with all features).
diffexpsvmrfe <-
  function(x, y, svmkernel = "radial") {
    stopifnot(!is.null(x) == TRUE, !is.null(y) == TRUE)

    n <- ncol(x)
    survivingFeaturesIndexes <- seq_len(n)
    featureRankedList <- vector(length = n)
    rankedFeatureIndex <- n

    while (length(survivingFeaturesIndexes) > 0) {
      # train the support vector machine
      svmModel <- svm(x[, survivingFeaturesIndexes], y, type = "nu-classification", kernel = svmkernel)

      # compute the weight vector
      w <- t(svmModel$coefs) %*% svmModel$SV

      # compute ranking criteria
      rankingCriteria <- w * w

      # rank the features
      ranking <- sort(rankingCriteria, index.return = TRUE)$ix

      # the worst feature gets the last free place in the ranking
      featureRankedList[rankedFeatureIndex] <- survivingFeaturesIndexes[ranking[1]]
      rankedFeatureIndex <- rankedFeatureIndex - 1

      if (length(survivingFeaturesIndexes) == n) {
        featureWeights <- rankingCriteria
      }

      # eliminate the feature with smallest ranking criterion
      survivingFeaturesIndexes <- survivingFeaturesIndexes[-ranking[1]]
    }

    return(list(featureRankedList = featureRankedList, featureWeights = featureWeights))
  }

# SVM recursive feature elimination, more than two classes.
# As diffexpsvmrfe(), but with the mean squared weight over all pairs of classes and without scaling.
diffexpsvmrfemulticlass <-
  function(x, y, svmkernel = "radial") {
    n <- ncol(x)
    survivingFeaturesIndexes <- seq(n)
    featureRankedList <- vector(length = n)
    rankedFeatureIndex <- n
    while (length(survivingFeaturesIndexes) > 0) {
      # train the support vector machine
      svmModel <- svm(x[, survivingFeaturesIndexes],
        y,
        scale = FALSE,
        type = "nu-classification", kernel = svmkernel
      )

      # compute the weights: one row per pair of classes
      multiclassWeights <- svm.getweights(svmModel)

      # ranking criterion: mean of the squared weights
      multiclassWeights <- multiclassWeights * multiclassWeights
      rankingCriteria <- 0
      for (i in 1:ncol(multiclassWeights)) rankingCriteria[i] <- mean(multiclassWeights[, i])

      # rank the features
      ranking <- sort(rankingCriteria, index.return = TRUE)$ix

      if (length(survivingFeaturesIndexes) == n) {
        featureWeights <- rankingCriteria
      }

      # the worst feature gets the last free place in the ranking
      featureRankedList[rankedFeatureIndex] <- survivingFeaturesIndexes[ranking[1]]
      rankedFeatureIndex <- rankedFeatureIndex - 1

      # eliminate the feature with smallest ranking criterion
      survivingFeaturesIndexes <- survivingFeaturesIndexes[-ranking[1]]
    }
    return(list(featureRankedList = featureRankedList, featureWeights = featureWeights))
  }

# Feature weights of an SVM: one row for two classes, otherwise one row per pair of classes
svm.getweights <-
  function(model) {
    w <- 0
    if (model$nclasses == 2) {
      w <- t(model$coefs) %*% model$SV
    } else {
      # first support vector of each class
      start <- c(1, cumsum(model$nSV) + 1)
      start <- start[-length(start)]

      # weights of the model that separates the classes i and j
      calcw <- function(i, j) {
        # support vectors of the classes i and j
        ri <- start[i]:(start[i] + model$nSV[i] - 1)
        rj <- start[j]:(start[j] + model$nSV[j] - 1)
        # their coefficients in this model
        coef1 <- model$coefs[ri, j - 1]
        coef2 <- model$coefs[rj, i]
        w <- t(coef1) %*% model$SV[ri, ] + t(coef2) %*% model$SV[rj, ]
        return(w)
      }

      # all pairs of classes
      W <- NULL
      for (i in 1:(model$nclasses - 1)) {
        for (j in (i + 1):model$nclasses) {
          wi <- calcw(i, j)
          W <- rbind(W, wi)
        }
      }
      w <- W
    }
    return(w)
  }
