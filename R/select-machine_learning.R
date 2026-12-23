# Feature selection with machine learning methods

# Random forest importance (optional package randomForest)
do_rf <-
  function(X, classlabels, ntrees = 1000, analysismode = "classification") {
    check_installed("randomForest")
    dataA <- t(X)
    dataA <- as.data.frame(dataA)
    classlabels <- as.data.frame(classlabels)
    dataA <- cbind(classlabels, dataA)
    dataA <- as.data.frame(dataA)

    colnames(dataA) <- c("Targetvar", paste("mz", seq(1, dim(X)[1]), sep = ""))
    dataA <- as.data.frame(dataA)

    set.seed(290875)
    if (analysismode == "classification") {
      set.seed(290875)
      rf2 <- randomForest::randomForest(as.factor(Targetvar) ~ ., data = dataA, importance = TRUE, proximity = FALSE, ntree = ntrees, keep.forest = FALSE)
    } else {
      set.seed(290875)
      rf2 <- randomForest::randomForest(Targetvar ~ ., data = dataA, importance = TRUE, proximity = FALSE, ntree = ntrees, keep.forest = FALSE)
    }

    # based on permutation importance;
    varimp_res <- randomForest::importance(rf2, type = 1, scale = FALSE)
    varimp_res_scaled <- randomForest::importance(rf2, type = 1, scale = TRUE)
    rm(dataA)

    return(list("rf_model" = rf2, "rf_varimp" = varimp_res, "rf_varimp_scaled" = varimp_res_scaled))
  }

# Boruta algorithm (optional package Boruta)
do_rf_boruta <-
  function(X, classlabels, maxRuns = 1000) {
    check_installed("Boruta")
    temp1 <- cbind(classlabels, t(X))
    temp1 <- as.data.frame(temp1)
    set.seed(290875)
    Boruta::Boruta(classlabels ~ ., data = temp1, maxRuns = maxRuns) -> Bor.test
    mean_imphistory <- apply(Bor.test$ImpHistory, 2, mean)
    varimp_res2 <- mean_imphistory[1:(length(mean_imphistory) - 3)]
    temp_decision_vec <- as.character(Bor.test$finalDecision)
    if (length(which(temp_decision_vec == "Rejected")) > 0) {
      temp_decision_vec <- replace(temp_decision_vec, which(temp_decision_vec == "Rejected"), 0)
    }
    if (length(which(temp_decision_vec == "Tentative")) > 0) {
      temp_decision_vec <- replace(temp_decision_vec, which(temp_decision_vec == "Tentative"), 1)
    }
    if (length(which(temp_decision_vec == "Confirmed")) > 0) {
      temp_decision_vec <- replace(temp_decision_vec, which(temp_decision_vec == "Confirmed"), 2)
    }
    temp_decision_vec <- as.numeric(as.character(temp_decision_vec))

    if (length(which(temp_decision_vec < 2)) > 0) {
      varimp_res2[which(temp_decision_vec < 2)] <- 0
    }
    return(varimp_res2)
  }

# Conditional random forest importance (optional package party)
do_rf_conditional <-
  function(X, classlabels, ntrees = 1000, analysismode = "classification") {
    check_installed("party")
    dataA <- as.data.frame(t(X))
    colnames(dataA) <- paste("mz", seq_len(ncol(dataA)), sep = "")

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

# Multivariate adaptive regression splines (optional package earth)
do_mars <-
  function(X, classlabels, analysismode = "classification", kfold = 10) {
    check_installed("earth")
    dataA <- t(X)
    dataA <- as.data.frame(dataA)
    rnames1 <- rownames(X)

    if (analysismode == "classification") {
      dataA <- cbind(classlabels, dataA)
      dataA <- as.data.frame(dataA)

      cnames <- c("Targetvar", paste("mz", seq(1, dim(X)[1]), sep = ""))

      colnames(dataA) <- as.character(cnames)

      if (dim(dataA)[1] < 20) {
        kfold <- 1
      }

      dataA <- as.data.frame(dataA)

      mars_res <- new("list")

      mars_res[[1]] <- earth::earth(formula = factor(Targetvar) ~ ., data = dataA, Use.beta.cache = FALSE, degree = 1, ncross = kfold, nfold = kfold)
      mars_res[[2]] <- earth::earth(formula = factor(Targetvar) ~ ., data = dataA, Use.beta.cache = FALSE, degree = 2, ncross = kfold, nfold = kfold)
      mars_res[[3]] <- earth::earth(formula = factor(Targetvar) ~ ., data = dataA, Use.beta.cache = FALSE, degree = 3, ncross = kfold, nfold = kfold)

      gcv_list <- c(mars_res[[1]]$gcv, mars_res[[2]]$gcv, mars_res[[3]]$gcv)

      max_gcv <- which(gcv_list == max(gcv_list, na.rm = TRUE))

      mars_res <- earth::earth(formula = factor(Targetvar) ~ ., data = dataA, Use.beta.cache = FALSE, degree = max_gcv[1], ncross = kfold, nfold = kfold)
    } else {
      if (analysismode == "regression") {
        mars_res <- new("list")

        classlabels <- as.data.frame(classlabels)

        if (dim(classlabels)[2] > 1) {
          classlabels <- apply(classlabels, 2, as.numeric)
          classlabels <- as.numeric(classlabels[, 1])
        } else {
          classlabels <- as.numeric(classlabels[, 1])
        }

        dataA <- cbind(classlabels, dataA)

        cnames <- c("Targetvar", paste("mz", seq(1, dim(X)[1]), sep = ""))

        colnames(dataA) <- as.character(cnames)

        if (dim(dataA)[1] < 20) {
          kfold <- 1
        }

        dataA <- as.data.frame(dataA)

        mars_res[[1]] <- earth::earth(formula = as.numeric(Targetvar) ~ ., data = dataA, Use.beta.cache = FALSE, degree = 1, ncross = kfold, nfold = kfold)
        mars_res[[2]] <- earth::earth(formula = as.numeric(Targetvar) ~ ., data = dataA, Use.beta.cache = FALSE, degree = 2, ncross = kfold, nfold = kfold)
        mars_res[[3]] <- earth::earth(formula = as.numeric(Targetvar) ~ ., data = dataA, Use.beta.cache = FALSE, degree = 3, ncross = kfold, nfold = kfold)
        gcv_list <- c(mars_res[[1]]$gcv, mars_res[[2]]$gcv, mars_res[[3]]$gcv)
        max_gcv <- which(gcv_list == max(gcv_list, na.rm = TRUE))

        mars_res <- earth::earth(formula = as.numeric(Targetvar) ~ ., data = dataA, Use.beta.cache = FALSE, degree = max_gcv[1], ncross = kfold, nfold = kfold)
      } else {
        stop("Invalid analysismode entered. Please use classification or regression.")
      }
    }

    varimp_res <- earth::evimp(mars_res, trim = FALSE)

    varimp_res <- varimp_res[order(varimp_res[, 1]), ]
    rownames(varimp_res) <- rnames1

    varimp_marsres1 <- varimp_res

    mars_mznames <- rownames(varimp_marsres1)

    g1 <- grep(pattern = "NA", x = mars_mznames)
    if (length(g1) > 0) {
      varimp_marsres1 <- varimp_marsres1[-g1, ]
    }

    return(list("mars_model" = mars_res, "mars_varimp" = varimp_marsres1))
  }

# Nearest shrunken centroids (optional package pamr)
do_pamr <-
  function(X, Y, fdrthresh = 0.1, nperms = 100, pamr.threshold.select.max = FALSE, kfold = 10) {
    check_installed("pamr")
    d1 <- list(
      x = as.matrix(X), y = factor(Y[, 1]), geneid = as.character(1:nrow(X)),
      genenames = paste("g", as.character(1:nrow(X)), sep = "")
    )

    p1 <- pamr::pamr.train(d1)

    set.seed(999)
    p2 <- pamr::pamr.cv(data = d1, fit = p1, nfold = kfold)

    threshold_CVerror_matrix <- cbind(p2$threshold, p2$error)
    threshold_CVerror_matrix <- as.data.frame(threshold_CVerror_matrix)
    colnames(threshold_CVerror_matrix) <- c("Threshold", "error")

    threshold_value <- max(threshold_CVerror_matrix[which(threshold_CVerror_matrix[, 2] == min(threshold_CVerror_matrix[, 2])), 1])[1]

    set.seed(999)
    p3 <- pamr::pamr.fdr(data = d1, p1, nperms = nperms)

    selected_feature_index <- {}

    max.discore <- {}

    # use median FDR
    if (length(which(p3$results[, 4] < fdrthresh)) > 0) {
      pamr_fdr_filt <- p3$results[which(p3$results[, 4] < fdrthresh), ]

      if (length((pamr_fdr_filt)) > 0) {
        threshold_CVerror_fdrmatrix <- merge(threshold_CVerror_matrix, pamr_fdr_filt, by = "Threshold")

        if (pamr.threshold.select.max == TRUE) {
          threshold_value <- max(threshold_CVerror_fdrmatrix[which(threshold_CVerror_fdrmatrix[, 2] == min(threshold_CVerror_fdrmatrix[, 2])), 1])[1]
        } else {
          threshold_value <- min(threshold_CVerror_fdrmatrix[which(threshold_CVerror_fdrmatrix[, 2] == min(threshold_CVerror_fdrmatrix[, 2])), 1])[1]
        }
      }
    } else {
      print("pamr: no features meet the fdr criteria")
    }

    p4 <- pamr::pamr.listgenes(fit = p1, data = d1, threshold = threshold_value)
    p4 <- as.data.frame(p4)

    selected_feature_index <- p4$id
    selected_feature_index <- as.numeric(as.character(selected_feature_index))

    discore_matrix <- p4[, -c(1)]
    if (nrow(discore_matrix) > 1) {
      discore_matrix <- apply(discore_matrix, 2, as.numeric)
      abs.discore_matrix <- abs(discore_matrix)
      max.discore <- apply(abs.discore_matrix, 1, max)
    } else {
      discore_matrix_1 <- unlist(discore_matrix)
      discore_matrix <- as.numeric(as.character(discore_matrix_1))
      abs.discore_matrix <- abs(discore_matrix)
      max.discore <- max(abs.discore_matrix)
    }

    pall <- pamr::pamr.listgenes(fit = p1, data = d1, threshold = 0)

    pall <- as.data.frame(pall)

    discore_matrix_all <- pall
    discore_matrix_all <- apply(discore_matrix_all, 2, as.numeric)
    discore_matrix_all <- as.data.frame(discore_matrix_all)
    discore_matrix_all <- discore_matrix_all[order(discore_matrix_all$id), ]

    discore_matrix_all <- discore_matrix_all[, -c(1)]
    if (nrow(discore_matrix_all) > 1) {
      discore_matrix_all <- apply(discore_matrix_all, 2, as.numeric)
      abs.discore_matrix_all <- abs(discore_matrix_all)
      max.discore.all <- apply(abs.discore_matrix_all, 1, max)

      max.discore.all.thresh <- min(max.discore.all[selected_feature_index], na.rm = TRUE)
    } else {
      discore_matrix_all_1 <- unlist(discore_matrix_all)
      discore_matrix_all <- as.numeric(as.character(discore_matrix_all_1))
      abs.discore_matrix_all <- abs(discore_matrix_all)
      max.discore.all <- max(abs.discore_matrix_all)

      max.discore.all.thresh <- min(max.discore.all[selected_feature_index], na.rm = TRUE)
    }

    return(list("feature.list" = selected_feature_index, "max.discore.sigfeats" = max.discore, "pam_train_model" = p1, "pam_toplist" = p4, "max.discore.allfeats" = max.discore.all, "threshold_value" = threshold_value, "max.discore.all.thresh" = max.discore.all.thresh))
  }

# Penalized regression (optional package glmnet)
do_ridge_lasso_elasticnet <-
  function(X, classlabels, alpha.val = 1) {
    check_installed("glmnet")
    x <- t(X)
    x <- as.matrix(x)
    classlabels <- as.numeric(as.factor(classlabels))
    cvfit <- glmnet::cv.glmnet(x, classlabels, alpha = alpha.val)

    plot(cvfit)
    res <- coef(cvfit, s = "lambda.min")

    res <- res[-c(1), ]

    return(res)
  }

# SVM recursive feature elimination, two classes
diffexpsvmrfe <-
  function(x, y, svmkernel = "radial") {
    # Checking for the variables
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

      # update feature ranked list
      featureRankedList[rankedFeatureIndex] <- survivingFeaturesIndexes[ranking[1]]
      rankedFeatureIndex <- rankedFeatureIndex - 1

      if (length(survivingFeaturesIndexes) == n) {
        featureWeights <- rankingCriteria
      }

      # eliminate the feature with smallest ranking criterion
      (survivingFeaturesIndexes <- survivingFeaturesIndexes[-ranking[1]])
    }

    return(list(featureRankedList = featureRankedList, featureWeights = featureWeights))
  }

# SVM recursive feature elimination, more than two classes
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
      # compute the weight vector
      multiclassWeights <- svm.getweights(svmModel)
      # compute ranking criteria
      multiclassWeights <- multiclassWeights * multiclassWeights
      rankingCriteria <- 0
      for (i in 1:ncol(multiclassWeights)) rankingCriteria[i] <- mean(multiclassWeights[, i])
      # rank the features
      (ranking <- sort(rankingCriteria, index.return = TRUE)$ix)

      if (length(survivingFeaturesIndexes) == n) {
        featureWeights <- rankingCriteria
      }

      ## New update feature ranked list
      featureRankedList[rankedFeatureIndex] <- survivingFeaturesIndexes[ranking[1]]
      rankedFeatureIndex <- rankedFeatureIndex - 1
      ## New to remove perc.rem

      # eliminate the feature with smallest ranking criterion

      (survivingFeaturesIndexes <- survivingFeaturesIndexes[-ranking[1]])
    }
    return(list(featureRankedList = featureRankedList, featureWeights = featureWeights))
  }

# Feature weights of a linear SVM
svm.getweights <-
  function(model) {
    w <- 0
    if (model$nclasses == 2) {
      w <- t(model$coefs) %*% model$SV
    } else {
      # when we deal with OVO svm classification
      ## compute start-index
      start <- c(1, cumsum(model$nSV) + 1)
      start <- start[-length(start)]
      calcw <- function(i, j) {
        ## ranges for class i and j:
        ri <- start[i]:(start[i] + model$nSV[i] - 1)
        rj <- start[j]:(start[j] + model$nSV[j] - 1)
        ## coefs for (i,j):
        coef1 <- model$coefs[ri, j - 1]
        coef2 <- model$coefs[rj, i]
        ## return w values:
        w <- t(coef1) %*% model$SV[ri, ] + t(coef2) %*% model$SV[rj, ]
        return(w)
      }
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
