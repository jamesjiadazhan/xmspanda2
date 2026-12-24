# Classification accuracy

# ---- Helpers ----

# Transpose a feature table (samples in rows) and leave out the columns with the
# numbers column.rm.index, e.g. mz and time
samples_in_rows <- function(featuretable, column.rm.index) {
  if (!is_missing(column.rm.index)) {
    t(featuretable[, -c(column.rm.index)])
  } else {
    t(featuretable)
  }
}

# Names of the features: row names, or mz and time from the first two columns
feature_names <- function(featuretable) {
  mz_time <- rownames(featuretable)
  if (length(mz_time) < 1) {
    mz_time <- paste0(round(featuretable[, 1], 5), "_", round(featuretable[, 2], 2))
  }
  mz_time
}

# Stop if the training and test tables have different numbers of features (rows)
check_feature_number <- function(featuretable, testfeaturetable) {
  if (nrow(featuretable) != nrow(testfeaturetable)) {
    stop("Number of features/variables should be same in the train and test sets.")
  }
  print("Note: the order of features/variables should be same in the train and test sets.")
}

# Data frame with the class labels in one column. The labels are in the second column of
# (SampleID, Class), in the only column, or in a vector.
class_label_column <- function(classlabels) {
  if (!is.vector(classlabels)) {
    classlabels <- as.data.frame(classlabels)
    if (dim(classlabels)[2] > 1) {
      classlabels <- classlabels[, 2]
    } else {
      classlabels <- classlabels[, 1]
    }
  }
  as.data.frame(classlabels)
}

# Limits of v folds of (almost) equal size: fold i has the samples (limits[i] + 1):limits[i + 1]
fold_limits <- function(num_samp, v) {
  n1 <- floor(num_samp / v)
  n2 <- num_samp - n1 * v
  n3 <- v - n2
  diffinv(rep(c(n1, n1 + 1), c(n3, n2)))
}

# Half width of the confidence interval of the mean accuracy (normal distribution)
accuracy_error <- function(acc, conflevel) {
  probval <- (1 - (conflevel * 0.01)) / 2
  probval <- 1 - probval
  qnorm(probval) * sd(acc, na.rm = TRUE) / sqrt(length(acc))
}

# Balanced accuracy: mean over the classes of the proportion of correctly classified samples
balanced_accuracy <- function(predfit, testclass) {
  class_names <- rownames(table(predfit, testclass))
  beracc <- {}
  for (c in 1:length(class_names)) {
    testclass_ind <- which(testclass == class_names[c])
    beracc <- c(beracc, length(which(predfit[testclass_ind] == testclass[testclass_ind])) / length(testclass_ind))
  }
  mean(beracc, na.rm = TRUE)
}

# Accuracy (%) in one fold. errortype: "CV" (correctly classified samples), "AUC", or any other value
# for the balanced accuracy. `y` are the classes of all samples (first column).
fold_accuracy <- function(predfit, testclass, y, errortype) {
  totacc <- length(which(predfit == testclass)) / length(testclass)
  beracc <- balanced_accuracy(predfit, testclass)
  100 * case_when(
    errortype == "CV" ~ totacc,
    errortype == "AUC" ~ multiclass_auc(
      as.vector(testclass), as.numeric(predfit),
      levels = levels(as.factor(as.vector(y[, 1])))
    ),
    .default = beracc
  )
}

# Mean, standard deviation and confidence interval of the accuracy in the folds
summarize_folds <- function(svm_acc, conflevel) {
  avg_acc <- mean(svm_acc, na.rm = TRUE)
  error <- accuracy_error(svm_acc, conflevel)
  list(
    avg_acc = avg_acc, sd_acc = sd(svm_acc, na.rm = TRUE), acc_each_fold = svm_acc,
    confint = c(avg_acc - error, avg_acc + error)
  )
}

# Last part of get_classification.accuracy(): summarize the cross-validation, train the classifier with
# all training samples, and evaluate it in the training set and (if available) in the test set.
# svm_acc: accuracy in every fold; cv_label: text that describes the cross-validation.
# Prints the results and returns them as a list.
evaluate_classifier <- function(svm_acc, cv_label, x, y, testfeaturetable, testclasslabels, kernelname, errortype,
                                conflevel, classifier, num_samp, svm.cost, svm.gamma, svm.type, opt_comp = NA,
                                plotroc = TRUE) {
  # ---- Cross-validation ----
  avg_acc <- round(mean(svm_acc, na.rm = TRUE), 2)
  error <- accuracy_error(svm_acc, conflevel)
  leftconfint <- round(avg_acc - error, 2)
  rightconfint <- round(avg_acc + error, 2)
  print(paste0("Training set ", cv_label, " ", errortype, " ", classifier, " classification accuracy (%):", avg_acc))
  print(paste0(
    "Training set ", cv_label, " ", errortype, " ", classifier, " classification accuracy ", conflevel,
    "% confidence interval:(", leftconfint, ",", rightconfint, ")"
  ))

  # ---- Training set ----
  y <- y[, 1]
  train_res <- get_classification.accuracy.child(
    temptrain = x, tempclass = y, kernelname = kernelname, errortype = errortype, classifier = classifier,
    num_samp = num_samp, temptest = x, testclass = y, plotroc = plotroc,
    svm.cost = svm.cost, svm.gamma = svm.gamma, svm.type = svm.type, opt_comp = opt_comp
  )
  print(paste0(
    "Training set ", errortype, " ", classifier, " classification accuracy (%):",
    round(train_res$classification_acc, 2)
  ))

  # ---- Test set ----
  test_acc <- NA
  test_confusion_matrix <- NA
  test_res <- {}
  if (!is_missing(testfeaturetable) && !is_missing(testclasslabels)) {
    testfeaturetable <- as.data.frame(testfeaturetable)
    test_res <- get_classification.accuracy.child(
      temptrain = x, tempclass = y, kernelname = kernelname, errortype = errortype, classifier = classifier,
      num_samp = num_samp, temptest = testfeaturetable, testclass = testclasslabels, plotroc = plotroc,
      svm.cost = svm.cost, svm.gamma = svm.gamma, svm.type = svm.type, opt_comp = opt_comp
    )
    test_acc <- round(test_res$classification_acc, 2)
    test_confusion_matrix <- test_res$confusion_matrix

    print(paste0("Test set ", errortype, " ", classifier, " classification accuracy (%):", test_acc))
    print(paste0("Test set confusion matrix using ", classifier))
    print(test_confusion_matrix)
  }

  # ---- Results ----
  cv_results <- list(
    avg.train.cv.acc = avg_acc, sd.train.cv.acc = sd(svm_acc, na.rm = TRUE),
    train.cv.acc.each.fold = svm_acc
  )
  # logistic regression: add the coefficients of the model
  if (classifier %in% c("logitreg", "LR")) {
    Class <- y
    dtemp <- as.data.frame(cbind(Class, x))
    mod_cv_all <- glm(as.factor(Class) ~ ., data = dtemp, family = binomial(logit))
    cv_results <- c(cv_results, list(glm_fit = summary(mod_cv_all)$coefficients))
  }
  c(cv_results, list(
    train.cv.acc.confint = c(leftconfint, rightconfint), test.acc = test_acc,
    test.confusion.matrix = test_confusion_matrix, test_res = test_res
  ))
}

# ---- Accuracy of one classifier ----

# Cross-validated and test set accuracy of a classifier.
# The cross-validation uses num.iter.cv random training sets with (kfold - 1) / kfold of the samples.
# featuretable: features in rows, samples in columns; classlabels: vector or table (SampleID, Class).
# errortype: "AUC", "CV" or "total" (correctly classified samples), other values: balanced accuracy.
get_classification.accuracy <-
  function(kfold, featuretable, classlabels, kernelname = "radial", errortype = "AUC", conflevel = 95,
           classifier = "svm", seednum = 555, testfeaturetable = NA, testclasslabels = NA,
           match_class_dist = TRUE, plotroc = TRUE, svm.cost = NA, svm.gamma = NA, opt_comp = NA,
           column.rm.index = c(1), svm.type = "nu-classification", num.iter.cv = 10) {
    check_method_packages(classifier = classifier)
    v <- kfold
    old_options <- options(warn = -1)
    on.exit(options(old_options), add = TRUE)

    # ---- Training and test data (samples in rows) ----
    featuretable <- as.data.frame(featuretable)
    mz_time <- feature_names(featuretable)
    x <- samples_in_rows(featuretable, column.rm.index)
    if (!is_missing(testfeaturetable)) {
      check_feature_number(featuretable, testfeaturetable)
      testfeaturetable <- samples_in_rows(testfeaturetable, column.rm.index)
      colnames(testfeaturetable) <- mz_time
      if (!is_missing(testclasslabels)) {
        # class labels are in the last of (SampleID, Class) or in the only column
        testclasslabels <- as.data.frame(testclasslabels)
        testclasslabels <- testclasslabels[, min(2, ncol(testclasslabels))]
      }
    }
    colnames(x) <- mz_time
    x <- as.data.frame(x)
    y <- class_label_column(classlabels)
    num_samp <- dim(x)[1]

    # ---- Cross-validation ----
    # group: samples of the training sets, one row per training set. match_class_dist = TRUE: same
    # proportions of the classes as in all samples.
    set.seed(seednum)
    seednum <- sample(1:1000, size = num.iter.cv)
    set.seed(seednum)
    group <- random_training_sets(y[, 1],
      niter = num.iter.cv, strat = match_class_dist == TRUE,
      ntrain = (num_samp - floor(num_samp / v))
    )

    svm_acc <- lapply(1:nrow(group), function(i) {
      # g: samples that are left out of the training set
      g <- seq_len(num_samp)[-group[i, ]]
      cv_res <- get_classification.accuracy.child(
        temptrain = x[-g, ], tempclass = y[-g, ], kernelname = kernelname, errortype = errortype,
        classifier = classifier, num_samp = num_samp, temptest = x[g, ], testclass = y[g, ],
        numfolds = v, plotroc = FALSE, rocfeatlist = NA, opt_comp = opt_comp,
        svm.cost = svm.cost, svm.gamma = svm.gamma, svm.type = svm.type, confint.auc = FALSE
      )
      return(cv_res$classification_acc)
    })

    # ---- Final model and results ----
    evaluate_classifier(
      svm_acc = unlist(svm_acc), cv_label = paste0(kfold, "-fold CV (repeated ", num.iter.cv, " times)"),
      x = x, y = y, testfeaturetable = testfeaturetable, testclasslabels = testclasslabels,
      kernelname = kernelname, errortype = errortype, conflevel = conflevel, classifier = classifier,
      num_samp = num_samp, svm.cost = svm.cost, svm.gamma = svm.gamma, svm.type = svm.type,
      opt_comp = opt_comp, plotroc = plotroc
    )
  }

# Trains a classifier on one training set and evaluates it on one test set.
# temptrain, temptest: samples in rows, features in columns; tempclass, testclass: classes of the samples.
# Returns the accuracy (%), the model, the confusion matrix, the ROC curve (only two classes, plotted if
# plotroc = TRUE) and the AUC with its confidence interval.
get_classification.accuracy.child <-
  function(temptrain, tempclass, kernelname = "radial", errortype = "AUC", classifier = "svm", num_samp,
           temptest = NA, testclass = NA, numfolds = 1, plotroc = TRUE, rocfeatlist = NA, svm.cost = NA,
           svm.gamma = NA, opt_comp = NA, svm.type = "nu-classification", confint.auc = TRUE) {
    old_options <- options(warn = -1)
    on.exit(options(old_options), add = TRUE)
    v <- numfolds
    classifier <- tolower(classifier)

    # work with integer class codes 1..K so that text labels are supported by all classifiers
    class_labels <- levels(as.factor(tempclass))
    tempclass <- factor(match(as.character(tempclass), class_labels), levels = seq_along(class_labels))
    testclass <- match(as.character(testclass), class_labels)

    # ---- Train the classifier and predict the classes of the test samples ----
    if (classifier %in% "svm") {
      # support vector machine
      if (is_missing(svm.cost) & is_missing(svm.gamma)) {
        mod_cv <- svm(x = temptrain, y = tempclass, type = svm.type, kernel = kernelname)
      } else {
        mod_cv <- svm(
          x = temptrain, y = tempclass, type = svm.type, kernel = kernelname,
          gamma = if (is_missing(svm.gamma)) 1 / ncol(temptrain) else svm.gamma,
          cost = if (is_missing(svm.cost)) 1 else svm.cost
        )
      }
      predfit <- predict(mod_cv, temptest)
    } else if (classifier %in% c("logitreg", "lr")) {
      # logistic regression: needs the classes 0 and 1
      Class <- as.numeric(tempclass)
      labels_1 <- levels(as.factor(Class))
      Class <- replace(Class, which(Class == labels_1[1]), 0)
      Class <- replace(Class, which(Class == labels_1[2]), 1)
      dtemp <- cbind(Class, temptrain)
      dtemp <- as.data.frame(dtemp)

      mod_cv <- glm(as.factor(Class) ~ ., data = dtemp, family = binomial(logit))
      predfit <- predict(mod_cv, temptest, type = "response")
      predfit <- ifelse(predfit > 0.5, 2, 1)
    } else if (classifier %in% c("randomforest", "rf", "cforest")) {
      # random forest or conditional random forest
      if (classifier == "cforest") {
        tempdata_c <- cbind(tempclass, temptrain)
        mod_cv <- party::cforest(tempclass ~ ., data = tempdata_c, controls = party::cforest_unbiased(ntree = 5000))
        predfit <- predict(mod_cv, newdata = temptest, OOB = FALSE, type = "response")
      } else {
        mod_cv <- randomForest::randomForest(x = (temptrain), y = as.factor(tempclass), ntree = 5000)
        predfit <- predict(mod_cv, temptest)
      }
      predfit <- as.numeric(as.character(predfit))
    } else if (classifier %in% "naivebayes") {
      mod_cv <- naiveBayes(x = (temptrain), y = as.factor(tempclass))
      predfit <- predict(mod_cv, temptest)
    } else if (classifier %in% c("plsda", "pls", "pls.lda")) {
      # PLS: choose the number of components (at most 10) by cross-validation
      if (is_missing(opt_comp)) {
        max_ncomp <- min(c(dim(temptrain)[2], 10))
        opt_comp <- choose_pls_lda_ncomp(
          Xtrain = temptrain, Ytrain = as.numeric(tempclass),
          ncomp = c(1:max_ncomp), nruncv = v, alpha = 2 / 3
        )
      }
      if (classifier == "pls.lda") {
        mod_cv <- pls_lda(temptrain, as.numeric(tempclass), temptest, ncomp = opt_comp, nruncv = v)
        predfit <- mod_cv$predclass
      } else {
        mod_cv <- fit_plsda(X = temptrain, Y = (tempclass), ncomp = opt_comp)
        set.seed(2543)
        predfit <- predict(mod_cv, temptest, ncomp = opt_comp)
      }
      predfit <- as.numeric(as.character(predfit))
    } else if (classifier %in% "plr") {
      # penalized logistic regression: needs the classes 0 and 1
      mod_cv <- stepPlr::plr(x = (temptrain), y = as.numeric(tempclass) - 1)
      predfit <- predict(mod_cv, temptest, type = "class")
      predfit <- as.numeric(as.character(predfit)) + 1
    } else {
      stop("Unknown classifier: ", classifier, ". Use one of svm, logitreg, rf, cforest, naivebayes, pls, pls.lda, plr.")
    }

    # ---- Accuracy ----
    svm_table <- table(predfit, testclass)
    totacc <- length(which(predfit == testclass)) / length(testclass)
    beracc <- balanced_accuracy(predfit, testclass)

    auc_acc <- {}
    conf.auc_acc <- {}
    if (errortype == "AUC") {
      auc_acc <- multiclass_auc(testclass, as.numeric(predfit), levels = levels(as.factor(testclass)))
      if (confint.auc == TRUE) {
        # 2.5%, 50% and 97.5% quantiles of the bootstrap
        set.seed(555)
        conf.auc_acc <- auc_confint(testclass, predfit)
      }
    }

    # ---- ROC curve (only for two classes) ----
    auc_val <- NA
    roc_res <- {}
    if (dim(svm_table)[1] == 2 && plotroc == TRUE) {
      predfit <- as.numeric(factor(predfit))
      if (length(levels(as.factor(testclass))) == 2) {
        pred1 <- roc_curve(predfit, testclass)
        roc_res <- pred1$coordinates
        auc_val <- round(pred1$auc, 2)

        mod.lab <- paste0(" performance, AUC: ", auc_val)
        if (length(conf.auc_acc) > 0) {
          mod.lab <- paste0(mod.lab, "\n", "95% CI:", round(conf.auc_acc[[1]], 2), "-", round(conf.auc_acc[[3]], 2))
        }
        plot(roc_res,
          type = "s", col = "black", lty = 2, main = c(classifier, mod.lab),
          cex.main = 0.7, lwd = 2
        )
      }
    }

    # original class labels instead of the codes
    dimnames(svm_table) <- lapply(dimnames(svm_table), function(code) class_labels[as.integer(code)])

    svm_acc <- 100 * case_when(
      errortype %in% c("CV", "total") ~ totacc,
      errortype == "AUC" ~ auc_acc,
      .default = beracc
    )
    return(list(
      classification_acc = svm_acc, classification_model = mod_cv, confusion_matrix = svm_table,
      roc_res = roc_res, auc_res = auc_val, test.auc.confint = conf.auc_acc
    ))
  }

# Earlier version of get_classification.accuracy(): one k-fold cross-validation instead of num.iter.cv
# random training sets
get_classification.accuracy_vold <-
  function(kfold, featuretable, classlabels, kernelname = "radial", errortype = "AUC", conflevel = 95,
           classifier = "svm", seednum = 555, testfeaturetable = NA, testclasslabels = NA,
           match_class_dist = TRUE, plotroc = TRUE, svm.cost = NA, svm.gamma = NA, opt_comp = NA,
           column.rm.index = c(1, 2), svm.type = "nu-classification") {
    v <- kfold
    old_options <- options(warn = -1)
    on.exit(options(old_options), add = TRUE)

    # ---- Training and test data (samples in rows) ----
    featuretable <- as.data.frame(featuretable)
    mz_time <- feature_names(featuretable)
    x <- samples_in_rows(featuretable, column.rm.index)
    if (!is_missing(testfeaturetable)) {
      check_feature_number(featuretable, testfeaturetable)
      testfeaturetable <- samples_in_rows(testfeaturetable, column.rm.index)
      colnames(testfeaturetable) <- mz_time
      if (!is_missing(testclasslabels)) {
        testclasslabels <- class_label_column(testclasslabels)[, 1]
      }
    }
    colnames(x) <- mz_time
    x <- as.data.frame(x)
    y <- class_label_column(classlabels)
    num_samp <- dim(x)[1]

    # ---- Cross-validation ----
    # match_class_dist = TRUE: v training sets with the same proportions of the classes as in all samples
    # (group: one row per training set); otherwise group has all samples in random order
    ind <- fold_limits(num_samp, v)
    set.seed(seednum)
    if (match_class_dist == TRUE) {
      group <- random_training_sets(y[, 1], niter = v, strat = TRUE, ntrain = (num_samp - floor(num_samp / v)))
    } else {
      group <- sample(1:num_samp, num_samp, replace = FALSE)
    }

    svm_acc <- lapply(1:v, function(i) {
      # g: samples that are left out of the training set
      if (match_class_dist == TRUE) {
        g <- seq(1, length(y[, 1]))[-group[i, ]]
      } else {
        g <- group[(ind[i] + 1):ind[i + 1]]
      }
      cv_res <- get_classification.accuracy.child(
        temptrain = x[-g, ], tempclass = y[-g, ], kernelname = kernelname, errortype = errortype,
        classifier = classifier, num_samp = num_samp, temptest = x[g, ], testclass = y[g, ],
        numfolds = v, plotroc = FALSE, rocfeatlist = NA, opt_comp = opt_comp,
        svm.cost = svm.cost, svm.gamma = svm.gamma, svm.type = svm.type
      )
      return(cv_res$classification_acc)
    })

    # ---- Final model and results ----
    evaluate_classifier(
      svm_acc = unlist(svm_acc), cv_label = paste0(kfold, "-fold CV"),
      x = x, y = y, testfeaturetable = testfeaturetable, testclasslabels = testclasslabels,
      kernelname = kernelname, errortype = errortype, conflevel = conflevel, classifier = classifier,
      num_samp = num_samp, svm.cost = svm.cost, svm.gamma = svm.gamma, svm.type = svm.type,
      opt_comp = opt_comp, plotroc = plotroc
    )
  }

# ---- Cross-validation only ----

# v-fold cross-validated accuracy (%) of a support vector machine.
# x: samples in rows, features in columns; y: table with the classes in the first column.
# errortype: "CV" (correctly classified samples), "AUC", other values: balanced accuracy.
svm_cv <-
  function(v, x, y, kname = "radial", errortype = "CV", conflevel = 95, seednum = 555, match_class_dist = TRUE,
           svm.type = "C-classification") {
    num_samp <- dim(x)[1]
    y[, 1] <- factor(y[, 1])

    # match_class_dist = TRUE: v training sets with the same proportions of the classes as in all samples
    # (group: one row per training set); otherwise group has all samples in random order
    ind <- fold_limits(num_samp, v)
    set.seed(seednum)
    if (match_class_dist == TRUE) {
      group <- random_training_sets(y[, 1], niter = v, strat = TRUE, ntrain = (num_samp - floor(num_samp / v)))
    } else {
      group <- sample(1:num_samp, num_samp, replace = FALSE)
    }

    svm_acc <- lapply(1:v, function(i) {
      # g: samples that are left out of the training set
      if (match_class_dist == TRUE) {
        g <- seq(1, length(y[, 1]))[-group[i, ]]
      } else {
        g <- group[(ind[i] + 1):ind[i + 1]]
      }
      temptest <- x[g, ]
      temptrain <- x[-g, ]
      tempclass <- y[-g, ]
      testclass <- y[g, ]

      mod_cv <- svm(x = temptrain, y = tempclass, type = svm.type, kernel = kname)
      if (v == num_samp) {
        # leave-one-out: the only test sample is a vector
        predfit <- predict(mod_cv, t(temptest))
      } else {
        predfit <- predict(mod_cv, (temptest))
      }
      fold_accuracy(predfit, testclass, y, errortype)
    })

    summarize_folds(unlist(svm_acc), conflevel)
  }

# v-fold cross-validated accuracy (%) of a support vector machine ("SVM"), logistic regression ("LR") or
# random forest ("RF"). Arguments and results as in svm_cv().
do_cv <-
  function(v, x, y, kname = "radial", errortype = "CV", conflevel = 95, classifier = "SVM", seednum = 555) {
    num_samp <- dim(x)[1]

    # only one feature
    if (length(num_samp) < 1) {
      num_samp <- length(x)
      x <- as.data.frame(x)
    }
    y <- as.data.frame(y)

    # samples in random order, divided into v folds
    ind <- fold_limits(num_samp, v)
    set.seed(seednum)
    group <- sample(1:num_samp, num_samp, replace = FALSE)

    svm_acc <- rep(0, v)
    for (i in 1:v) {
      # g: samples that are left out of the training set
      g <- group[(ind[i] + 1):ind[i + 1]]
      temptest <- x[g, ]
      temptrain <- x[-g, ]
      tempclass <- y[-g, ]
      testclass <- y[g, ]

      if (classifier == "SVM") {
        mod_cv <- svm(x = temptrain, y = tempclass, type = "nu-classification", kernel = kname)
        predfit <- predict(mod_cv, (temptest))
      } else if (classifier == "LR") {
        Class <- tempclass
        dtemp <- cbind(Class, temptrain)
        mod_cv <- glm(as.factor(Class) ~ ., data = dtemp, family = binomial(logit))
        if (v == num_samp) {
          predfit <- predict(mod_cv, t(temptest), type = "response")
        } else {
          predfit <- predict(mod_cv, temptest, type = "response")
        }
        predfit <- ifelse(predfit > 0.5, 1, 0)
      } else if (classifier == "RF") {
        Class <- tempclass
        d1 <- cbind(Class, temptrain)
        mod_cv <- randomForest::randomForest(as.factor(Class) ~ ., data = d1)
        if (v == num_samp) {
          predfit <- predict(mod_cv, t(temptest))
        } else {
          predfit <- predict(mod_cv, (temptest))
        }
      }
      svm_acc[i] <- fold_accuracy(predfit, testclass, y, errortype)
    }

    summarize_folds(svm_acc, conflevel)
  }

# ---- Confusion matrix ----

# Table of predicted (rows) and true (columns) classes. Both have the levels of the true classes.
confusion_matrix2 <-
  function(prediction,
           target,
           positive = NULL,
           prevalence = NULL,
           return_table = FALSE,
           dnn = c("Predicted", "Target"),
           longer = FALSE,
           ...) {
    init <- data.frame(prediction, target)
    init[] <- lapply(init, function(x) as.factor(if (is.logical(x)) as.numeric(x) else x))

    if (any(levels(init$target) != levels(init$prediction))) {
      warning(
        "Levels are not the same for target and prediction.
    \nRefactoring prediction to match. Some statistics may not be available."
      )

      init$prediction <- factor(init$prediction, levels = levels(init$target))
    }

    prediction <- init$prediction
    target <- init$target
    table(prediction, target, dnn = dnn)
  }

# Sensitivity, specificity and related statistics of a confusion matrix.
# tabble: table of predicted (rows) and true (columns) classes; positive: name of the positive class;
# prevalence: proportion of the positive class, by default estimated from the table.
# Returns a data frame with one row.
calc_stats <-
  function(tabble, prevalence = NULL, positive, ...) {
    # using original all.equal checks will fail
    if (!identical(nrow(tabble), ncol(tabble))) {
      stop("the table must have nrow = ncol")
    }

    # this doesn't really check order
    if (!identical(rownames(tabble), colnames(tabble))) {
      stop("the table must the same groups in the same order")
    }

    tabble_init <- tabble

    print(tabble)

    # ---- Sensitivity ----

    # more than two classes: combine all other classes to one negative class
    if (nrow(tabble_init) > 2) {
      tmp <- tabble_init
      tabble <- matrix(NA, 2, 2)

      colnames(tabble) <- rownames(tabble) <- c("pos", "neg")
      posCol <- which(colnames(tmp) %in% positive)
      negCol <- which(!(colnames(tmp) %in% positive))

      tabble[1, 1] <- sum(tmp[posCol, posCol])
      tabble[1, 2] <- sum(tmp[posCol, negCol])
      tabble[2, 1] <- sum(tmp[negCol, posCol])
      tabble[2, 2] <- sum(tmp[negCol, negCol])
      tabble <- as.table(tabble)

      pos <- "pos"
      neg <- "neg"

      rm(tmp)
    } else {
      pos <- positive
      neg <- rownames(tabble_init)[rownames(tabble_init) != positive]
    }

    numer <- sum(tabble[pos, pos])
    denom <- sum(tabble[, pos])
    sens <- ifelse(denom > 0, numer / denom, NA)

    detection_rate <- sum(tabble[pos, pos]) / sum(tabble)
    detection_prevalence <- sum(tabble[pos, ]) / sum(tabble)

    # ---- Specificity ----
    numer <- sum(tabble[neg, neg])
    denom <- sum(tabble[, neg])
    spec <- ifelse(denom > 0, numer / denom, NA)

    # ---- Prevalence ----
    if (is.null(prevalence)) {
      prevalence <- sum(tabble_init[, positive]) / sum(tabble_init)
    }

    # ---- PPV/NPV ----
    ppv <-
      (sens * prevalence) /
        ((sens * prevalence) + ((1 - spec) * (1 - prevalence)))

    npv <-
      (spec * (1 - prevalence)) /
        (((1 - sens) * prevalence) + ((spec) * (1 - prevalence)))

    # ---- F1 ----
    f1 <- 2 / (1 / sens + 1 / ppv)

    # ---- d-prime/AUC ----
    # not possible if a class was never predicted
    if (any(rowSums(tabble) == 0)) {
      d_prime <- NA
      auc <- NA
    } else {
      d_prime <- qnorm(sens) - qnorm(1 - spec)

      # d-prime is infinite if the sensitivity or specificity is 0 or 1: change them slightly
      sens_ <- sens
      spec_ <- spec
      if (is.infinite(d_prime)) {
        warning("Encountered infinite values for d_prime,
    fudge factor introduced to correct.")
        sens_ <- abs(sens - .000001)
        spec_ <- abs(spec - .000001)
        d_prime <- qnorm(sens_) - qnorm(1 - spec_)
      }

      # ROC curve of two normal distributions; AUC with the trapezoidal rule
      xmax <- max(4, d_prime + 3)
      x <- seq(-3, xmax, 0.05)
      vpx <- stats::pnorm(x + stats::qnorm(sens_))
      fpx <- stats::pnorm(x - stats::qnorm(spec_))
      fpx.diff <- diff(fpx)
      lower.sum <- sum(fpx.diff * vpx[-1])
      upper.sum <- sum(fpx.diff * vpx[-length(vpx)])
      auc <- (lower.sum + upper.sum) / 2
      auc <- ifelse(auc < .5, 1 - auc, auc)
    }

    # ---- Results ----
    data.frame(
      check.names = FALSE,
      `Sensitivity/Recall/TPR` = sens,
      `Specificity/TNR` = spec,
      `PPV/Precision` = ppv,
      `NPV` = npv,
      `F1/Dice` = f1,
      `Prevalence` = prevalence,
      `Detection Rate` = detection_rate,
      `Detection Prevalence` = detection_prevalence,
      `Balanced Accuracy` = (sens + spec) / 2,
      `FDR` = 1 - ppv,
      `FOR` = 1 - npv,
      `FPR/Fallout` = 1 - spec,
      `FNR` = 1 - sens,
      `D Prime` = d_prime,
      `AUC` = auc
    )
  }
