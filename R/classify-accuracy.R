# Classification accuracy

# Cross-validated or test set accuracy of a classifier with permutation test
get_classification.accuracy <-
  function(kfold, featuretable, classlabels, kernelname = "radial", errortype = "AUC", conflevel = 95, classifier = "svm", seednum = 555, testfeaturetable = NA, testclasslabels = NA, match_class_dist = TRUE, plotroc = TRUE, svm.cost = NA, svm.gamma = NA, opt_comp = NA, column.rm.index = c(1), svm.type = "nu-classification", num.iter.cv = 10) {
    check_method_packages(classifier = classifier)
    v <- kfold
    kname <- kernelname

    old_options <- options(warn = -1)
    on.exit(options(old_options), add = TRUE)

    featuretable <- as.data.frame(featuretable)

    mz_time <- rownames(featuretable)

    if (length(mz_time) < 1) {
      mz_time <- paste(round(featuretable[, 1], 5), "_", round(featuretable[, 2], 2), sep = "")
    }

    if (!is_missing(column.rm.index)) {
      x <- t(featuretable[, -c(column.rm.index)])
    } else {
      x <- t(featuretable)
    }
    if (!is_missing(testfeaturetable)) {
      if (nrow(featuretable) != nrow(testfeaturetable)) {
        stop("Number of features/variables should be same in the train and test sets.")
      }

      print("Note: the order of features/variables should be same in the train and test sets.")

      if (!is_missing(column.rm.index)) {
        testfeaturetable <- t(testfeaturetable[, -c(column.rm.index)])
      } else {
        testfeaturetable <- t(testfeaturetable)
      }
      colnames(testfeaturetable) <- mz_time
      if (!is_missing(testclasslabels)) {
        # class labels are in the last of (SampleID, Class) or in the only column
        testclasslabels <- as.data.frame(testclasslabels)
        testclasslabels <- testclasslabels[, min(2, ncol(testclasslabels))]
      }
    }

    colnames(x) <- mz_time
    if (is.vector(classlabels) == TRUE) {
      y <- as.data.frame(classlabels)
    } else {
      classlabels <- as.data.frame(classlabels)
      y <- classlabels
      if (dim(y)[2] > 1) {
        y <- classlabels[, 2]
      } else {
        y <- classlabels[, 1]
      }
    }
    y <- as.data.frame(y)

    num_samp <- dim(x)[1]

    if (length(num_samp) < 1) {
      num_samp <- length(x)
      x <- as.data.frame(x)
    }
    y <- as.data.frame(y)
    x <- as.data.frame(x)

    num_datasets <- floor(num_samp)
    n1 <- floor(num_samp / v)
    n2 <- num_samp - n1 * v
    n3 <- v - n2

    ind <- rep(c(n1, n1 + 1), c(n3, n2))
    ind <- diffinv(ind)
    min_err <- 1
    best_k <- 1

    parent_svm_acc <- {}

    set.seed(seednum)
    seednum <- sample(1:1000, size = num.iter.cv)

    {
      if (match_class_dist == TRUE) {
        set.seed(seednum)
        group <- random_training_sets(y[, 1], niter = num.iter.cv, strat = TRUE, ntrain = (num_samp - floor(num_samp / v)))
      } else {
        set.seed(seednum)
        group <- random_training_sets(y[, 1], niter = num.iter.cv, strat = FALSE, ntrain = (num_samp - floor(num_samp / v)))
      }

      itr <- 0

      svm_acc <- rep(0, v)
      mod_cv_list <- new("list")
      svm_acc <- lapply(1:nrow(group), function(i) {
        if (match_class_dist == TRUE) {
          g <- group[i, ]
          g <- seq(1, length(y[, 1]))[-group[i, ]]
        } else {
          g <- group[(ind[i] + 1):ind[i + 1]]
        }

        temptest <- x[g, ]
        temptrain <- x[-g, ]
        tempclass <- y[-g, ]
        testclass <- y[g, ]

        cv_res <- get_classification.accuracy.child(
          temptrain = temptrain, tempclass = tempclass, kernelname = kernelname, errortype = errortype, classifier = classifier, num_samp = num_samp, temptest = temptest, testclass = testclass, numfolds = v, plotroc = FALSE,
          rocfeatlist = NA, svm.cost = svm.cost, svm.gamma = svm.gamma, svm.type = svm.type, confint.auc = FALSE
        )

        return(cv_res$classification_acc)
      })

      svm_acc <- unlist(svm_acc)

      parent_svm_acc <- c(parent_svm_acc, svm_acc)
    }

    seednum <- seednum[1]

    svm_acc <- parent_svm_acc

    avg_acc <- mean(svm_acc, na.rm = TRUE)
    sd_acc <- sd(svm_acc, na.rm = TRUE)

    ## Get confidence interval
    probval <- (1 - (conflevel * 0.01)) / 2
    probval <- 1 - probval

    error <- qnorm(probval) * sd_acc / sqrt(length(svm_acc))
    avg_acc <- round(avg_acc, 2)
    leftconfint <- avg_acc - error
    rightconfint <- avg_acc + error
    test_acc <- NA
    test_confusion_matrix <- NA

    leftconfint <- round(leftconfint, 2)
    rightconfint <- round(rightconfint, 2)
    print(paste("Training set ", kfold, "-fold CV (repeated ", num.iter.cv, " times) ", errortype, " ", classifier, " classification accuracy (%):", avg_acc, sep = ""))
    print(paste("Training set ", kfold, "-fold CV (repeated ", num.iter.cv, " times) ", errortype, " ", classifier, " classification accuracy ", conflevel, "% confidence interval:(", leftconfint, ",", rightconfint, ")", sep = ""))

    x <- as.data.frame(x)
    y <- y[, 1]
    train_res <- get_classification.accuracy.child(temptrain = x, tempclass = y, kernelname = kernelname, errortype = errortype, classifier = classifier, num_samp = num_samp, temptest = x, testclass = y, svm.cost = svm.cost, svm.gamma = svm.gamma)
    print(paste("Training set ", errortype, " ", classifier, " classification accuracy (%):", round(train_res$classification_acc, 2), sep = ""))

    mod_cv <- train_res$classification_model

    test_res <- {}
    # evaluate test set accuracy
    if (!is_missing(testfeaturetable)) {
      if (!is_missing(testclasslabels)) {
        testfeaturetable <- as.data.frame(testfeaturetable)

        test_res <- get_classification.accuracy.child(temptrain = x, tempclass = y, kernelname = kernelname, errortype = errortype, classifier = classifier, num_samp = num_samp, temptest = testfeaturetable, testclass = testclasslabels, plotroc = TRUE, svm.cost = svm.cost, svm.gamma = svm.gamma)

        test_acc <- test_res$classification_acc
        test_acc <- round(test_acc, 2)
        test_pred_table <- test_res$confusion_matrix

        print(paste("Test set ", errortype, " ", classifier, " classification accuracy (%):", test_acc, sep = ""))
        print(paste("Test set confusion matrix using ", classifier, sep = ""))
        print(test_pred_table)

        test_confusion_matrix <- test_pred_table
      }
    }

    if (classifier == "logitreg" | classifier == "LR") {
      Class <- y

      dtemp <- cbind(Class, x)
      dtemp <- as.data.frame(dtemp)

      mod_cv_all <- glm(as.factor(Class) ~ ., data = dtemp, family = binomial(logit))
      s1 <- summary(mod_cv_all)

      return(list(avg.train.cv.acc = avg_acc, sd.train.cv.acc = sd_acc, train.cv.acc.each.fold = svm_acc, glm_fit = s1$coefficients, train.cv.acc.confint = c(leftconfint, rightconfint), test.acc = test_acc, test.confusion.matrix = test_confusion_matrix, test_res = test_res))
    } else {
      return(list(avg.train.cv.acc = avg_acc, sd.train.cv.acc = sd_acc, train.cv.acc.each.fold = svm_acc, train.cv.acc.confint = c(leftconfint, rightconfint), test.acc = test_acc, test.confusion.matrix = test_confusion_matrix, test_res = test_res))
    }
  }

# Trains a classifier on one training set and evaluates it on one test set
get_classification.accuracy.child <-
  function(temptrain, tempclass, kernelname = "radial", errortype = "AUC", classifier = "svm", num_samp, temptest = NA, testclass = NA, numfolds = 1, plotroc = TRUE, rocfeatlist = NA, svm.cost = NA, svm.gamma = NA, opt_comp = NA, svm.type = "nu-classification", confint.auc = TRUE) {
    old_options <- options(warn = -1)
    on.exit(options(old_options), add = TRUE)
    v <- numfolds
    classifier <- tolower(classifier)

    auc_val <- NA

    # work with integer class codes 1..K so that text labels are supported by all classifiers
    class_labels <- levels(as.factor(tempclass))
    tempclass <- factor(match(as.character(tempclass), class_labels), levels = seq_along(class_labels))
    testclass <- match(as.character(testclass), class_labels)

    if (classifier == "SVM" | classifier == "svm") {
      if (is_missing(svm.cost) & is_missing(svm.gamma)) {
        mod_cv <- svm(x = temptrain, y = tempclass, type = svm.type, kernel = kernelname)
      } else {
        mod_cv <- svm(x = temptrain, y = tempclass, type = svm.type, kernel = kernelname, gamma = if (is_missing(svm.gamma)) 1 / ncol(temptrain) else svm.gamma, cost = if (is_missing(svm.cost)) 1 else svm.cost)
      }

      if (v == num_samp) {
        predfit <- predict(mod_cv, (temptest))
      } else {
        predfit <- predict(mod_cv, (temptest))
      }
    } else {
      if (classifier == "logitreg" | classifier == "LR" | classifier == "lr") {
        Class <- as.numeric(tempclass)

        labels_1 <- levels(as.factor(Class))

        Class <- replace(Class, which(Class == labels_1[1]), 0)
        Class <- replace(Class, which(Class == labels_1[2]), 1)

        dtemp <- cbind(Class, temptrain)
        dtemp <- as.data.frame(dtemp)

        mod_cv <- glm(as.factor(Class) ~ ., data = dtemp, family = binomial(logit))

        if (v == num_samp) {
          predfit <- predict(mod_cv, (temptest), type = "response")
        } else {
          predfit <- predict(mod_cv, temptest, type = "response")
        }

        predfit <- ifelse(predfit > 0.5, 2, 1)
      } else {
        if (classifier == "RF" | classifier == "randomforest" | classifier == "rf" | classifier == "cforest") {
          Class <- tempclass

          if (classifier == "cforest") {
            tempdata_c <- cbind(tempclass, temptrain)
            cnames_c <- colnames(tempdata_c)

            mod_cv <- party::cforest(tempclass ~ ., data = tempdata_c, controls = party::cforest_unbiased(ntree = 5000))

            predfit <- predict(mod_cv, newdata = temptest, OOB = FALSE, type = "response")
          } else {
            mod_cv <- randomForest::randomForest(x = (temptrain), y = as.factor(tempclass), ntree = 5000)

            if (v == num_samp) {
              predfit <- predict(mod_cv, (temptest))
            } else {
              predfit <- predict(mod_cv, (temptest))
            }
          }

          predfit <- as.numeric(as.character(predfit))
        } else {
          if (classifier == "NaiveBayes" | classifier == "naivebayes") {
            Class <- tempclass

            mod_cv <- naiveBayes(x = (temptrain), y = as.factor(tempclass))

            if (v == num_samp) {
              predfit <- predict(mod_cv, (temptest))
            } else {
              predfit <- predict(mod_cv, (temptest))
            }
          } else {
            if (classifier == "plsda" | classifier == "pls" | classifier == "pls.lda") {
              if (is_missing(opt_comp)) {
                max_ncomp <- min(c(dim(temptrain)[2], 10))

                opt_comp <- choose_pls_lda_ncomp(Xtrain = temptrain, Ytrain = as.numeric(tempclass), ncomp = c(1:max_ncomp), nruncv = v, alpha = 2 / 3)
              }

              if (classifier == "pls.lda") {
                mod_cv <- pls_lda(temptrain, as.numeric(tempclass), temptest, ncomp = opt_comp, nruncv = v)
                predfit <- mod_cv$predclass
                predfit <- as.numeric(as.character(predfit))
              } else {
                mod_cv <- fit_plsda(X = temptrain, Y = (tempclass), ncomp = opt_comp)

                set.seed(2543) # for reproducibility here, only when the `cpus' argument is not used

                predfit <- predict(mod_cv, temptest, ncomp = 1)

                predfit <- as.numeric(as.character(predfit))
              }
            } else {
              if (classifier == "plr" | classifier == "pLR") {
                Class <- tempclass

                mod_cv <- stepPlr::plr(x = (temptrain), y = as.numeric(tempclass) - 1)

                if (v == num_samp) {
                  predfit <- predict(mod_cv, (temptest), type = "class")
                } else {
                  predfit <- predict(mod_cv, (temptest), type = "class")
                }
                predfit <- as.numeric(as.character(predfit)) + 1
              }
            }
          }
        }
      }
    }

    if (!exists("predfit", inherits = FALSE)) {
      stop("Unknown classifier: ", classifier, ". Use one of svm, logitreg, rf, cforest, naivebayes, pls, pls.lda, plr.")
    }

    svm_table <- table(predfit, testclass)

    conf.auc_acc <- {}

    class_names <- rownames(svm_table)
    beracc <- {}
    auc_acc <- {}
    totacc <- length(which(predfit == testclass)) / length(testclass)
    for (c in 1:dim(svm_table)[1]) {
      testclass_ind <- which(testclass == class_names[c])
      beracc <- c(beracc, length(which(predfit[testclass_ind] == testclass[testclass_ind])) / length(testclass_ind))
    }
    if (errortype == "AUC") {
      testclass <- as.vector(testclass)

      pred_acc_orig <- multiclass_auc(testclass, as.numeric(predfit), levels = levels(as.factor(testclass)))
      auc_acc <- c(auc_acc, pred_acc_orig)

      if (confint.auc == TRUE) {
        set.seed(555)
        conf.auc_acc <- auc_confint(testclass, predfit)
      }
    }

    roc_svm <- {}
    roc_lr <- {}
    roc_res <- {}

    if (dim(svm_table)[1] == 2) {
      if (plotroc == TRUE) {
        temptrain <- t(temptrain)

        temptest <- t(temptest)

        predfit <- as.numeric(factor(predfit))

        if (length(levels(as.factor(testclass))) == 2) {
          pred1 <- roc_curve(predfit, testclass)
          roc_res <- pred1$coordinates
          fname1 <- paste("ROC", classifier, ".rda", sep = "")
          x1 <- seq(0, 1, 0.01)
          y1 <- x1

          if (length(conf.auc_acc) > 0) {
            mod.lab <- c(classifier, paste(" performance, AUC: ", round(pred1$auc, 2), "\n", "95% CI:", round(conf.auc_acc[[1]]), "-", round(conf.auc_acc[[2]]), sep = ""))
          } else {
            mod.lab <- c(classifier, paste(" performance, AUC: ", round(pred1$auc, 2), sep = ""))
          }
          auc_val <- round(pred1$auc, 2)

          plot(roc_res, type = "s", col = "black", lty = 2, main = mod.lab, cex.main = 0.7, lwd = 2)
        }
      }
    }

    dimnames(svm_table) <- lapply(dimnames(svm_table), function(code) class_labels[as.integer(code)])

    beracc <- mean(beracc, na.rm = TRUE)

    if (errortype == "CV" | errortype == "total") {
      svm_acc <- (totacc * 100)
    } else {
      if (errortype == "AUC") {
        svm_acc <- (auc_acc * 100)
      } else {
        svm_acc <- (beracc * 100)
      }
    }
    return(list(classification_acc = svm_acc, classification_model = mod_cv, confusion_matrix = svm_table, roc_res = roc_res, auc_res = auc_val, test.auc.confint = conf.auc_acc))
  }

# Earlier version of get_classification.accuracy()
get_classification.accuracy_vold <-
  function(kfold, featuretable, classlabels, kernelname = "radial", errortype = "AUC", conflevel = 95, classifier = "svm", seednum = 555, testfeaturetable = NA, testclasslabels = NA, match_class_dist = TRUE, plotroc = TRUE, svm.cost = NA, svm.gamma = NA, opt_comp = NA, column.rm.index = c(1, 2), svm.type = "nu-classification") {
    v <- kfold
    kname <- kernelname

    old_options <- options(warn = -1)
    on.exit(options(old_options), add = TRUE)

    featuretable <- as.data.frame(featuretable)

    mz_time <- rownames(featuretable)

    if (length(mz_time) < 1) {
      mz_time <- paste(round(featuretable[, 1], 5), "_", round(featuretable[, 2], 2), sep = "")
    }

    if (!is_missing(column.rm.index)) {
      x <- t(featuretable[, -c(column.rm.index)])
    } else {
      x <- t(featuretable)
    }
    if (!is_missing(testfeaturetable)) {
      if (nrow(featuretable) != nrow(testfeaturetable)) {
        stop("Number of features/variables should be same in the train and test sets.")
      }

      print("Note: the order of features/variables should be same in the train and test sets.")

      if (!is_missing(column.rm.index)) {
        testfeaturetable <- t(testfeaturetable[, -c(column.rm.index)])
      } else {
        testfeaturetable <- t(testfeaturetable)
      }
      colnames(testfeaturetable) <- mz_time
      if (!is_missing(testclasslabels)) {
        if (is.vector(testclasslabels) == TRUE) {
          testclasslabels <- as.data.frame(testclasslabels)
        } else {
          testclasslabels <- as.data.frame(testclasslabels)

          if (dim(testclasslabels)[2] > 1) {
            testclasslabels <- testclasslabels[, 2]
          } else {
            testclasslabels <- testclasslabels[, 1]
          }
        }
      }
    }

    colnames(x) <- mz_time
    if (is.vector(classlabels) == TRUE) {
      y <- as.data.frame(classlabels)
    } else {
      classlabels <- as.data.frame(classlabels)
      y <- classlabels
      if (dim(y)[2] > 1) {
        y <- classlabels[, 2]
      } else {
        y <- classlabels[, 1]
      }
    }
    y <- as.data.frame(y)

    num_samp <- dim(x)[1]

    if (length(num_samp) < 1) {
      num_samp <- length(x)
      x <- as.data.frame(x)
    }
    y <- as.data.frame(y)
    x <- as.data.frame(x)

    num_datasets <- floor(num_samp)
    n1 <- floor(num_samp / v)
    n2 <- num_samp - n1 * v
    n3 <- v - n2

    ind <- rep(c(n1, n1 + 1), c(n3, n2))
    ind <- diffinv(ind)
    min_err <- 1
    best_k <- 1

    if (match_class_dist == TRUE) {
      set.seed(seednum)

      group <- random_training_sets(y[, 1], niter = v, strat = TRUE, ntrain = (num_samp - floor(num_samp / v)))
    } else {
      set.seed(seednum)
      group <- sample(1:num_samp, num_samp, replace = FALSE)
    }

    itr <- 0

    svm_acc <- rep(0, v)
    mod_cv_list <- new("list")
    svm_acc <- lapply(1:v, function(i) {
      if (match_class_dist == TRUE) {
        g <- group[i, ]
        g <- seq(1, length(y[, 1]))[-group[i, ]]
      } else {
        g <- group[(ind[i] + 1):ind[i + 1]]
      }

      temptest <- x[g, ]
      temptrain <- x[-g, ]
      tempclass <- y[-g, ]
      testclass <- y[g, ]

      cv_res <- get_classification.accuracy.child(temptrain = temptrain, tempclass = tempclass, kernelname = kernelname, errortype = errortype, classifier = classifier, num_samp = num_samp, temptest = temptest, testclass = testclass, numfolds = v, plotroc = FALSE, rocfeatlist = NA, svm.cost = svm.cost, svm.gamma = svm.gamma, svm.type = svm.type)

      return(cv_res$classification_acc)
    })

    svm_acc <- unlist(svm_acc)

    avg_acc <- mean(svm_acc, na.rm = TRUE)
    sd_acc <- sd(svm_acc, na.rm = TRUE)

    ## Get confidence interval
    probval <- (1 - (conflevel * 0.01)) / 2
    probval <- 1 - probval

    error <- qnorm(probval) * sd_acc / sqrt(length(svm_acc))
    avg_acc <- round(avg_acc, 2)
    leftconfint <- avg_acc - error
    rightconfint <- avg_acc + error
    test_acc <- NA
    test_confusion_matrix <- NA

    leftconfint <- round(leftconfint, 2)
    rightconfint <- round(rightconfint, 2)
    print(paste("Training set ", kfold, "-fold CV ", errortype, " ", classifier, " classification accuracy (%):", avg_acc, sep = ""))
    print(paste("Training set ", kfold, "-fold CV ", errortype, " ", classifier, " classification accuracy ", conflevel, "% confidence interval:(", leftconfint, ",", rightconfint, ")", sep = ""))

    x <- as.data.frame(x)
    y <- y[, 1]
    train_res <- get_classification.accuracy.child(temptrain = x, tempclass = y, kernelname = kernelname, errortype = errortype, classifier = classifier, num_samp = num_samp, temptest = x, testclass = y, svm.cost = svm.cost, svm.gamma = svm.gamma)
    print(paste("Training set ", errortype, " ", classifier, " classification accuracy (%):", round(train_res$classification_acc, 2), sep = ""))

    mod_cv <- train_res$classification_model

    test_res <- {}
    # evaluate test set accuracy
    if (!is_missing(testfeaturetable)) {
      if (!is_missing(testclasslabels)) {
        testfeaturetable <- as.data.frame(testfeaturetable)

        test_res <- get_classification.accuracy.child(temptrain = x, tempclass = y, kernelname = kernelname, errortype = errortype, classifier = classifier, num_samp = num_samp, temptest = testfeaturetable, testclass = testclasslabels, plotroc = TRUE, svm.cost = svm.cost, svm.gamma = svm.gamma)

        test_acc <- test_res$classification_acc
        test_acc <- round(test_acc, 2)
        test_pred_table <- test_res$confusion_matrix

        print(paste("Test set ", errortype, " ", classifier, " classification accuracy (%):", test_acc, sep = ""))
        print(paste("Test set confusion matrix using ", classifier, sep = ""))
        print(test_pred_table)

        test_confusion_matrix <- test_pred_table
      }
    }

    if (classifier == "logitreg" | classifier == "LR") {
      Class <- y

      dtemp <- cbind(Class, x)
      dtemp <- as.data.frame(dtemp)

      mod_cv_all <- glm(as.factor(Class) ~ ., data = dtemp, family = binomial(logit))
      s1 <- summary(mod_cv_all)

      return(list(avg.train.cv.acc = avg_acc, sd.train.cv.acc = sd_acc, train.cv.acc.each.fold = svm_acc, glm_fit = s1$coefficients, train.cv.acc.confint = c(leftconfint, rightconfint), test.acc = test_acc, test.confusion.matrix = test_confusion_matrix, test_res = test_res))
    } else {
      return(list(avg.train.cv.acc = avg_acc, sd.train.cv.acc = sd_acc, train.cv.acc.each.fold = svm_acc, train.cv.acc.confint = c(leftconfint, rightconfint), test.acc = test_acc, test.confusion.matrix = test_confusion_matrix, test_res = test_res))
    }
  }

# k-fold cross-validated accuracy of a support vector machine
svm_cv <-
  function(v, x, y, kname = "radial", errortype = "CV", conflevel = 95, seednum = 555, match_class_dist = TRUE, svm.type = "C-classification") {
    num_samp <- dim(x)[1]

    num_datasets <- floor(num_samp)
    n1 <- floor(num_samp / v)
    n2 <- num_samp - n1 * v
    n3 <- v - n2

    ind <- rep(c(n1, n1 + 1), c(n3, n2))
    ind <- diffinv(ind)
    min_err <- 1
    best_k <- 1
    y[, 1] <- factor(y[, 1])

    if (match_class_dist == TRUE) {
      set.seed(seednum)
      group <- random_training_sets(y[, 1], niter = v, strat = TRUE, ntrain = (num_samp - floor(num_samp / v)))
    } else {
      set.seed(seednum)
      group <- sample(1:num_samp, num_samp, replace = FALSE)
    }

    itr <- 0
    svm_acc <- rep(0, v)

    svm_acc <- lapply(1:v, function(i) {
      if (match_class_dist == TRUE) {
        g <- group[i, ]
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
        predfit <- predict(mod_cv, t(temptest))
      } else {
        predfit <- predict(mod_cv, (temptest))
      }

      svm_table <- table(predfit, testclass)

      class_names <- rownames(svm_table)
      beracc <- {}
      auc_acc <- {}
      totacc <- length(which(predfit == testclass)) / length(testclass)
      for (c in 1:dim(svm_table)[1]) {
        testclass_ind <- which(testclass == class_names[c])
        beracc <- c(beracc, length(which(predfit[testclass_ind] == testclass[testclass_ind])) / length(testclass_ind))
      }
      if (errortype == "AUC") {
        testclass <- as.vector(testclass)
        y1 <- as.vector(y[, 1])
        pred_acc_orig <- multiclass_auc(testclass, as.numeric(predfit), levels = levels(as.factor(y1)))
        auc_acc <- c(auc_acc, pred_acc_orig)
      }

      beracc <- mean(beracc, na.rm = TRUE)

      if (errortype == "CV") {
        svm_acc <- (totacc * 100)
      } else {
        if (errortype == "AUC") {
          svm_acc <- (auc_acc * 100)
        } else {
          svm_acc <- (beracc * 100)
        }
      }
      return(svm_acc)
    })

    svm_acc <- unlist(svm_acc)
    avg_acc <- mean(svm_acc, na.rm = TRUE)
    sd_acc <- sd(svm_acc, na.rm = TRUE)

    probval <- (1 - (conflevel * 0.01)) / 2
    probval <- 1 - probval
    error <- qnorm(probval) * sd_acc / sqrt(length(svm_acc))

    leftconfint <- avg_acc - error
    rightconfint <- avg_acc + error

    return(list(avg_acc = avg_acc, sd_acc = sd_acc, acc_each_fold = svm_acc, confint = c(leftconfint, rightconfint)))
  }

# k-fold cross-validated accuracy of several classifiers
do_cv <-
  function(v, x, y, kname = "radial", errortype = "CV", conflevel = 95, classifier = "SVM", seednum = 555) {
    num_samp <- dim(x)[1]

    if (length(num_samp) < 1) {
      num_samp <- length(x)
      x <- as.data.frame(x)
    }
    y <- as.data.frame(y)

    num_datasets <- floor(num_samp)
    n1 <- floor(num_samp / v)
    n2 <- num_samp - n1 * v
    n3 <- v - n2

    ind <- rep(c(n1, n1 + 1), c(n3, n2))
    ind <- diffinv(ind)
    min_err <- 1
    best_k <- 1

    set.seed(seednum)
    group <- sample(1:num_samp, num_samp, replace = FALSE)

    itr <- 0
    svm_acc <- rep(0, v)
    for (i in 1:v)
    {
      g <- group[(ind[i] + 1):ind[i + 1]]
      temptest <- x[g, ]
      temptrain <- x[-g, ]
      tempclass <- y[-g, ]
      testclass <- y[g, ]

      if (classifier == "SVM") {
        mod_cv <- svm(x = temptrain, y = tempclass, type = "nu-classification", kernel = kname)

        if (v == num_samp) {
          predfit <- predict(mod_cv, (temptest))
        } else {
          predfit <- predict(mod_cv, (temptest))
        }
      } else {
        if (classifier == "LR") {
          Class <- tempclass

          dtemp <- cbind(Class, temptrain)
          mod_cv <- glm(as.factor(Class) ~ ., data = dtemp, family = binomial(logit))

          if (v == num_samp) {
            predfit <- predict(mod_cv, t(temptest), type = "response")
          } else {
            predfit <- predict(mod_cv, temptest, type = "response")
          }

          predfit <- ifelse(predfit > 0.5, 1, 0)
        } else {
          if (classifier == "RF") {
            Class <- tempclass

            d1 <- cbind(Class, temptrain)
            mod_cv <- randomForest::randomForest(as.factor(Class) ~ ., data = d1)

            if (v == num_samp) {
              predfit <- predict(mod_cv, t(temptest))
            } else {
              predfit <- predict(mod_cv, (temptest))
            }
          }
        }
      }

      svm_table <- table(predfit, testclass)

      class_names <- rownames(svm_table)
      beracc <- {}
      auc_acc <- {}
      totacc <- length(which(predfit == testclass)) / length(testclass)
      for (c in 1:dim(svm_table)[1]) {
        testclass_ind <- which(testclass == class_names[c])
        beracc <- c(beracc, length(which(predfit[testclass_ind] == testclass[testclass_ind])) / length(testclass_ind))
      }
      if (errortype == "AUC") {
        testclass <- as.vector(testclass)
        y1 <- as.vector(y[, 1])
        pred_acc_orig <- multiclass_auc(testclass, as.numeric(predfit), levels = levels(as.factor(y1)))
        auc_acc <- c(auc_acc, pred_acc_orig)
      }

      beracc <- mean(beracc, na.rm = TRUE)

      if (errortype == "CV") {
        svm_acc[i] <- (totacc * 100)
      } else {
        if (errortype == "AUC") {
          svm_acc[i] <- (auc_acc * 100)
        } else {
          svm_acc[i] <- (beracc * 100)
        }
      }
    }
    avg_acc <- mean(svm_acc, na.rm = TRUE)
    sd_acc <- sd(svm_acc, na.rm = TRUE)

    probval <- (1 - (conflevel * 0.01)) / 2
    probval <- 1 - probval
    error <- qnorm(probval) * sd_acc / sqrt(length(svm_acc))

    leftconfint <- avg_acc - error
    rightconfint <- avg_acc + error

    return(list(avg_acc = avg_acc, sd_acc = sd_acc, acc_each_fold = svm_acc, confint = c(leftconfint, rightconfint)))
  }

# Table of predicted and true classes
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

    # changed focus to be on target levels; prediction can have a single class
    # without failure.
    classLevels <- levels(target)
    numLevels <- length(classLevels)

    if (numLevels == 2 & is.null(positive)) positive <- levels(target)[1]

    # create confusion matrix

    conf_mat <- table(prediction, target, dnn = dnn)

    return(conf_mat)
  }

# Sensitivity, specificity and related statistics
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

    # Calculate Sensitivity ---------------------------------------------------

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

    # Calculate Specificity ---------------------------------------------------

    numer <- sum(tabble[neg, neg])
    denom <- sum(tabble[, neg])
    spec <- ifelse(denom > 0, numer / denom, NA)

    # Calculate Prevalence ----------------------------------------------------

    if (is.null(prevalence)) {
      prevalence <- sum(tabble_init[, positive]) / sum(tabble_init)
    }

    # Calculate PPV/NPV -------------------------------------------------------

    ppv <-
      (sens * prevalence) /
        ((sens * prevalence) + ((1 - spec) * (1 - prevalence)))

    npv <-
      (spec * (1 - prevalence)) /
        (((1 - sens) * prevalence) + ((spec) * (1 - prevalence)))

    # Calculate F1 ------------------------------------------------------------

    f1 <- 2 / (1 / sens + 1 / ppv)

    # Calculate d-prime/AUC ---------------------------------------------------

    # check for inability to calculate
    if (any(rowSums(tabble) == 0)) {
      d_prime <- NA
      auc <- NA
    } else {
      d_prime <- qnorm(sens) - qnorm(1 - spec) # primary calculation

      # check if sens/spec 1/0 and fudge with warning
      if (is.infinite(d_prime)) {
        warning("Encountered infinite values for d_prime,
    fudge factor introduced to correct.")
        sens_ <- abs(sens - .000001)
        spec_ <- abs(spec - .000001)
        d_prime <- qnorm(sens_) - qnorm(1 - spec_)

        xmax <- max(4, d_prime + 3)
        x <- seq(-3, xmax, 0.05)

        vpx <- stats::pnorm(x + stats::qnorm(sens_))
        fpx <- stats::pnorm(x - stats::qnorm(spec_))
      } else {
        xmax <- max(4, d_prime + 3)
        x <- seq(-3, xmax, 0.05)

        vpx <- stats::pnorm(x + stats::qnorm(sens))
        fpx <- stats::pnorm(x - stats::qnorm(spec))
      }

      fpx.diff <- diff(fpx)
      lower.sum <- sum(fpx.diff * vpx[-1])
      upper.sum <- sum(fpx.diff * vpx[-length(vpx)])
      auc <- (lower.sum + upper.sum) / 2
      auc <- ifelse(auc < .5, 1 - auc, auc)
    }

    # Return result -----------------------------------------------------------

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
