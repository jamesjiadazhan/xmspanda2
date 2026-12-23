# Cross-validation of PLS models

# Accuracy of PLS-LDA in v-fold cross-validation.
# x: samples in rows, features in columns. y: class labels.
# errortype: "CV" = proportion of correct predictions, "AUC" = area under the ROC curve,
# other values = balanced accuracy (mean of the accuracies of the classes).
# Returns mean, standard deviation and confidence limits (conflevel in percent) of the accuracy in percent.
plsda_cv <-
  function(v, x, y, ncomp, errortype = "total", conflevel = 99) {
    num_samp <- dim(x)[1]

    # sizes of the folds: n3 folds with n1 samples and n2 folds with n1 + 1 samples
    n1 <- floor(num_samp / v)
    n2 <- num_samp - n1 * v
    n3 <- v - n2

    # ind[i] + 1 is the position of the first sample of fold i
    ind <- rep(c(n1, n1 + 1), c(n3, n2))
    ind <- diffinv(ind)

    # random order of the samples
    set.seed(555)
    group <- sample(1:num_samp, num_samp, replace = FALSE)

    # ---- Accuracy of each fold ----
    plsda_error <- rep(0, v)
    for (i in 1:v) {
      # train with the other folds, predict the samples of this fold
      g <- group[(ind[i] + 1):ind[i + 1]]
      temptest <- x[g, ]
      temptrain <- x[-g, ]
      tempclass <- y[-g]
      testclass <- y[g]

      predfit <- pls_lda(temptrain, tempclass, temptest, ncomp = ncomp, nruncv = v)

      svm_table <- table(predfit$predclass, testclass)

      class_names <- rownames(svm_table)
      predfit <- predfit$predclass

      # accuracy for all samples
      totacc <- length(which(predfit == testclass)) / length(testclass)

      # accuracy (and AUC) for each predicted class
      beracc <- {}
      auc_acc <- {}
      for (c in 1:dim(svm_table)[1]) {
        testclass_ind <- which(testclass == class_names[c])
        beracc <- c(beracc, length(which(predfit[testclass_ind] == testclass[testclass_ind])) / length(testclass_ind))

        if (errortype == "AUC") {
          pred_acc_orig <- multiclass_auc(testclass, as.numeric(predfit), levels = levels(as.factor(y)))
          auc_acc <- c(auc_acc, pred_acc_orig)
        }
      }

      # balanced accuracy
      beracc <- mean(beracc, na.rm = TRUE)

      plsda_error[i] <- 100 * case_when(
        errortype == "CV" ~ totacc,
        errortype == "AUC" ~ auc_acc,
        .default = beracc
      )
    }

    # ---- Mean accuracy and confidence interval ----
    avgacc <- mean(plsda_error)
    sdacc <- sd(plsda_error)

    probval <- (1 - (conflevel * 0.01)) / 2
    probval <- 1 - probval

    error <- qnorm(probval) * sdacc / sqrt(length(y))

    leftconfint <- avgacc - error
    rightconfint <- avgacc + error

    return(list(
      mean_acc = avgacc, sd_acc = sdacc, acc_each_fold = plsda_error,
      confint = c(leftconfint, rightconfint)
    ))
  }
