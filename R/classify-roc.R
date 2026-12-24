# ROC curves

# ROC curves of a support vector machine or logistic regression ("logit"). With rocfeatincrement = TRUE, one
# curve is drawn for each number of features in rocfeatlist (1 = first feature, 2 = first two features ...),
# otherwise one curve for all features of rocfeatlist together.
# dataA, testset: features in rows, samples in columns; classlabels: classes in the first column.
# Returns the coordinates (only for two classes) and the AUC of the last curve.
get_roc <-
  function(dataA, classlabels, classifier = "svm", kname = "radial", rocfeatlist = c(1, 2, 3, 4, 5), rocfeatincrement = TRUE,
           testset = NA, testclasslabels = NA, mainlabel = NA,
           col_lab = c("black"), legend = TRUE, newdevice = FALSE, mz_names = NA, svm.type = "C-classification") {
    old_options <- options(warn = -1)
    on.exit(options(old_options), add = TRUE)

    d1 <- dataA
    rm(dataA)

    if (newdevice == TRUE) {
      if (dir.exists("Figures")) {
        pdf("Figures/ROC.pdf")
      } else {
        pdf("ROC.pdf")
      }
    }

    # ---- Training and test data ----
    classlabels <- as.data.frame(classlabels)
    testclasslabels <- as.data.frame(testclasslabels)
    class_vec <- as.character(classlabels[, 1])
    if (classifier %in% c("logitreg", "logit") && length(unique(class_vec)) != 2) {
      stop("ROC curves with logistic regression need exactly two classes.")
    }
    # no coordinates of a curve for more than two classes
    roc_res <- NULL

    # rows of the features to use, by default all features
    if (is_missing(rocfeatlist)) {
      num_select <- dim(d1)[1]
      rocfeatlist <- 1:num_select
    } else {
      num_select <- length(rocfeatlist)
    }

    # d2: samples in rows, features in columns. Without mz_names, the first two columns of the feature
    # table are mz and time.
    has_mz_time <- is_missing(mz_names)
    if (has_mz_time) {
      colnames(d1)[1:2] <- c("mz", "time")
      d1 <- as.data.frame(d1)
      d2 <- t(d1[, -c(1:2)])
    } else {
      d1 <- as.data.frame(d1)
      d2 <- t(d1)
      mz_names <- unique(mz_names)
    }

    # no test set: use the training set
    if (is_missing(testset)) {
      testset <- d1
      testclasslabels <- classlabels
    }

    # keep only the features of rocfeatlist
    if (max(rocfeatlist, na.rm = TRUE) > ncol(d2)) {
      rocfeatlist <- rocfeatlist[-which(rocfeatlist > ncol(d2))]
    }
    testset <- if (has_mz_time) t(testset[, -c(1:2)]) else t(testset)
    testset <- testset[, rocfeatlist, drop = FALSE]
    d2 <- d2[, rocfeatlist, drop = FALSE]
    d1 <- d1[rocfeatlist, ]
    mz_names <- if (has_mz_time) paste(d1$mz, d1$time, sep = "_") else mz_names[rocfeatlist]

    # logistic regression: classes as numbers
    use_logit <- classifier %in% c("logitreg", "logit")
    if (use_logit) {
      class_vec <- as.numeric(as.factor(class_vec)) - 1
      testclasslabels <- as.numeric(as.factor(testclasslabels[, 1]))
    } else {
      testclasslabels <- as.character(testclasslabels[, 1])
    }

    # d3: table with the class in the first column and the features in the other columns
    d3 <- as.data.frame(cbind(class_vec, d2))
    colnames(testset) <- as.character(mz_names)
    colnames(d3) <- as.character(c("Class", mz_names))

    # ---- Colors, title and number of features ----
    if (is_missing(col_lab)) {
      if (length(rocfeatlist) > 1) {
        col_lab <- rainbow(length(rocfeatlist))
      } else {
        col_lab <- c("blue")
      }
    }

    if (!is_missing(mainlabel)) {
      mainlab <- mainlabel
    } else if (use_logit) {
      mainlab <- "ROC curves using logistic regression"
    } else {
      mainlab <- "ROC curves using SVM"
    }

    featlist <- rocfeatlist
    extra_index <- which(featlist > (dim(d1)[1] + 1))
    if (length(extra_index) > 0) {
      featlist <- featlist[-extra_index]
    }
    featlist <- unique(featlist)

    # ---- Small helper functions ----

    # Intensities as numbers; cbind() with the class labels made them text
    make_numeric <- function(d4) {
      if (ncol(d4) > 2) {
        d4[, -c(1)] <- apply(d4[, -c(1)], 2, function(x) {
          as.numeric(as.character(x))
        })
      } else {
        d4[, c(2)] <- as.numeric(as.character(d4[, c(2)]))
      }
      d4
    }

    # Stop if the features of the test set are not the same or not in the same order
    check_names <- function(test_names, train_names) {
      match_names_check <- match(test_names, train_names)
      if (anyNA(match_names_check)) {
        stop("Column names don't match between training and test sets.")
      }
      if (max(abs(diff(match_names_check))) > 1) {
        stop("Column order doesn't match between training and test sets.")
      }
    }

    # ROC curve (two classes) or only the AUC (more classes) of a support vector machine. The columns of the
    # predicted probabilities are in the order of the training samples, so the second class is taken by its name.
    svm_roc <- function(model, newdata, class_names) {
      if (length(class_names) > 2) {
        pred <- predict(model, newdata)
        return(list(auc = multiclass_auc(testclasslabels, as.numeric(pred), levels = class_names)))
      }
      pred <- predict(model, newdata, probability = TRUE)
      roc_curve(attributes(pred)$probabilities[, class_names[2]], testclasslabels)
    }

    # Diagonal line (AUC = 0.5) and legend
    add_diagonal <- function() {
      x1 <- seq(0, 1, 0.01)
      lines(x1, x1, col = "black", type = "l", lwd = 2)
      if (legend == TRUE) {
        legend("bottomright", c(mod.lab), col = col_lab, lwd = c(2, 1), lty = 1:3, cex = 0.8, bty = "n")
      }
    }

    # mod.lab: one line of the legend for every curve
    mod.lab <- {}

    if (rocfeatincrement == TRUE) {
      # ---- One ROC curve for the first feature, the first two features, ... ----

      # number of columns of d3 for every model (class + features)
      featlist <- featlist + 1
      alltestset <- as.data.frame(testset)

      for (n in 1:length(featlist)) {
        num_select <- featlist[n]
        d4 <- as.data.frame(d3[, c(1:num_select)])
        cnames1 <- colnames(d4)

        # the same features in the test set
        testset <- alltestset[, which(colnames(alltestset) %in% cnames1)]
        testset <- as.data.frame(testset)
        colnames(testset) <- cnames1[-c(1)]
        check_names(colnames(testset), cnames1[-c(1)])

        # train the model and predict the test set
        d4 <- make_numeric(d4)
        num_classes <- length(levels(as.factor(d4$Class)))
        if (use_logit) {
          model1 <- glm(d4$Class ~ ., data = d4, family = "binomial")
          pred <- predict(model1, testset, type = "response")
          pred1 <- roc_curve(pred, testclasslabels)
        } else {
          model1 <- svm(as.factor(d4$Class) ~ ., data = d4, type = svm.type, probability = TRUE, kernel = kname)
          pred1 <- svm_roc(model1, testset, levels(as.factor(d4$Class)))
        }

        # plots are only possible for two classes
        if (num_classes == 2) {
          roc_res <- pred1$coordinates
          mod.lab <- c(mod.lab, paste0("using top ", (num_select - 1), " m/z features: AUC ", round(pred1$auc, 2)))
          if (n == 1) {
            plot(roc_res, type = "s", col = col_lab[n], lty = 2, main = mainlab, cex.main = 0.7, lwd = 2)
          } else {
            lines(roc_res, type = "s", col = col_lab[n], lty = 2, lwd = 2)
          }
        }
      }
    } else {
      # ---- One ROC curve for all features together ----
      d4 <- as.data.frame(d3)
      testset <- as.data.frame(testset)
      testset <- testset[, which(colnames(testset) %in% colnames(d4)), drop = FALSE]
      check_names(colnames(testset), colnames(d4))

      # train the model and predict the test set
      d4 <- make_numeric(d4)
      num_classes <- length(levels(as.factor(d4$Class)))
      if (use_logit) {
        testset <- as.data.frame(testset)
        model1 <- glm(d4$Class ~ ., data = d4, family = binomial)
        pred <- predict(model1, testset, type = "response")
        pred1 <- roc_curve(pred, testclasslabels)
      } else {
        model1 <- svm(as.factor(d4$Class) ~ ., data = d4, type = svm.type, probability = TRUE, kernel = kname)
        pred1 <- svm_roc(model1, testset, levels(as.factor(d4$Class)))
      }

      # plots are only possible for two classes
      if (num_classes == 2) {
        roc_res <- pred1$coordinates
        mod.lab <- c(mod.lab, paste0("using selected ", (num_select), " m/z features: AUC ", round(pred1$auc, 2)))
        plot(roc_res, type = "s", col = col_lab[1], lty = 2, main = mainlab, cex.main = 0.7, lwd = 2)
      }
    }

    if (num_classes == 2) {
      add_diagonal()
    }

    if (newdevice == TRUE) {
      try(dev.off(), silent = TRUE)
    }
    return(list("roc" = roc_res, "auc" = pred1$auc))
  }

# Sensitivity, specificity and predictive values for all thresholds, and the area under the ROC curve.
# test: scores; resp: true classes (two classes, the second one is the positive class).
# plot = TRUE draws the ROC curve; `...` are options of the plot.
ROCinternal.panda <-
  function(test, resp, plot, ...) {
    dotsCall <- substitute(list(...))
    ll <- eval(dotsCall)
    if (!hasArg(xlab)) ll$xlab <- "Threshold for assignment to class 1"
    if (!hasArg(ylab)) ll$ylab <- "specificity for class 0"
    if (!hasArg(main)) ll$main <- "Receiver Operator Characteristic"
    if (!hasArg(lwd)) ll$lwd <- 2

    # number of samples with a score of at least fv (rows); columns: class 0, class 1, both
    m <- as.matrix(table(test, resp))
    fv <- as.numeric(row.names(m))
    nr <- dim(m)[1]
    a <- apply(m, 2, sum)
    m <- addmargins(m, 2)
    m <- apply(m[nr:1, ], 2, cumsum)[nr:1, ]

    # sensitivity, specificity, positive and negative predictive value for every threshold
    sn <- c(m[, 2] / a[2], 0)
    sp <- c((a[1] - m[, 1]) / a[1], 1)
    pvp <- c(m[, 2] / m[, 3], 1)
    pvn <- (a[1] - m[, 1]) / (sum(a) - m[, 3])
    pvn <- c(pvn, rev(pvn)[1])
    res <- data.frame(cbind(sn, sp, pvp, pvn, c(NA, fv)))

    # AUC with the trapezoidal rule
    auc <- sum((res[-1, 1] + res[-nr, 1]) / 2 * diff(res[, 2]))

    # coordinates and options of the plot
    ll$x <- 1 - res[, 2]
    ll$y <- res[, 1]
    ll$xlim <- 0:1
    ll$xlab <- "1-specificity"
    ll$ylim <- 0:1
    ll$ylab <- "Sensitivity"
    ll$type <- "n"
    if (plot) {
      do.call("plot", args = ll)
      box()
      ll$type <- "l"
      do.call("lines", args = ll)

      # diagonal line (AUC = 0.5)
      plot(function(x) x, from = 0, to = 1, lty = "dashed", add = TRUE)
      text(0.8, 0.1, cex = 2, label = paste0("AUC=", round(auc, 3)))
    }
    names(auc) <- "auc"
    return(list("plotcoordinates" = ll, "auc" = auc))
  }
