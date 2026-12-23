# ROC curves

# ROC curves of SVM or logistic regression with an increasing number of features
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
    cnames <- colnames(d1)

    classlabels <- as.data.frame(classlabels)
    testclasslabels <- as.data.frame(testclasslabels)
    class_inf <- classlabels

    if (is_missing(rocfeatlist)) {
      num_select <- dim(d1)[1]
      rocfeatlist <- 1:num_select
    } else {
      num_select <- length(rocfeatlist)
    }

    if (is_missing(mz_names)) {
      cnames[1] <- "mz"
      cnames[2] <- "time"
      colnames(d1) <- cnames
      d1 <- as.data.frame(d1)

      d2 <- t(d1[, -c(1:2)])

      cnames <- colnames(d1)

      if (is_missing(testset)) {
        testset <- d1
        testclasslabels <- classlabels
      }

      if (is_missing(rocfeatlist)) {
        rocfeatlist <- seq(1, dim(d2)[2])
      }

      if (max(rocfeatlist, na.rm = TRUE) > ncol(d2)) {
        rocfeatlist <- rocfeatlist[-which(rocfeatlist > ncol(d2))]
      }

      testset <- t(testset[, -c(1:2)])
      testset <- testset[, rocfeatlist]

      d2 <- d2[, rocfeatlist]
      d1 <- d1[rocfeatlist, ]
      mz_names <- paste(d1$mz, d1$time, sep = "_")
    } else {
      d1 <- as.data.frame(d1)

      d2 <- t(d1)

      cnames <- colnames(d1)

      mz_names <- unique(mz_names)

      if (is_missing(testset)) {
        testset <- d1
        testclasslabels <- classlabels
      }

      if (is_missing(rocfeatlist)) {
        rocfeatlist <- seq(1, dim(d2)[2])
      }

      if (max(rocfeatlist, na.rm = TRUE) > ncol(d2)) {
        rocfeatlist <- rocfeatlist[-which(rocfeatlist > ncol(d2))]
      }

      testset <- t(testset)
      testset <- testset[, rocfeatlist]
      d2 <- d2[, rocfeatlist]
      d1 <- d1[rocfeatlist, ]
      mz_names <- mz_names[rocfeatlist]
    }

    featlist <- rocfeatlist
    featincrement <- rocfeatincrement

    class_vec <- as.character(class_inf[, 1])

    class_levels <- levels(as.factor(class_vec))

    if (length(class_levels) > 2) {
    }

    if (classifier == "logitreg" || classifier == "logit") {
      class_vec <- as.numeric(as.factor(class_vec)) - 1

      testclasslabels <- as.numeric(as.factor(testclasslabels[, 1]))
    }

    d3 <- cbind(class_vec, d2)
    d3 <- as.data.frame(d3)

    colnames(d2) <- as.character(mz_names)
    colnames(testset) <- as.character(mz_names)
    mz_names <- c("Class", mz_names)

    colnames(d3) <- as.character(mz_names)

    d3 <- as.data.frame(d3)

    mod.lab <- {}

    if (is_missing(col_lab)) {
      if (length(featlist) > 1) {
        col_lab <- palette(rainbow(length(featlist)))
      } else {
        col_lab <- c("blue")
      }
    }

    extra_index <- which(featlist > (dim(d1)[1] + 1))

    if (length(extra_index) > 0) {
      featlist <- featlist[-extra_index]
    }
    featlist <- unique(featlist)

    if (is_missing(mainlabel)) {
      if (classifier == "logitreg" || classifier == "logit") {
        mainlab <- "ROC curves using logistic regression"
      } else {
        mainlab <- "ROC curves using SVM"
      }
    } else {
      mainlab <- mainlabel
    }

    roc_res_list <- new("list")

    if (featincrement == TRUE) {
      featlist <- featlist + 1

      alltestset <- testset

      for (n in 1:length(featlist)) {
        testset <- alltestset
        num_select <- featlist[n]

        d4 <- as.data.frame(d3[, c(1:num_select)])

        cnames1 <- colnames(d4)

        testset <- as.data.frame(testset)

        testset <- testset[, which(colnames(testset) %in% colnames(d4))]
        testset <- as.data.frame(testset)

        colnames(testset) <- cnames1[-c(1)]

        match_names_check <- match(colnames(testset), cnames1[-c(1)])

        if (length(which(is.na(match_names_check)) == TRUE) > 0) {
          stop("Column names don't match between training and test sets.")
        }

        if (max(abs(diff(match_names_check))) > 1) {
          stop("Column order doesn't match between training and test sets.")
        }

        if (classifier == "logitreg" || classifier == "logit") {
          if (ncol(d4) > 2) {
            d4[, -c(1)] <- apply(d4[, -c(1)], 2, function(x) {
              as.numeric(as.character(x))
            })
          } else {
            d4[, c(2)] <- as.numeric(as.character(d4[, c(2)]))
          }
          model1 <- glm(d4$Class ~ ., data = d4, family = "binomial")

          pred <- predict(model1, testset, type = "response")
          pred1 <- roc_curve(pred, testclasslabels)
        } else {
          # Use SVM

          if (ncol(d4) > 2) {
            d4[, -c(1)] <- apply(d4[, -c(1)], 2, function(x) {
              as.numeric(as.character(x))
            })
          } else {
            d4[, c(2)] <- as.numeric(as.character(d4[, c(2)]))
          }

          model1 <- svm(as.factor(d4$Class) ~ ., data = d4, type = "C", probability = TRUE, kernel = kname)

          if (length(levels(as.factor(d4$Class))) > 2) {
            pred <- predict(model1, testset, probability = FALSE, decision.values = FALSE, type = "prob")

            pred1 <- list(auc = multiclass_auc(testclasslabels, pred, levels = levels(as.factor(d4$Class))))
          } else {
            pred <- predict(model1, testset, probability = TRUE, decision.values = TRUE, type = "prob")

            pred1 <- roc_curve(attributes(pred)$probabilities[, 2], testclasslabels)
          }
        }

        if (length(levels(as.factor(d4$Class))) == 2) {
          roc_res <- pred1$coordinates
          fname1 <- paste("ROC", classifier, ".rda", sep = "")
          x1 <- seq(0, 1, 0.01)
          y1 <- x1
          mod.lab <- c(mod.lab, paste("using top ", (num_select - 1), " m/z features: AUC ", round(pred1$auc, 2), sep = ""))
          if (n == 1) {
            plot(roc_res, type = "s", col = col_lab[n], lty = 2, main = mainlab, cex.main = 0.7, lwd = 2)
          } else {
            lines(roc_res, type = "s", col = col_lab[n], lty = 2, lwd = 2)
          }
        }

        roc_res_list[[n]] <- roc_res
      }

      if (length(levels(as.factor(d4$Class))) == 2) {
        lines(x1, y1, col = "black", type = "l", lwd = 2)
        if (legend == TRUE) {
          legend("bottomright", c(mod.lab), col = col_lab, lwd = c(2, 1), lty = 1:3, cex = 0.8, bty = "n")
        }
      }
    } else {
      d4 <- as.data.frame(d3)
      testset <- as.data.frame(testset)

      testset <- testset[, which(colnames(testset) %in% colnames(d4))]

      match_names_check <- match(colnames(testset), colnames(d4))

      if (length(which(is.na(match_names_check)) == TRUE) > 0) {
        stop("Column names don't match between training and test sets.")
      }

      if (max(abs(diff(match_names_check))) > 1) {
        stop("Column order doesn't match between training and test sets.")
      }

      if (classifier == "logit" || classifier == "logitreg") {
        testset <- as.data.frame(testset)

        if (ncol(d4) > 2) {
          d4[, -c(1)] <- apply(d4[, -c(1)], 2, function(x) {
            as.numeric(as.character(x))
          })
        } else {
          d4[, c(2)] <- as.numeric(as.character(d4[, c(2)]))
        }

        model1 <- glm(d4$Class ~ ., data = d4, family = binomial)

        pred <- predict(model1, testset)

        pred1 <- list(auc = multiclass_auc(testclasslabels, as.numeric(pred)))
      } else {
        if (ncol(d4) > 2) {
          d4[, -c(1)] <- apply(d4[, -c(1)], 2, function(x) {
            as.numeric(as.character(x))
          })
        } else {
          d4[, c(2)] <- as.numeric(as.character(d4[, c(2)]))
        }

        model1 <- svm(as.factor(d4$Class) ~ ., data = d4, type = svm.type, probability = TRUE, kernel = kname)

        if (length(levels(as.factor(d4$Class))) > 2) {
          pred <- predict(model1, testset, probability = FALSE, decision.values = FALSE, type = "prob")

          pred <- as.numeric(as.character(pred))

          pred1 <- list(auc = multiclass_auc(testclasslabels, pred, levels = levels(as.factor(d4$Class))))
        } else {
          pred <- predict(model1, testset, probability = TRUE, decision.values = TRUE, type = "prob")
          pred1 <- roc_curve(attributes(pred)$probabilities[, 2], testclasslabels)
        }
      }

      n <- 1

      if (length(levels(as.factor(d4$Class))) == 2) {
        roc_res <- pred1$coordinates

        fname1 <- paste("ROC", classifier, ".rda", sep = "")
        x1 <- seq(0, 1, 0.01)
        y1 <- x1
        mod.lab <- c(mod.lab, paste("using selected ", (num_select), " m/z features: AUC ", round(pred1$auc, 2), sep = ""))
        if (n == 1) {
          plot(roc_res,
            type = "s", col = col_lab[n], lty = 2,
            main = mainlab, cex.main = 0.7, lwd = 2
          )
        } else {
          lines(roc_res, type = "s", col = col_lab[n], lty = 2, lwd = 2)
        }

        roc_res_list[[1]] <- roc_res
      }
    }

    if (length(levels(as.factor(d4$Class))) == 2) {
      lines(x1, y1, col = "black", type = "l", lwd = 2)
      if (legend == TRUE) {
        legend("bottomright", c(mod.lab), col = col_lab, lwd = c(2, 1), lty = 1:3, cex = 0.8, bty = "n")
      }

      auc_res <- pred1$auc
    }

    if (newdevice == TRUE) {
      try(dev.off(), silent = TRUE)
    } else {
    }
    return(list("roc" = roc_res))
  }

# Sensitivity and specificity for all thresholds
ROCinternal.panda <-
  function(test, resp, plot, ...) {
    dotsCall <- substitute(list(...))
    ll <- eval(dotsCall)
    if (!hasArg(xlab)) ll$xlab <- "Threshold for assignment to class 1"
    if (!hasArg(ylab)) ll$ylab <- "specificity for class 0"
    if (!hasArg(main)) ll$main <- "Receiver Operator Characteristic"
    if (!hasArg(lwd)) ll$lwd <- 2
    m <- as.matrix(table(test, resp))
    fv <- as.numeric(row.names(m))
    nr <- dim(m)[1]
    a <- apply(m, 2, sum)
    m <- addmargins(m, 2)
    m <- apply(m[nr:1, ], 2, cumsum)[nr:1, ]
    sn <- c(m[, 2] / a[2], 0)
    sp <- c((a[1] - m[, 1]) / a[1], 1)
    pvp <- c(m[, 2] / m[, 3], 1)
    pvn <- (a[1] - m[, 1]) / (sum(a) - m[, 3])
    pvn <- c(pvn, rev(pvn)[1])
    res <- data.frame(cbind(sn, sp, pvp, pvn, c(NA, fv)))
    auc <- sum((res[-1, 1] + res[-nr, 1]) / 2 * diff(res[, 2]))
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

      plot(function(x) x, from = 0, to = 1, lty = "dashed", add = TRUE)
      text(0.8, 0.1, cex = 2, label = paste("AUC=", round(auc, 3), sep = ""))
    }
    names(auc) <- "auc"
    return(list("plotcoordinates" = ll, "auc" = auc))
  }
