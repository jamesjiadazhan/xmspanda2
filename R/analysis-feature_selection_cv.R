# Feature selection and classifier evaluation by resampling (optional package CMA)

# Selects features that are stable across resampled training sets, then trains and compares several
# classifiers on training and test data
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
           alphabetical.order = FALSE, boxplot.type = "ggplot", balance.classes = FALSE, deeplearning = FALSE, alpha.col = 1, ggplot.type1 = NA) {
    check_installed(c("CMA", "ROSE", "randomForest", "Boruta"))
    old_options <- options(warn = -1)
    on.exit(options(old_options), add = TRUE)

    match_class_dist <- TRUE
    analysistype <- "oneway"
    iter.quantile.thresh <- prop.select.thresh

    confounderfdrmethod <- fdrmethod
    confounderfdrthresh <- fdrthresh

    errortype <- "BER"
    tune_scda <- NA
    if (typeof(X) == "logical") {
      X <- read.table(feature_table_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
    }

    if (typeof(Y) == "logical") {
      Y <- read.table(class_labels_file, sep = "\t", header = TRUE)
    }

    X <- as.data.frame(X)

    if (is_missing(Xtest)) {
      test_data_check <- NA
    } else {
      test_data_check <- 1
    }

    Xorig <- X
    cnames1 <- colnames(X)

    cnames1 <- tolower(cnames1)

    check_name1 <- grep(cnames1, pattern = "name|Name")
    if (length(check_name1) > 0) {
      mzrt <- X$Name
      sampnames <- colnames(X[, -c(1)])
      mzrt_id <- X$Name
      # Transpose X and Xtrain; rows are samples; columns are metabs
      X <- t(X[, -c(1)])
    } else {
      mzrt <- X[, c(1:2)]

      sampnames <- colnames(X[, -c(1:2)])

      mzrt_id <- paste(X$mz, "_", X$time, sep = "")

      # Transpose X and Xtrain; rows are samples; columns are metabs
      X <- t(X[, -c(1:2)])
    }

    if (num.var.sel > dim(Xorig)[1]) {
      num.var.sel <- dim(Xorig)[1]
    }

    suppressWarnings(dir.create(outloc, showWarnings = FALSE))
    setwd(outloc)

    outloc <- getwd()

    if (output.device.type != "pdf") {
      dir.create("Figures", showWarnings = FALSE)
    }
    fname <- "InputParameters.csv"

    nsamp <- dim(X)[1]

    Xtrain <- X
    Ytrain_mat <- Y
    Ytest_mat <- NA

    # ---- Split into training and test set ----
    if (split.train.test == TRUE) {
      if (nsamp < 30) {
        print("N is too small for train/test analysis. Continuing using all data as training set.")
        split.train.test <- FALSE
        Xtrain <- X
        Y <- as.factor(Y[, 2])
        Ytrain_mat <- Y
        Ytest_mat <- NA
      } else {
        test_data_check <- 1
        numtrain <- round(train.pct * nsamp)
        set.seed(seedvalue)
        train_test_sets <- CMA::GenerateLearningsets(y = Y[, 2], method = "MCCV", ntrain = numtrain, niter = 1, strat = TRUE, fold = kfold)
        allindex <- 1:nsamp
        set.seed(seedvalue)
        train_index <- train_test_sets@learnmatrix[1, ]
        check_index <- which(train_index == 0)
        if (length(check_index) > 0) {
          train_index <- train_index[-check_index]
        }
        test_index <- allindex[-train_index]
        Ytrain_mat <- Y[train_index, ]
        Ytest_mat <- Y[test_index, ]
        Xtest <- X[test_index, ]
        Ytest <- as.factor(Y[test_index, 2])
        Y <- as.factor(Y[train_index, 2])
        Ytrain <- Y
        Xtrain <- X[train_index, ]
        print("Dim of train set")
        print(dim(Xtrain))
        print("Dim of test set")
        print(dim(Xtest))

        if (balance.classes == TRUE) {
          data1 <- cbind(Ytrain, Xtrain)
          data1 <- as.data.frame(data1)

          data1$Ytrain <- as.factor(data1$Ytrain)

          ## now using SMOTE to create a more "balanced problem"

          colnames(data1) <- c("Ytrain", paste("var", seq(1, ncol(data1) - 1), sep = ""))
          newData <- ROSE::ROSE(Ytrain ~ ., data1, seed = 1, N = nrow(data1) * 2)$data
          print(table(newData$Ytrain))

          Xtrain <- newData[, -c(1)]
          Xtrain <- as.matrix(Xtrain)
          Ytrain <- newData[, c(1)]
          Y <- Ytrain
          Ytrain_mat <- cbind((rownames(Xtrain)), (Ytrain))
          Ytrain_mat <- as.data.frame(Ytrain_mat)
          print("new data")
          print(dim(Xtrain))
          print(dim(Ytrain_mat))
          print(length(Ytrain))
        }

        if (length(check_name1) > 0) {
          sampnames <- colnames(Xorig[, c(train_index + 1)])
          sampnames_test <- colnames(Xorig[, c(test_index + 1)])
        } else {
          sampnames <- colnames(Xorig[, c(train_index + 2)])
          sampnames_test <- colnames(Xorig[, c(test_index + 2)])
        }

        if (!is_missing(confounder.matrix)) {
          confounder.matrix <- confounder.matrix[train_index, ]
        }
      }
    } else {
      Xtrain <- X
      Y <- as.factor(Y[, 2])

      if (!is_missing(Xtest)) {
        Xtestorig <- Xtest

        mzrt_test <- Xtest[, c(1:2)]

        sampnames_test <- colnames(Xtest[, -c(1:2)])
        Xtest <- t(Xtest[, -c(1:2)])
        Ytest <- as.factor(Ytest[, 2])

        {
          res1 <- getVenn(dataA = mzrt, dataB = mzrt_test, name_a = "train", name_b = "test", time.thresh = time.thresh, mz.thresh = mz.thresh, xMSanalyzer.outloc = getwd())

          if (nrow(res1$common) < 1) {
            stop("No common features found.")
          } else {
            if (nrow(res1$common) != nrow(mzrt)) {
            }

            Xtrain <- Xtrain[, unique(res1$common$index.A)]

            Xtest <- Xtest[, unique(res1$common$index.B)]
          }
        }
      } else {
        print("Using the training set as the test set")
        Xtest <- Xtrain
        Ytest <- Y
        sampnames_test <- colnames(Xorig[, -c(1:2)])
      }
    }

    X <- (Xtrain)

    svm_acc <- {}
    class_levels <- levels(as.factor(Y))

    if (learningsetmethod == "bootstrap") {
      niter <- 1000
    } else {
      niter <- niter
    }

    if (!is_missing(Xtest)) {
      if (ncol(Xtrain) != ncol(Xtest)) {
        stop("The train and test sets should have same number of variables.")
      }
    }
    importance <- randomForest::importance
    set.seed(seedvalue)
    fiveCV10iter <- CMA::GenerateLearningsets(y = Y, method = learningsetmethod, fold = kfold, niter = niter, strat = TRUE)

    feat_sel_matrix <- matrix(nrow = dim(X)[2], ncol = length(feat.sel.methods), 0)

    # ---- Feature selection in each resampled training set ----
    if (is_missing(good_feats_index)) {
      if (!is_missing(feat.sel.methods)) {
        X1orig <- X
        Y1orig <- Y

        for (m in 1:length(feat.sel.methods)) {
          X <- X1orig
          Y <- Y1orig
          method <- feat.sel.methods[m]

          v1 <- matrix(ncol = dim(fiveCV10iter@learnmatrix)[1], nrow = dim(X)[2], 0)

          rank_matrix <- matrix(nrow = dim(fiveCV10iter@learnmatrix)[1], ncol = dim(X)[2], 0)

          ranked_list_2 <- {}

          if (method == "pls" || method == "spls" || method == "opls" || method == "ospls" || method == "rfboruta" || method == "rferadial" || method == "lmreg" || method == "lmregrobust" || method == "logitreg" || method == "logitregrobust" || method == "poissonregrobust" || method == "poissonreg") {
            for (i in 1:dim(fiveCV10iter@learnmatrix)[1]) {
              X <- X1orig
              Y <- Y1orig
              temptrain <- t(X[fiveCV10iter@learnmatrix[i, ], ])
              tempclass <- Y[fiveCV10iter@learnmatrix[i, ]]

              classlabels_sub <- cbind(paste("S", rep(1, length(tempclass)), sep = ""), tempclass)

              classlabels_sub <- as.data.frame(classlabels_sub)

              if (method == "rfboruta") {
                varimp_res <- do_rf_boruta(X = temptrain, classlabels = tempclass, maxRuns = 1000)

                varindex <- which(varimp_res > 0)

                if (length(varindex) > 0) {
                  v1[varindex, i] <- 1
                }
              } else {
                if (method == "rferadial") {
                  ranked_var_list <- diffexpsvmrfe(x = temptrain, y = tempclass, svmkernel = "radial")

                  varindex <- which(varimp_res < num.var.sel)
                  if (length(varindex) > 0) {
                    v1[varindex, i] <- 1
                  }
                } else {
                  if (method == "lmreg") {
                    lmregres <- runlmreg(X = temptrain, Y = tempclass, pvalue.thresh = pvalue.thresh, fdrmethod = fdrmethod, fdrthresh = fdrthresh)

                    varindex <- lmregres$selected.index
                    if (length(varindex) > 0) {
                      v1[varindex, i] <- 1
                    }
                  } else {
                    if (method == "logitreg") {
                      lmregres <- runlmreg(X = temptrain, Y = tempclass, pvalue.thresh = pvalue.thresh, fdrmethod = fdrmethod, fdrthresh = fdrthresh, logistic_reg = TRUE)

                      varindex <- lmregres$selected.index
                      if (length(varindex) > 0) {
                        v1[varindex, i] <- 1
                      }
                    } else {
                      if (method == "lmregrobust") {
                        lmregres <- runlmreg(X = temptrain, Y = tempclass, pvalue.thresh = pvalue.thresh, fdrmethod = fdrmethod, fdrthresh = fdrthresh, robust.estimate = TRUE)

                        varindex <- lmregres$selected.index
                        if (length(varindex) > 0) {
                          v1[varindex, i] <- 1
                        }
                      } else {
                        if (method == "logitregrobust") {
                          lmregres <- runlmreg(X = temptrain, Y = tempclass, pvalue.thresh = pvalue.thresh, fdrmethod = fdrmethod, fdrthresh = fdrthresh, robust.estimate = TRUE, logistic_reg = TRUE)

                          varindex <- lmregres$selected.index
                          if (length(varindex) > 0) {
                            v1[varindex, i] <- 1
                          }
                        }
                      }
                    }
                  }
                }
              }

              if (method == "spls") {
                sparseselect <- TRUE
              } else {
                sparseselect <- FALSE
              }

              var_rsd <- apply(temptrain, 1, do_rsd)

              temptrain <- temptrain

              X <- t(temptrain)
              Y <- tempclass
              rownames(X) <- seq(1, nrow(X))

              if (ncol(X) > 0) {
                numcomp <- 5

                set.seed(123)
                opt_comp <- choose_pls_lda_ncomp(Xtrain = X, Ytrain = Y, ncomp = c(1:numcomp), nruncv = kfold, alpha = 2 / 3)

                if (method == "ospls") {
                  Ytemp <- as.numeric(Y)
                  Xcorr <- remove_orthogonal_variation(X, Ytemp)

                  X <- Xcorr
                  method <- "spls"
                }

                if (method == "opls") {
                  Ytemp <- as.numeric(Y)
                  Xcorr <- remove_orthogonal_variation(X, Ytemp)

                  X <- Xcorr
                  method <- "pls"
                }

                max_comp_sel <- opt_comp
                if (method == "spls") {
                  keep_X_vec <- rep(num.var.sel, opt_comp)

                  linn.pls <- fit_plsda(X, Y, ncomp = opt_comp, keepX = keep_X_vec)

                  linn.vip <- linn.pls$loadings$X

                  if (opt_comp > 1) {
                    vip_res1 <- abs(linn.vip)

                    if (max_comp_sel > 1) {
                      vip_res1 <- apply(vip_res1, 1, mean)
                    } else {
                      vip_res1 <- vip_res1[, c(1)]
                    }
                  } else {
                    vip_res1 <- abs(linn.vip)
                  }

                  pls_vip <- vip_res1

                  # based on loadings for sPLS
                  varindex <- which(pls_vip != 0)
                  if (length(varindex) > 0) {
                    v1[varindex, i] <- 1
                  }
                } else {
                  linn.pls <- fit_plsda(X, Y, ncomp = opt_comp)

                  linn.vip <- vip_scores(linn.pls)

                  if (opt_comp > 1) {
                    vip_res1 <- (linn.vip)
                    if (max_comp_sel > 1) {
                      vip_res1 <- apply(vip_res1, 1, mean)
                    } else {
                      vip_res1 <- vip_res1[, c(1)]
                    }
                  } else {
                    vip_res1 <- linn.vip
                  }

                  pls_vip <- vip_res1

                  pls_vip_order <- pls_vip[order(pls_vip, decreasing = TRUE)]

                  pls_vip_thresh <- min(pls_vip_order[1:num.var.sel])[1]

                  rank_matrix[i, ] <- t(order(pls_vip, decreasing = TRUE))

                  varindex <- which(pls_vip >= pls_vip_thresh)
                  if (length(varindex) > 0) {
                    v1[varindex, i] <- 1
                  }
                }
              }
            }

            ranked_list <- rank_matrix
            for (rnum in 1:nrow(ranked_list)) {
              ranked_list_2 <- rbind(ranked_list_2, t(mzrt_id[ranked_list[rnum, ]]))
            }
          } else {
            set.seed(seedvalue)
            if (method == "rf") {
              g1 <- CMA::GeneSelection(X = X, y = Y, learningsets = fiveCV10iter, method = method, trace = FALSE, seed = 100)
            } else {
              g1 <- CMA::GeneSelection(X = X, y = Y, learningsets = fiveCV10iter, method = method, trace = FALSE)
            }
            gmatrix <- {}

            ranked_list <- {}
            rank_matrix <- g1@rankings[[1]]

            v1 <- matrix(nrow = dim(X)[2], ncol = dim(rank_matrix)[1], 0)

            X <- Xtrain

            ranked_list <- g1@rankings[[1]]

            for (rnum in 1:nrow(ranked_list)) {
              ranked_list_2 <- rbind(ranked_list_2, t(mzrt_id[ranked_list[rnum, ]]))
            }
            for (i in 1:dim(rank_matrix)[1]) {
              varindex <- {}
              varindex1 <- CMA::toplist(g1, iter = i, k = num.var.sel, show = FALSE)

              if (length(g1@rankings) > 1) {
                varindex <- c(varindex, varindex1[g1@rankings][, 1])
              } else {
                varindex <- varindex1[, 1]
              }

              varindex <- unique(varindex)

              v1[varindex, i] <- 1
            }
          }

          # iter.quantile.thresh: means that value is 1 in (1-iter.quantile.thresh)% or more sets;
          stability_measure <- apply(v1, 1, function(x) {
            length(which(x == 1)) / length(x)
          })

          stability_matrix <- stability_measure
          if (m == 1) {
            stability_matrix_1 <- cbind(mzrt, stability_measure)
          } else {
            stability_matrix_1 <- cbind(stability_matrix_1, stability_measure)
          }

          max_varsel <- num.var.sel

          if (aggregation.method == "consensus") {
            feat_sel_matrix[which(stability_matrix >= iter.quantile.thresh), m] <- 1
          } else {
            if (aggregation.method == "RankAggreg") {
              r1 <- RankAggreg(x = ranked_list_2, k = max_varsel, verbose = TRUE, distance = "Spearman", method = "CE", maxIter = aggregation.max.iter)
            } else {
              if (aggregation.method == "RankAggregGA") {
                r1 <- RankAggreg(x = ranked_list_2, k = max_varsel, verbose = TRUE, distance = "Spearman", method = "GA", maxIter = aggregation.max.iter)
              } else {
                feat_sel_matrix[which(stability_matrix == 1), m] <- 1
              }
            }

            stability_matrix_1 <- as.data.frame(stability_matrix_1)

            if (length(check_name1) > 0) {
              colnames(stability_matrix_1) <- c("Name", "stability_measure")
              mz_rt_all <- stability_matrix_1$Name
            } else {
              mz_rt_all <- paste(stability_matrix_1$mz, "_", stability_matrix_1$time, sep = "")
            }

            common_row_index <- which(mz_rt_all %in% r1$top.list)

            feat_sel_matrix[common_row_index, m] <- 1
          }
        }

        X <- X1orig
        Y <- Y1orig
      } else {
        feat_sel_matrix <- matrix(nrow = dim(Xtrain)[1], ncol = length(feat.sel.methods), 1)
      }

      if (length(feat.sel.methods) > 1) {
        feat_sel_matrix <- apply(feat_sel_matrix, 1, sum)
      }

      if (num.methods.sel > length(feat.sel.methods)) {
        num.methods.sel <- length(feat.sel.methods)
      }

      if (length(check_name1) > 0) {
        colnames(stability_matrix_1) <- c("mzrt", feat.sel.methods)
      } else {
        colnames(stability_matrix_1) <- c("mz", "time", feat.sel.methods)
      }

      pdf("Results.pdf")

      write.table(stability_matrix_1, file = "stability_matrix.txt", sep = "\t", row.names = FALSE)

      good_feats_index <- which(feat_sel_matrix >= num.methods.sel)

      good_feats <- Xtrain[, good_feats_index]

      if (length(check_name1) > 0) {
        mzrt_sub <- mzrt[good_feats_index]
      } else {
        mzrt_sub <- mzrt[good_feats_index, ]
      }
      good_feats <- t(good_feats)

      cnames_1 <- colnames(good_feats)

      good_feats <- cbind(mzrt_sub, good_feats)

      if (!is_missing(Xtest)) {
        good_feats_test <- Xtest[, good_feats_index]
        good_feats_test <- t(good_feats_test)
        colnames(good_feats_test) <- sampnames_test
        good_feats_test <- cbind(mzrt_sub, good_feats_test)
      } else {
        good_feats_test <- NA
        Ytest_mat <- NA
      }
    } else {
      pdf("Results.pdf")

      good_feats <- Xtrain[, good_feats_index]

      mzrt_sub <- mzrt[good_feats_index, ]

      good_feats <- t(good_feats)

      cnames_1 <- colnames(good_feats)

      colnames(good_feats) <- sampnames

      good_feats <- cbind(mzrt_sub, good_feats)

      if (!is_missing(Xtest)) {
        good_feats_test <- Xtest[, good_feats_index]
        good_feats_test <- t(good_feats_test)
        colnames(good_feats_test) <- sampnames_test
        good_feats_test <- cbind(mzrt_sub, good_feats_test)
      } else {
        good_feats_test <- NA
        Ytest_mat <- NA
      }
    }

    print("Number of features selected")
    print(length(good_feats_index))

    if (length(good_feats_index) > 1) {
      X <- X[, good_feats_index]

      if (!is_missing(Xtest)) {
        Xtest <- Xtest[, good_feats_index]
      }

      return(good_feats_index)

      # ---- Train and evaluate the classifiers ----
      if (tune_classifiers == TRUE) {
        print("Building classification model using training set without tuning")

        if (length(good_feats_index) >= 3) {
          set.seed(seedvalue)
          tune_plslda <- suppressWarnings(CMA::tune(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::pls_ldaCMA, grids = list(comp = 1:10), trace = FALSE))

          set.seed(seedvalue)
          tune_plsrf <- CMA::tune(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::pls_rfCMA, grids = list(comp = 1:10), trace = FALSE)
        }

        set.seed(seedvalue)
        tune_scda <- try(CMA::tune(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::scdaCMA, grids = list(), trace = FALSE), silent = TRUE)

        if (is(tune_scda, "try-error")) {
        }

        set.seed(seedvalue)
        tune_svm <- CMA::tune(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::svmCMA, grids = list(), kernel = "radial", trace = FALSE)

        set.seed(seedvalue)

        set.seed(seedvalue)

        {
          if (dim(X)[2] > 100) {
            tune_nnet <- CMA::tune(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::nnetCMA, trace = FALSE)
          } else {
            tune_nnet <- CMA::tune(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::nnetCMA, trace = FALSE)
          }
        }

        set.seed(seedvalue)
        class_nnet <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::nnetCMA, trace = FALSE, tuneres = tune_nnet)

        if (length(good_feats_index) > 2) {
          set.seed(seedvalue)
          class_plslda <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::pls_ldaCMA, tuneres = tune_plslda, trace = FALSE)
          set.seed(seedvalue)
          class_plsrf <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::pls_rfCMA, tuneres = tune_plsrf, trace = FALSE)
        }

        set.seed(seedvalue)

        if (is(tune_scda, "try-error")) {
          class_scda <- NA
        } else {
          class_scda <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::scdaCMA, tuneres = tune_scda, trace = FALSE)
        }

        set.seed(seedvalue)
        class_svm <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::svmCMA, tuneres = tune_svm, kernel = "radial", trace = FALSE, probability = TRUE)
      } else {
        print("Building classification model using training set without tuning")
        if (length(good_feats_index) > 2) {
          set.seed(seedvalue)
          class_plslda <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::pls_ldaCMA, trace = FALSE)
          set.seed(seedvalue)
          class_plsrf <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::pls_rfCMA, trace = FALSE)
        }

        set.seed(seedvalue)
        class_scda <- try(CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::scdaCMA, trace = FALSE), silent = TRUE)

        if (is(class_scda, "try-error")) {
          class_scda <- NA
        }

        set.seed(seedvalue)
        class_svm <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::svmCMA, kernel = "radial", trace = FALSE, probability = TRUE)

        set.seed(seedvalue)
        class_nnet <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::nnetCMA, trace = FALSE)
      }

      set.seed(seedvalue)
      class_rf <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::rfCMA, trace = FALSE)
      set.seed(seedvalue)
      class_plr <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::plrCMA, trace = FALSE)
      if (length(good_feats_index) > 2) {
      }

      if (length(class_levels) == 2) {
        eval_measure <- "auc"
      } else {
        eval_measure <- "misclassification"
      }

      if (length(good_feats_index) >= 2) {
        if (!is_missing(class_scda)) {
          eval_scda <- try(CMA::evaluation(class_scda, measure = eval_measure), silent = TRUE)
          if (is(eval_scda, "try-error")) {
            eval_scda <- NA
            class_scda <- NA
          }
        } else {
          eval_scda <- NA
          class_scda <- NA
        }

        eval_svm <- try(CMA::evaluation(class_svm, measure = eval_measure), silent = TRUE)
        eval_rf <- try(CMA::evaluation(class_rf, measure = eval_measure), silent = TRUE)
        eval_nnet <- try(CMA::evaluation(class_nnet, measure = eval_measure), silent = TRUE)
        eval_plr <- CMA::evaluation(class_plr, measure = eval_measure)

        if (is(eval_nnet, "try-error")) {
          eval_nnet <- new("evaloutput", score = 1)
        }

        if (is(eval_rf, "try-error")) {
          eval_rf <- new("evaloutput", score = 1)
        }
        if (is(eval_svm, "try-error")) {
          eval_svm <- new("evaloutput", score = 1)
        }

        if (is(eval_plr, "try-error")) {
          eval_plr <- new("evaloutput", score = 1)
        }

        if (length(good_feats_index) > 2) {
          eval_plslda <- CMA::evaluation(class_plslda, measure = eval_measure)
          eval_plsrf <- CMA::evaluation(class_plsrf, measure = eval_measure)
        } else {
          eval_plslda <- eval_svm
          eval_plsrf <- eval_svm
          eval_plslda@score <- (1)
          eval_plsrf@score <- (1)
        }

        if (eval_measure == "auc") {
          eval_plslda@score <- 1 - mean(eval_plslda@score)
          eval_plsrf@score <- 1 - mean(eval_plsrf@score)

          if (!is_missing(class_scda)) {
            eval_scda@score <- 1 - mean(eval_scda@score)
          } else {
            eval_scda <- eval_svm
            eval_scda@score <- (1)
          }
          eval_svm@score <- 1 - mean(eval_svm@score)
          eval_rf@score <- 1 - mean(eval_rf@score)
          eval_nnet@score <- 1 - mean(eval_nnet@score)
          eval_plr@score <- 1 - mean(eval_plr@score)
        }
      }

      text2 <- paste(dim(v1)[2], " learning sets using training data", sep = "")

      if (length(class_levels) == 0) {
        eval_mat1 <- cbind(text2, 100 * (1 - mean(eval_plslda@score)), 100 * (1 - mean(eval_plslr@score)), 100 * (1 - mean(eval_plsrf@score)), 100 * (1 - mean(eval_scda@score)), 100 * (1 - mean(eval_svm@score)), 100 * (1 - mean(eval_rf@score)), 100 * (1 - mean(eval_nnet@score)), 100 * (1 - mean(eval_plr@score)), 100 * (1 - mean(eval_lassoplr@score)), 100 * (1 - mean(eval_elasticnetplr@score)))

        best_classifier <- which(eval_mat1 == max(eval_mat1))
        classifier_names <- c("PLSLDA", "PLSLR", "PLSRF", "SCDA", "SVM", "RF", "NNet", "pLR", "pLRlasso", "pLRelasticnet")

        best_classifier_name <- classifier_names[best_classifier]

        eval_mat1 <- cbind(text2, 100 * (1 - mean(eval_plslda@score)), 100 * (1 - mean(eval_plslr@score)), 100 * (1 - mean(eval_plsrf@score)), 100 * (1 - mean(eval_scda@score)), 100 * (1 - mean(eval_svm@score)), 100 * (1 - mean(eval_rf@score)), 100 * (1 - mean(eval_nnet@score)), 100 * (1 - mean(eval_plr@score)), 100 * (1 - mean(eval_lassoplr@score)), 100 * (1 - mean(eval_elasticnetplr@score)))

        colnames(eval_mat1) <- c("Dataset", "PLSLDA", "PLSLR", "PLSRF", "SCDA", "SVM", "RF", "NNet", "pLR", "pLRlasso", "pLRelasticnet")
      } else {
        if (length(good_feats_index) > 2) {
          eval_mat1 <- cbind(100 * (1 - mean(eval_plslda@score)), 100 * (1 - mean(eval_plsrf@score)), 100 * (1 - mean(eval_scda@score)), 100 * (1 - mean(eval_svm@score)), 100 * (1 - mean(eval_rf@score)), 100 * (1 - mean(eval_nnet@score)), 100 * (1 - mean(eval_plr@score)))
        } else {
          if (!is_missing(class_scda)) {
            eval_scda@score <- 1 - mean(eval_scda@score)
          } else {
            eval_scda <- eval_svm
            eval_scda@score <- (1)
          }
          eval_mat1 <- cbind(100 * (1 - 1), 100 * (1 - 1), 100 * (1 - mean(eval_scda@score)), 100 * (1 - mean(eval_svm@score)), 100 * (1 - mean(eval_rf@score)), 100 * (1 - mean(eval_nnet@score)), 100 * (1 - mean(eval_plr@score)))
        }

        best_classifier <- which(eval_mat1 == max(eval_mat1)[1])

        classifier_names <- c("PLSLDA", "PLSRF", "SCDA", "SVM", "RF", "NNet", "pLR")

        best_classifier_name <- classifier_names[best_classifier]

        best_innerkfold_acc <- max(eval_mat1)[1]

        eval_mat_1 <- round(eval_mat1, 2)
        eval_mat1 <- cbind(text2, eval_mat_1)

        colnames(eval_mat1) <- c("Dataset", "PLSLDA", "PLSRF", "SCDA", "SVM", "RF", "NNet", "pLR")
      }

      if (output.device.type != "pdf") {
        temp_filename_1 <- "Figures/Barplot_classifier_comparison_CVaccuracy.png"

        png(temp_filename_1, width = plots.width, height = plots.height, res = plots.res, type = plots.type, units = "in")
      }

      w <- 0.1
      par(omd = c(0, 1 - w, 0, 1), cex.main = 0.7)
      barplot(eval_mat_1,
        beside = TRUE, main = "Comparison of CV accuracy using different classifiers\n based on learning sets",
        xlab = "Classifier", ylab = "kfold classification accuracy(%)", col = barplot.col.opt[1], type = "p", ylim = c(0, 100), xpd = FALSE, cex.axis = 0.7, cex.names = 0.7
      )

      if (output.device.type != "pdf") {
        try(dev.off(), silent = TRUE)
      }

      if (length(check_name1) > 0) {
        mzrt_1 <- good_feats[, 1]
      } else {
        mzrt_1 <- paste(round(good_feats[, 1], 5), round(good_feats[, 2], 1), sep = "_")
      }
      rownames(good_feats) <- mzrt_1

      Y1 <- cbind(sampnames, as.character(Y))
      Y1 <- as.data.frame(Y1)

      if (length(good_feats_index) >= 3) {
        if (output.device.type != "pdf") {
          temp_filename_1 <- "Figures/HCA_selectedfeats.png"

          png(temp_filename_1, width = plots.width, height = plots.height, res = plots.res, type = plots.type, units = "in")
        }

        good_feats <- as.data.frame(good_feats)

        try(get_hca(
          parentoutput_dir = outloc, X = good_feats, Y = Y1, heatmap.col.opt = heatmap.col.opt, cor.method = "spearman", is.data.znorm = FALSE, analysismode = "classification",
          sample.col.opt = "rainbow", plots.width = 2000, plots.height = 2000, plots.res = 300, alphacol = 0.3, hca_type = hca_type,
          newdevice = FALSE, labRow.value = labRow.value, labCol.value = labCol.value, similarity.matrix = similarity.matrix, cexLegend = hca.cex.legend, cexRow = cex.plots, cexCol = cex.plots
        ), silent = TRUE)

        if (output.device.type != "pdf") {
          try(dev.off(), silent = TRUE)
        }

        if (output.device.type != "pdf") {
          temp_filename_1 <- "Figures/PCAplots_selectedfeats.pdf"

          pdf(temp_filename_1, width = plots.width, height = plots.height)
        }
      }

      if (output.device.type != "pdf") {
        try(dev.off(), silent = TRUE)
      }

      if (output.device.type != "pdf") {
        temp_filename_1 <- "Figures/Boxplots_selectedfeats.pdf"

        pdf(temp_filename_1, width = plots.width, height = plots.height)
      }

      par(mfrow = c(1, 1), family = "sans", cex = cex.plots)
      get_boxplots(
        X = good_feats, Y = Y1, parentoutput_dir = outloc, boxplot.col.opt = boxplot.col.opt,
        sample.col.opt = sample.col.opt,
        newdevice = FALSE, cex.plots = cex.plots,
        ylabel = ylabel, add.pvalues = add.pvalues, add.jitter = add.jitter,
        boxplot.type = boxplot.type, study.design = analysistype, multiple.figures.perpanel = multiple.figures.perpanel, alphacol = alpha.col, ggplot.type1 = ggplot.type1, facet.nrow = facet.nrow
      )

      if (output.device.type != "pdf") {
        try(dev.off(), silent = TRUE)
      }

      num_levels <- levels(as.factor(Y))

      {
        best_kfold_acc <- best_innerkfold_acc

        permkfold_acc <- {}
        permkfold_acc1 <- {}

        permkfold_acc2 <- {}

        permkfold_acc3 <- {}

        permkfold_acc4 <- {}

        permkfold_acc5 <- {}

        permkfold_acc6 <- {}

        permkfold_acc7 <- {}
        Yorig <- Y

        text2B <- paste("Permuted ", dim(v1)[2], " learning sets using training data", sep = "")

        nperm <- 3
        seedvalue_rand_list <- runif(nperm, 1, 10000)
        eval_mat_perm <- lapply(1:nperm, function(p1) {
          seedvalue_cur <- round(seedvalue_rand_list[p1], 0)
          set.seed(seedvalue_cur)
          Y <- Yorig[sample(1:length(Yorig), size = length(Yorig))]
          set.seed(seedvalue_cur)
          fiveCV10iter <- CMA::GenerateLearningsets(y = Y, method = learningsetmethod, fold = kfold, niter = 1, strat = TRUE)

          classifier_names <- c("PLSLDA", "PLSRF", "SCDA", "SVM", "RF", "NNet", "pLR")

          if (length(good_feats_index) >= 3) {
            set.seed(seedvalue)
            class_plslda <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::pls_ldaCMA, trace = FALSE)
            testeval_res1 <- CMA::evaluation(class_plslda, measure = eval_measure)

            set.seed(seedvalue)
            class_plsrf <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::pls_rfCMA, trace = FALSE)
            testeval_res2 <- CMA::evaluation(class_plsrf, measure = eval_measure)
          }
          set.seed(seedvalue)

          if (!is_missing(class_scda)) {
            class_scda <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::scdaCMA, trace = FALSE)
            testeval_res3 <- try(CMA::evaluation(class_scda, measure = eval_measure), silent = TRUE)

            if (is(testeval_res3, "try-error")) {
              testeval_res3 <- NA
            }
          } else {
            testeval_res3 <- NA
          }

          set.seed(seedvalue)
          class_svm <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::svmCMA, kernel = "radial", trace = FALSE, probability = TRUE)
          testeval_res4 <- CMA::evaluation(class_svm, measure = eval_measure)

          set.seed(seedvalue)
          class_rf <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::rfCMA, trace = FALSE)
          testeval_res5 <- CMA::evaluation(class_rf, measure = eval_measure)

          set.seed(seedvalue)
          class_nnet <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::nnetCMA, trace = FALSE)

          testeval_res6 <- CMA::evaluation(class_nnet, measure = eval_measure)

          set.seed(seedvalue)
          class_plr <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::plrCMA, trace = FALSE)
          testeval_res7 <- CMA::evaluation(class_plr, measure = eval_measure)

          if (eval_measure == "auc") {
            eval_plslda@score <- 1 - mean(eval_plslda@score)
            eval_plsrf@score <- 1 - mean(eval_plsrf@score)

            if (!is_missing(class_scda)) {
              eval_scda@score <- 1 - mean(eval_scda@score)
            }
            eval_svm@score <- 1 - mean(eval_svm@score)
            eval_rf@score <- 1 - mean(eval_rf@score)
            eval_nnet@score <- 1 - mean(eval_nnet@score)
            eval_plr@score <- 1 - mean(eval_plr@score)
          }

          if (length(good_feats_index) >= 3) {
            permkfold_acc1 <- c(permkfold_acc1, 100 * (1 - mean(testeval_res1@score)))

            permkfold_acc2 <- c(permkfold_acc2, 100 * (1 - mean(testeval_res2@score)))
          } else {
            permkfold_acc1 <- c(permkfold_acc1, 0)
            permkfold_acc2 <- c(permkfold_acc2, 0)
            testeval_res1 <- testeval_res4
            testeval_res2 <- testeval_res4
            testeval_res1@score <- 1
            testeval_res2@score <- 1
          }

          if (!is_missing(class_scda)) {
            if (!is_missing(testeval_res3)) {
              permkfold_acc3 <- 100 * (1 - mean(testeval_res3@score))
            } else {
              permkfold_acc3 <- (0)
            }
          } else {
            permkfold_acc3 <- (0)
          }

          permkfold_acc4 <- c(permkfold_acc4, 100 * (1 - mean(testeval_res4@score)))

          permkfold_acc5 <- c(permkfold_acc5, 100 * (1 - mean(testeval_res5@score)))

          permkfold_acc6 <- c(permkfold_acc6, 100 * (1 - mean(testeval_res6@score)))

          permkfold_acc7 <- c(permkfold_acc7, 100 * (1 - mean(testeval_res7@score)))

          temp_res <- c(
            100 * (1 - mean(testeval_res1@score)), 100 * (1 - mean(testeval_res2@score)), permkfold_acc3,
            100 * (1 - mean(testeval_res4@score)), 100 * (1 - mean(testeval_res5@score)), 100 * (1 - mean(testeval_res6@score)),
            100 * (1 - mean(testeval_res7@score))
          )

          return(temp_res)
        })

        eval_mat_perm <- do.call(rbind, eval_mat_perm)
        eval_mat_perm <- apply(eval_mat_perm, 2, mean)

        eval_mat_perm <- t(eval_mat_perm)
        eval_mat_perm <- round(eval_mat_perm, 2)

        eval_mat_perm_final <- cbind(text2B, eval_mat_perm)

        colnames(eval_mat_perm_final) <- c("Dataset", "PLSLDA", "PLSRF", "SCDA", "SVM", "RF", "NNet", "pLR")

        eval_mat_actual <- as.data.frame(eval_mat_1)
        eval_mat_perm1 <- as.data.frame(eval_mat_perm)
        eval_mat_perm1 <- round(eval_mat_perm1, 2)

        colnames(eval_mat_perm1) <- colnames(eval_mat_actual)
        emat1 <- rbind(eval_mat_actual, eval_mat_perm1)

        emat1 <- t(emat1)
        classifier_names <- c("PLSLDA", "PLSRF", "SCDA", "SVM", "RF", "NNet", "pLR")

        rownames(emat1) <- classifier_names

        eval_mat_actual <- ((emat1[, 1] - emat1[, 2]) * 0.5) + (0.5 * (emat1[, 1]))

        emat1 <- cbind(emat1, eval_mat_actual)
        colnames(emat1) <- c("Actual.accuracy", "Permuted.accuracy", "Score")

        test_acc <- NA
        test_acc_mat <- {}
        Y <- Yorig
        if (!is_missing(Xtest)) {
          if (num_levels == 2) {
            if (split.train.test == TRUE) {
              res <- get_classification.accuracy(kfold = kfold, featuretable = good_feats, classlabels = Y, classifier = "logit", testfeaturetable = good_feats_test, testclasslabels = Ytest, errortype = "BAR", kernelname = svm_kernel, svm.cost = svm.cost, svm.gamma = svm.gamma)
            } else {
              res <- get_classification.accuracy(kfold = kfold, featuretable = good_feats, classlabels = Y, classifier = "logit", testfeaturetable = good_feats_test, testclasslabels = Ytest, errortype = "BAR", kernelname = svm_kernel, svm.cost = svm.cost, svm.gamma = svm.gamma)
            }
          }

          test_acc_mat <- {}
          class_levels_vec <- levels(as.factor(Y))

          learnmatrix <- matrix(seq(1, nrow(X)), nrow = 1)
          fiveCV10iter <- new("learningsets", learnmatrix = learnmatrix, method = "none", ntrain = ncol(learnmatrix), iter = nrow(learnmatrix))
          X <- rbind(X, Xtest)
          Y <- c(Y, Ytest)
          classifier_names <- c("PLSLDA", "PLSRF", "SCDA", "SVM", "RF", "NNet", "pLR", "H2O.deeplearning", "PLSLR", "pLRlasso", "pLRelasticnet")

          result_cma_list <- new("list")

          confusion_matrix_list <- new("list")

          if (length(good_feats_index) > 2) {
            if (tune_classifiers == TRUE) {
              s1 <- bind_results(tune_plslda@tuneres)

              s2 <- apply(s1, 2, median)

              t1 <- new("list")
              confusion_matrix_list <- new("list")
              t1[[1]] <- s2
              tune_plslda1 <- tune_plslda
              tune_plslda1@tuneres <- t1

              set.seed(seedvalue)
              class_res <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::pls_ldaCMA, tuneres = tune_plslda1, trace = FALSE)

              b1 <- CMA::best(tune_plslda1)

              learnmatrix <- as.numeric(learnmatrix)

              set.seed(seedvalue)
              class_res2 <- CMA::pls_ldaCMA(X = X, y = Y, learnind = learnmatrix, comp = median(unlist(b1)))
            } else {
              set.seed(seedvalue)
              class_res <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::pls_ldaCMA, trace = FALSE)
              learnmatrix <- as.numeric(learnmatrix)

              set.seed(seedvalue)
              class_res2 <- CMA::pls_ldaCMA(X = X, y = Y, learnind = learnmatrix)
            }
            result_cma_list[[1]] <- class_res2

            confusion_matrix_list[[1]] <- table(class_res2@y, class_res2@yhat)

            if (length(class_levels_vec) == 2) {
              testeval_res_auc <- CMA::evaluation(class_res, measure = "auc")

              test_auc <- 100 * (mean(testeval_res_auc@score))
              test_acc_mat <- c(test_acc_mat, test_auc)
            } else {
              test_acc <- CMA::evaluation(class_res)

              test_acc <- 100 * (1 - mean(testeval_res_auc@score))
              test_acc_mat <- c(test_acc_mat, test_acc)
            }

            if (tune_classifiers == TRUE) {
              s1 <- bind_results(tune_plsrf@tuneres)
              s2 <- apply(s1, 2, median)
              t1 <- new("list")
              t1[[1]] <- s2

              tune_plsrf1 <- tune_plsrf
              tune_plsrf1@tuneres <- t1
              set.seed(seedvalue)
              class_res <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::pls_rfCMA, tuneres = tune_plsrf1, trace = FALSE)

              b1 <- CMA::best(tune_plsrf1)

              learnmatrix <- as.numeric(learnmatrix)

              set.seed(seedvalue)
              class_res2 <- CMA::pls_rfCMA(X = X, y = Y, learnind = learnmatrix, comp = median(unlist(b1)))
            } else {
              set.seed(seedvalue)
              class_res <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::pls_rfCMA, trace = FALSE)
              learnmatrix <- as.numeric(learnmatrix)

              set.seed(seedvalue)
              class_res2 <- CMA::pls_rfCMA(X = X, y = Y, learnind = learnmatrix)
            }

            result_cma_list[[2]] <- class_res2

            confusion_matrix_list[[2]] <- table(class_res2@y, class_res2@yhat)

            if (length(class_levels_vec) == 2) {
              testeval_res_auc <- CMA::evaluation(class_res, measure = "auc")

              test_auc <- 100 * (mean(testeval_res_auc@score))
              test_acc_mat <- c(test_acc_mat, test_auc)
            } else {
              test_acc <- CMA::evaluation(class_res)

              test_acc <- 100 * (1 - mean(testeval_res_auc@score))
              test_acc_mat <- c(test_acc_mat, test_acc)
            }

            if (tune_classifiers == TRUE) {
              s1 <- bind_results(tune_scda@tuneres)
              s2 <- apply(s1, 2, median)

              t1 <- new("list")
              t1[[1]] <- s2

              tune_scda1 <- tune_scda
              tune_scda1@tuneres <- t1

              set.seed(seedvalue)
              class_res <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::scdaCMA, tuneres = tune_scda1, trace = FALSE)

              b1 <- CMA::best(tune_scda1)

              learnmatrix <- as.numeric(learnmatrix)
              set.seed(seedvalue)
              class_res2 <- CMA::scdaCMA(X = X, y = Y, learnind = learnmatrix, delta = median(unlist(b1)))
            } else {
              if (!is_missing(class_scda)) {
                set.seed(seedvalue)
                class_res <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::scdaCMA, trace = FALSE)
                set.seed(seedvalue)
                class_res2 <- CMA::scdaCMA(X = X, y = Y, learnind = learnmatrix)
              }
            }

            if (!is_missing(class_scda)) {
              result_cma_list[[3]] <- class_res2

              confusion_matrix_list[[3]] <- table(class_res2@y, class_res2@yhat)

              if (length(class_levels_vec) == 2) {
                testeval_res_auc <- CMA::evaluation(class_res, measure = "auc")

                test_auc <- 100 * (mean(testeval_res_auc@score))
                test_acc_mat <- c(test_acc_mat, test_auc)
              } else {
                test_acc <- CMA::evaluation(class_res)

                test_acc <- 100 * (1 - mean(testeval_res_auc@score))
                test_acc_mat <- c(test_acc_mat, test_acc)
              }
            } else {
              result_cma_list[[3]] <- NA
              confusion_matrix_list[[3]] <- NA
              test_acc_mat <- c(test_acc_mat, 0)
            }

            if (tune_classifiers == TRUE) {
              s1 <- bind_results(tune_svm@tuneres)

              s2 <- apply(s1, 2, median)

              t1 <- new("list")
              t1[[1]] <- s2
              tune_svm1 <- tune_svm
              tune_svm1@tuneres <- t1

              b1 <- CMA::best(tune_svm1)

              set.seed(seedvalue)
              class_res <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::svmCMA, tuneres = tune_svm1, kernel = "radial", trace = FALSE, probability = TRUE)

              b2 <- unlist(unlist(b1))

              learnmatrix <- as.numeric(learnmatrix)

              set.seed(seedvalue)

              class_res2 <- CMA::svmCMA(X = X, y = Y, learnind = learnmatrix, probability = TRUE, cost = median(b2[seq(1, length(b2), 2)]), gamma = median(b2[seq(2, length(b2), 2)]))
            } else {
              set.seed(seedvalue)
              class_res <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::svmCMA, kernel = "radial", trace = FALSE, probability = TRUE)
              set.seed(seedvalue)
              class_res2 <- CMA::svmCMA(X = X, y = Y, learnind = learnmatrix, probability = TRUE)
            }

            result_cma_list[[4]] <- class_res2
            confusion_matrix_1 <- table(class_res2@y, class_res2@yhat)

            confusion_matrix_list[[4]] <- table(class_res2@y, class_res2@yhat)

            if (length(class_levels_vec) == 2) {
              testeval_res_auc <- CMA::evaluation(class_res, measure = "auc")

              test_auc <- 100 * (mean(testeval_res_auc@score))
              test_acc_mat <- c(test_acc_mat, test_auc)
            } else {
              test_acc <- CMA::evaluation(class_res)

              test_acc <- 100 * (1 - mean(testeval_res_auc@score))
              test_acc_mat <- c(test_acc_mat, test_acc)
            }

            set.seed(seedvalue)
            class_res <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::rfCMA, trace = FALSE)

            learnmatrix <- as.numeric(learnmatrix)

            set.seed(seedvalue)
            class_res2 <- CMA::rfCMA(X = X, y = Y, learnind = learnmatrix, varimp = FALSE)

            result_cma_list[[5]] <- class_res2

            confusion_matrix_1 <- table(class_res2@y, class_res2@yhat)

            confusion_matrix_list[[5]] <- table(class_res2@y, class_res2@yhat)

            if (length(class_levels_vec) == 2) {
              testeval_res_auc <- CMA::evaluation(class_res, measure = "auc")

              test_auc <- 100 * (mean(testeval_res_auc@score))
              test_acc_mat <- c(test_acc_mat, test_auc)
            } else {
              test_acc <- CMA::evaluation(class_res)

              test_acc <- 100 * (1 - mean(testeval_res_auc@score))
              test_acc_mat <- c(test_acc_mat, test_acc)
            }

            if (tune_classifiers == TRUE) {
              s1 <- bind_results(tune_nnet@tuneres)
              s2 <- apply(s1, 2, median)

              t1 <- new("list")
              t1[[1]] <- s2

              tune_nnet1 <- tune_nnet
              tune_nnet1@tuneres <- t1

              b1 <- CMA::best(tune_nnet1)
              b2 <- unlist(unlist(b1))

              size_val <- b1[[1]]$size
              decay_val <- b1[[1]]$decay

              set.seed(seedvalue)
              class_res <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::nnetCMA, trace = FALSE, tuneres = tune_nnet1)
              testeval_res_auc <- CMA::evaluation(class_res, measure = "auc")

              set.seed(seedvalue)
              class_res2 <- CMA::nnetCMA(X = X, y = Y, learnind = as.numeric(learnmatrix), size = median(b2[seq(1, length(b2), 2)]), decay = median(b2[seq(2, length(b2), 2)]))
            } else {
              set.seed(seedvalue)
              class_res <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::nnetCMA, trace = FALSE)
              testeval_res_auc <- CMA::evaluation(class_res, measure = "auc")

              set.seed(seedvalue)
              class_res2 <- CMA::nnetCMA(X = X, y = Y, learnind = as.numeric(learnmatrix))
            }

            result_cma_list[[6]] <- class_res2
            confusion_matrix_1 <- table(class_res2@y, class_res2@yhat)

            confusion_matrix_list[[6]] <- table(class_res2@y, class_res2@yhat)

            if (length(class_levels_vec) == 2) {
              testeval_res_auc <- CMA::evaluation(class_res, measure = "auc")

              test_auc <- 100 * (mean(testeval_res_auc@score))
              test_acc_mat <- c(test_acc_mat, test_auc)
            } else {
              test_acc <- CMA::evaluation(class_res)

              test_acc <- 100 * (1 - mean(testeval_res_auc@score))
              test_acc_mat <- c(test_acc_mat, test_acc)
            }

            set.seed(seedvalue)
            class_res <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::plrCMA, trace = FALSE)

            set.seed(seedvalue)
            class_res2 <- CMA::plrCMA(X = X, y = Y, learnind = learnmatrix)

            result_cma_list[[7]] <- class_res2

            confusion_matrix_1 <- table(class_res2@y, class_res2@yhat)

            confusion_matrix_list[[7]] <- table(class_res2@y, class_res2@yhat)

            if (length(class_levels_vec) == 2) {
              testeval_res_auc <- CMA::evaluation(class_res, measure = "auc")

              test_auc <- 100 * (mean(testeval_res_auc@score))
              test_acc_mat <- c(test_acc_mat, test_auc)
            } else {
              test_acc <- CMA::evaluation(class_res)

              test_acc <- 100 * (1 - mean(testeval_res_auc@score))
              test_acc_mat <- c(test_acc_mat, test_acc)
            }

            h2o_res <- NA

            if (deeplearning == TRUE) {
              try(h2o::h2o.removeAll(), silent = TRUE)

              localH2O <- h2o::h2o.init(ip = "localhost", port = 54321, startH2O = TRUE, max_mem_size = "2g", nthreads = 1)

              train_hex_split <- new("list")
              if (length(learnmatrix) < 1000) {
                set.seed(555)

                learnmatrixa <- learnmatrix[sample(1:length(learnmatrix), size = 1000, replace = TRUE)]
              } else {
                learnmatrixa <- learnmatrix
              }

              stopping_metric <- "AUC"

              print("length of learnmatrix")
              print(length(learnmatrix))

              train_hex_split <- new("list")

              Class <- Y[learnmatrix]
              train_hex_split[[1]] <- cbind(X[learnmatrix, ], Class)

              train_hex_split[[1]] <- as.data.frame(train_hex_split[[1]])
              train_hex_split[[1]]$Class <- as.factor(train_hex_split[[1]]$Class)

              hyper_params <- list(
                activation = c("Rectifier", "Tanh", "Maxout", "RectifierWithDropout", "TanhWithDropout", "MaxoutWithDropout"),
                hidden = list(c(20, 20), c(50, 50), c(30, 30, 30), c(25, 25, 25, 25), c(64, 64, 64), c(128, 128), c(128, 128, 128), rep(128, 5), c(100, 100, 100), c(16, 32, 64, 128, 256)),
                input_dropout_ratio = c(0, 0.01, 0.05),
                l1 = seq(0, 1e-2, 1e-4),
                l2 = seq(0, 1e-2, 1e-4),
                epochs = c(1, 5, 10),
                rho = c(0.9, 0.95, 0.99, 0.999),
                epsilon = c(1e-10, 1e-8, 1e-6, 1e-4)
              )

              ## Stop once the top 5 models are within 1% of each other (i.e., the windowed average varies less than 1%)
              search_criteria <- list(strategy = "RandomDiscrete", max_runtime_secs = 360, max_models = 100, seed = 1234567, stopping_rounds = 2, stopping_tolerance = 1e-2)

              dl_random_grid <- h2o::h2o.grid(
                algorithm = "deeplearning",
                nfolds = 10,
                grid_id = "dl_grid_random",
                training_frame = h2o::as.h2o(train_hex_split[[1]]),
                validation_frame = h2o::as.h2o(train_hex_split[[1]]),
                x = 1:(ncol(train_hex_split[[1]]) - 1),
                y = "Class",
                stopping_metric = stopping_metric, reproducible = T,
                score_validation_samples = 100, ## downsample validation set for faster scoring
                score_duty_cycle = 0.025, ## don't score more than 2.5% of the wall time
                max_w2 = 10, ## can help improve stability for Rectifier
                hyper_params = hyper_params,
                search_criteria = search_criteria
              )

              if (stopping_metric == "AUC") {
                grid <- h2o::h2o.getGrid("dl_grid_random", sort_by = "AUC", decreasing = TRUE)
              } else {
                if (stopping_metric == "logloss") {
                  grid <- h2o::h2o.getGrid("dl_grid_random", sort_by = "logloss", decreasing = FALSE)
                }
              }

              best_model <- h2o::h2o.getModel(grid@model_ids[[1]]) ## model with lowest logloss

              train_hex_split <- new("list")

              Class <- Y[learnmatrix]
              train_hex_split[[1]] <- cbind(X[learnmatrix, ], Class)
              Class <- Y[-learnmatrix]
              train_hex_split[[2]] <- cbind(X[-learnmatrix, ], Class)

              train_hex_split[[1]] <- as.data.frame(train_hex_split[[1]])
              train_hex_split[[1]]$Class <- as.factor(train_hex_split[[1]]$Class)
              train_hex_split[[2]] <- as.data.frame(train_hex_split[[2]])
              train_hex_split[[2]]$Class <- as.factor(train_hex_split[[2]]$Class)

              amd.dl <- h2o::h2o.deeplearning(
                x = 1:(ncol(train_hex_split[[1]]) - 1), y = "Class", seed = 1234567, training_frame = h2o::as.h2o(train_hex_split[[1]]), activation = best_model@parameters$activation, epoch = best_model@parameters$epochs, l1 = best_model@parameters$l1, l2 = best_model@parameters$l2, rho = best_model@parameters$rho, epsilon = best_model@parameters$epsilon,
                nfolds = 10, balance_classes = TRUE, hidden = best_model@parameters$hidden, input_dropout_ratio = best_model@parameters$input_dropout_ratio,
                stopping_metric = stopping_metric, validation_frame = h2o::as.h2o(train_hex_split[[2]][, 1:(ncol(train_hex_split[[2]]))]), reproducible = T
              )

              predictions <- h2o::h2o.predict(amd.dl, h2o::as.h2o(train_hex_split[[2]][, 1:(ncol(train_hex_split[[2]]) - 1)]))

              p1 <- (predictions$predict)

              predfit <- as.numeric(as.character(p1))

              h2o_res <- h2o::h2o.auc(amd.dl, train = TRUE, valid = TRUE, xval = TRUE)

              h2o_results <- list("res" = amd.dl, "pred" = predfit)

              if (is_missing(test_data_check)) {
                h2o_res <- c(100 * h2o_res[3], NA, NA, 100 * h2o_res[1])
              } else {
                h2o_res <- c(100 * h2o_res[3], NA, NA, 100 * h2o_res[2])
              }

              try(h2o::h2o.shutdown(prompt = F), silent = FALSE)
            }

            if (length(class_levels_vec) == 2) {
              acc_mat <- cbind(emat1, test_acc_mat)
              acc_mat <- rbind(acc_mat, h2o_res)

              if (is_missing(test_data_check)) {
                colnames(acc_mat) <- c("Training kfold CV Accuracy (AUC)", "Training permuted kfold CV accuracy", "Score", "Training accuracy(AUC)")

                print("Training set evaluation using selected features and the best classifier based on AUC measure")
              } else {
                colnames(acc_mat) <- c("Training kfold CV Accuracy (AUC)", "Training permuted kfold CV accuracy", "Score", "Test accuracy(AUC)")

                print("Test set evaluation using selected features and the best classifier based on AUC measure")
              }

              write.table(acc_mat, file = "Classification_evaluation_results_AUC.txt", sep = "\t")
            } else {
              acc_mat <- cbind(emat1, test_acc_mat)

              if (is_missing(test_data_check)) {
                colnames(acc_mat) <- c("Training kfold CV Accuracy (Misclassification)", "Training permuted kfold CV Accuracy (Misclassification)", "Score", "Training accuracy (Misclassification)")
                print("Training set evaluation using selected features and the best classifier based on misclassification rate measure")
              } else {
                colnames(acc_mat) <- c("Training kfold CV Accuracy (Misclassification)", "Training permuted kfold CV Accuracy (Misclassification)", "Score", "Test accuracy (Misclassification)")
                print("Test set evaluation using selected features and the best classifier based on misclassification rate measure")
              }

              print(acc_mat[, c(1, 4)])

              write.table(acc_mat, file = "Classification_evaluation_results_misclassification.txt", sep = "\t")
            }

            acc_mat <- acc_mat[, -c(3)]

            mainlab <- paste("Performance evaluation using classifiers and selected features", sep = "")

            if (output.device.type != "pdf") {
              temp_filename_1 <- "Figures/Barplot_classification_accuracy.png"

              png(temp_filename_1, width = plots.width, height = plots.height, res = plots.res, type = plots.type, units = "in")
            }

            acc_mat1 <- t(acc_mat)
            w <- 0.1
            par(omd = c(0, 1 - w, 0, 1), cex.main = 0.7)
            if (length(class_levels_vec) == 2) {
              barplot(acc_mat1[c(1, 3), ], main = mainlab, ylab = "Classification accuracy(%)", ylim = c(50, 100), xpd = FALSE, beside = TRUE, col = barplot.col.opt, cex.axis = 0.7, cex.names = 0.7)
            } else {
              barplot(acc_mat1[c(1, 3), ], main = mainlab, ylab = "Classification accuracy(%)", ylim = c(50, 100), xpd = FALSE, beside = TRUE, col = barplot.col.opt, cex.axis = 0.7, cex.names = 0.7)
            }

            if (is_missing(test_data_check)) {
              le1 <- (legend(par("usr")[2], par("usr")[4], bty = "n", xpd = NA, c("Training (kfold)", "Training (overall)"), pch = rep(19, 2), pt.cex = 0.6, title = "", cex = 0.7, col = barplot.col.opt))
            } else {
              le1 <- (legend(par("usr")[2], par("usr")[4], bty = "n", xpd = NA, c("Training (kfold)", "Test"), pch = rep(19, 2), pt.cex = 0.6, title = "", cex = 0.7, col = barplot.col.opt))
            }

            if (output.device.type != "pdf") {
              try(dev.off(), silent = TRUE)
            }

            try(dev.off(), silent = TRUE)
          } else {
            test_acc_mat <- c(0, 0)

            if (tune_classifiers == TRUE) {
              s1 <- bind_results(tune_scda@tuneres)
              s2 <- apply(s1, 2, median)

              t1 <- new("list")
              t1[[1]] <- s2

              tune_scda1 <- tune_scda
              tune_scda1@tuneres <- t1

              set.seed(seedvalue)
              class_res <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::scdaCMA, tuneres = tune_scda1, trace = FALSE)

              b1 <- CMA::best(tune_scda)

              learnmatrix <- as.numeric(learnmatrix)
              set.seed(seedvalue)
              class_res2 <- CMA::scdaCMA(X = X, y = Y, learnind = learnmatrix, delta = median(unlist(b1)))
            } else {
              if (!is_missing(class_scda)) {
                set.seed(seedvalue)
                class_res <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::scdaCMA, trace = FALSE)
                set.seed(seedvalue)
                class_res2 <- CMA::scdaCMA(X = X, y = Y, learnind = learnmatrix)
              }
            }

            if (!is_missing(class_scda)) {
              result_cma_list[[3]] <- class_res2

              confusion_matrix_list[[3]] <- table(class_res2@y, class_res2@yhat)

              if (length(class_levels_vec) == 2) {
                testeval_res_auc <- CMA::evaluation(class_res, measure = "auc")

                test_auc <- 100 * (mean(testeval_res_auc@score))

                test_acc_mat <- c(test_acc_mat, test_auc)
              } else {
                test_acc <- CMA::evaluation(class_res)

                test_acc <- 100 * (1 - mean(test_acc@score))
                test_acc_mat <- c(test_acc_mat, test_acc)
              }
            } else {
              result_cma_list[[3]] <- NA
              confusion_matrix_list[[3]] <- NA
              test_acc_mat <- c(test_acc_mat, 0)
            }

            if (tune_classifiers == TRUE) {
              s1 <- bind_results(tune_svm@tuneres)

              s2 <- apply(s1, 2, median)

              t1 <- new("list")
              t1[[1]] <- s2

              tune_svm1 <- tune_svm
              tune_svm1@tuneres <- t1

              b1 <- CMA::best(tune_svm1)

              set.seed(seedvalue)
              class_res <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::svmCMA, tuneres = tune_svm1, kernel = "radial", trace = FALSE, probability = TRUE)

              cost_1 <- b1[[1]]$cost
              gamma_1 <- b1[[1]]$gamma

              b2 <- unlist(unlist(b1))

              learnmatrix <- as.numeric(learnmatrix)

              set.seed(seedvalue)
              class_res2 <- CMA::svmCMA(X = X, y = Y, learnind = learnmatrix, probability = TRUE, cost = median(b2[seq(1, length(b2), 2)]), gamma = median(b2[seq(2, length(b2), 2)]))
            } else {
              set.seed(seedvalue)
              class_res <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::svmCMA, kernel = "radial", trace = FALSE, probability = TRUE)
              set.seed(seedvalue)
              class_res2 <- CMA::svmCMA(X = X, y = Y, learnind = learnmatrix, probability = TRUE)
            }

            result_cma_list[[4]] <- class_res2
            confusion_matrix_1 <- table(class_res2@y, class_res2@yhat)

            confusion_matrix_list[[4]] <- table(class_res2@y, class_res2@yhat)

            if (length(class_levels_vec) == 2) {
              testeval_res_auc <- CMA::evaluation(class_res, measure = "auc")

              test_auc <- 100 * (mean(testeval_res_auc@score))

              test_acc_mat <- c(test_acc_mat, test_auc)
            } else {
              test_acc <- CMA::evaluation(class_res)

              test_acc <- 100 * (1 - mean(test_acc@score))
              test_acc_mat <- c(test_acc_mat, test_acc)
            }

            set.seed(seedvalue)
            class_res <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::rfCMA, trace = FALSE)

            learnmatrix <- as.numeric(learnmatrix)

            set.seed(seedvalue)
            class_res2 <- CMA::rfCMA(X = X, y = Y, learnind = learnmatrix, varimp = FALSE)

            result_cma_list[[5]] <- class_res2

            confusion_matrix_1 <- table(class_res2@y, class_res2@yhat)

            confusion_matrix_list[[5]] <- table(class_res2@y, class_res2@yhat)

            if (length(class_levels_vec) == 2) {
              testeval_res_auc <- CMA::evaluation(class_res, measure = "auc")

              test_auc <- 100 * (mean(testeval_res_auc@score))

              test_acc_mat <- c(test_acc_mat, test_auc)
            } else {
              test_acc <- CMA::evaluation(class_res)

              test_acc <- 100 * (1 - mean(test_acc@score))
              test_acc_mat <- c(test_acc_mat, test_acc)
            }

            if (tune_classifiers == TRUE) {
              s1 <- bind_results(tune_nnet@tuneres)
              s2 <- apply(s1, 2, median)

              t1 <- new("list")
              t1[[1]] <- s2

              tune_nnet1 <- tune_nnet
              tune_nnet1@tuneres <- t1

              b1 <- CMA::best(tune_nnet1)
              b2 <- unlist(unlist(b1))

              set.seed(seedvalue)
              class_res <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::nnetCMA, trace = FALSE, tuneres = tune_nnet1)
              testeval_res_auc <- CMA::evaluation(class_res, measure = "auc")

              set.seed(seedvalue)
              class_res2 <- CMA::nnetCMA(X = X, y = Y, learnind = as.numeric(learnmatrix), size = median(b2[seq(1, length(b2), 2)]), decay = median(b2[seq(2, length(b2), 2)]))
            } else {
              set.seed(seedvalue)
              class_res <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::nnetCMA, trace = FALSE)
              testeval_res_auc <- CMA::evaluation(class_res, measure = "auc")

              set.seed(seedvalue)
              class_res2 <- CMA::nnetCMA(X = X, y = Y, learnind = as.numeric(learnmatrix))
            }

            result_cma_list[[6]] <- class_res2
            confusion_matrix_1 <- table(class_res2@y, class_res2@yhat)

            confusion_matrix_list[[6]] <- table(class_res2@y, class_res2@yhat)

            if (length(class_levels_vec) == 2) {
              testeval_res_auc <- CMA::evaluation(class_res, measure = "auc")

              test_auc <- 100 * (mean(testeval_res_auc@score))

              test_acc_mat <- c(test_acc_mat, test_auc)
            } else {
              test_acc <- CMA::evaluation(class_res)

              test_acc <- 100 * (1 - mean(test_acc@score))
              test_acc_mat <- c(test_acc_mat, test_acc)
            }

            set.seed(seedvalue)
            class_res <- CMA::classification(X = X, y = Y, learningsets = fiveCV10iter, classifier = CMA::plrCMA, trace = FALSE)

            set.seed(seedvalue)
            class_res2 <- CMA::plrCMA(X = X, y = Y, learnind = learnmatrix)

            result_cma_list[[7]] <- class_res2

            confusion_matrix_1 <- table(class_res2@y, class_res2@yhat)

            confusion_matrix_list[[7]] <- table(class_res2@y, class_res2@yhat)

            if (length(class_levels_vec) == 2) {
              testeval_res_auc <- CMA::evaluation(class_res, measure = "auc")

              test_auc <- 100 * (mean(testeval_res_auc@score))

              test_acc_mat <- c(test_acc_mat, test_auc)
            } else {
              test_acc <- CMA::evaluation(class_res)

              test_acc <- 100 * (1 - mean(test_acc@score))
              test_acc_mat <- c(test_acc_mat, test_acc)
            }

            if (length(class_levels_vec) == 2) {
              acc_mat <- cbind(emat1, test_acc_mat)

              if (is_missing(test_data_check)) {
                colnames(acc_mat) <- c("Training kfold CV Accuracy (AUC)", "Training permuted kfold CV accuracy", "Score", "Training accuracy(AUC)")

                print("Training set evaluation using selected features and the best classifier based on AUC measure")
              } else {
                colnames(acc_mat) <- c("Training kfold CV Accuracy (AUC)", "Training permuted kfold CV accuracy", "Score", "Test accuracy(AUC)")

                print("Test set evaluation using selected features and the best classifier based on AUC measure")
              }

              write.table(acc_mat, file = "Classification_evaluation_results_AUC.txt", sep = "\t")
            } else {
              acc_mat <- cbind(emat1, test_acc_mat)

              if (is_missing(test_data_check)) {
                colnames(acc_mat) <- c("Training kfold CV Accuracy (Misclassification)", "Training permuted kfold CV Accuracy (Misclassification)", "Score", "Training accuracy (Misclassification)")

                print("Training set evaluation using selected features and the best classifier based on misclassification rate measure")
              } else {
                colnames(acc_mat) <- c("Training kfold CV Accuracy (Misclassification)", "Training permuted kfold CV Accuracy (Misclassification)", "Score", "Test accuracy (Misclassification)")

                print("Test set evaluation using selected features and the best classifier based on misclassification rate measure")
              }

              print(acc_mat[, c(1, 4)])

              write.table(acc_mat, file = "Classification_evaluation_results_misclassification.txt", sep = "\t")
            }

            acc_mat <- acc_mat[, -c(3)]

            mainlab <- paste("Performance evaluation using classifiers and selected features", sep = "")

            if (output.device.type != "pdf") {
              temp_filename_1 <- "Figures/Barplot_classification_accuracy.png"

              png(temp_filename_1, width = plots.width, height = plots.height, res = plots.res, type = plots.type, units = "in")
            }

            acc_mat1 <- t(acc_mat)
            w <- 0.1
            par(omd = c(0, 1 - w, 0, 1), cex.main = 0.7)
            if (length(class_levels_vec) == 2) {
              barplot(acc_mat1[c(1, 3), ], main = mainlab, ylab = "Classification accuracy(%)", ylim = c(50, 100), xpd = FALSE, beside = TRUE, col = barplot.col.opt, cex.axis = 0.7, cex.names = 0.7)
            } else {
              barplot(acc_mat1[c(1, 3), ], main = mainlab, ylab = "Classification accuracy(%)", ylim = c(50, 100), xpd = FALSE, beside = TRUE, col = barplot.col.opt, cex.axis = 0.7, cex.names = 0.7)
            }
            le1 <- (legend(par("usr")[2], par("usr")[4], bty = "n", xpd = NA, c("Training (kfold)", "Test"), pch = rep(19, 2), pt.cex = 0.6, title = "", cex = 0.7, col = barplot.col.opt))

            if (output.device.type != "pdf") {
              try(dev.off(), silent = TRUE)
            }

            try(dev.off(), silent = TRUE)
            print("number of features too small.")
          }
        } else {
          acc_mat <- acc_mat[, -c(3)]

          acc_mat1 <- t(acc_mat)

          colnames(acc_mat) <- c("kfold CV accuracy", "Permuted kfold CV accuracy")
          mainlab <- paste("Performance evaluation using ", best_classifier_name, " classifier and selected features", sep = "")

          if (output.device.type != "pdf") {
            temp_filename_1 <- "Figures/Barplot_classification_accuracy.png"

            png(temp_filename_1, width = plots.width, height = plots.height, res = plots.res, type = plots.type, units = "in")
          }

          w <- 0.1
          par(omd = c(0, 1 - w, 0, 1), cex.main = 0.7)
          if (length(class_levels_vec) == 2) {
            barplot(acc_mat1, main = mainlab, ylab = "Classification accuracy(%)", ylim = c(50, 100), xpd = FALSE, beside = TRUE, col = barplot.col.opt, cex.axis = 0.7, cex.names = 0.7)
          } else {
            barplot(acc_mat1, main = mainlab, ylab = "Classification accuracy(%)", ylim = c(50, 100), xpd = FALSE, beside = TRUE, col = barplot.col.opt, cex.axis = 0.7, cex.names = 0.7)
          }

          le1 <- (legend(par("usr")[2], par("usr")[4], bty = "n", xpd = NA, c("Training (kfold)", "Training (permuted)"), pch = rep(19, 2), pt.cex = 0.6, title = "", cex = 0.7, col = barplot.col.opt))

          if (output.device.type != "pdf") {
            try(dev.off(), silent = TRUE)
          }
        }
      }

      try(dev.off(), silent = TRUE)

      eval_mat1 <- rbind(eval_mat1, eval_mat_perm_final)

      write.table(emat1, file = "Classifier_accuracy_comparison_training_set.txt", sep = "\t", row.names = TRUE)

      confounder_eval <- NA
      if (!is_missing(confounder.matrix)) {
        response_mat <- confounder.matrix[, -c(1)]
        confounder_eval <- try(runlmreg(X = good_feats, Y = response_mat, fdrmethod = confounderfdrmethod, fdrthresh = confounderfdrthresh), silent = TRUE)
      }

      parentoutput_dir <- outloc
      setwd(parentoutput_dir)

      if (globalcor == TRUE) {
        print("##############Level 2: Correlation network analysis selected features###########")
        print(paste("Generating metabolome-wide ", cor.method, " correlation network", sep = ""))
        data_m_fc_withfeats <- as.data.frame(Xorig)

        good_feats <- as.data.frame(good_feats)
        sigfeats_index <- which(data_m_fc_withfeats$mz %in% good_feats$mz)
        sigfeats <- sigfeats_index

        outloc <- paste(parentoutput_dir, "/MWASresults", "/", sep = "")

        suppressWarnings(dir.create(outloc, showWarnings = FALSE))
        setwd(outloc)

        if (networktype == "complete") {
          mwan_fdr <- do_cor(data_m_fc_withfeats, subindex = sigfeats_index, targetindex = NA, outloc, networkscope = "global", cor.method, abs.cor.thresh, cor.fdrthresh, max.cor.num, net_node_colors, net_legend, cex.plots = cex.plots)
        } else {
          if (networktype == "GGM") {
            mwan_fdr <- get_partial_cornet(data_m_fc_withfeats,
              sigfeats.index = sigfeats_index, targeted.index = NA, networkscope = "global", cor.method,
              abs.cor.thresh, cor.fdrthresh, outloc = outloc, net_node_colors, net_legend
            )
          } else {
            print("Invalid option. Please use complete or GGM.")
          }
        }

        print("##############Level 2: processing complete###########")
      }

      if (length(good_feats) > 0) {
        write.csv(good_feats, file = "train_selected_data.csv", row.names = FALSE)
        try(write.csv(good_feats_test, file = "test_selected_data.csv", row.names = FALSE), silent = TRUE)
        try(write.csv(confounder_eval, file = "confounder_eval.csv", row.names = FALSE), silent = TRUE)

        write.csv(Ytrain_mat, file = "train_classlabels_data.csv", row.names = FALSE)
        try(write.csv(Ytest_mat, file = "test_classlabels_data.csv", row.names = FALSE), silent = TRUE)
      }

      col_vec <- c("#0072B2", "#E69F00", "#009E73", "#56B4E9", "#D55E00", "#CC79A7", "#E64B35FF", "#3C5488FF", "#F39B7FFF", "grey57")
      auc_vec <- {}
      classifier_names <- c("PLSLDA", "PLSRF", "SCDA", "SVM", "RF", "NNet", "pLR")

      if (length(class_levels) == 2) {
        png("ROC_classifier_comparison.png", width = 8, height = 8, res = 300, type = "cairo", units = "in")
        if (length(good_feats_index) >= 3) {
          start_ind <- 1
        } else {
          start_ind <- 3
        }
        for (i in start_ind:length(result_cma_list))
        {
          object <- result_cma_list[[i]]

          roc1 <- try(ROCinternal.panda(test = object@prob[, 2], object@y, FALSE), silent = TRUE)

          if (is(roc1, "try-error")) {
          } else {
            auc_vec <- c(auc_vec, round(roc1$auc, 2))
            roc1 <- roc1$plotcoordinates

            if (i == start_ind) {
              plot(roc1$x, roc1$y, col = col_vec[i], type = "s", lty = i, lwd = 2, xlab = "1-specificity", ylab = "Sensitivity", main = "Receiver Operating Characteristic curve")
              lines(seq(0, 1), seq(0, 1), lwd = 2)
            } else {
              lines(roc1$x, roc1$y, col = col_vec[i], type = "s", lty = i, lwd = 2)
            }
          }
        }

        legend("bottomright", paste(classifier_names, ":", auc_vec, sep = ""), col = col_vec[1:7], lty = 1:7, cex = 0.8, bty = "n", lwd = rep(2, 7))

        dev.off()
      }

      return(list(train.selected.data = good_feats, test.selected.data = good_feats_test, classifier.comparison = emat1, feature.selection.matrix = stability_matrix_1, best.performance.measures = acc_mat, train.class = Ytrain_mat, test.class = Ytest_mat, confounder.eval.res = confounder_eval, test.result.classifiers = result_cma_list, h2o_results = h2o_results))
    }
  }
