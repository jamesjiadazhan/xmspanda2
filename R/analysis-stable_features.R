# Stable feature selection across resampled training sets

# Network and ensemble based feature selection: features selected repeatedly by one or more methods
nefs <-
  function(X = NA, Y = NA, feature_table_file = NA, class_labels_file = NA, feat.sel.methods = c("rf", "rfe", "pls", "limma", "lasso"), num.var.sel = 10, prop.select.thresh = 0.7, split.train.test = FALSE, train.pct = 0.7, outloc, kfold = 10, pca.ellipse = TRUE, Xtest = NA, Ytest = NA, rsdthresh = 1, pls_vip_thresh = 2, seedvalue = 27611, learningsetmethod = "CV", confounder.matrix = NA, fdrmethod = "BH", fdrthresh = 0.05, num.methods.sel = 1, globalcor = FALSE, cor.method = "spearman", networktype = "complete", abs.cor.thresh = 0.4, cor.fdrthresh = 0.05, max.cor.num = 100, net_node_colors = c("green", "red"), net_legend = TRUE, niter = 10, output.device.type = "pdf", heatmap.col.opt = "RdBu", boxplot.col.opt = c("white"), barplot.col.opt = c("grey57", "grey90"), sample.col.opt = "rainbow", mz.thresh = 1, time.thresh = 10, svm_kernel = "radial", good_feats_index = NA, pvalue.thresh = 0.05, plots.width = 8, plots.height = 8, plots.res = 600, plots.type = "cairo", num_nodes = 2, ylabel = "Intensity", cex.plots = 0.7, tune_classifiers = FALSE, find.common.features = FALSE, aggregation.method = "consensus", aggregation.max.iter = 1000, add.pvalues = TRUE, add.jitter = TRUE, alphabetical.order = FALSE, boxplot.type = "ggplot", balance.classes = FALSE, deeplearning = FALSE) {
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

      return(list("selected.features.index" = good_feats_index, "train.select" = X, "test.select" = Xtest, "stability_matrix" = stability_matrix_1, "feat.sel.matrix" = feat_sel_matrix, train.class = Ytrain_mat, test.class = Ytest_mat))
    }
  }
