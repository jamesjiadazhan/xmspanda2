# Imputation of missing values

# QRILC: random values from the lower tail of each sample, for values missing because of low intensity
# (method of the package imputeLCMD)
QRILCimpute <-
  function(dataSet.mvs, tune.sigma = 1) {
    # samples in cols; features in rows

    nFeatures <- dim(dataSet.mvs)[1]
    nSamples <- dim(dataSet.mvs)[2]
    dataSet.imputed <- dataSet.mvs
    QR.obj <- list()

    cl <- start_workers(max(1, detectCores() * 0.5))

    results <- workers_lapply(cl, 1:nSamples, function(i, dataSet.mvs) {
      curr.sample <- dataSet.mvs[, i]
      if (!anyNA(curr.sample)) {
        return(curr.sample)
      }
      pNAs <- length(which(is.na(curr.sample))) / length(curr.sample)
      upper.q <- 0.95
      q.normal <- qnorm(seq(pNAs, upper.q, (upper.q - pNAs) / (upper.q * 10000)), mean = 0, sd = 1)
      q.curr.sample <- quantile(curr.sample, probs = seq(0, upper.q, 1e-04), na.rm = T)
      temp.QR <- lm(q.curr.sample ~ q.normal)
      QR.obj[[i]] <- temp.QR
      mean.CDD <- temp.QR$coefficients[1]
      sd.CDD <- as.numeric(temp.QR$coefficients[2])
      data.to.imp <- rnorm_below(nFeatures, mean = mean.CDD, sd = sqrt(sd.CDD * tune.sigma), upper = qnorm(pNAs, mean = mean.CDD, sd = sd.CDD))
      curr.sample.imputed <- curr.sample
      curr.sample.imputed[which(is.na(curr.sample))] <- data.to.imp[which(is.na(curr.sample))]
      return(curr.sample.imputed)
    }, dataSet.mvs = dataSet.mvs)

    stop_workers(cl)

    return(results)
  }

# Random forest imputation, serial version of missForest() (Stekhoven and Buehlmann, 2012)
RFimpute <-
  function(xmis, maxiter = 10, ntree = 100, variablewise = FALSE,
           decreasing = FALSE, verbose = FALSE, mtry = floor(sqrt(ncol(xmis))),
           replace = TRUE, classwt = NULL, cutoff = NULL, strata = NULL,
           sampsize = NULL, nodesize = NULL, maxnodes = NULL, xtrue = NA) {
    n <- nrow(xmis)
    p <- ncol(xmis)
    if (!is.null(classwt)) {
      stopifnot(length(classwt) == p, typeof(classwt) == "list")
    }
    if (!is.null(cutoff)) {
      stopifnot(length(cutoff) == p, typeof(cutoff) == "list")
    }
    if (!is.null(strata)) {
      stopifnot(length(strata) == p, typeof(strata) == "list")
    }
    if (!is.null(nodesize)) {
      stopifnot(length(nodesize) == 2)
    }
    if (any(apply(is.na(xmis), 2, sum) == n)) {
      indCmis <- which(apply(is.na(xmis), 2, sum) == n)
      xmis <- xmis[, -indCmis]
      p <- ncol(xmis)
      cat("  removed variable(s)", indCmis, "due to the missingness of all entries\n")
    }
    ximp <- xmis
    xAttrib <- lapply(xmis, attributes)
    varType <- character(p)
    for (t.co in 1:p) {
      if (is.null(xAttrib[[t.co]])) {
        varType[t.co] <- "numeric"
        ximp[is.na(xmis[, t.co]), t.co] <- mean(xmis[, t.co],
          na.rm = TRUE
        )
      } else {
        varType[t.co] <- "factor"
        max.level <- max(table(ximp[, t.co]))
        class.assign <- sample(names(which(max.level == summary(ximp[
          ,
          t.co
        ]))), 1)
        if (class.assign != "NA's") {
          ximp[is.na(xmis[, t.co]), t.co] <- class.assign
        } else {
          while (class.assign == "NA's") {
            class.assign <- sample(names(which(max.level ==
              summary(ximp[, t.co]))), 1)
          }
          ximp[is.na(xmis[, t.co]), t.co] <- class.assign
        }
      }
    }
    NAloc <- is.na(xmis)
    noNAvar <- apply(NAloc, 2, sum)
    sort.j <- order(noNAvar)
    if (decreasing) {
      sort.j <- rev(sort.j)
    }
    sort.noNAvar <- noNAvar[sort.j]
    nzsort.j <- sort.j[sort.noNAvar > 0]
    Ximp <- vector("list", maxiter)
    iter <- 0
    k <- length(unique(varType))
    convNew <- rep(0, k)
    convOld <- rep(Inf, k)
    OOBerror <- numeric(p)
    names(OOBerror) <- varType
    if (k == 1) {
      if (unique(varType) == "numeric") {
        names(convNew) <- c("numeric")
      } else {
        names(convNew) <- c("factor")
      }
      convergence <- c()
      OOBerr <- numeric(1)
    } else {
      names(convNew) <- c("numeric", "factor")
      convergence <- matrix(NA, ncol = 2)
      OOBerr <- numeric(2)
    }
    stopCriterion <- function(varType, convNew, convOld, iter,
                              maxiter) {
      k <- length(unique(varType))
      if (k == 1) {
        (convNew < convOld) & (iter < maxiter)
      } else {
        ((convNew[1] < convOld[1]) | (convNew[2] < convOld[2])) &
          (iter < maxiter)
      }
    }
    while (stopCriterion(varType, convNew, convOld, iter, maxiter)) {
      if (iter != 0) {
        convOld <- convNew
        OOBerrOld <- OOBerr
      }
      cat("  missForest iteration", iter + 1, "in progress...")
      t.start <- proc.time()
      ximp.old <- ximp
      for (s in 1:p) {
        varInd <- sort.j[s]
        if (noNAvar[[varInd]] != 0) {
          obsi <- !NAloc[, varInd]
          misi <- NAloc[, varInd]
          obsY <- ximp[obsi, varInd]
          obsX <- ximp[obsi, seq(1, p)[-varInd]]
          misX <- ximp[misi, seq(1, p)[-varInd]]
          typeY <- varType[varInd]
          if (typeY == "numeric") {
            RF <- randomForest::randomForest(
              x = obsX, y = obsY,
              ntree = ntree, mtry = mtry, replace = replace,
              sampsize = if (!is.null(sampsize)) {
                sampsize[[varInd]]
              } else if (replace) {
                nrow(obsX)
              } else {
                ceiling(0.632 * nrow(obsX))
              }, nodesize = if (!is.null(nodesize)) {
                nodesize[1]
              } else {
                1
              }, maxnodes = if (!is.null(maxnodes)) {
                maxnodes
              } else {
                NULL
              }
            )
            OOBerror[varInd] <- RF$mse[ntree]
            misY <- predict(RF, misX)
          } else {
            obsY <- factor(obsY)
            summarY <- summary(obsY)
            if (length(summarY) == 1) {
              misY <- factor(rep(names(summarY), sum(misi)))
            } else {
              RF <- randomForest::randomForest(
                x = obsX, y = obsY,
                ntree = ntree, mtry = mtry, replace = replace,
                classwt = if (!is.null(classwt)) {
                  classwt[[varInd]]
                } else {
                  rep(1, nlevels(obsY))
                }, cutoff = if (!is.null(cutoff)) {
                  cutoff[[varInd]]
                } else {
                  rep(1 / nlevels(obsY), nlevels(obsY))
                },
                strata = if (!is.null(strata)) {
                  strata[[varInd]]
                } else {
                  obsY
                }, sampsize = if (!is.null(sampsize)) {
                  sampsize[[varInd]]
                } else if (replace) {
                  nrow(obsX)
                } else {
                  ceiling(0.632 * nrow(obsX))
                }, nodesize = if (!is.null(nodesize)) {
                  nodesize[2]
                } else {
                  5
                }, maxnodes = if (!is.null(maxnodes)) {
                  maxnodes
                } else {
                  NULL
                }
              )
              OOBerror[varInd] <- RF$err.rate[[
                ntree,
                1
              ]]
              misY <- predict(RF, misX)
            }
          }
          ximp[misi, varInd] <- misY
        }
      }
      cat("done!\n")
      iter <- iter + 1
      Ximp[[iter]] <- ximp
      t.co2 <- 1
      for (t.type in names(convNew)) {
        t.ind <- which(varType == t.type)
        if (t.type == "numeric") {
          convNew[t.co2] <- sum((ximp[, t.ind] - ximp.old[
            ,
            t.ind
          ])^2) / sum(ximp[, t.ind]^2)
        } else {
          dist <- sum(as.character(as.matrix(ximp[, t.ind])) !=
            as.character(as.matrix(ximp.old[, t.ind])))
          convNew[t.co2] <- dist / (n * sum(varType == "factor"))
        }
        t.co2 <- t.co2 + 1
      }
      if (!variablewise) {
        NRMSE <- sqrt(mean(OOBerror[varType == "numeric"]) / var(as.vector(as.matrix(xmis[
          ,
          varType == "numeric"
        ])), na.rm = TRUE))
        PFC <- mean(OOBerror[varType == "factor"])
        if (k == 1) {
          if (unique(varType) == "numeric") {
            OOBerr <- NRMSE
            names(OOBerr) <- "NRMSE"
          } else {
            OOBerr <- PFC
            names(OOBerr) <- "PFC"
          }
        } else {
          OOBerr <- c(NRMSE, PFC)
          names(OOBerr) <- c("NRMSE", "PFC")
        }
      } else {
        OOBerr <- OOBerror
        names(OOBerr)[varType == "numeric"] <- "MSE"
        names(OOBerr)[varType == "factor"] <- "PFC"
      }
      if (any(!is.na(xtrue))) {
        err <- imputation_nrmse(ximp, xmis, xtrue)
      }
      if (verbose) {
        delta.start <- proc.time() - t.start
        if (any(!is.na(xtrue))) {
          cat("    error(s):", err, "\n")
        }
        cat("    estimated error(s):", OOBerr, "\n")
        cat("    difference(s):", convNew, "\n")
        cat("    time:", delta.start[3], "seconds\n\n")
      }
    }
    if (iter == maxiter) {
      if (any(is.na(xtrue))) {
        out <- list(ximp = Ximp[[iter]], OOBerror = OOBerr)
      } else {
        out <- list(
          ximp = Ximp[[iter]], OOBerror = OOBerr,
          error = err
        )
      }
    } else {
      if (any(is.na(xtrue))) {
        out <- list(ximp = Ximp[[iter - 1]], OOBerror = OOBerrOld)
      } else {
        out <- list(
          ximp = Ximp[[iter - 1]], OOBerror = OOBerrOld,
          error = suppressWarnings(imputation_nrmse(Ximp[[iter -
            1]], xmis, xtrue))
        )
      }
    }
    class(out) <- "missForest"
    return(out)
  }

# Normalized root mean squared error of the imputed values
imputation_nrmse <- function(ximp, xmis, xtrue) {
  imputed <- is.na(as.matrix(xmis))
  truth <- as.matrix(xtrue)[imputed]
  sqrt(mean((as.matrix(ximp)[imputed] - truth)^2) / var(truth))
}
