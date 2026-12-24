# Imputation of missing values

# Replace the missing values of a vector by half of its smallest value
fill_half_minimum <- function(x) {
  naind <- which(is.na(x))
  if (length(naind) > 0) {
    x[naind] <- min(x, na.rm = TRUE) / 2
  }
  x
}

# Replace the missing values of a vector by its mean
fill_mean <- function(x) {
  naind <- which(is.na(x))
  if (length(naind) > 0) {
    x[naind] <- mean(x, na.rm = TRUE)
  }
  x
}

# k-nearest neighbor imputation (optional package impute); features in rows, samples in columns
impute_knn <- function(x) {
  impute::impute.knn(x, k = 10, rowmax = 0.5, colmax = 0.8, maxp = 1500, rng.seed = 362436069)$data
}

# Bayesian PCA imputation (optional package pcaMethods); features in rows, samples in columns
impute_bpca <- function(x) {
  t(pcaMethods::completeObs(pcaMethods::pca(t(x), method = "bpca", nPcs = 3, scale = "uv")))
}

# Random forest imputation; features in rows, samples in columns. Features without any value stay missing.
impute_random_forest <- function(x) {
  x <- as.matrix(x)
  has_values <- rowSums(!is.na(x)) > 0
  x[has_values, ] <- t(RFimpute(t(x[has_values, , drop = FALSE]))$ximp)
  x
}

# QRILC imputation; features in rows, samples in columns. Negative imputed values are set to 0.
impute_qrilc <- function(x) {
  x <- as.matrix(x)
  imputed <- do.call(cbind, QRILCimpute(x))
  missing <- which(is.na(x))
  x[missing] <- pmax(imputed[missing], 0)
  x
}

# QRILC: random values from the lower tail of each sample, for values missing because of low intensity
# (method of the package imputeLCMD).
# dataSet.mvs: features in rows, samples in columns. Returns a list with one vector per sample.
QRILCimpute <-
  function(dataSet.mvs, tune.sigma = 1) {
    nFeatures <- dim(dataSet.mvs)[1]
    nSamples <- dim(dataSet.mvs)[2]

    cl <- start_workers(max(1, detectCores() * 0.5))

    results <- workers_lapply(cl, 1:nSamples, function(i, dataSet.mvs) {
      curr.sample <- dataSet.mvs[, i]
      if (!anyNA(curr.sample)) {
        return(curr.sample)
      }

      # estimate mean and standard deviation of the complete distribution: line through the observed
      # quantiles against the quantiles of a normal distribution without its lower part (missing values)
      pNAs <- length(which(is.na(curr.sample))) / length(curr.sample)
      upper.q <- 0.95
      q.normal <- qnorm(seq(pNAs, upper.q, (upper.q - pNAs) / (upper.q * 10000)), mean = 0, sd = 1)
      q.curr.sample <- quantile(curr.sample, probs = seq(0, upper.q, 1e-04), na.rm = T)
      temp.QR <- lm(q.curr.sample ~ q.normal)

      mean.CDD <- temp.QR$coefficients[1]
      sd.CDD <- as.numeric(temp.QR$coefficients[2])

      # random values below the quantile that corresponds to the proportion of missing values
      data.to.imp <- rnorm_below(
        nFeatures,
        mean = mean.CDD, sd = sqrt(sd.CDD * tune.sigma),
        upper = qnorm(pNAs, mean = mean.CDD, sd = sd.CDD)
      )
      curr.sample.imputed <- curr.sample
      curr.sample.imputed[which(is.na(curr.sample))] <- data.to.imp[which(is.na(curr.sample))]
      return(curr.sample.imputed)
    }, dataSet.mvs = dataSet.mvs)

    stop_workers(cl)

    return(results)
  }

# Random forest imputation, serial version of missForest() (Stekhoven and Buehlmann, 2012).
# xmis: samples in rows, variables in columns. xtrue: optional complete data, used to calculate the
# true error. The other arguments are passed to randomForest().
# Returns the imputed data (ximp) and the out-of-bag error (OOBerror).
RFimpute <-
  function(xmis, maxiter = 10, ntree = 100, variablewise = FALSE,
           decreasing = FALSE, verbose = FALSE, mtry = floor(sqrt(ncol(xmis))),
           replace = TRUE, classwt = NULL, cutoff = NULL, strata = NULL,
           sampsize = NULL, nodesize = NULL, maxnodes = NULL, xtrue = NA) {
    # ---- Check the arguments ----
    # one element per variable; nodesize has one element for numeric variables and one for factors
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

    # remove variables without any value
    if (any(apply(is.na(xmis), 2, sum) == n)) {
      indCmis <- which(apply(is.na(xmis), 2, sum) == n)
      xmis <- xmis[, -indCmis]
      p <- ncol(xmis)
      cat("  removed variable(s)", indCmis, "due to the missingness of all entries\n")
    }

    # ---- First guess: mean of numeric variables, most frequent class of factors ----
    ximp <- xmis
    xAttrib <- lapply(xmis, attributes)
    varType <- character(p)
    for (t.co in 1:p) {
      if (is.null(xAttrib[[t.co]])) {
        varType[t.co] <- "numeric"
        ximp[is.na(xmis[, t.co]), t.co] <- mean(xmis[, t.co], na.rm = TRUE)
      } else {
        varType[t.co] <- "factor"
        max.level <- max(table(ximp[, t.co]))
        # random choice if several classes are equally frequent; "NA's" is not a class
        class.assign <- sample(names(which(max.level == summary(ximp[, t.co]))), 1)
        while (class.assign == "NA's") {
          class.assign <- sample(names(which(max.level == summary(ximp[, t.co]))), 1)
        }
        ximp[is.na(xmis[, t.co]), t.co] <- class.assign
      }
    }

    # variables are imputed in the order of their number of missing values
    NAloc <- is.na(xmis)
    noNAvar <- apply(NAloc, 2, sum)
    sort.j <- order(noNAvar)
    if (decreasing) {
      sort.j <- rev(sort.j)
    }

    # ---- Convergence and error measures, separate for numeric variables and factors ----
    # Ximp: imputed data of each iteration
    Ximp <- vector("list", maxiter)
    iter <- 0
    k <- length(unique(varType))
    convNew <- rep(0, k)
    convOld <- rep(Inf, k)
    OOBerror <- numeric(p)
    names(OOBerror) <- varType
    if (k == 1) {
      names(convNew) <- unique(varType)
      OOBerr <- numeric(1)
    } else {
      names(convNew) <- c("numeric", "factor")
      OOBerr <- numeric(2)
    }

    # TRUE as long as the difference between two iterations gets smaller
    stopCriterion <- function(varType, convNew, convOld, iter, maxiter) {
      k <- length(unique(varType))
      if (k == 1) {
        (convNew < convOld) & (iter < maxiter)
      } else {
        ((convNew[1] < convOld[1]) | (convNew[2] < convOld[2])) & (iter < maxiter)
      }
    }

    # ---- Iterations ----
    while (stopCriterion(varType, convNew, convOld, iter, maxiter)) {
      if (iter != 0) {
        convOld <- convNew
        OOBerrOld <- OOBerr
      }
      cat("  missForest iteration", iter + 1, "in progress...")
      t.start <- proc.time()
      ximp.old <- ximp

      # predict the missing values of each variable from all other variables
      for (s in 1:p) {
        varInd <- sort.j[s]
        if (noNAvar[[varInd]] != 0) {
          obsi <- !NAloc[, varInd]
          misi <- NAloc[, varInd]
          obsY <- ximp[obsi, varInd]
          obsX <- ximp[obsi, seq(1, p)[-varInd]]
          misX <- ximp[misi, seq(1, p)[-varInd]]
          typeY <- varType[varInd]

          # number of samples drawn for each tree
          sampsize_var <- if (!is.null(sampsize)) {
            sampsize[[varInd]]
          } else if (replace) {
            nrow(obsX)
          } else {
            ceiling(0.632 * nrow(obsX))
          }

          if (typeY == "numeric") {
            RF <- randomForest::randomForest(
              x = obsX, y = obsY,
              ntree = ntree, mtry = mtry, replace = replace,
              sampsize = sampsize_var,
              nodesize = if (!is.null(nodesize)) nodesize[1] else 1,
              maxnodes = maxnodes
            )
            OOBerror[varInd] <- RF$mse[ntree]
            misY <- predict(RF, misX)
          } else {
            obsY <- factor(obsY)
            summarY <- summary(obsY)
            if (length(summarY) == 1) {
              # only one class: no model needed
              misY <- factor(rep(names(summarY), sum(misi)))
            } else {
              RF <- randomForest::randomForest(
                x = obsX, y = obsY,
                ntree = ntree, mtry = mtry, replace = replace,
                classwt = if (!is.null(classwt)) classwt[[varInd]] else rep(1, nlevels(obsY)),
                cutoff = if (!is.null(cutoff)) cutoff[[varInd]] else rep(1 / nlevels(obsY), nlevels(obsY)),
                strata = if (!is.null(strata)) strata[[varInd]] else obsY,
                sampsize = sampsize_var,
                nodesize = if (!is.null(nodesize)) nodesize[2] else 5,
                maxnodes = maxnodes
              )
              OOBerror[varInd] <- RF$err.rate[[ntree, 1]]
              misY <- predict(RF, misX)
            }
          }
          ximp[misi, varInd] <- misY
        }
      }
      cat("done!\n")
      iter <- iter + 1
      Ximp[[iter]] <- ximp

      # difference to the last iteration: relative squared difference (numeric variables) and
      # proportion of changed classes (factors)
      t.co2 <- 1
      for (t.type in names(convNew)) {
        t.ind <- which(varType == t.type)
        if (t.type == "numeric") {
          convNew[t.co2] <- sum((ximp[, t.ind] - ximp.old[, t.ind])^2) / sum(ximp[, t.ind]^2)
        } else {
          dist <- sum(as.character(as.matrix(ximp[, t.ind])) !=
            as.character(as.matrix(ximp.old[, t.ind])))
          convNew[t.co2] <- dist / (n * sum(varType == "factor"))
        }
        t.co2 <- t.co2 + 1
      }

      # out-of-bag error: normalized root mean squared error (NRMSE, numeric variables) and
      # proportion of falsely classified values (PFC, factors)
      if (!variablewise) {
        observed <- as.vector(as.matrix(xmis[, varType == "numeric"]))
        NRMSE <- sqrt(mean(OOBerror[varType == "numeric"]) / var(observed, na.rm = TRUE))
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

      # true error, if the complete data are known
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

    # ---- Result ----
    # if the iterations stopped because the difference increased, the iteration before the last one is best
    if (iter == maxiter) {
      if (any(is.na(xtrue))) {
        out <- list(ximp = Ximp[[iter]], OOBerror = OOBerr)
      } else {
        out <- list(ximp = Ximp[[iter]], OOBerror = OOBerr, error = err)
      }
    } else if (any(is.na(xtrue))) {
      out <- list(ximp = Ximp[[iter - 1]], OOBerror = OOBerrOld)
    } else {
      out <- list(
        ximp = Ximp[[iter - 1]], OOBerror = OOBerrOld,
        error = suppressWarnings(imputation_nrmse(Ximp[[iter - 1]], xmis, xtrue))
      )
    }
    class(out) <- "missForest"
    return(out)
  }

# Normalized root mean squared error of the imputed values.
# ximp: imputed data, xmis: data with missing values, xtrue: complete data
imputation_nrmse <- function(ximp, xmis, xtrue) {
  imputed <- is.na(as.matrix(xmis))
  truth <- as.matrix(xtrue)[imputed]
  sqrt(mean((as.matrix(ximp)[imputed] - truth)^2) / var(truth))
}
