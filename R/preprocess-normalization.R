# Normalization methods; features are in rows and samples in columns

# log2(x + constant)
do_log2transform_norm <-
  function(data_m, log2.transform.constant = 1) {
    data_m <- log2(data_m + log2.transform.constant)
    return(data_m)
  }

# Autoscaling: mean 0 and standard deviation 1 for each feature
do_znormtransform_norm <-
  function(data_m) {
    # autoscaling; z-scaling
    data_m <- scale(t(data_m))
    data_m <- t(data_m)
    return(data_m)
  }

# Subtract the median of each feature
do_medcenter_norm <-
  function(data_m) {
    colmedians <- apply(data_m, 1, function(x) {
      median(x, na.rm = TRUE)
    })
    data_m <- sweep(data_m, 1, colmedians)
    return(data_m)
  }

# Pareto scaling: divide by the square root of the standard deviation
do_paretoscaling_norm <-
  function(data_m) {
    # pareto scaling
    data_m <- apply(data_m, 1, function(x) {
      (x - mean(x)) / sqrt(sd(x))
    })

    data_m <- data_m / mean(abs(data_m))
    data_m <- data_m + 1000
    data_m <- t(data_m)

    return(data_m)
  }

# Range scaling: divide by the range of each feature
do_rangescaling_norm <-
  function(data_m) {
    # range scaling
    data_m <- apply(data_m, 1, function(x) {
      (x - min(x)) / (max(x) - min(x))
    })

    data_m <- t(data_m)
    return(data_m)
  }

# Scale each sample to the range newmin to newmax
do_minmax <-
  function(data_m, newmin, newmax) {
    data_m <- apply(data_m, 2, function(x) {
      minx <- min(x, na.rm = TRUE)
      maxx <- max(x, na.rm = TRUE)
      if (minx != maxx) {
        (((x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))) * (newmax - newmin)) + newmin
      } else {
        (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE) + 1)
      }
    })
    return(data_m)
  }

# Quantile normalization (limma)
do_quantile_norm <-
  function(data_m) {
    data_m <- normalizeQuantiles(data_m)
    return(data_m)
  }

# Cyclic loess normalization (limma)
do_loess_norm <-
  function(data_m) {
    data_m <- normalizeCyclicLoess(data_m)
    return(data_m)
  }

# Cubic spline normalization
do_cubicspline_norm <-
  function(data_m) {
    data_m <- as.matrix(data_m)
    data_norm <- normalize.qspline(data_m, verbose = FALSE)
    dimnames(data_norm) <- dimnames(data_m)
    return(data_norm)
  }

# Fits splines between the quantiles of each sample and a target distribution
# (from the Bioconductor package affy, LGPL)
normalize.qspline <-
  function(x, target = NULL, samples = NULL, fit.iters = 5, min.offset = 5,
           spline.method = "natural", smooth = TRUE, spar = 0, p.min = 0,
           p.max = 1, incl.ends = TRUE, converge = FALSE, verbose = TRUE,
           na.rm = FALSE) {
    if (is.null(target)) {
      target <- exp(apply(log(x), 1, mean))
    }
    x.n <- dim(x)[1]
    m <- dim(x)[2]
    if (is.null(samples)) {
      samples <- max(round(x.n / 1000), 100)
    } else if (samples < 1) {
      samples <- round(samples * x.n)
    }
    p <- (1:samples) / samples
    p <- p[which(p <= p.max) & which(p >= p.min)]
    samples <- length(p)
    k <- fit.iters
    if (na.rm == TRUE) {
      y.n <- sum(!is.na(target))
    } else {
      y.n <- length(target)
    }
    py.inds <- as.integer(p * y.n)
    y.offset <- round(py.inds[1] / fit.iters)
    if (y.offset <= min.offset) {
      y.offset <- min.offset
      k <- round(py.inds[1] / min.offset)
    }
    if (k <= 1) {
      warning("'k' found is non-sense. using default 'fit.iter'")
      k <- fit.iters
    }
    y.offset <- c(0, array(y.offset, (k - 1)))
    y.order <- order(target)
    fx <- matrix(0, x.n, m)
    if (verbose == TRUE) {
      print(paste("samples=", samples, "k=", k, "first=", py.inds[1]))
    }
    for (i in 1:m) {
      if (na.rm == TRUE) {
        x.valid <- which(!is.na(x[, i]))
      } else {
        x.valid <- 1:x.n
      }
      x.n <- length(x.valid)
      px.inds <- as.integer(p * x.n)
      x.offset <- round(px.inds[1] / fit.iters)
      if (x.offset <= min.offset) {
        x.offset <- min.offset
        k <- max(1, min(round(px.inds[1] / min.offset), k))
      }
      x.offset <- c(0, array(x.offset, (k - 1)))
      x.order <- order(x[, i])
      y.inds <- py.inds
      x.inds <- px.inds
      for (j in 1:k) {
        y.inds <- y.inds - y.offset[j]
        x.inds <- x.inds - x.offset[j]
        ty.inds <- y.inds
        tx.inds <- x.inds
        if (verbose == TRUE) {
          print(paste(
            "sampling(array=", i, "iter=", j,
            "off=", x.inds[1], -x.offset[j], y.inds[1],
            -y.offset[j], ")"
          ))
        }
        if (converge == TRUE) {
          ty.inds <- as.integer(c(1, y.inds))
          tx.inds <- as.integer(c(1, x.inds))
          if (j > 1) {
            ty.inds <- c(ty.inds, y.n)
            tx.inds <- c(tx.inds, x.n)
          }
        }
        qy <- target[y.order[ty.inds]]
        qx <- x[x.order[tx.inds], i]
        if (smooth == TRUE) {
          sspl <- smooth.spline(qx, qy, spar = spar)
          qx <- sspl$x
          qy <- sspl$y
        }
        fcn <- splinefun(qx, qy, method = spline.method)
        fx[x.valid, i] <- fx[x.valid, i] + fcn(x[
          x.valid,
          i
        ]) / k
      }
      if (na.rm == TRUE) {
        invalid <- which(is.na(x[, i]))
        fx[invalid, i] <- NA
      }
    }
    return(fx)
  }

# Total ion intensity normalization
do_TIC_norm <-
  function(data_m) {
    sum_int <- apply(data_m, 2, function(x) {
      sum(x, na.rm = TRUE)
    })

    median_int <- apply(data_m, 2, function(x) {
      median(x, na.rm = TRUE)
    })

    data_m <- sweep(data_m, 2, (sum_int / median_int), "/")
    return(data_m)
  }

# MS total useful signal: like TIC, but only with features detected in nearly all samples
do_MSTUS_norm <-
  function(data_m, missing.val = 0) {
    total_sigs <- apply(data_m, 1, function(x) {
      if (!is_missing(missing.val)) {
        return(length(which(x > missing.val)))
      } else {
        return(length(which(is.na(x) == FALSE)))
      }
    })

    useful_metabs_1 <- which(total_sigs >= dim(data_m)[2])

    useful_metabs_2 <- which(total_sigs >= dim(data_m)[2] * 0.95)

    if (length(useful_metabs_1) > 0) {
      data_useful <- data_m[useful_metabs_1, ]
    } else {
      if (length(useful_metabs_2) > 0) {
        data_useful <- data_m[useful_metabs_2, ]
      } else {
        useful_metabs_3 <- which(total_sigs >= dim(data_m)[2] * 0.9)

        if (length(useful_metabs_3) > 0) {
          data_useful <- data_m[useful_metabs_3, ]
        } else {
          useful_metabs_4 <- which(total_sigs >= dim(data_m)[2] * 0.8)

          if (length(useful_metabs_4) > 0) {
            data_useful <- data_m[useful_metabs_4, ]
          }
        }
      }
    }
    median_int <- apply(data_m, 2, function(x) {
      median(x, na.rm = TRUE)
    })
    sum_int <- apply(data_useful, 2, function(x) {
      sum(x, na.rm = TRUE)
    })

    data_m <- sweep(data_m, 2, (sum_int / median_int), "/")

    return(data_m)
  }

# Variance stabilizing normalization (optional package vsn)
do_vsn_norm <-
  function(data_m) {
    check_installed("vsn")
    data_m <- normalizeVSN(data_m)
    return(data_m)
  }

# Variance stabilizing transformation for counts (optional package DESeq2)
do_vst_norm_count <-
  function(countdata) {
    check_installed("DESeq2")
    countdata <- as.matrix(countdata)
    condition <- data.frame(condition = factor(rep("Class", ncol(countdata))))
    dds <- DESeq2::DESeqDataSetFromMatrix(countdata, colData = condition, design = ~1)
    dds <- DESeq2::estimateSizeFactors(dds)
    vstdata <- DESeq2::varianceStabilizingTransformation(dds, blind = TRUE)
    return(SummarizedExperiment::assay(vstdata))
  }

# Surrogate variable analysis (optional package sva)
do_sva_norm <-
  function(data_m, classlabels, featselmethod = NA, pairedanalysis = FALSE) {
    check_installed("sva")
    edata <- (data_m)

    pdata <- classlabels

    cnames_1 <- colnames(classlabels)

    if (dim(classlabels)[2] > 2) {
      if (!is_missing(featselmethod)) {
        if (featselmethod == "limma2way" | featselmethod == "limma2wayrepeat" | featselmethod == "lm2wayanova" | featselmethod == "lm2wayanovarepeat") {
          if (pairedanalysis == FALSE) {
            treatment_vec <- as.factor(paste(classlabels[, 2], ":", classlabels[, 3], sep = ""))
          } else {
            treatment_vec <- as.factor(paste(classlabels[, 3], ":", classlabels[, 4], sep = ""))
          }
        } else {
          if (featselmethod == "limma1way" | featselmethod == "limma1wayrepeat" | featselmethod == "lm1wayanova" | featselmethod == "lm1wayanovarepeat") {
            check_factor2 <- grep(cnames_1, pattern = "Factor1")

            if (pairedanalysis == FALSE) {
              treatment_vec <- as.factor(classlabels[, 2])
            } else {
              treatment_vec <- as.factor(classlabels[, 3])
            }
          } else {
            treatment_vec <- as.factor(classlabels[, 2])
          }
        }
      } else {
        treatment_vec <- as.factor(classlabels[, 2])
      }
    } else {
      treatment_vec <- as.factor(classlabels[, 2])
    }

    classlabels <- as.matrix(classlabels)

    trainMod <- model.matrix(~treatment_vec)
    trainMod0 <- model.matrix(~1, data = pdata)

    edata <- as.matrix(edata)

    trainSv <- sva::sva(edata, trainMod, trainMod0)

    fsvaobj <- sva::fsva(dbdat = edata, mod = trainMod, sv = trainSv, newdat = edata)

    data_m <- (fsvaobj$db)

    return(data_m)
  }
