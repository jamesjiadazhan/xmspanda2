# EigenMS normalization (Karpievitch and others, 2009 and 2014; code adapted from EigenMS)

# EigenMS normalization of a feature table (features in rows, samples in columns).
# classlabels: see get_treatment_groups(). feature_id_vector: optional names of the features.
# Returns the matrix of normalized intensities.
do_eigenms_norm <-
  function(data_m, classlabels, featselmethod = NA, feature_id_vector = NA, pairedanalysis = FALSE) {
    treatment_vec <- get_treatment_groups(classlabels, featselmethod, pairedanalysis)
    edata <- as.matrix(data_m)

    # table with the IDs of the features
    if (!is_missing(feature_id_vector)) {
      prot.info <- cbind(paste0("ID_", seq(1:nrow(data_m))), feature_id_vector)
    } else {
      prot.info <- cbind(paste0("ID_", seq(1:nrow(data_m))), seq(1:nrow(data_m)))
    }

    set.seed(123)
    ints_eig1 <- eig_norm1(m = edata, treatment = treatment_vec, prot.info = prot.info)

    set.seed(123)
    data_m <- eig_norm2(rv = ints_eig1)
    data_m <- data_m$norm_m
    return(data_m)
  }

# Step 1: find systematic trends that are not explained by the groups.
# m: features in rows, samples in columns. treatment: one factor, or a data frame of factors.
# prot.info: table with the unique IDs of the features in column 1.
# Returns a list with the input, the features found in all groups (pres), the features without missing
# values (complete), the trends of the residuals (my.svd) and the number of significant trends (h.c).
eig_norm1 <-
  function(m, treatment, prot.info, write_to_file = "", plot.trend = FALSE) {
    # number of factors and number of groups (combinations of the factors)
    if (is.factor(treatment)) {
      n.treatment <- 1
      n.u.treatment <- length(unique(treatment))[1]
    } else {
      n.treatment <- dim(treatment)[2]
      n.u.treatment <- dim(unique(treatment))[1]
    }

    # one factor with all groups
    m <- as.matrix(m)
    grpFactors <- treatment
    nGrpFactors <- n.treatment
    if (nGrpFactors > 1) {
      ugrps <- unique(grpFactors)
      udims <- dim(ugrps)
      grp <- NULL
      for (ii in seq_len(udims[1])) {
        pos <- grpFactors[, 1] == ugrps[ii, 1]
        for (jj in seq(2, udims[2])) {
          pos <- pos & grpFactors[, jj] == ugrps[ii, jj]
        }
        grp[pos] <- rep(ii, sum(pos))
      }
      grp <- as.factor(grp)
    } else {
      grp <- treatment
    }
    message("Treatment groups: ", grp)

    # number of observed values of each feature (row) in each group (column)
    nobs <- array(NA, c(nrow(m), length(unique(grp))))

    for (ii in seq_len(nrow(m))) {
      for (jj in seq_len(length(unique(grp)))) {
        nobs[ii, jj] <- sum(!is.na(m[ii, grp == unique(grp)[jj]]))
      }
    }

    # split the features: missing completely in at least one group (pmiss) or found in all groups (pres)
    present.min <- apply(nobs, 1, min)
    ii <- present.min == 0
    pmiss <- rbind(m[ii, ])
    rownames(pmiss) <- prot.info[ii, 1]
    present <- prot.info[!(prot.info[, 1] %in% rownames(pmiss)), ]
    pres <- m[!(prot.info[, 1] %in% rownames(pmiss)), ]
    rownames(pres) <- prot.info[!(prot.info[, 1] %in% rownames(pmiss)), 1]

    # features without missing values
    nobs <- rowSums(!is.na(pres))
    iii <- nobs == ncol(pres)
    complete <- rbind(pres[iii, ])
    if (write_to_file != "") {
      utils::write.table(complete,
        file = write_to_file, append = FALSE,
        quote = FALSE, sep = "\t", eol = "\n", na = "NaN",
        dec = ".", row.names = TRUE, col.names = TRUE, qmethod = c("escape", "double")
      )
    }

    # ---- Trends of the residuals ----
    # residuals after removing the group means; samples in rows
    if (n.u.treatment > 1) {
      lm.fm <- makeLMFormula(treatment, "TREATS")
      TREATS <- data.frame(treatment)
      if (is.factor(treatment)) {
        colnames(TREATS) <- "TREATS"
      } else {
        colnames(TREATS) <- colnames(treatment)
      }

      # used by its name in the formula text
      Y.c <- as.matrix(complete)
      formula1 <- paste0("t(Y.c)~", as.character(lm.fm$lm.formula)[2])
      treatment_data <- TREATS
      fit_lmAll <- stats::lm(stats::as.formula(formula1), data = treatment_data)
      R.c <- stats::residuals(fit_lmAll)
    } else {
      # one group: lm.fm does not exist, but sva.id() does not use it in this case
      message("Got 1 treatment grp")
      R.c <- t(as.matrix(complete))
      treatment_data <- NULL
    }

    # singular value decomposition of the centered residuals; u and v are exchanged because the samples
    # are in rows
    R.c_center <- scale(R.c, center = TRUE, scale = FALSE)
    my.svd <- svd(R.c_center)
    temp <- my.svd$u
    my.svd$u <- my.svd$v
    my.svd$v <- temp
    numcompletepep <- dim(complete)[1]

    # number of significant trends
    set.seed(123)
    h.c <- sva.id(complete, n.u.treatment, lm.fm = lm.fm, treatment_data = treatment_data)$n.sv
    message("Number of bias trends automatically detected ", h.c)

    # trends of the data before normalization, for the plot
    complete_center <- scale(t(complete), center = TRUE, scale = FALSE)

    toplot1 <- svd(complete_center)
    temp <- toplot1$u
    toplot1$u <- toplot1$v
    toplot1$v <- temp
    if (plot.trend == TRUE) {
      message("Preparing to plot...")
      graphics::par(mfcol = c(3, 2))
      graphics::par(mar = c(2, 2, 2, 2))
      plot.eigentrends(toplot1, "Raw Data")
      plot.eigentrends(my.svd, "Residual Data")
    }

    # variation explained by each trend in percent
    d <- my.svd$d
    ss <- d^2
    Tk <- signif(ss / sum(ss) * 100, 2)
    retval <- list(
      m = m, treatment = treatment, my.svd = my.svd,
      pres = pres, n.treatment = n.treatment, n.u.treatment = n.u.treatment,
      h.c = h.c, present = present, prot.info = prot.info,
      complete = complete, toplot1 = toplot1, Tk = Tk, ncompl = numcompletepep,
      grp = grp
    )
    return(retval)
  }

# Step 2: remove these trends.
# rv: result of eig_norm1(). Change rv$h.c to remove another number of trends.
# Returns a list with
#   normalized: normalized intensities with the IDs of the features
#   norm_m: matrix of the normalized intensities
#   eigentrends: the trends that were removed
#   rescrange: always NULL (there is no rescaling)
#   norm.svd: trends in the normalized data
#   exPeps: 0 for each feature, or 1 or 2 if its linear model could not be fitted
eig_norm2 <-
  function(rv, plot.trend = FALSE) {
    old_options <- options(warn = -1)
    on.exit(options(old_options), add = TRUE)

    treatment <- rv$treatment
    my.svd <- rv$my.svd
    pres <- rv$pres

    n.u.treatment <- rv$n.u.treatment

    print(paste("Unique number of treatment combinations:", n.u.treatment))
    h.c <- rv$h.c
    present <- rv$present
    toplot1 <- rv$toplot1
    # features with an error in the linear model
    exPeps <- vector(mode = "numeric", length = nrow(pres))

    print("Normalizing...")
    treatment <- data.frame(treatment)
    norm_m <- array(NA, c(nrow(pres), ncol(pres)))
    numsamp <- dim(pres)[2]

    # the significant trends (samples in rows)
    V0 <- my.svd$v[, seq_len(h.c), drop = FALSE]

    # ---- Remove the trends from each feature ----
    if (n.u.treatment == 1) {
      # one group
      for (ii in 1:nrow(pres)) {
        if (ii %% 250 == 0) {
          print(paste("Processing variable ", ii))
        }
        # projection of the observed values on the trends
        pep <- pres[ii, ]
        pos <- !is.na(pep)
        resm <- rep(NA, numsamp)
        resm[pos] <- as.numeric(pep[pos])
        bias <- array(NA, numsamp)
        bias[pos] <- resm[pos] %*% V0[pos, ] %*% t(V0[pos, ])
        norm_m[ii, ] <- as.numeric(pep - bias)
      }
    } else {
      # two or more groups
      for (ii in 1:nrow(pres)) {
        if (ii %% 100 == 0) {
          print(paste("Processing variable ", ii))
        }
        pep <- pres[ii, ]

        pos <- !is.na(pep)
        peptemp <- as.matrix(pep[pos])

        # design matrix for the samples with observed values
        ftemp <- treatment[pos, ]
        ftemp <- data.frame(ftemp)
        lm.fm <- makeLMFormula(ftemp, "ftemp")
        modt <- try(model.matrix(lm.fm$lm.formula, data = ftemp, eval(parse(text = lm.fm$lm.params))), silent = TRUE)

        if (!inherits(modt, "try-error")) {
          # coefficients of the linear model (least squares)
          bhat <- try(solve(t(modt) %*% modt) %*% t(modt) %*% peptemp)
          if (!inherits(bhat, "try-error")) {
            # effects of the groups
            ceffects <- modt %*% bhat

            # projection of the residuals on the trends = bias; subtract it from the data
            resm <- rep(NA, numsamp)
            resm[pos] <- as.numeric(pep[pos] - ceffects)
            bias <- array(NA, numsamp)
            bias[pos] <- resm[pos] %*% V0[pos, ] %*% t(V0[pos, ])
            norm_m[ii, ] <- as.numeric(pep - bias)
          } else {
            print(paste("got exception 2 at variable:", ii, "should not get here..."))
            exPeps[ii] <- 2
          }
        } else {
          print(paste("got exception at variable:", ii))
          exPeps[ii] <- 1
        }
      }
    }

    # ---- Result with the names of the samples and features ----
    # no rescaling: the variation that is removed was added by the bias
    y_rescaled <- norm_m
    colnames(y_rescaled) <- colnames(pres)
    rownames(y_rescaled) <- rownames(pres)
    final <- data.frame(present, y_rescaled)
    rownames(final) <- rownames(pres)

    # ---- Trends in the normalized data ----
    # features without missing values
    complete_all <- y_rescaled[rowSums(is.na(y_rescaled)) == 0, , drop = F]

    par(mfcol = c(3, 2))
    par(mar = c(2, 2, 2, 2))
    # center each feature
    complete_all_center <- t(scale(t(complete_all), center = TRUE, scale = FALSE))
    toplot3 <- svd(complete_all_center)

    if (plot.trend == TRUE) {
      plot.eigentrends(toplot1, "Raw Data")
      plot.eigentrends(toplot3, "Normalized Data")
    }
    colnames(V0) <- paste("Trend", 1:ncol(V0), sep = "_")

    return(list(
      normalized = final, norm_m = y_rescaled, eigentrends = V0, rescrange = NULL,
      norm.svd = toplot3, exPeps = exPeps
    ))
  }

# Number of significant trends (permutation test).
# dat: features in rows, samples in columns, without missing values. n.u.treatment: number of groups.
# lm.fm: result of makeLMFormula(). treatment_data: data frame of the factors. B: number of permutations.
# Returns the number of trends with p <= sv.sig (n.sv) and the p-values of all trends (p.sv).
sva.id <-
  function(dat, n.u.treatment, lm.fm, treatment_data = NULL, B = 500, sv.sig = 0.05) {
    n <- ncol(dat)
    ncomp <- n.u.treatment

    # residuals after removing the group means
    if (ncomp > 1) {
      formula1 <- paste0("t(dat)~", as.character(lm.fm$lm.formula)[2])
      fit_lmAll <- stats::lm(stats::as.formula(formula1), data = treatment_data)
      res <- t(stats::residuals(fit_lmAll))
    } else {
      res <- dat
    }

    # proportion of the variation explained by each trend
    res_center <- t(scale(t(res), center = TRUE, scale = FALSE))
    s0 <- svd(t(res_center))$d^2
    dstat <- s0 / sum(s0)
    ndf <- length(dstat)

    # the same for permuted data (rows: permutations): shuffle the samples of each feature separately
    dstat0 <- matrix(0, nrow = B, ncol = ndf)
    for (ii in seq_len(B)) {
      res0 <- t(apply(res, 1, sample, replace = FALSE))
      res0_center <- t(scale(t(res0), center = TRUE, scale = FALSE))
      ss0 <- svd(res0_center)$d^2
      dstat0[ii, ] <- ss0 / sum(ss0)
    }

    # p-value: proportion of permutations in which the trend explains more variation
    psv <- rep(1, n)
    for (ii in seq_len(ndf)) {
      posGreater <- dstat0[, ii] > dstat[ii]
      psv[ii] <- sum(posGreater) / B
    }

    # p-values must not decrease; a smaller value is replaced by the previous one
    for (ii in 2:ndf) {
      if (psv[(ii - 1)] > psv[ii]) {
        psv[ii] <- psv[(ii - 1)]
      }
    }
    nsv <- sum(psv <= sv.sig)
    return(list(n.sv = nsv, p.sv = psv))
  }

# Linear model formula for the groups.
# eff: a factor or a data frame of factors. var_name: name of the variable if eff is a single factor.
# Returns the formula (lm.formula) and the argument for sum contrasts as text (lm.params).
makeLMFormula <-
  function(eff, var_name = "") {
    # names of the factors
    if (is.factor(eff)) {
      ndims <- 1
      cols1 <- var_name
    } else {
      ndims <- dim(eff)[2]
      cols1 <- colnames(eff)
    }
    lhs <- cols1[1]
    lm.fm <- NULL

    # first factor
    params <- paste("contrasts=list(", cols1[1], "=contr.sum")

    # other factors
    if (ndims > 1) {
      for (ii in 2:length(cols1)) {
        lhs <- paste(lhs, "+", cols1[ii])
        params <- paste0(params, ",", cols1[ii], "=contr.sum")
      }
    }
    params <- paste(params, ")")
    lm.formula <- as.formula(paste("~", lhs))
    lm.fm$lm.formula <- lm.formula
    lm.fm$lm.params <- params
    return(lm.fm)
  }

# Factors as text for a formula, optionally with interactions
make.formula.string <-
  function(factors, do.interactions = FALSE) {
    fs <- "1"
    if (length(factors)) {
      fs <- paste(factors, collapse = " + ")
      if (do.interactions && length(factors) > 1) {
        # all pairs of factors, separated by "*"
        factor_pairs <- as.data.frame(t(t(combn(factors, 2))), stringsAsFactors = F)
        fs <- paste(unlist(lapply(factor_pairs, paste, collapse = "*")), collapse = " + ")
      }
    }
    return(fs)
  }

# Matrix product that ignores missing values. Elements of the result are NA where B is NA.
mmul <-
  function(A, B) {
    X <- A
    Y <- B
    X[is.na(A)] <- Y[is.na(B)] <- 0
    R <- X %*% Y
    R[is.na(B)] <- NA
    R
  }

# Impute features that are missing completely in one group with random values far below the mean of the
# other group.
# nosib.miss: features in rows, samples in columns. treatment: group of each sample. For more than two
# groups, only one of them should be missing.
# Returns the imputed features (proteins) and a logical vector (notblank.idx): TRUE for the features
# with values in all groups.
imp_elim_proteins <-
  function(nosib.miss, treatment) {
    tlvls <- unique(treatment)
    proteins <- nosib.miss
    ng <- length(unique(treatment))
    for (i in 1:nrow(proteins)) {
      pr <- as.vector(proteins[i, ])

      # number of missing values in each group; the group with the fewest is used for the mean
      miss <- array(NA, c(1, ng))
      for (j in 1:ng) miss[j] <- sum(is.na(pr[treatment == unique(treatment)[j]]))
      pos <- miss == min(miss)
      present_groups <- pr[treatment == unique(treatment)[pos]]

      # mean and standard deviation of the observed values
      pospres <- !is.na(present_groups)
      presvals <- present_groups[pospres]
      pepmean <- mean(presvals)
      pepstd <- sd(presvals)
      if (is_missing(pepstd)) next

      # random values with a mean 6 standard deviations lower for the other groups
      for (j in 1:ng) {
        if (!pos[j]) {
          imppos <- is.na(pr[treatment == tlvls[j]])
          imppepmean <- pepmean - 6 * pepstd
          imppepstd <- pepstd

          # increase the mean if the values could be negative (at most 10 steps)
          tt <- imppepmean - 3 * imppepstd
          kk <- 0
          while (tt < 0 && kk < 10) {
            offset <- .25
            gap <- imppepstd * offset
            imppepstd <- imppepstd * (1 - offset)
            imppepmean <- imppepmean + 3 * gap
            tt <- imppepmean - 3 * imppepstd
            kk <- kk + 1
          }
          imp_tmp <- rnorm(length(imppos), imppepmean, pepstd)
          pr[treatment == tlvls[j]] <- imp_tmp
        }
      }
      proteins[i, ] <- pr
    }

    # number of observed values of each feature in each group; 0 = still missing completely
    xx <- (!is.na(proteins)) %*% model.matrix(~ treatment - 1)
    notblank.idx <- rep(TRUE, nrow(xx))
    for (jj in 1:ncol(xx)) notblank.idx <- notblank.idx & xx[, jj]

    return(list(proteins = proteins, notblank.idx = notblank.idx))
  }

# Plot three trends against the sample number.
# trends: samples in rows, trends in columns. titles: text above each plot. title1: title of the first plot.
plot_three_trends <- function(trends, titles, range.y, title1) {
  for (j in 1:3) {
    trend <- as.numeric(trends[, j])
    plot(c(1:length(trend)), trend, type = "b", ann = F, ylim = range.y)
    mtext(titles[j], cex = 0.7, padj = -0.7, adj = 1)
    abline(h = 0, lty = 3)
    if (j == 1) {
      title(title1, cex.main = 1.2, font.main = 1, col.main = "purple", ylab = NULL)
    }
  }
}

# Plot the three largest trends. svdr: singular value decomposition with the trends in v.
# Returns the variation explained by each trend in percent.
plot.eigentrends <-
  function(svdr, title1) {
    v <- svdr$v
    d <- svdr$d
    ss <- d^2
    Tk <- signif(ss / sum(ss) * 100, 2)

    titles <- paste0("Trend ", 1:3, " (", Tk[1:3], "%)")
    range.y <- range(as.numeric(v[, 1:3]), na.rm = T)
    plot_three_trends(v[, 1:3], titles, range.y, title1)
    return(Tk)
  }

# Plot three trends, starting with trend number pos1 (not checked: pos1 + 3 trends have to exist)
plot.eigentrends.start <-
  function(svdr, title1, pos1 = 1) {
    v <- svdr$v
    d <- svdr$d
    ss <- d^2
    Tk <- signif(ss / sum(ss) * 100, 2)

    # the range of the y axis includes a fourth trend that is not plotted
    titles <- paste0("Trend ", pos1:(pos1 + 3), " (", Tk[pos1:(pos1 + 3)], "%)")
    range.y <- range(as.numeric(v[, pos1:(pos1 + 3)]), na.rm = T)
    plot_three_trends(v[, pos1:(pos1 + 2)], titles, range.y, title1)
    return(Tk)
  }

# Density of the standard normal distribution
phi <-
  function(x) {
    dnorm(x)
  }

# Density of the normal distribution divided by a mixture of my.pi and the cumulative distribution
# (helper for the imputation model)
my.Psi <-
  function(x, my.pi) {
    exp(log(1 - my.pi) + dnorm(x, 0, 1, log = T) - log(my.pi + (1 - my.pi) * pnorm(x, 0, 1)))
  }

# Derivative of my.Psi()
my.Psi.dash <-
  function(x, my.pi) {
    -my.Psi(x, my.pi) * (x + my.Psi(x, my.pi))
  }

# Random numbers from a normal distribution truncated on both sides
rnorm.trunc <-
  function(n, mu, sigma, lo = -Inf, hi = Inf) {
    p.lo <- pnorm(lo, mu, sigma)
    p.hi <- pnorm(hi, mu, sigma)
    u <- runif(n, p.lo, p.hi)
    return(qnorm(u, mu, sigma))
  }
