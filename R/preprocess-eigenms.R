# EigenMS normalization (Karpievitch and others, 2009 and 2014; code adapted from EigenMS)

# EigenMS normalization of a feature table
do_eigenms_norm <-
  function(data_m, classlabels, featselmethod = NA, feature_id_vector = NA, pairedanalysis = FALSE) {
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
    edata <- data_m
    edata <- as.matrix(edata)

    set.seed(123)

    if (!is_missing(feature_id_vector)) {
      ints_eig1 <- eig_norm1(m = edata, treatment = treatment_vec, prot.info = cbind(paste("ID_", seq(1:nrow(data_m)), sep = ""), feature_id_vector))
    } else {
      ints_eig1 <- eig_norm1(m = edata, treatment = treatment_vec, prot.info = cbind(paste("ID_", seq(1:nrow(data_m)), sep = ""), seq(1:nrow(data_m))))
    }

    set.seed(123)
    data_m <- eig_norm2(rv = ints_eig1)
    data_m <- data_m$norm_m
    return(data_m)
  }

# Step 1: find systematic trends that are not explained by the groups
eig_norm1 <-
  function(m, treatment, prot.info, write_to_file = "", plot.trend = FALSE) {
    if (is.factor(treatment)) {
      n.treatment <- 1
      n.u.treatment <- length(unique(treatment))[1]
    } else {
      n.treatment <- dim(treatment)[2]
      n.u.treatment <- dim(unique(treatment))[1]
    }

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
    nobs <- array(NA, c(nrow(m), length(unique(grp))))
    message("Treatment groups: ", grp)

    for (ii in seq_len(nrow(m))) {
      for (jj in seq_len(length(unique(grp)))) {
        nobs[ii, jj] <- sum(!is.na(m[ii, grp == unique(grp)[jj]]))
      }
    }
    present.min <- apply(nobs, 1, min)
    ii <- present.min == 0
    pmiss <- rbind(m[ii, ])
    rownames(pmiss) <- prot.info[ii, 1]
    present <- prot.info[!(prot.info[, 1] %in% rownames(pmiss)), ]
    pres <- m[!(prot.info[, 1] %in% rownames(pmiss)), ]
    rownames(pres) <- prot.info[
      !(prot.info[, 1] %in% rownames(pmiss)),
      1
    ]
    nobs <- array(NA, nrow(pres))
    numiter <- nrow(pres)
    nobs <- rowSums(!is.na(pres))
    iii <- nobs == ncol(pres)
    complete <- rbind(pres[iii, ])
    if (write_to_file != "") {
      utils::write.table(complete,
        file = write_to_file, append = FALSE,
        quote = FALSE, sep = "\t", eol = "\n", na = "NaN",
        dec = ".", row.names = TRUE, col.names = TRUE, qmethod = c(
          "escape",
          "double"
        )
      )
    }
    if (n.u.treatment > 1) {
      lm.fm <- makeLMFormula(treatment, "TREATS")
      TREATS <- treatment
      TREATS <- data.frame(treatment)
      if (is.factor(treatment)) {
        colnames(TREATS) <- "TREATS"
      } else {
        colnames(TREATS) <- colnames(treatment)
      }
      mod.c <- stats::model.matrix(lm.fm$lm.formula,
        data = TREATS,
        eval(parse(text = lm.fm$lm.params))
      )
      Y.c <- as.matrix(complete)
      formula1 <- paste("t(Y.c)~", as.character(lm.fm$lm.formula)[2],
        sep = ""
      )
      treatment_data <- TREATS
      fit_lmAll <- stats::lm(stats::as.formula(formula1), data = treatment_data)
      TREATS <- treatment
      R.c <- stats::residuals(fit_lmAll)
    } else {
      message("Got 1 treatment grp")
      mod.c <- as.numeric(t(treatment))
      R.c <- t(as.matrix(complete))
      TREATS <- treatment
      treatment_data <- NULL
    }
    R.c_center <- scale(R.c, center = TRUE, scale = FALSE)
    my.svd <- svd(R.c_center)
    temp <- my.svd$u
    my.svd$u <- my.svd$v
    my.svd$v <- temp
    numcompletepep <- dim(complete)[1]

    set.seed(123)
    h.c <- sva.id(complete, n.u.treatment, lm.fm = lm.fm, treatment_data = treatment_data)$n.sv
    message("Number of bias trends automatically detected ", h.c)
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

# Step 2: remove these trends
eig_norm2 <-
  function(rv, plot.trend = FALSE) {
    old_options <- options(warn = -1)
    on.exit(options(old_options), add = TRUE)

    # UNPUT:
    #   rv - return value from the eig_norm1
    #   if user wants to change the number of bias trends that will be eliminated h.c in rv should
    #   be updates to the desired number
    # OUTPUT:
    #   normalized - matrix of normalized abundances with 2 columns of protein and peptdie names
    #   norm_m - matrix of normalized abundances, no extra columns
    #   eigentrends - found in raw data, bias trendsup to h.c
    #   rescrange - rescaling range for the addition of the while noise to avoid overfitting
    #   norm.svd - trends in normalized data, if one wanted to plot at later time.
    #   exPeps - excluded variables - excluded due to exception in fitting a linear model

    m <- rv$pres # yuliya: use pres matrix, as we cannot deal with m anyways, need to narrow it down to 'complete' variables
    treatment <- rv$treatment
    my.svd <- rv$my.svd
    pres <- rv$pres
    n.treatment <- rv$n.treatment
    n.u.treatment <- rv$n.u.treatment
    numFact <- dim(rv$treatment)[2]
    print(paste("Unique number of treatment combinations:", n.u.treatment))
    h.c <- rv$h.c
    present <- rv$present
    toplot1 <- rv$toplot1
    # vector of indicators of variables that threw exeptions
    exPeps <- vector(mode = "numeric", length = nrow(pres))

    print("Normalizing...")
    treatment <- data.frame(treatment) # does this need to be done?
    if (n.u.treatment > 1) {
      lm.fm <- makeLMFormula(treatment, "ftemp")
      mtmp <- model.matrix(lm.fm$lm.formula, data = treatment, eval(parse(text = lm.fm$lm.params)))
    } else { # have 1 treatment group
      mtmp <- treatment
    }

    # above needed to know how many values will get back for some matrices
    # create some variables:
    betahat <- matrix(NA, nrow = dim(mtmp)[2], ncol = nrow(pres))
    newR <- array(NA, c(nrow(pres), ncol(pres)))
    norm_m <- array(NA, c(nrow(pres), ncol(pres)))
    numsamp <- dim(pres)[2]
    numpep <- dim(pres)[1]
    betahat_n <- matrix(NA, nrow = dim(mtmp)[2], ncol = nrow(pres))
    rm(mtmp)

    V0 <- my.svd$v[, 1:h.c, drop = F] # residual eigenvariables

    if (n.u.treatment == 1) { # got 1 treatment group
      for (ii in 1:nrow(pres)) {
        if (ii %% 250 == 0) {
          print(paste("Processing variable ", ii))
        }
        pep <- pres[ii, ]
        pos <- !is.na(pep)
        peptemp <- as.matrix(pep[pos]) # take only the observed values
        resm <- rep(NA, numsamp)
        resm[pos] <- as.numeric(pep[pos])
        bias <- array(NA, numsamp)
        bias[pos] <- resm[pos] %*% V0[pos, ] %*% t(V0[pos, ])
        norm_m[ii, ] <- as.numeric(pep - bias)
      }
    } else { # got 2+ treatment groups
      for (ii in 1:nrow(pres)) {
        if (ii %% 100 == 0) {
          print(paste("Processing variable ", ii))
        }
        pep <- pres[ii, ]

        pos <- !is.na(pep)
        peptemp <- as.matrix(pep[pos]) # take only the observed values, may not be needed in R? but this works

        ftemp <- treatment[pos, ]
        ftemp <- data.frame(ftemp)
        #### use try, not entirely sure if need for modt, need it for solve lm?!
        lm.fm <- makeLMFormula(ftemp, "ftemp") # using general function that can accomodate for 1+ number of factors
        modt <- try(model.matrix(lm.fm$lm.formula, data = ftemp, eval(parse(text = lm.fm$lm.params))), silent = TRUE)

        if (!inherits(modt, "try-error")) { # do nothing if could not make model matrix
          # if we are able to solve this, we are able to estimate bias
          bhat <- try(solve(t(modt) %*% modt) %*% t(modt) %*% peptemp)
          if (!inherits(bhat, "try-error")) {
            betahat[, ii] <- bhat
            ceffects <- modt %*% bhat # these are the group effects, from estimated coefficients betahat

            resm <- rep(NA, numsamp) # really a vector only, not m
            resm[pos] <- as.numeric(pep[pos] - ceffects)
            bias <- array(NA, numsamp)
            bias[pos] <- resm[pos] %*% V0[pos, ] %*% t(V0[pos, ])
            norm_m[ii, ] <- as.numeric(pep - bias)

            # yuliya:  but newR should be computed on Normalized data
            resm_n <- rep(NA, numsamp)
            bhat_n <- solve(t(modt) %*% modt) %*% t(modt) %*% norm_m[ii, pos]
            betahat_n[, ii] <- bhat_n
            ceffects_n <- modt %*% bhat_n
            resm_n[pos] <- norm_m[ii, pos] - ceffects
            newR[ii, ] <- resm_n
          } else {
            print(paste("got exception 2 at variable:", ii, "should not get here..."))
            exPeps[ii] <- 2 # should not get 2 here ever...
          }
        } else {
          print(paste("got exception at variable:", ii))
          exPeps[ii] <- 1 # keep track of variables that threw exeptions, check why...
        }
      }
    }

    # rescaling has been eliminated form the code after discussion that bias
    # adds variation and we remove it, so no need to rescale after as we removed what was introduced
    y_rescaled <- norm_m # for 1 group normalization only, we do not rescale
    # add column names to y-rescaled, now X1, X2,...
    colnames(y_rescaled) <- colnames(pres) # these have same number of cols
    rownames(y_rescaled) <- rownames(pres)
    y_resc <- data.frame(present, y_rescaled)
    rownames(y_resc) <- rownames(pres)
    final <- y_resc # row names are assumed to be UNIQUE, variable IDs are unique

    # rows with all observations present
    complete_all <- y_rescaled[rowSums(is.na(y_rescaled)) == 0, , drop = F]

    par(mfcol = c(3, 2))
    par(mar = c(2, 2, 2, 2))
    # center each variable around zero (subtract its mean across samples)
    # note: we are not changing matrix itself, only centerig what we pass to svd
    complete_all_center <- t(scale(t(complete_all), center = TRUE, scale = FALSE))
    toplot3 <- svd(complete_all_center)

    if (plot.trend == TRUE) {
      plot.eigentrends(toplot1, "Raw Data")
      plot.eigentrends(toplot3, "Normalized Data")
    }
    colnames(V0) <- paste("Trend", 1:ncol(V0), sep = "_")

    maxrange <- NULL
    return(list(
      normalized = final, norm_m = y_rescaled, eigentrends = V0, rescrange = maxrange,
      norm.svd = toplot3, exPeps = exPeps
    ))
  }

# Number of significant trends (permutation test)
sva.id <-
  function(dat, n.u.treatment, lm.fm, treatment_data = NULL, B = 500, sv.sig = 0.05) {
    n <- ncol(dat)
    ncomp <- n.u.treatment
    # should be true for either case and can be used later

    if (ncomp > 1) {
      formula1 <- paste("t(dat)~", as.character(lm.fm$lm.formula)[2], sep = "")
      fit_lmAll <- stats::lm(stats::as.formula(formula1), data = treatment_data)
      res <- t(stats::residuals(fit_lmAll))
    } else {
      res <- dat
    }
    # center each peptide around zero (subtract its mean across samples)
    res_center <- t(scale(t(res), center = TRUE, scale = FALSE))

    uu <- svd(t(res_center)) # NEED a WRAPPER for t(). the diag is min(n, m)
    temp <- uu$u
    uu$u <- uu$v
    uu$v <- temp

    s0 <- uu$d
    s0 <- s0^2
    dstat <- s0 / sum(s0)
    ndf <- length(dstat)
    dstat0 <- matrix(0, nrow = B, ncol = ndf) # num samples

    # Bootstrap procedure determines the number of significant eigertrends...
    for (ii in seq_len(B)) {
      res0 <- t(apply(res, 1, sample, replace = FALSE))
      # center each peptide around zero (subtract its mean across samples)
      # note: not changing matrix itself, only centerig what we pass to svd
      res0_center <- t(scale(t(res0), center = TRUE, scale = FALSE))
      uu0 <- svd(res0_center)
      temp <- uu0$u # why did tom do this??
      uu0$u <- uu0$v
      uu0$v <- temp

      ss0 <- uu0$d # no need for diag....
      ss0 <- ss0^2
      dstat0[ii, ] <- ss0 / sum(ss0) # Tk0 in Matlab
    }

    # yuliya: check p-values here, Tom had mean value...
    psv <- rep(1, n)
    for (ii in seq_len(ndf)) {
      # should this be compared to a mean? ie dstat0[ii,] ?
      posGreater <- dstat0[, ii] > dstat[ii]
      psv[ii] <- sum(posGreater) / B
    }

    # p-values for trends have to be in the monotonically increasing order,
    # set equal to previous one if not the case
    for (ii in 2:ndf) {
      if (psv[(ii - 1)] > psv[ii]) {
        psv[ii] <- psv[(ii - 1)]
      }
    }
    nsv <- sum(psv <= sv.sig)
    return(list(n.sv = nsv, p.sv = psv))
  }

# Linear model formula for the groups
makeLMFormula <-
  function(eff, var_name = "") {
    # eff - effects used in contrasts
    # var_name - for singe factor use var-name that is passed in as variable names, otherwise it has no colnmae
    #           only used for a single factor
    if (is.factor(eff)) {
      ndims <- 1
      cols1 <- var_name # ftemp in EigenMS
    } else {
      ndims <- dim(eff)[2]
      cols1 <- colnames(eff)
    }
    lhs <- cols1[1]
    lm.fm <- NULL
    # check if can have a list if only have 1 factor...

    params <- paste("contrasts=list(", cols1[1], "=contr.sum", sep = )

    if (ndims > 1) { # removed ndims[2] here, now ndims holds only 1 dimention...
      for (ii in 2:length(cols1))
      {
        lhs <- paste(lhs, "+", cols1[ii])
        params <- paste(params, ",", cols1[ii], "=contr.sum", sep = "")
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
        fs <- paste(unlist(lapply(as.data.frame(t(t(combn(factors, 2))), stringsAsFactors = F), paste, collapse = "*")), collapse = " + ")
      }
    }
    return(fs)
  }

# Matrix product that ignores missing values
mmul <-
  function(A, B) {
    # multiply square matrix by rectangle with NA's (???)
    X <- A
    Y <- B
    X[is.na(A)] <- Y[is.na(B)] <- 0
    R <- X %*% Y
    R[is.na(B)] <- NA
    R
  }

# Impute features that are missing completely in one group
imp_elim_proteins <-
  function(nosib.miss, treatment) {
    # Impute 1 variable proteins with 1 grp completely missing
    # INPUT: proteins - 1 variable proteins with 1 grp missing completely (NaNs)
    #        grps - grouping information for observations, can be 2+ grps here,
    #               but not sure what to do with more then 2 groups if 2+ gs are
    #               missing completely. So only 1 grp is completely missing.
    # OUTPUT: prs - imputed proteins, same size as proteins parameter
    tlvls <- unique(treatment)
    proteins <- nosib.miss
    ng <- length(unique(treatment))
    for (i in 1:nrow(proteins)) {
      pr <- as.vector(proteins[i, ])
      # % find number of missing values in ALL groups
      miss <- array(NA, c(1, ng))
      for (j in 1:ng) miss[j] <- sum(is.na(pr[treatment == unique(treatment)[j]]))
      pos <- miss == min(miss) # Tom 092510
      present_groups <- pr[treatment == unique(treatment)[pos]]

      # compute mean and stdev from one of the present groups, make sure no NaNs are used
      pospres <- !is.na(present_groups)
      presvals <- present_groups[pospres]
      pepmean <- mean(presvals)
      pepstd <- sd(presvals)
      if (is_missing(pepstd)) next

      # % imputing only COMPLETELY missing variables here
      for (j in 1:ng) {
        if (!pos[j]) { # % imute only the ones not at pos complete
          imppos <- is.na(pr[treatment == tlvls[j]]) # % should be all in this group, but double check
          imppepmean <- pepmean - 6 * pepstd
          imppepstd <- pepstd
          tt <- imppepmean - 3 * imppepstd
          kk <- 0
          while (tt < 0 && kk < 10) { # added kk counter - tom 092510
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

    # tom - this routine gives some nearly-blank rows
    # to avoid singularities, i'm going to scan this to see which protein rows
    # have all blanks in one row and remove them
    xx <- (!is.na(proteins)) %*% model.matrix(~ treatment - 1)
    notblank.idx <- rep(TRUE, nrow(xx))
    for (jj in 1:ncol(xx)) notblank.idx <- notblank.idx & xx[, jj]

    return(list(proteins = proteins, notblank.idx = notblank.idx))
  }

# Plot the largest trends
plot.eigentrends <-
  function(svdr, title1) {
    v <- svdr$v
    d <- svdr$d
    ss <- d^2
    Tk <- signif(ss / sum(ss) * 100, 2)

    titles <- paste("Trend ", 1:3, " (", Tk[1:3], "%)", sep = "")
    do.text <- function(j) mtext(titles[j], cex = 0.7, padj = -0.7, adj = 1)
    range.y <- range(as.numeric(v[, 1:3]), na.rm = T)

    toplot1_1 <- as.numeric(v[, 1])
    toplot1_2 <- as.numeric(v[, 2])
    toplot1_3 <- as.numeric(v[, 3])

    plot(c(1:length(toplot1_1)), toplot1_1, type = "b", ann = F, ylim = range.y)
    do.text(1)
    abline(h = 0, lty = 3)
    title(title1, cex.main = 1.2, font.main = 1, col.main = "purple", ylab = NULL)
    plot(c(1:length(toplot1_2)), toplot1_2, type = "b", ann = F, ylim = range.y)
    do.text(2)
    abline(h = 0, lty = 3)
    plot(c(1:length(toplot1_3)), toplot1_3, type = "b", ann = F, ylim = range.y)
    do.text(3)
    abline(h = 0, lty = 3)
    return(Tk)
  }

# Plot trends, starting with a chosen one
plot.eigentrends.start <-
  function(svdr, title1, pos1 = 1) {
    # No check for valid range of pos1 is performed!!!
    v <- svdr$v
    d <- svdr$d
    ss <- d^2
    Tk <- signif(ss / sum(ss) * 100, 2)
    titles <- paste("Trend ", pos1:(pos1 + 3), " (", Tk[pos1:(pos1 + 3)], "%)", sep = "")
    do.text <- function(j) mtext(titles[j], cex = 0.7, padj = -0.7, adj = 1)
    range.y <- range(as.numeric(v[, pos1:(pos1 + 3)]), na.rm = T)

    toplot1_1 <- as.numeric(v[, pos1])
    toplot1_2 <- as.numeric(v[, (pos1 + 1)])
    toplot1_3 <- as.numeric(v[, (pos1 + 2)])

    plot(c(1:length(toplot1_1)), toplot1_1, type = "b", ann = F, ylim = range.y)
    do.text(1)
    abline(h = 0, lty = 3)
    title(title1, cex.main = 1.2, font.main = 1, col.main = "purple", ylab = NULL)
    plot(c(1:length(toplot1_2)), toplot1_2, type = "b", ann = F, ylim = range.y)
    do.text(2)
    abline(h = 0, lty = 3)
    plot(c(1:length(toplot1_3)), toplot1_3, type = "b", ann = F, ylim = range.y)
    do.text(3)
    abline(h = 0, lty = 3)
    return(Tk)
  }

# Density of the standard normal distribution
phi <-
  function(x) {
    dnorm(x)
  }

# Helper for the imputation model
my.Psi <-
  function(x, my.pi) {
    # calculates Psi
    exp(log(1 - my.pi) + dnorm(x, 0, 1, log = T) - log(my.pi + (1 - my.pi) * pnorm(x, 0, 1)))
  }

# Derivative of my.Psi()
my.Psi.dash <-
  function(x, my.pi) {
    # calculates the derivative of Psi
    -my.Psi(x, my.pi) * (x + my.Psi(x, my.pi))
  }

# Random numbers from a normal distribution truncated on both sides
rnorm.trunc <-
  function(n, mu, sigma, lo = -Inf, hi = Inf) {
    # Calculates truncated noraml
    p.lo <- pnorm(lo, mu, sigma)
    p.hi <- pnorm(hi, mu, sigma)
    u <- runif(n, p.lo, p.hi)
    return(qnorm(u, mu, sigma))
  }
