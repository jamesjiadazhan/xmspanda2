# Tests and linear models for one feature; the callers apply them to all features

# Recode a two-class outcome: first level = 0, second level = 1
recode_two_classes <- function(x) {
  labels_1 <- levels(as.factor(x))
  x <- replace(x, which(x == labels_1[1]), 0)
  replace(x, which(x == labels_1[2]), 1)
}

# Coefficient table of a model with robust standard errors, z-tests and 95% confidence limits
robust_coefficients <- function(model, vcovHC.type) {
  std.err <- sqrt(diag(robust_vcov(model, vcovHC.type)))
  cbind(
    Estimate = coef(model), "Robust SE" = std.err, "z value" = coef(model) / std.err,
    "Pr(>|z|)" = 2 * pnorm(abs(coef(model) / std.err), lower.tail = FALSE),
    LL = coef(model) - 1.96 * std.err,
    UL = coef(model) + 1.96 * std.err
  )
}

# Linear mixed model with correlated errors within the subjects (column subject_inf of dataA).
# modeltype: ".RI" = random intercept, ".RIRS" = random intercept and random slope;
# "lme" or "nlme" is the function of the package nlme that fits the model.
# random_slope: formula of the random effects for the ".RIRS" models
fit_mixed_model <- function(fixed, random_slope, dataA, modeltype) {
  random <- if (modeltype %in% c("lme.RIRS", "nlme.RIRS")) random_slope else ~ 1 | subject_inf

  # res does not exist for other model types, so that they stop with an error
  if (modeltype %in% c("lme.RI", "lme.RIRS")) {
    res <- lme(fixed,
      random = random, data = dataA, control = lmeControl(opt = "optim"),
      correlation = corCompSymm(form = ~ 1 | subject_inf)
    )
  } else if (modeltype %in% c("nlme.RI", "nlme.RIRS")) {
    res <- nlme(fixed,
      random = random, data = dataA, control = lmeControl(opt = "optim"),
      correlation = corCompSymm(form = ~ 1 | subject_inf)
    )
  }
  res
}

# Linear, logistic or Poisson regression, optionally with robust standard errors.
# dataA: column 1 = Response (the feature), column 2 = outcome, other columns = covariates.
# Linear regression: the feature is the response. Logistic and Poisson regression: the outcome is
# the response and the feature is a predictor.
# Returns p-values, estimates, test statistics, standard errors, adjusted R2 and confidence limits
# of all coefficients except the intercept.
diffexplmreg <-
  function(dataA, logistic_reg = FALSE, poisson_reg = FALSE, robust.estimate = FALSE, vcovHC.type = "HC3") {
    dataA <- as.data.frame(dataA)
    cnames1 <- colnames(dataA)
    cnames1[2] <- "Class"
    colnames(dataA) <- cnames1

    # ---- Fit the model ----
    if (logistic_reg == TRUE) {
      dataA$Class <- recode_two_classes(dataA$Class)
      a1 <- glm(dataA$Class ~ ., family = binomial(logit), data = dataA)
    } else if (poisson_reg == TRUE) {
      dataA$Class <- as.numeric(dataA$Class)
      a1 <- glm(dataA$Class ~ ., family = poisson(log), data = dataA)
    } else {
      dataA$Class <- as.numeric(dataA$Class)
      a1 <- lm(dataA$Response ~ ., data = dataA)
    }
    s1 <- summary(a1)

    if (logistic_reg == FALSE) {
      r2 <- s1$adj.r.squared
    } else {
      r2 <- NA
    }

    # ---- Coefficient table ----
    # columns: estimate, standard error, test statistic, p-value
    if (robust.estimate == FALSE) {
      s1 <- s1$coefficients
    } else {
      s1 <- robust_coefficients(a1, vcovHC.type)
    }

    if (nrow(s1) > 1) {
      # remove the intercept; a single remaining row becomes a vector and has to be a table again
      s1 <- s1[-c(1), ]
      if (dim(dataA)[2] < 3) {
        s1 <- t(s1)
      }

      # 95% confidence limits
      confint_lower <- s1[, 1] - (1.96 * s1[, 2])
      confint_upper <- s1[, 1] + (1.96 * s1[, 2])

      return(list(
        "mainpvalues" = s1[, 4], "estimates" = s1[, 1], "statistic" = s1[, 3], "stderr" = s1[, 2],
        "r2" = r2, "confint" = c(confint_lower, confint_upper)
      ))
    } else {
      # only the intercept could be estimated
      return(list(
        "mainpvalues" = NA, "estimates" = NA, "statistic" = NA, "stderr" = NA,
        "r2" = r2, "confint" = c(NA, NA)
      ))
    }
  }

# Linear mixed model for a numeric outcome (Factor1) and repeated measures.
# covar.matrix: optional covariates. modeltype: see fit_mixed_model().
# Returns p-value, estimate, standard error and t-value of the outcome, or NA if the model with
# random slopes cannot be fitted.
diffexplmregrepeat <-
  function(dataA, subject_inf, modeltype = "lme.RIRS", covar.matrix = NA) {
    dataA <- as.data.frame(dataA)
    dataA <- cbind(dataA, subject_inf)

    if (!is_missing(covar.matrix)) {
      fixed <- as.numeric(Response) ~ as.numeric(Factor1) + covar.matrix
    } else {
      fixed <- as.numeric(Response) ~ as.numeric(Factor1)
    }
    random_slope <- ~ 1 + Factor1 | subject_inf

    # models with random slopes often do not converge: no error in this case
    if (modeltype %in% c("lme.RIRS", "nlme.RIRS")) {
      res <- try(fit_mixed_model(fixed, random_slope, dataA, modeltype), silent = TRUE)
    } else {
      res <- fit_mixed_model(fixed, random_slope, dataA, modeltype)
    }

    if (is(res, "try-error")) {
      return(NA)
    } else {
      # row 2 = Factor1 (row 1 is the intercept)
      s1 <- summary(res)
      s2 <- s1$tTable[2, c("p-value", "Value", "Std.Error", "t-value")]
      return(s2)
    }
  }

# Logistic regression with Factor1 as the response and all other columns as predictors.
# Returns p-values, estimates, z statistics, standard errors and 95% confidence limits.
diffexplogitreg <-
  function(dataA) {
    dataA <- as.data.frame(dataA)

    # code the two classes as 0 and 1
    labels_1 <- labels(as.factor(dataA$Factor1))
    dataA$Factor1 <- replace(dataA$Factor1, which(dataA$Factor1 == labels_1[1]), 0)
    dataA$Factor1 <- replace(dataA$Factor1, which(dataA$Factor1 == labels_1[2]), 1)

    a1 <- glm(dataA$Factor1 ~ ., family = binomial(logit), data = dataA)

    # the profile confidence limits are not used; the call stops with an error if they cannot be calculated
    confint(a1, level = 0.95)

    # coefficients without the intercept
    s1 <- summary(a1)$coefficients
    s1 <- s1[-c(1), ]

    confint_lower <- s1[, 1] - (1.96 * s1[, 2])
    confint_upper <- s1[, 1] + (1.96 * s1[, 2])

    return(list(
      "mainpvalues" = s1[, 4], "estimates" = s1[, 1], "zstat" = s1[, 3], "stderr" = s1[, 2],
      "confint" = c(confint_lower, confint_upper)
    ))
  }

# Linear, logistic or Poisson regression. In spite of its name, this function does not fit a Cox model.
# It is similar to diffexplmreg(), but always uses robust standard errors for the Poisson regression.
diffexpcoxph <-
  function(dataA, logistic_reg = FALSE, poisson_reg = FALSE, vcovHC.type = "HC3") {
    dataA <- as.data.frame(dataA)

    # the outcome is in column 2
    if (logistic_reg == TRUE || poisson_reg == TRUE) {
      cnames1 <- colnames(dataA)
      cnames1[2] <- "Class"
      colnames(dataA) <- cnames1
    }

    # ---- Fit the model ----
    if (logistic_reg == TRUE) {
      dataA$Class <- recode_two_classes(dataA$Class)
      a1 <- glm(dataA$Class ~ ., family = binomial(logit), data = dataA)
    } else if (poisson_reg == TRUE) {
      dataA$Class <- as.numeric(dataA$Class)
      a1 <- glm(dataA$Class ~ ., family = poisson(log), data = dataA)
    } else {
      a1 <- lm(dataA$Response ~ ., data = dataA)
    }
    s1 <- summary(a1)

    if (logistic_reg == FALSE) {
      r2 <- s1$adj.r.squared
    } else {
      r2 <- NA
    }

    # ---- Coefficient table ----
    # columns: estimate, standard error, test statistic, p-value
    if (poisson_reg == FALSE) {
      s1 <- s1$coefficients
    } else {
      s1 <- robust_coefficients(a1, vcovHC.type)
    }

    # remove the intercept; a single remaining row becomes a vector and has to be a table again
    s1 <- s1[-c(1), ]
    if (dim(dataA)[2] < 3) {
      s1 <- t(s1)
    }

    # 95% confidence limits
    confint_lower <- s1[, 1] - (1.96 * s1[, 2])
    confint_upper <- s1[, 1] + (1.96 * s1[, 2])

    return(list(
      "mainpvalues" = s1[, 4], "estimates" = s1[, 1], "statistic" = s1[, 3], "stderr" = s1[, 2],
      "r2" = r2, "confint" = c(confint_lower, confint_upper)
    ))
  }

# One-way ANOVA of Response with Tukey post-hoc tests for all pairs of groups (Factor1).
# Returns the p-values of the ANOVA and of the pairs.
diffexponewayanova <-
  function(dataA, covar.matrix = NA) {
    dataA <- as.data.frame(dataA)

    a1 <- aov(dataA$Response ~ ., data = dataA)

    posthoc <- TukeyHSD(x = a1, conf.level = 0.95)
    anova_res <- anova(a1)

    # p-values without the row of the residuals
    num_rows <- dim(anova_res)
    pvalues_factors <- data.frame(t(anova_res["Pr(>F)"][-c(num_rows), ]))

    return(list("mainpvalues" = pvalues_factors, "posthocfactor1" = posthoc$Factor1[, 4]))
  }

# Two-way ANOVA of Response (Factor1, Factor2 and their interaction) with Tukey post-hoc tests.
# Returns the p-values of the ANOVA, the p-values of all pairs of groups and a plot of the
# differences to the reference groups.
diffexplmtwowayanova <-
  function(dataA, covar.matrix = NA, plot.tukeyhsd = FALSE, var.name = NA) {
    dataA <- as.data.frame(dataA)

    dataA$Factor1 <- as.factor(dataA$Factor1)
    dataA$Factor2 <- as.factor(dataA$Factor2)

    # reference group of the interaction: the group of the first sample
    ref_group <- dataA$Factor1:dataA$Factor2
    ref_group <- ref_group[1]

    res <- aov(as.numeric(Response) ~ (Factor1) + (Factor2) + (Factor1) * (Factor2), data = dataA)
    anova_res <- anova(res)

    # post-hoc comparisons: Tukey honestly significant differences (HSD)
    posthoc <- TukeyHSD(x = res, conf.level = 0.95)

    # ---- Plot of the differences ----

    # rows of a post-hoc table that compare a group with the reference group
    versus_reference <- function(tab, reference) {
      tab[grep(rownames(tab), pattern = paste0("-", reference, "$")), ]
    }
    p1 <- posthoc
    p1$`Factor1` <- versus_reference(p1$`Factor1`, levels(dataA$Factor1)[1])
    p1$`Factor2` <- versus_reference(p1$`Factor2`, levels(dataA$Factor2)[1])
    p1$`Factor1:Factor2` <- versus_reference(p1$`Factor1:Factor2`, ref_group)

    ref_groups <- paste0(
      "Differences in mean levels \ncompared to the reference group: ",
      c(levels(dataA$Factor1)[1], levels(dataA$Factor2)[1], levels(dataA$Factor1:dataA$Factor2)[1])
    )
    plot_res <- try(
      plotTukeyHSD1(tukey.res = p1, x.axis.label = "", y.axis.label = ref_groups, var.name = var.name),
      silent = TRUE
    )

    # ---- Tables of p-values ----

    # ANOVA: one column per term, without the residuals
    num_rows <- dim(anova_res)[1]

    pvalues_factors <- data.frame(t(anova_res["Pr(>F)"][-c(num_rows), ]))

    names(pvalues_factors) <- rownames(anova_res)[-c(num_rows)]

    # post-hoc tests: one column per pair of groups
    interact_res <- t(c(posthoc$Factor1[, 4], posthoc$Factor2[, 4], posthoc$"Factor1:Factor2"[, 4]))

    colnames(interact_res) <- c(rownames(posthoc$Factor1), rownames(posthoc$Factor2), rownames(posthoc$"Factor1:Factor2"))

    return(list("mainpvalues" = pvalues_factors, "posthoc" = interact_res, "plot.tukeyhsd" = plot_res))
  }

# One-way ANOVA for repeated measures (mixed model with the fixed effect Factor1).
# analysismode = "regression" uses Factor1 as a number and has no post-hoc tests.
# modeltype: "lme.RI", "lme.RIRS", "nlme.RI" or "nlme.RIRS", see fit_mixed_model().
# Returns the p-value of Factor1 and the p-values of all pairs of groups.
diffexplmonewayanovarepeat <-
  function(dataA, subject_inf, analysismode = "classification", modeltype = "RIRS", covar.matrix = NA) {
    dataA <- as.data.frame(dataA)

    if (analysismode == "classification") {
      dataA$Factor1 <- as.factor(dataA$Factor1)
    }

    dataA <- cbind(dataA, subject_inf)

    fixed <- as.numeric(Response) ~ Factor1
    random_slope <- ~ 1 + Factor1 | subject_inf

    # models with random slopes often do not converge: no error in this case
    if (modeltype %in% c("lme.RIRS", "nlme.RIRS")) {
      res <- try(fit_mixed_model(fixed, random_slope, dataA, modeltype), silent = TRUE)
    } else {
      res <- fit_mixed_model(fixed, random_slope, dataA, modeltype)
    }

    if (is(res, "try-error")) {
      return(list("mainpvalues" = NA, "posthoc" = NA))
    } else {
      anova_res <- anova(res)

      # p-value without the row of the intercept
      pvalues_factors <- data.frame(t(anova_res["p-value"][-c(1), ]))

      if (analysismode == "classification") {
        # estimated marginal means for the post-hoc comparisons
        posthoc_pvalues <- pairwise_lme_pvalues(res, dataA, "Factor1")

        return(list("mainpvalues" = pvalues_factors, "posthoc" = posthoc_pvalues))
      } else {
        return(list("mainpvalues" = pvalues_factors))
      }
    }
  }

# Two-way ANOVA for repeated measures (mixed model with Factor1, Factor2 and their interaction).
# The random slope is for Factor2. modeltype: see fit_mixed_model().
# Returns the p-values of the three terms and of all pairs of groups.
diffexplmtwowayanovarepeat <-
  function(dataA, subject_inf, modeltype = "lme.RIRS", covar.matrix = NA) {
    dataA <- as.data.frame(dataA)

    dataA$Factor1 <- as.factor(dataA$Factor1)
    dataA$Factor2 <- as.factor(dataA$Factor2)

    subject_inf <- as.vector(subject_inf)
    dataA <- cbind(dataA, subject_inf)

    # unlike in the one-way ANOVA, a model that does not converge is an error
    res <- fit_mixed_model(
      fixed = as.numeric(Response) ~ Factor1 + Factor2 + Factor1 * Factor2,
      random_slope = ~ 1 + Factor2 | subject_inf, dataA = dataA, modeltype = modeltype
    )

    if (is(res, "try-error")) {
      return(list("mainpvalues" = NA, "posthoc" = NA))
    } else {
      anova_res <- anova(res)

      # estimated marginal means for the post-hoc comparisons
      posthoc_pvalues <- pairwise_lme_pvalues(res, dataA, c("Factor1", "Factor2"))

      # p-values without the row of the intercept
      pvalues_factors <- data.frame(t(anova_res["p-value"][-c(1), ]))

      names(pvalues_factors) <- rownames(anova_res)[-c(1)]

      return(list("mainpvalues" = pvalues_factors, "posthoc" = posthoc_pvalues))
    }
  }

# Linear or logistic regression for all features.
# X: feature table with mz and time in columns 1 and 2. Y: outcome (column 1) and covariates.
# Writes the tables <lmreg or logitreg>results.allfeatures.txt and ...results.selectedfeatures.txt.
# Returns the table of all features, the selected features (adjusted p-value < fdrthresh and
# p-value < pvalue.thresh) and their row numbers.
runlmreg <-
  function(X, Y, fdrmethod = "BH", fdrthresh = 0.05, pvalue.thresh = 0.05, logistic_reg = FALSE,
           poisson_reg = FALSE, robust.estimate = FALSE) {
    old_options <- options(warn = -1)
    on.exit(options(old_options), add = TRUE)

    data_m_fc <- X[, -c(1:2)]
    classlabels_response_mat <- Y
    data_m_fc_withfeats <- X
    rm(X)

    # the argument poisson_reg is not used
    poisson_reg <- FALSE

    # beginning of the names of the output files
    if (logistic_reg == FALSE) {
      fileheader <- "lmreg"
    } else {
      fileheader <- "logitreg"
    }

    # ---- Fit one model per feature ----

    res1 <- apply(data_m_fc, 1, function(x) {
      xvec <- x

      # column 1 = intensities of the feature, other columns = outcome and covariates
      data_mat_anova <- cbind(xvec, classlabels_response_mat)
      cnames <- colnames(data_mat_anova)
      cnames[1] <- "Response"
      colnames(data_mat_anova) <- cnames

      anova_res <- diffexplmreg(
        dataA = data_mat_anova, logistic_reg = logistic_reg, poisson_reg = poisson_reg,
        robust.estimate = robust.estimate
      )

      return(anova_res)
    })

    # ---- Table with the results of all features ----

    # one row per feature: p-values, estimates, standard errors and test statistics of all variables
    all_inf_mat <- lapply(1:length(res1), function(i) {
      cur_pvals <- t(res1[[i]]$mainpvalues)
      cur_est <- t(res1[[i]]$estimates)
      cur_stderr <- t(res1[[i]]$stderr)
      cur_tstat <- t(res1[[i]]$statistic)
      cur_res <- cbind(cur_pvals, cur_est, cur_stderr, cur_tstat)

      return(cur_res)
    })
    all_inf_mat <- do.call(rbind, all_inf_mat)

    # p-values of the outcome; 1 if the model could not be fitted
    pvalues <- all_inf_mat[, 1]
    pvalues <- replace(pvalues, which(is.na(pvalues)), 1)
    all_inf_mat[, 1] <- pvalues

    # names of the variables, taken from the first model
    cur_pvals <- t(res1[[1]]$mainpvalues)
    cnames_1 <- c(
      paste0("P.value_", colnames(cur_pvals)), paste0("Estimate_", colnames(cur_pvals)),
      paste0("StdError_var_", colnames(cur_pvals)), paste0("t-statistic_", colnames(cur_pvals))
    )

    data_allinf_withfeats <- cbind(all_inf_mat, data_m_fc_withfeats)
    colnames(data_allinf_withfeats) <- c(cnames_1, colnames(data_m_fc_withfeats))

    # ---- Adjust the p-values and select features ----

    fdr_adjust_pvalue <- adjust_pvalues(pvalues, fdrmethod)
    pvalues <- as.data.frame(pvalues)
    sel.diffdrthresh <- fdr_adjust_pvalue < fdrthresh & pvalues < pvalue.thresh

    # new order of the columns: p-values, adjusted p-values, other statistics, feature table
    pval_columns <- grep(colnames(data_allinf_withfeats), pattern = "P.value")
    fdr_adjusted_pvalue <- get_fdr_adjusted_pvalue(data_matrix = data_allinf_withfeats, fdrmethod = fdrmethod)
    data_allinf_withfeats <- cbind(
      data_allinf_withfeats[, pval_columns], fdr_adjusted_pvalue,
      data_allinf_withfeats[, -c(pval_columns)]
    )

    # ---- Write the tables ----

    filename <- paste0(fileheader, "results.allfeatures.txt")
    write.table(data_allinf_withfeats, file = filename, sep = "\t", row.names = FALSE)

    filename <- paste0(fileheader, "results.selectedfeatures.txt")
    data_select_withfeats <- data_allinf_withfeats[sel.diffdrthresh, ]
    write.table(data_select_withfeats, file = filename, sep = "\t", row.names = FALSE)

    # new column names; the name of the variable is only added if there are several variables
    classlabels_response_mat <- as.data.frame(classlabels_response_mat)
    class_column_names <- colnames(classlabels_response_mat)

    if (ncol(classlabels_response_mat) > 1) {
      cnames_1 <- c(
        paste0("FDR.adjusted.P.value_", class_column_names), paste0("P.value_", class_column_names),
        paste0("Estimate_", class_column_names), paste0("StdError_", class_column_names),
        paste0("t-statistic_", class_column_names)
      )
    } else {
      cnames_1 <- c("FDR.adjusted.P.value", "P.value", "Estimate", "StdError", "t-statistic")
    }
    colnames(data_allinf_withfeats) <- as.character(c(cnames_1, colnames(data_m_fc_withfeats)))

    # this replaces the file with the selected features by the table of all features
    write.table(data_allinf_withfeats, file = filename, sep = "\t", row.names = FALSE)

    # row numbers of the selected features, sorted by column 2
    sel.diffdrthresh <- which(sel.diffdrthresh == TRUE)
    sel.diffdrthresh <- sel.diffdrthresh[order(data_allinf_withfeats[sel.diffdrthresh, 2])]

    return(list(
      "all" = data_allinf_withfeats, "selected" = data_select_withfeats,
      "selected.index" = sel.diffdrthresh
    ))
  }

# Logistic regression for all features, see runlmreg()
runlogitreg <-
  function(X, Y, fdrmethod = "BH", fdrthresh = 0.05, pvalue.thresh = 0.05, robust.estimate = FALSE) {
    old_options <- options(warn = -1)
    on.exit(options(old_options), add = TRUE)

    res <- runlmreg(
      X = X, Y = Y, fdrmethod = fdrmethod, fdrthresh = fdrthresh, pvalue.thresh = pvalue.thresh,
      logistic_reg = TRUE, robust.estimate = robust.estimate
    )
    return(res)
  }

# Diagnostic plots of a model: residuals and observed values against the fitted values, and a normal
# Q-Q plot of the residuals
check_model <-
  function(model.fit, dependent.var) {
    residuals <- resid(model.fit)
    plot(fitted(model.fit), residuals)
    abline(0, 0)

    plot(fitted(model.fit), dependent.var)

    qqnorm(residuals)
    qqline(residuals)
  }

# One and two sample z-test with known standard deviations (sigma.x, sigma.y).
# Returns an object of the class htest, like t.test().
z.test <-
  function(x, y = NULL, alternative = "two.sided", mu = 0, sigma.x = NULL,
           sigma.y = NULL, conf.level = 0.95) {
    # ---- Check the arguments ----
    choices <- c("two.sided", "greater", "less")
    alt <- pmatch(alternative, choices)
    alternative <- choices[alt]
    if (length(alternative) > 1 || is_missing(alternative)) {
      stop("alternative must be one \"greater\", \"less\", \"two.sided\"")
    }
    if (!missing(mu) && (length(mu) != 1 || is_missing(mu))) {
      stop("mu must be a single number")
    }
    if (is.null(sigma.x) && !is.null(x) && is.null(y)) {
      stop("You must enter the value for sigma.x")
    }
    if (!is.null(y) && is.null(sigma.y) || is.null(sigma.x)) {
      stop("You must enter values for both sigma.x and sigma.y")
    }
    if (!missing(conf.level) &&
      (length(conf.level) != 1 || is_missing(conf.level) || conf.level < 0 || conf.level > 1)) {
      stop("conf.level must be a number between 0 and 1")
    }
    # names of the data for the printed result
    if (!is.null(y)) {
      dname <- paste(deparse(substitute(x)), "and", paste(deparse(substitute(y))))
    } else {
      dname <- deparse(substitute(x))
    }

    # ---- Test statistic ----
    nx <- length(x)
    if (nx <= 2) {
      stop("not enough x observations")
    }
    mx <- mean(x)
    estimate <- mx
    if (is.null(y)) {
      stderr <- sigma.x / sqrt(nx)
      zobs <- (mx - mu) / stderr
      method <- c("One-sample z-Test")
      names(estimate) <- c("mean of x")
    } else {
      ny <- length(y)
      if (ny <= 2) {
        stop("not enough y observations")
      }
      my <- mean(y)
      method <- c("Two-sample z-Test")
      estimate <- c(mx, my)
      names(estimate) <- c("mean of x", "mean of y")
      stderr <- sqrt(((sigma.x^2) / nx) + ((sigma.y^2) / ny))
      zobs <- (mx - my - mu) / stderr
    }

    # ---- P-value and confidence interval ----
    if (alternative == "less") {
      pval <- stats::pnorm(zobs)
      cint <- c(NA, zobs * stderr + qnorm(conf.level) * stderr)
    } else if (alternative == "greater") {
      pval <- 1 - stats::pnorm(zobs)
      cint <- c(
        zobs * stderr - stats::qnorm(conf.level) * stderr,
        NA
      )
    } else {
      pval <- 2 * stats::pnorm(-abs(zobs))
      alpha <- 1 - conf.level
      cint <- c(
        zobs * stderr - stats::qnorm((1 - alpha / 2)) * stderr,
        zobs * stderr + stats::qnorm((1 - alpha / 2)) * stderr
      )
    }
    cint <- cint + mu

    # ---- Result ----
    names(zobs) <- "z"
    if (!is.null(y)) {
      names(mu) <- "difference in means"
    } else {
      names(mu) <- "mean"
    }
    attr(cint, "conf.level") <- conf.level
    rval <- list(
      statistic = zobs, p.value = pval, conf.int = cint,
      estimate = estimate, null.value = mu, alternative = alternative,
      method = method, data.name = dname
    )
    attr(rval, "class") <- "htest"
    return(rval)
  }
