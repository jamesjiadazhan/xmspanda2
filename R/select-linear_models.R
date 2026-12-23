# Tests and linear models for one feature; the callers apply them to all features

# Linear, logistic or Poisson regression, optionally with robust standard errors
diffexplmreg <-
  function(dataA, logistic_reg = FALSE, poisson_reg = FALSE, robust.estimate = FALSE, vcovHC.type = "HC3") {
    dataA <- as.data.frame(dataA)

    if (logistic_reg == TRUE) {
      cnames1 <- colnames(dataA)
      cnames1[2] <- "Class"
      colnames(dataA) <- cnames1

      labels_1 <- levels(as.factor(dataA$Class))

      dataA$Class <- replace(dataA$Class, which(dataA$Class == labels_1[1]), 0)
      dataA$Class <- replace(dataA$Class, which(dataA$Class == labels_1[2]), 1)

      a1 <- glm(dataA$Class ~ ., family = binomial(logit), data = dataA)
    } else {
      if (poisson_reg == TRUE) {
        cnames1 <- colnames(dataA)
        cnames1[2] <- "Class"
        colnames(dataA) <- cnames1

        labels_1 <- levels(as.factor(dataA$Class))
        dataA$Class <- as.numeric(dataA$Class)

        a1 <- glm(dataA$Class ~ ., family = poisson(log), data = dataA)
      } else {
        cnames1 <- colnames(dataA)
        cnames1[2] <- "Class"
        colnames(dataA) <- cnames1
        dataA$Class <- as.numeric(dataA$Class)
        a1 <- lm(dataA$Response ~ ., data = dataA)
      }
    }
    s1 <- summary(a1)

    if (logistic_reg == FALSE) {
      r2 <- s1$adj.r.squared
    } else {
      r2 <- NA
    }

    if (robust.estimate == FALSE) {
      s1 <- s1$coefficients
    } else {
      cov.a1 <- robust_vcov(a1, vcovHC.type)
      std.err <- sqrt(diag(cov.a1))
      s1 <- cbind(
        Estimate = coef(a1), "Robust SE" = std.err, "z value" = coef(a1) / std.err,
        "Pr(>|z|)" = 2 * pnorm(abs(coef(a1) / std.err), lower.tail = FALSE),
        LL = coef(a1) - 1.96 * std.err,
        UL = coef(a1) + 1.96 * std.err
      )
    }

    if (nrow(s1) > 1) {
      s1 <- s1[-c(1), ]

      if (dim(dataA)[2] < 3) {
        s1 <- t(s1)
      }

      confint_lower <- s1[, 1] - (1.96 * s1[, 2])
      confint_upper <- s1[, 1] + (1.96 * s1[, 2])

      return(list("mainpvalues" = s1[, 4], "estimates" = s1[, 1], "statistic" = s1[, 3], "stderr" = s1[, 2], "r2" = r2, "confint" = c(confint_lower, confint_upper)))
    } else {
      return(list("mainpvalues" = NA, "estimates" = NA, "statistic" = NA, "stderr" = NA, "r2" = r2, "confint" = c(NA, NA)))
    }
  }

# Linear mixed model for a numeric outcome and repeated measures
diffexplmregrepeat <-
  function(dataA, subject_inf, modeltype = "lme.RIRS", covar.matrix = NA) {
    dataA <- as.data.frame(dataA)

    Subject <- subject_inf
    dataA <- cbind(dataA, subject_inf)

    if (!is_missing(covar.matrix)) {
      if (modeltype == "lme.RI") {
        res <- lme(as.numeric(Response) ~ as.numeric(Factor1) + covar.matrix, random = ~ 1 | subject_inf, data = dataA, control = lmeControl(opt = "optim"), correlation = corCompSymm(form = ~ 1 | subject_inf))
      } else {
        if (modeltype == "lme.RIRS") {
          res <- try(lme(as.numeric(Response) ~ as.numeric(Factor1) + covar.matrix, random = ~ 1 + Factor1 | subject_inf, data = dataA, control = lmeControl(opt = "optim"), correlation = corCompSymm(form = ~ 1 | subject_inf)), silent = TRUE)
        } else {
          if (modeltype == "nlme.RIRS") {
            res <- try(nlme(as.numeric(Response) ~ as.numeric(Factor1) + covar.matrix, random = ~ 1 + Factor1 | subject_inf, data = dataA, control = lmeControl(opt = "optim"), correlation = corCompSymm(form = ~ 1 | subject_inf)), silent = TRUE)
          } else {
            if (modeltype == "nlme.RI") {
              res <- nlme(as.numeric(Response) ~ as.numeric(Factor1) + covar.matrix, random = ~ 1 | subject_inf, data = dataA, control = lmeControl(opt = "optim"), correlation = corCompSymm(form = ~ 1 | subject_inf))
            }
          }
        }
      }
    } else {
      if (modeltype == "lme.RI") {
        res <- lme(as.numeric(Response) ~ as.numeric(Factor1), random = ~ 1 | subject_inf, data = dataA, control = lmeControl(opt = "optim"), correlation = corCompSymm(form = ~ 1 | subject_inf))
      } else {
        if (modeltype == "lme.RIRS") {
          res <- try(lme(as.numeric(Response) ~ as.numeric(Factor1), random = ~ 1 + Factor1 | subject_inf, data = dataA, control = lmeControl(opt = "optim"), correlation = corCompSymm(form = ~ 1 | subject_inf)), silent = TRUE)
        } else {
          if (modeltype == "nlme.RIRS") {
            res <- try(nlme(as.numeric(Response) ~ as.numeric(Factor1), random = ~ 1 + Factor1 | subject_inf, data = dataA, control = lmeControl(opt = "optim"), correlation = corCompSymm(form = ~ 1 | subject_inf)), silent = TRUE)
          } else {
            if (modeltype == "nlme.RI") {
              res <- nlme(as.numeric(Response) ~ as.numeric(Factor1), random = ~ 1 | subject_inf, data = dataA, control = lmeControl(opt = "optim"), correlation = corCompSymm(form = ~ 1 | subject_inf))
            }
          }
        }
      }
    }
    if (is(res, "try-error")) {
      return(NA)
    } else {
      s1 <- summary(res)

      s2 <- s1$tTable[2, c("p-value", "Value", "Std.Error", "t-value")]
      return(s2)
    }
  }

# Logistic regression
diffexplogitreg <-
  function(dataA) {
    dataA <- as.data.frame(dataA)

    labels_1 <- labels(as.factor(dataA$Factor1))

    dataA$Factor1 <- replace(dataA$Factor1, which(dataA$Factor1 == labels_1[1]), 0)
    dataA$Factor1 <- replace(dataA$Factor1, which(dataA$Factor1 == labels_1[2]), 1)

    a1 <- glm(dataA$Factor1 ~ ., family = binomial(logit), data = dataA)

    c1 <- confint(a1, level = 0.95)
    s1 <- summary(a1)

    anova_res <- anova(a1)
    num_rows <- dim(anova_res)

    s1 <- s1$coefficients
    s1 <- s1[-c(1), ]

    confint_lower <- s1[, 1] - (1.96 * s1[, 2])
    confint_upper <- s1[, 1] + (1.96 * s1[, 2])

    return(list("mainpvalues" = s1[, 4], "estimates" = s1[, 1], "zstat" = s1[, 3], "stderr" = s1[, 2], "confint" = c(confint_lower, confint_upper)))
  }

# Cox proportional hazards model
diffexpcoxph <-
  function(dataA, logistic_reg = FALSE, poisson_reg = FALSE, vcovHC.type = "HC3") {
    dataA <- as.data.frame(dataA)

    if (logistic_reg == TRUE) {
      cnames1 <- colnames(dataA)
      cnames1[2] <- "Class"
      colnames(dataA) <- cnames1

      labels_1 <- levels(as.factor(dataA$Class))

      dataA$Class <- replace(dataA$Class, which(dataA$Class == labels_1[1]), 0)
      dataA$Class <- replace(dataA$Class, which(dataA$Class == labels_1[2]), 1)

      a1 <- glm(dataA$Class ~ ., family = binomial(logit), data = dataA)
    } else {
      if (poisson_reg == TRUE) {
        cnames1 <- colnames(dataA)
        cnames1[2] <- "Class"
        colnames(dataA) <- cnames1

        labels_1 <- levels(as.factor(dataA$Class))
        dataA$Class <- as.numeric(dataA$Class)

        a1 <- glm(dataA$Class ~ ., family = poisson(log), data = dataA)
      } else {
        a1 <- lm(dataA$Response ~ ., data = dataA)
      }
    }
    s1 <- summary(a1)

    if (logistic_reg == FALSE) {
      r2 <- s1$adj.r.squared
    } else {
      r2 <- NA
    }
    if (poisson_reg == FALSE) {
      s1 <- s1$coefficients
    } else {
      cov.a1 <- robust_vcov(a1, vcovHC.type)
      std.err <- sqrt(diag(cov.a1))
      s1 <- cbind(
        Estimate = coef(a1), "Robust SE" = std.err, "z value" = coef(a1) / std.err,
        "Pr(>|z|)" = 2 * pnorm(abs(coef(a1) / std.err), lower.tail = FALSE),
        LL = coef(a1) - 1.96 * std.err,
        UL = coef(a1) + 1.96 * std.err
      )
    }

    s1 <- s1[-c(1), ]

    if (dim(dataA)[2] < 3) {
      s1 <- t(s1)
    }

    confint_lower <- s1[, 1] - (1.96 * s1[, 2])
    confint_upper <- s1[, 1] + (1.96 * s1[, 2])

    return(list("mainpvalues" = s1[, 4], "estimates" = s1[, 1], "statistic" = s1[, 3], "stderr" = s1[, 2], "r2" = r2, "confint" = c(confint_lower, confint_upper)))
  }

# One-way ANOVA with Tukey post-hoc tests
diffexponewayanova <-
  function(dataA, covar.matrix = NA) {
    dataA <- as.data.frame(dataA)

    a1 <- aov(dataA$Response ~ ., data = dataA)

    posthoc <- TukeyHSD(x = a1, conf.level = 0.95)
    anova_res <- anova(a1)

    num_rows <- dim(anova_res)
    pvalues_factors <- data.frame(t(anova_res["Pr(>F)"][-c(num_rows), ]))

    return(list("mainpvalues" = pvalues_factors, "posthocfactor1" = posthoc$Factor1[, 4]))
  }

# Two-way ANOVA with Tukey post-hoc tests
diffexplmtwowayanova <-
  function(dataA, covar.matrix = NA, plot.tukeyhsd = FALSE, var.name = NA) {
    dataA <- as.data.frame(dataA)

    dataA$Factor1 <- as.factor(dataA$Factor1)
    dataA$Factor2 <- as.factor(dataA$Factor2)

    ref_group <- dataA$Factor1:dataA$Factor2

    ref_group <- ref_group[1]

    # Fit a 2-way ANOVA model
    res <- aov(as.numeric(Response) ~ (Factor1) + (Factor2) + (Factor1) * (Factor2), data = dataA)

    # get ANOVA results with p-values
    anova_res <- anova(res)

    # Perform post-hoc comparisons using the Tukey Honestly Significant Differences (HSD) test
    posthoc <- TukeyHSD(x = res, conf.level = 0.95)

    p1 <- posthoc
    p2 <- p1$`Factor1`[grep(rownames(p1$`Factor1`), pattern = paste("-", levels(dataA$Factor1)[1], "$", sep = "")), ]
    p1$`Factor1` <- p2
    p2 <- p1$`Factor2`[grep(rownames(p1$`Factor2`), pattern = paste("-", levels(dataA$Factor2)[1], "$", sep = "")), ]
    p1$`Factor2` <- p2
    p2 <- p1$`Factor1:Factor2`[grep(rownames(p1$`Factor1:Factor2`), pattern = paste("-", ref_group, "$", sep = "")), ]

    p1$`Factor1:Factor2` <- p2

    ref_groups <- paste("Differences in mean levels \ncompared to the reference group: ", c(levels(dataA$Factor1)[1], levels(dataA$Factor2)[1], levels(dataA$Factor1:dataA$Factor2)[1]), sep = "")

    plot_res <- try(plotTukeyHSD1(tukey.res = p1, x.axis.label = "", y.axis.label = ref_groups, var.name = var.name), silent = TRUE)

    num_rows <- dim(anova_res)[1]

    pvalues_factors <- data.frame(t(anova_res["Pr(>F)"][-c(num_rows), ]))

    names(pvalues_factors) <- rownames(anova_res)[-c(num_rows)]

    interact_res <- t(c(posthoc$Factor1[, 4], posthoc$Factor2[, 4], posthoc$"Factor1:Factor2"[, 4]))

    colnames(interact_res) <- c(rownames(posthoc$Factor1), rownames(posthoc$Factor2), rownames(posthoc$"Factor1:Factor2"))

    # return resutls
    return(list("mainpvalues" = pvalues_factors, "posthoc" = interact_res, "plot.tukeyhsd" = plot_res))
  }

# One-way ANOVA for repeated measures (mixed model)
diffexplmonewayanovarepeat <-
  function(dataA, subject_inf, analysismode = "classification", modeltype = "RIRS", covar.matrix = NA) {
    dataA <- as.data.frame(dataA)

    if (analysismode == "classification") {
      dataA$Factor1 <- as.factor(dataA$Factor1)
    }
    Subject <- subject_inf
    dataA <- cbind(dataA, subject_inf)

    if (modeltype == "lme.RI") {
      res <- lme(as.numeric(Response) ~ Factor1, random = ~ 1 | subject_inf, data = dataA, control = lmeControl(opt = "optim"), correlation = corCompSymm(form = ~ 1 | subject_inf))
    } else {
      if (modeltype == "lme.RIRS") {
        res <- try(lme(as.numeric(Response) ~ Factor1, random = ~ 1 + Factor1 | subject_inf, data = dataA, control = lmeControl(opt = "optim"), correlation = corCompSymm(form = ~ 1 | subject_inf)), silent = TRUE)
      } else {
        if (modeltype == "nlme.RIRS") {
          res <- try(nlme(as.numeric(Response) ~ Factor1, random = ~ 1 + Factor1 | subject_inf, data = dataA, control = lmeControl(opt = "optim"), correlation = corCompSymm(form = ~ 1 | subject_inf)), silent = TRUE)
        } else {
          if (modeltype == "nlme.RI") {
            res <- nlme(as.numeric(Response) ~ Factor1, random = ~ 1 | subject_inf, data = dataA, control = lmeControl(opt = "optim"), correlation = corCompSymm(form = ~ 1 | subject_inf))
          }
        }
      }
    }

    if (is(res, "try-error")) {
      return(list("mainpvalues" = NA, "posthoc" = NA))
    } else {
      anova_res <- anova(res)
      num_rows <- dim(anova_res)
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

# Two-way ANOVA for repeated measures (mixed model)
diffexplmtwowayanovarepeat <-
  function(dataA, subject_inf, modeltype = "lme.RIRS", covar.matrix = NA) {
    dataA <- as.data.frame(dataA)

    dataA$Factor1 <- as.factor(dataA$Factor1)
    dataA$Factor2 <- as.factor(dataA$Factor2)

    subject_inf <- as.vector(subject_inf)

    Subject <- subject_inf
    dataA <- cbind(dataA, subject_inf)

    if (modeltype == "lme.RI") {
      # call the lme function from the nlme package; random intercept only model
      res <- lme(as.numeric(Response) ~ Factor1 + Factor2 + Factor1 * Factor2, random = ~ 1 | subject_inf, data = dataA, control = lmeControl(opt = "optim"), correlation = corCompSymm(form = ~ 1 | subject_inf))
    } else {
      if (modeltype == "lme.RIRS") {
        # call the lme function from the nlme package;random intercept and random slope model
        res <- lme(as.numeric(Response) ~ Factor1 + Factor2 + Factor1 * Factor2, random = ~ 1 + Factor2 | subject_inf, data = dataA, control = lmeControl(opt = "optim"), correlation = corCompSymm(form = ~ 1 | subject_inf))
      } else {
        if (modeltype == "nlme.RIRS") {
          # call the lme function from the nlme package;random intercept and random slope model
          res <- nlme(as.numeric(Response) ~ Factor1 + Factor2 + Factor1 * Factor2, random = ~ 1 + Factor2 | subject_inf, data = dataA, control = lmeControl(opt = "optim"), correlation = corCompSymm(form = ~ 1 | subject_inf))
        } else {
          if (modeltype == "nlme.RI") {
            # call the lme function from the nlme package; random intercept only model
            res <- nlme(as.numeric(Response) ~ Factor1 + Factor2 + Factor1 * Factor2, random = ~ 1 | subject_inf, data = dataA, control = lmeControl(opt = "optim"), correlation = corCompSymm(form = ~ 1 | subject_inf))
          }
        }
      }
    }

    if (is(res, "try-error")) {
      return(list("mainpvalues" = NA, "posthoc" = NA))
    } else {
      anova_res <- anova(res)

      # estimated marginal means for the post-hoc comparisons
      posthoc_pvalues <- pairwise_lme_pvalues(res, dataA, c("Factor1", "Factor2"))

      num_rows <- dim(anova_res)
      pvalues_factors <- data.frame(t(anova_res["p-value"][-c(1), ]))

      names(pvalues_factors) <- rownames(anova_res)[-c(1)]

      return(list("mainpvalues" = pvalues_factors, "posthoc" = posthoc_pvalues))
    }
  }

# Regression for all features with adjusted p-values
runlmreg <-
  function(X, Y, fdrmethod = "BH", fdrthresh = 0.05, pvalue.thresh = 0.05, logistic_reg = FALSE, poisson_reg = FALSE, robust.estimate = FALSE) {
    old_options <- options(warn = -1)
    on.exit(options(old_options), add = TRUE)
    data_m_fc <- X[, -c(1:2)]

    classlabels_response_mat <- Y
    data_m_fc_withfeats <- X

    poisson_reg <- FALSE
    rm(X)

    if (logistic_reg == FALSE) {
      fileheader <- "lmreg"
    } else {
      fileheader <- "logitreg"
    }

    res1 <- apply(data_m_fc, 1, function(x) {
      xvec <- x

      data_mat_anova <- cbind(xvec, classlabels_response_mat)

      cnames <- colnames(data_mat_anova)
      cnames[1] <- "Response"

      colnames(data_mat_anova) <- cnames

      anova_res <- diffexplmreg(dataA = data_mat_anova, logistic_reg = logistic_reg, poisson_reg = poisson_reg, robust.estimate = robust.estimate)

      return(anova_res)
    })

    main_pval_mat <- {}

    posthoc_pval_mat <- {}
    pvalues <- {}

    all_inf_mat <- {}

    all_inf_mat <- lapply(1:length(res1), function(i) {
      main_pval_mat <- rbind(main_pval_mat, res1[[i]]$mainpvalues)
      pvalues <- c(pvalues, res1[[i]]$mainpvalues[1])

      cur_pvals <- t(res1[[i]]$mainpvalues)
      cur_est <- t(res1[[i]]$estimates)
      cur_stderr <- t(res1[[i]]$stderr)
      cur_tstat <- t(res1[[i]]$statistic)
      cur_res <- cbind(cur_pvals, cur_est, cur_stderr, cur_tstat)

      return(cur_res)
    })

    cur_pvals <- t(res1[[1]]$mainpvalues)

    all_inf_mat <- do.call(rbind, all_inf_mat)

    pvalues <- all_inf_mat[, 1]

    pvalues <- replace(pvalues, which(is.na(pvalues) == TRUE), 1)
    all_inf_mat[, 1] <- pvalues

    cnames_1 <- c(paste("P.value_", colnames(cur_pvals), sep = ""), paste("Estimate_", colnames(cur_pvals), sep = ""), paste("StdError_var_", colnames(cur_pvals), sep = ""), paste("t-statistic_", colnames(cur_pvals), sep = ""))

    data_allinf_withfeats <- cbind(all_inf_mat, data_m_fc_withfeats)

    colnames(data_allinf_withfeats) <- c(cnames_1, colnames(data_m_fc_withfeats))

    if (fdrmethod == "BH") {
      fdr_adjust_pvalue <- p.adjust(pvalues, method = "BH")
    } else {
      if (fdrmethod == "ST") {
        fdr_adjust_pvalue <- storey_qvalues(pvalues)
      } else {
        if (fdrmethod == "Strimmer") {
          pdf("fdrtool.pdf")

          fdr_adjust_pvalue <- suppressWarnings(fdrtool(as.vector(pvalues), statistic = "pvalue", verbose = FALSE))
          fdr_adjust_pvalue <- fdr_adjust_pvalue$qval
          try(dev.off(), silent = TRUE)
        } else {
          if (fdrmethod == "none") {
            fdr_adjust_pvalue <- p.adjust(pvalues, method = "none")
          } else {
            if (fdrmethod == "BY") {
              fdr_adjust_pvalue <- p.adjust(pvalues, method = "BY")
            } else {
              if (fdrmethod == "bonferroni") {
                fdr_adjust_pvalue <- p.adjust(pvalues, method = "bonferroni")
              }
            }
          }
        }
      }
    }

    cnames_tab <- colnames(data_m_fc_withfeats)

    pvalues <- as.data.frame(pvalues)

    final.pvalues <- pvalues

    sel.diffdrthresh <- fdr_adjust_pvalue < fdrthresh & final.pvalues < pvalue.thresh

    filename <- paste(fileheader, "results.allfeatures.txt", sep = "")

    pval_columns <- grep(colnames(data_allinf_withfeats), pattern = "P.value")

    fdr_adjusted_pvalue <- get_fdr_adjusted_pvalue(data_matrix = data_allinf_withfeats, fdrmethod = fdrmethod)

    cnames_tab1 <- c(cnames_tab[pval_columns], colnames(fdr_adjusted_pvalue), cnames_tab[-pval_columns])
    pval_columns <- grep(colnames(data_allinf_withfeats), pattern = "P.value")

    fdr_adjusted_pvalue <- get_fdr_adjusted_pvalue(data_matrix = data_allinf_withfeats, fdrmethod = fdrmethod)

    data_allinf_withfeats <- cbind(data_allinf_withfeats[, pval_columns], fdr_adjusted_pvalue, data_allinf_withfeats[, -c(pval_columns)])

    cnames_tab1 <- c(cnames_tab[pval_columns], colnames(fdr_adjusted_pvalue), cnames_tab[-pval_columns])

    write.table(data_allinf_withfeats, file = filename, sep = "\t", row.names = FALSE)
    filename <- paste(fileheader, "results.selectedfeatures.txt", sep = "")

    data_select_withfeats <- data_allinf_withfeats[sel.diffdrthresh, ]

    write.table(data_select_withfeats, file = filename, sep = "\t", row.names = FALSE)

    cnames_tab <- colnames(data_m_fc_withfeats)

    classlabels_response_mat <- as.data.frame(classlabels_response_mat)

    class_column_names <- colnames(classlabels_response_mat)

    if (ncol(classlabels_response_mat) > 1) {
      cnames_1 <- c(
        paste("FDR.adjusted.P.value_", class_column_names, sep = ""), paste("P.value_", class_column_names, sep = ""),
        paste("Estimate_", class_column_names, sep = ""), paste("StdError_", class_column_names, sep = ""),
        paste("t-statistic_", class_column_names, sep = "")
      )
    } else {
      cnames_1 <- c(
        paste("FDR.adjusted.P.value", sep = ""), paste("P.value", sep = ""),
        paste("Estimate", sep = ""), paste("StdError", sep = ""),
        paste("t-statistic", sep = "")
      )
    }

    cnames_tab <- c(cnames_1, cnames_tab)

    colnames(data_allinf_withfeats) <- as.character(cnames_tab)

    write.table(data_allinf_withfeats, file = filename, sep = "\t", row.names = FALSE)

    sel.diffdrthresh <- which(sel.diffdrthresh == TRUE)
    sel.diffdrthresh <- sel.diffdrthresh[order(data_allinf_withfeats[sel.diffdrthresh, 2])]

    return(list("all" = data_allinf_withfeats, "selected" = data_select_withfeats, "selected.index" = sel.diffdrthresh))
  }

# Logistic regression for all features
runlogitreg <-
  function(X, Y, fdrmethod = "BH", fdrthresh = 0.05, pvalue.thresh = 0.05, robust.estimate = FALSE) {
    old_options <- options(warn = -1)
    on.exit(options(old_options), add = TRUE)
    logistic_reg <- TRUE
    res <- runlmreg(X = X, Y = Y, fdrmethod = fdrmethod, fdrthresh = fdrthresh, pvalue.thresh = pvalue.thresh, logistic_reg = TRUE, robust.estimate = robust.estimate)
    return(res)
  }

# Residual plots of a model
check_model <-
  function(model.fit, dependent.var) {
    residuals <- resid(model.fit)
    plot(fitted(model.fit), residuals)
    abline(0, 0)

    plot(fitted(model.fit), dependent.var)

    qqnorm(residuals)
    qqline(residuals)
  }

# One and two sample z-test
z.test <-
  function(x, y = NULL, alternative = "two.sided", mu = 0, sigma.x = NULL,
           sigma.y = NULL, conf.level = 0.95) {
    choices <- c("two.sided", "greater", "less")
    alt <- pmatch(alternative, choices)
    alternative <- choices[alt]
    if (length(alternative) > 1 || is_missing(alternative)) {
      stop("alternative must be one \"greater\", \"less\", \"two.sided\"")
    }
    if (!missing(mu)) {
      if (length(mu) != 1 || is_missing(mu)) {
        stop("mu must be a single number")
      }
    }
    if (is.null(sigma.x) && !is.null(x) && is.null(y)) {
      stop("You must enter the value for sigma.x")
    }
    if (!is.null(y) && is.null(sigma.y) || is.null(sigma.x)) {
      stop("You must enter values for both sigma.x and sigma.y")
    }
    if (!missing(conf.level)) {
      if (length(conf.level) != 1 || is_missing(conf.level) || conf.level <
        0 || conf.level > 1) {
        stop("conf.level must be a number between 0 and 1")
      }
    }
    if (!is.null(y)) {
      dname <- paste(deparse(substitute(x)), "and", paste(deparse(substitute(y))))
    } else {
      dname <- deparse(substitute(x))
    }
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
