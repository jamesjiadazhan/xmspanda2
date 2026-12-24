# Survival analysis

# Cox proportional hazards models: one model with all features (survival curves) and one model for each
# feature (survival curves, forest plot and diagnosis).
# Xmat: feature table, first column = feature names, other columns = samples.
# Ymat: sample ID, time, status (event), then optional covariates.
# cox.glmnet = TRUE keeps only the features selected by a LASSO Cox model.
# Returns one row per feature with coefficient, hazard ratio, standard error, z, p-value and 95% limits.
get_survivalanalysis <-
  function(Xmat, Ymat, GroupBy.variable = "sex", cox.glmnet = FALSE, newdevice = TRUE,
           plot.width = 8, plot.height = 8, KMplot = TRUE) {
    # ---- Join survival data and features ----

    # one row per sample: sample ID (SID), then the features
    Xmat1 <- cbind(colnames(Xmat[, -c(1)]), t(Xmat[, -c(1)]))
    Xmat1 <- as.data.frame(Xmat1)
    # names of the features (first column of Xmat); names that are not unique get a number
    names_ymat <- c("SID", "time", "status", colnames(Ymat)[-c(1:3)])
    colnames(Xmat1) <- c("SID", make.unique(c(names_ymat, as.character(Xmat[, 1])))[-seq_along(names_ymat)])

    # t() made text of the intensities; convert them back to numbers. Features without any number stay categories
    Xmat1[, -c(1)] <- lapply(Xmat1[, -c(1), drop = FALSE], function(x) {
      values <- suppressWarnings(as.numeric(as.character(x)))
      if (all(is.na(values))) as.factor(x) else values
    })
    colnames(Ymat)[1:3] <- c("SID", "time", "status")

    # merge() sorts the samples by their ID and keeps only the samples that are in both tables.
    # The columns of Ymat come first, then the features
    sdata1 <- merge(Ymat, Xmat1, by = "SID")

    # ---- Feature selection with LASSO ----

    if (cox.glmnet == TRUE) {
      check_installed("glmnet")
      # find the best penalty (lambda) by cross-validation, then fit the model with it
      cox.cv.glmnet <- glmnet::cv.glmnet(
        x = data.matrix(sdata1[, -c(1:3)]), y = Surv(sdata1$time, sdata1$status),
        family = "cox", alpha = 1
      )
      cox.glmnet.res <- glmnet::glmnet(
        x = data.matrix(sdata1[, -c(1:3)]), y = Surv(sdata1$time, sdata1$status),
        family = "cox", lambda = cox.cv.glmnet$lambda.min
      )

      # features with a non-zero coefficient
      select_feats <- which(abs(as.matrix(cox.glmnet.res$beta)) > 0)

      if (length(select_feats) < 1) {
        stop("No features selected.")
      }
      Xmat2 <- Xmat1[, c(1, select_feats + 1)]
      sdata1 <- merge(Ymat, Xmat2, by = "SID")
    }

    # ---- Survival curves of the model with all features ----

    if (newdevice == TRUE) {
      pdf("CPH_results.pdf", width = plot.width, height = plot.height)
    }
    if (KMplot == TRUE) {
      fit <- coxph(Surv(time, status) ~ ., data = sdata1[, -c(1)])
      if (GroupBy.variable %in% colnames(sdata1)) {
        # one curve for each value of the grouping variable
        p <- get_survplot_adjustedcurve(fit,
          data = sdata1, variable = GroupBy.variable, L_ratio_test = FALSE, waldtest = FALSE,
          logrank = TRUE, concordance = FALSE, add.risk.table = TRUE, add.cumulative.events = FALSE
        )
      } else {
        # one curve for all samples
        p <- get_survplot_adjustedcurve(fit,
          data = sdata1, method = "single", L_ratio_test = FALSE, waldtest = FALSE,
          logrank = FALSE, concordance = FALSE, add.risk.table = FALSE, add.cumulative.events = FALSE
        )
      }

      plot_title <- text_label("Kaplan-Meier survival curve", size = 16)
      print(arrange_plots(plot_title, p, ncol = 1, nrow = 2, heights = c(0.75, 5)))
    }

    # ---- One model for each feature ----

    res <- lapply((ncol(Ymat) + 1):ncol(sdata1), function(j) {
      # survival data and intensities of the same samples (both from the merged table).
      # Columns: time, status, the feature (with its name), other covariates
      survival_data <- sdata1[, 2:ncol(Ymat)]
      colnames(survival_data) <- colnames(Ymat)[-c(1)]
      sdata_temp <- cbind(survival_data, intensity = sdata1[, j])
      cnames_other <- colnames(sdata_temp)
      cnames_other <- cnames_other[!(cnames_other %in% c("time", "status", "intensity"))]
      sdata_temp <- sdata_temp[, c("time", "status", "intensity", cnames_other)]
      colnames(sdata_temp)[colnames(sdata_temp) == "intensity"] <- colnames(sdata1)[j]

      # curves for each group if the grouping variable is in Ymat, otherwise one curve for all samples
      if (GroupBy.variable %in% colnames(Ymat)) {
        KM.method <- "conditional"
        title_text <- "Forest plot for variable: "
      } else {
        KM.method <- "single"
        title_text <- "Forest plot for CPH model for variable: "
      }

      res <- get_survivalanalysis_univariate(
        sdata = sdata_temp, KMplot = TRUE, forestplot = TRUE, diagnosis = TRUE, maintitle = "",
        KM.variable = GroupBy.variable,
        KM.reference = NULL,
        KM.method = KM.method,
        KM.plottitle = "",
        KM.xlab = "Time", KM.ylab = "Survival probability",
        KM.size = 1, KM.xincrement = "auto", KM.yincrement = 0.25,
        KM.concordance = TRUE, KM.rsquare = TRUE, KM.L_ratio_test = FALSE, KM.waldtest = FALSE, KM.logrank = TRUE,
        KM.linecolor = "auto", KM.add.risk.table = TRUE, KM.add.cumulative.events = TRUE,
        forest.xlab = "", forest.ylab = "Hazard Ratio (95% CI)", forest.sigcolor = "red",
        diagnosis.covariate = NULL, diagnosis.type = "pha", cox.glmnet = FALSE, cv.glm.alpha = 1
      )

      # the second plot is the forest plot
      plot_title <- text_label(paste0(title_text, colnames(sdata1)[j]), size = 16)
      print(arrange_plots(plot_title, res$plots[[2]], ncol = 1, nrow = 2, heights = c(1, 5)))

      # The first row of the coefficients is the feature, the other rows are the covariates.
      # The 95% limits are calculated on the log scale: exp(coef -/+ 1.96 standard errors)
      feature <- summary(res$stats[[1]])$coefficients[1, ]
      resvec <- c(feature, exp(feature[1] + c(-1.96, 1.96) * feature[3]))

      return(resvec)
    })

    # one table for all features
    res <- bind_results(res)
    rownames(res) <- colnames(sdata1)[c((ncol(Ymat) + 1):ncol(sdata1))]
    try(dev.off(), silent = TRUE)
    colnames(res) <- c("coef", "exp(coef)", "se(coef)", "z", "pvalue", "lower.confint.95pct", "upper.confint.95pct")
    return(res)
  }

# Cox model for one feature with diagnosis, forest plot and survival curves.
# sdata: time, status, the feature and optional covariates. The arguments KM.* are for the survival curves,
# forest.* for the forest plot and diagnosis.* for get_diagnosis().
# Returns a list with "stats" (fitted model, combined plots, diagnosis) and "plots" (the single plots).
get_survivalanalysis_univariate <-
  function(sdata, KMplot = TRUE, forestplot = TRUE, diagnosis = TRUE, maintitle = "",
           KM.variable = NULL,
           KM.reference = NULL,
           KM.method = "conditional",
           KM.plottitle = "",
           KM.xlab = "Time", KM.ylab = "Survival probability",
           KM.size = 1, KM.xincrement = "auto", KM.yincrement = 0.25,
           KM.concordance = TRUE, KM.rsquare = TRUE, KM.L_ratio_test = TRUE, KM.waldtest = TRUE, KM.logrank = TRUE,
           KM.linecolor = "auto", KM.add.risk.table = TRUE, KM.add.cumulative.events = TRUE,
           forest.xlab = "", forest.ylab = "Hazard Ratio (95% CI)", forest.sigcolor = "red",
           diagnosis.covariate = NULL, diagnosis.type = "pha", cox.glmnet = FALSE, cv.glm.alpha = 1) {
    outlist <- list()

    if (is.numeric(sdata[, 1]) & is.numeric(sdata[, 2])) {
      fit <- coxph(Surv(time, status) ~ ., data = sdata)

      outlist[[length(outlist) + 1]] <- fit
      names(outlist)[length(outlist)] <- "fitted_model"

      # survival curves and forest plot
      plist <- list()
      if (KMplot == TRUE) {
        p <- get_survplot_adjustedcurve(fit,
          data = sdata, variable = KM.variable, reference = KM.reference, method = KM.method,
          plottitle = KM.plottitle, xlab = KM.xlab, ylab = KM.ylab, size = KM.size,
          xincrement = KM.xincrement, yincrement = KM.yincrement, concordance = KM.concordance,
          rsquare = KM.rsquare, L_ratio_test = KM.L_ratio_test, waldtest = KM.waldtest,
          logrank = KM.logrank, linecolor = KM.linecolor, add.risk.table = KM.add.risk.table,
          add.cumulative.events = KM.add.cumulative.events
        )

        plist[[length(plist) + 1]] <- p
      }

      if (forestplot == TRUE) {
        p <- get_forestplot(fit, data = sdata, xlab = forest.xlab, ylab = forest.ylab, sigcolor = forest.sigcolor)

        plist[[length(plist) + 1]] <- p
      }

      # both plots side by side with a common title
      if (length(plist) != 0) {
        pcombine <- arrange_plots(plotlist = plist, ncol = 2)
        title <- text_label(maintitle, size = 16, face = "bold")
        pcombine <- arrange_plots(title, pcombine, nrow = 2, heights = c(0.1, 1))

        outlist[[length(outlist) + 1]] <- pcombine
        names(outlist)[length(outlist)] <- "analysisplots"
      }

      # check the assumptions of the model
      if (diagnosis == TRUE) {
        pdiagnosis <- get_diagnosis(fit,
          data = sdata,
          covariate = diagnosis.covariate, type = diagnosis.type,
          maintitle = maintitle
        )

        outlist[[length(outlist) + 1]] <- pdiagnosis
        names(outlist)[length(outlist)] <- "diagnosis"
      }

      return(list("stats" = outlist, "plots" = plist))
    } else {
      print(paste0(
        "Error occured: There are something wrong in the first three columns. ",
        "Please double check your input data and make sure there is no missing value and all numeric values."
      ))
    }
  }

# Checks of the assumptions of a Cox model (optional package survminer). type:
#   "pha": proportional hazards (Schoenfeld residuals)
#   "io": influential observations
#   "nl": non-linear effect of a continuous covariate
get_diagnosis <-
  function(fit, data, covariate = NULL, type = "pha", maintitle = "") {
    check_installed("survminer")
    indata <- .get_data(fit, data)
    custom_theme <- theme(
      axis.title = element_text(size = 15),
      axis.text = element_text(size = 12),
      axis.line = element_line(linewidth = 1, colour = "black"),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_blank(),
      panel.background = element_blank(),
      legend.key = element_blank(),
      legend.title = element_text(size = 13),
      legend.position = "none",
      plot.title = element_text(size = 18, hjust = 0),
      strip.background = element_blank(),
      strip.text = element_text(size = 12),
      axis.text.x = element_text(colour = "black", size = 12, angle = 0),
      axis.text.y = element_text(colour = "black", size = 12)
    )

    if (type == "pha") {
      # check the proportional hazards assumption for the Cox model
      ptmp <- survminer::ggcoxzph(cox.zph(fit), ggtheme = custom_theme)
      p <- arrange_plots(plotlist = ptmp, ncol = 2)
      note <- text_label(
        "Notice: The proportional hazard assumption is supported by the non-significant p-value",
        color = "red"
      )
      title <- text_label(maintitle, size = 16, face = "bold")
      p <- arrange_plots(title, p, note, nrow = 3, heights = c(0.1, 1, 0.07))
    } else if (type == "io") {
      # check influential observations
      p <- survminer::ggcoxdiagnostics(fit,
        type = "dfbeta", linear.predictions = FALSE,
        ggtheme = custom_theme, ylab = "Residuals", title = maintitle
      )
    } else if (type == "nl" & !is.null(covariate)) {
      # check non linearity in relationship between the log hazard and the covariates
      model_formula <- paste0(
        as.character(fit$call$formula)[2], "~", covariate, "+log(", covariate, ")+sqrt(", covariate, ")"
      )
      newfunction <- coxph(as.formula(model_formula), data = indata)
      p <- survminer::ggcoxfunctional(newfunction, data = indata)
      p <- arrange_plots(plotlist = p, ncol = 2)
      title <- text_label(maintitle, size = 16, face = "bold")
      p <- arrange_plots(title, p, nrow = 2, heights = c(0.1, 1))
    } else {
      stop(
        "This function only supports three types: 'pha', 'io' and 'nl'. ",
        "If chossing 'nl', please make sure the covariate is continuous."
      )
    }
  }
