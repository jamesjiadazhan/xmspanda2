# Survival curves (adjusted curves adapted from survminer, GPL-2)

# Adjusted survival curves with statistics and risk table
get_survplot_adjustedcurve <-
  function(fit,
           variable = NULL,
           data = NULL,
           reference = NULL,
           method = "conditional",
           plottitle = "",
           xlab = "Time", ylab = "Survival probability",
           size = 1, xincrement = "auto", yincrement = 0.25,
           concordance = TRUE, rsquare = FALSE, L_ratio_test = FALSE, waldtest = TRUE, logrank = FALSE,
           linecolor = "auto", add.risk.table = TRUE, add.cumulative.events = FALSE) {
    stopifnot(method %in% c("marginal", "average", "conditional", "single"))
    indata <- .get_data(fit, data)

    # deal with default arguments
    if (is.null(reference)) {
      reference <- indata
    }

    if (is.null(variable)) {
      # is there a 'strata' component?
      term.labels <- attr(terms(fit$formula), "term.labels")
      strata.term.labels <- grep(term.labels, pattern = "strata(", fixed = TRUE, value = TRUE)
      if (length(strata.term.labels) > 0) {
        variable <- gsub(
          gsub(
            strata.term.labels,
            pattern = "strata(", replacement = "", fixed = TRUE
          )[1],
          pattern = "[\\) ]", replacement = ""
        )
        cat("The variable argument is missing. Using", variable, "as extracted from strata\n")
      } else {
        # if not then leave variable = NULL
        method <- "single"
      }
    }

    if (method == "single") {
      add.risk.table <- FALSE
      add.cumulative.events <- FALSE
    }

    curve <- switch(method,
      single = ggadjustedcurves.single(indata, fit),
      average = ggadjustedcurves.average(indata, fit, variable),
      conditional = suppressWarnings(ggadjustedcurves.conditional(indata, fit, variable, reference)),
      marginal = ggadjustedcurves.marginal(indata, fit, variable)
    )

    timepoints <- unique(curve$time)

    mintime <- 0
    maxtime <- ceiling(max(timepoints) / 100) * 100
    if (xincrement == "auto") {
      xincrement <- maxtime / 5
    } else {
      xincrement <- xincrement
    }

    sfit <- summary(fit)
    ydecrease <- 0
    if (concordance == TRUE) {
      label_concordance <- sprintf("%-46s", paste("Concordance = ", format(round(sfit$concordance[1], 3), nsmall = 3), sep = ""))
      annotation_concordance <- annotate("text", label = label_concordance, x = (maxtime - 120), y = (1 - ydecrease))
      ydecrease <- ydecrease + 0.04
    } else {
      annotation_concordance <- NULL
    }
    if (rsquare == TRUE) {
      label_rsquare <- sprintf("%-49s", paste("R-square = ", format(round(sfit$rsq[1], 3), nsmall = 3), sep = ""))
      annotation_rsquare <- annotate("text", label = label_rsquare, x = (maxtime - 120), y = (1 - ydecrease))
      ydecrease <- ydecrease + 0.04
    } else {
      annotation_rsquare <- NULL
    }
    if (L_ratio_test == TRUE) {
      label_LRT <- sprintf("%-39s", paste("Likelihood ratio test p-value = ", format(round(sfit$logtest[3], 3), nsmall = 3), sep = ""))
      annotation_LRT <- annotate("text", label = label_LRT, x = (maxtime - 120), y = (1 - ydecrease))
      ydecrease <- ydecrease + 0.04
    } else {
      annotation_LRT <- NULL
    }
    if (waldtest == TRUE) {
      label_waldtest <- sprintf("%-43s", paste("Wald test p-value = ", format(round(sfit$waldtest[3], 3), nsmall = 3), sep = ""))
      annotation_waldtest <- annotate("text", label = label_waldtest, x = (maxtime - 120), y = (1 - ydecrease))
      ydecrease <- ydecrease + 0.04
    } else {
      annotation_waldtest <- NULL
    }
    if (logrank == TRUE) {
      label_logrank <- sprintf("%-41s", paste("Log-rank test p-value = ", format(round(sfit$sctest[3], 3), nsmall = 3), sep = ""))
      annotation_logrank <- annotate("text", label = label_logrank, x = (maxtime - 120), y = (1 - ydecrease))
      ydecrease <- ydecrease + 0.04
    } else {
      annotation_logrank <- NULL
    }

    if (length(linecolor) == 1 & linecolor[1] == "auto") {
      scale_color_value <- NULL
      table_group_color <- NULL
    } else {
      group <- levels(factor(curve$variable))
      names(linecolor) <- group
      scale_color_value <- scale_colour_manual(values = linecolor)
      table_group_color <- linecolor
    }

    plot <- list()
    i <- 0

    p1 <- ggplot(curve, aes(x = time, y = surv)) +
      geom_step(aes(color = factor(variable)), linewidth = size) +
      labs(color = variable) +
      xlab(xlab) +
      ylab(ylab) +
      ggtitle(plottitle) +
      scale_color_value +
      annotation_concordance +
      annotation_rsquare +
      annotation_LRT +
      annotation_waldtest +
      annotation_logrank +
      scale_x_continuous(breaks = seq(mintime, maxtime, by = xincrement), limits = c(0, maxtime)) +
      scale_y_continuous(breaks = seq(0, 1, by = yincrement)) +
      theme(
        axis.title = element_text(size = 12),
        axis.text = element_text(size = 12),
        axis.line = element_line(linewidth = 1, colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(),
        legend.key = element_blank(),
        legend.title = element_text(size = 13),
        legend.position = "bottom",
        plot.title = element_text(size = 18, hjust = 0),
        axis.text.x = element_text(colour = "black", size = 11, angle = 0),
        axis.text.y = element_text(colour = "black", size = 11)
      )

    if (method == "single") {
      p1 <- p1 + theme(legend.position = "none")
    }
    i <- i + 1
    plot[[i]] <- p1

    if (add.risk.table == TRUE) {
      p2 <- survival_table(survfit(as.formula(paste(as.character(fit$call$formula)[2], "~", variable, sep = " ")), data = indata),
        times = seq(0, maxtime, by = xincrement), events = FALSE,
        labels = levels(factor(indata[, variable])), palette = table_group_color
      )
      p2 <- p2 + theme(
        legend.position = "none",
        plot.margin = unit(c(5.5, 5.5, 5.5, 28), "pt"),
        axis.line = element_blank()
      )
      i <- i + 1
      plot[[i]] <- p2
    }

    if (add.cumulative.events == TRUE) {
      p3 <- survival_table(survfit(as.formula(paste(as.character(fit$call$formula)[2], "~", variable, sep = " ")), data = indata),
        times = seq(0, maxtime, by = xincrement), events = TRUE,
        labels = levels(factor(indata[, variable])), palette = table_group_color
      )
      p3 <- p3 + theme(
        legend.position = "none",
        plot.margin = unit(c(5.5, 5.5, 5.5, 28), "pt"),
        axis.line = element_blank()
      )
      i <- i + 1
      plot[[i]] <- p3
    }

    if (length(plot) == 1) {
      p <- arrange_plots(plotlist = plot, nrow = 1)
    } else if (length(plot) == 2) {
      height1 <- 0.85 - (length(levels(curve$variable)) - 2) * 0.3
      height2 <- 0.15 + (length(levels(curve$variable)) - 2) * 0.3
      p <- arrange_plots(plotlist = plot, nrow = 2, heights = c(height1, height2))
    } else if (length(plot) == 3) {
      height1 <- 0.7 - (length(levels(curve$variable)) - 2) * 0.6
      height2 <- 0.15 + (length(levels(curve$variable)) - 2) * 0.3
      height3 <- 0.15 + (length(levels(curve$variable)) - 2) * 0.3
      p <- arrange_plots(plotlist = plot, nrow = 3, heights = c(height1, height2, height3))
    }
    return(p)
  }

# Average of the predicted curves in each group
ggadjustedcurves.average <-
  function(data, fit, variable) {
    time <- surv <- NULL

    lev <- sort(unique(data[, variable]))
    pred <- survexp(as.formula(paste("~", variable)),
      data = data,
      ratetable = fit
    )

    curve <- data.frame(
      time = rep(c(0, pred$time), length(lev)),
      variable = factor(rep(lev, each = 1 + length(pred$time))),
      surv = c(rbind(1, pred$surv))
    )
  }

# Curves for a balanced population
ggadjustedcurves.conditional <-
  function(data, fit, variable, reference) {
    time <- surv <- NULL

    lev <- sort(unique(data[, variable]))
    reference[, variable] <- "_reference_"
    df0 <- reference
    # model of the group membership given the other covariates
    covariates <- attr(terms(formula(fit), data = data), "term.labels")
    covariates <- setdiff(covariates[!grepl("^strata\\(", covariates)], c(variable, paste0("`", variable, "`")))
    form <- paste(variable, "~", if (length(covariates) > 0) paste(covariates, collapse = " + ") else "1")

    allRes <- list()
    rwt <- numeric(nrow(data))
    for (level in as.character(lev)) {
      indexes <- which(data[, variable] == level)
      if (length(indexes) > 0) {
        df1 <- data[indexes, ]
        ndf <- rbind(df0, df1)
        ndf[, variable] <- factor(ndf[, variable])
        model <- glm(as.formula(form), ndf, family = "binomial")
        allRes[[level]] <- predict(model, newdata = data, type = "response")
        rwt[indexes] <- 1 / allRes[[level]][indexes]
      }
    }

    nform <- paste(as.character(formula(fit))[2], "~", variable)
    nfit <- coxph(as.formula(nform), data = data, weights = rwt)

    pred <- survexp(as.formula(paste("~", variable)), data = data, ratetable = nfit)

    # remove leading zeros
    # while survexp returns non monotonic results
    if (length(dim(pred$surv)) == 2) {
      for (i in 1:ncol(pred$surv)) {
        for (j in nrow(pred$surv):2) {
          if (pred$surv[j, i] > pred$surv[j - 1, i]) {
            pred$surv[j - 1, i] <- 1
          }
        }
      }
    }

    curve <- data.frame(
      time = rep(c(0, pred$time), length(lev)),
      variable = factor(rep(lev, each = 1 + length(pred$time))),
      surv = c(rbind(1, pred$surv))
    )
  }

# Curves weighted to a reference population
ggadjustedcurves.marginal <-
  function(data, fit, variable) {
    time <- surv <- NULL

    lev <- sort(unique(data[, variable]))
    ndata <- data[
      rep(1:nrow(data), each = length(lev)),
      setdiff(colnames(data), variable)
    ]
    ndata[, variable] <- rep(lev, nrow(data))

    pred <- survexp(as.formula(paste("~", variable)),
      data = ndata,
      ratetable = fit
    )
    # remove leading zeros
    # while survexp returns non monotonic results
    if (length(dim(pred$surv)) == 2) {
      for (i in 1:ncol(pred$surv)) {
        for (j in nrow(pred$surv):2) {
          if (pred$surv[j, i] > pred$surv[j - 1, i]) {
            pred$surv[j - 1, i] <- 1
          }
        }
      }
    }

    curve <- data.frame(
      time = rep(c(0, pred$time), length(lev)),
      variable = factor(rep(lev, each = 1 + length(pred$time))),
      surv = c(rbind(1, pred$surv))
    )
  }

# One curve for the whole population
ggadjustedcurves.single <-
  function(data, fit) {
    time <- surv <- variable <- NULL

    pred <- survexp(~1, data = data, ratetable = fit)

    curve <- data.frame(
      time = c(0, pred$time),
      variable = "total",
      surv = c(1, pred$surv)
    )
  }

# Hazard ratios with confidence intervals
get_forestplot <-
  function(fit, data, xlab = "", ylab = "Hazard Ratio (95% CI)", sigcolor = "red") {
    indata <- .get_data(fit, data)
    fit_summary <- summary(fit)
    coef_table <- fit_summary$coefficients
    plotdata <- data.frame(
      predictor = as.character(rownames(coef_table)),
      hazard_ratio = as.numeric(round(coef_table[, 2], 3)),
      upper = as.numeric(coef_table[, 2]) + 1.96 * as.numeric(coef_table[, 3]),
      lower = as.numeric(coef_table[, 2]) - 1.96 * as.numeric(coef_table[, 3]),
      pvalue = as.numeric(round(coef_table[, 5], 3)),
      stringsAsFactors = FALSE
    )
    plotdata$predictor <- factor(plotdata$predictor, levels = plotdata$predictor)
    plotdata[, "sig"] <- ifelse(plotdata$pvalue < 0.05, "Yes", "No")
    plotdata[plotdata$pvalue < 0.05, "annotation"] <- paste(round(plotdata[plotdata$pvalue < 0.05, "hazard_ratio"], 3), " (p value ", round(plotdata[plotdata$pvalue < 0.05, "pvalue"], 3), "*)", sep = "")
    plotdata[plotdata$pvalue < 0.01, "annotation"] <- paste(round(plotdata[plotdata$pvalue < 0.01, "hazard_ratio"], 3), " (p value ", round(plotdata[plotdata$pvalue < 0.01, "pvalue"], 3), "**)", sep = "")
    plotdata[plotdata$pvalue < 0.001, "annotation"] <- paste(round(plotdata[plotdata$pvalue < 0.001, "hazard_ratio"], 3), " (p value ", round(plotdata[plotdata$pvalue < 0.001, "pvalue"], 3), "***)", sep = "")
    plotdata[is.na(plotdata$annotation), "annotation"] <- paste(round(plotdata[is.na(plotdata$annotation), "hazard_ratio"], 3), " (p value ", round(plotdata[is.na(plotdata$annotation), "pvalue"], 3), ")", sep = "")

    p <- ggplot(data = plotdata, aes(x = predictor, y = hazard_ratio, ymin = lower, ymax = upper, color = sig)) +
      geom_errorbar(width = 0.2) +
      geom_point() +
      geom_text(aes(label = plotdata$annotation), vjust = -1, hjust = 0.5) +
      geom_hline(yintercept = 1, lty = 2) +
      coord_flip() +
      xlab(xlab) +
      ylab(ylab) +
      scale_x_discrete(limits = rev(plotdata$predictor)) +
      scale_colour_manual(name = "Significant", values = c("No" = "black", "Yes" = sigcolor), labels = c("No", "Yes")) +
      theme(
        axis.title = element_text(size = 10),
        axis.text = element_text(size = 15),
        axis.line = element_line(linewidth = 1, colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(),
        legend.key = element_blank(),
        legend.title = element_text(size = 13),
        legend.position = "none",
        plot.title = element_text(size = 18, hjust = 0),
        axis.text.x = element_text(colour = "black", size = 12, angle = 0),
        axis.text.y = element_text(colour = "black", size = 12)
      )
    return(p)
  }
