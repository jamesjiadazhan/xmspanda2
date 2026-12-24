# Survival curves (adjusted curves adapted from survminer, GPL-2)

# Survival curves of a Cox model, adjusted for the other covariates.
# variable: column of the groups (default: the strata of the model). method: "single" (one curve for all
# samples), "average", "conditional" or "marginal", see the functions ggadjustedcurves.* below.
# concordance, rsquare, L_ratio_test, waldtest, logrank: which statistics are written into the plot.
# The number at risk and the cumulative number of events can be added below the curves.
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

    # ---- Default arguments ----

    if (is.null(reference)) {
      reference <- indata
    }

    if (is.null(variable)) {
      # is there a 'strata' component?
      term.labels <- attr(terms(fit$formula), "term.labels")
      strata.term.labels <- grep(term.labels, pattern = "strata(", fixed = TRUE, value = TRUE)
      if (length(strata.term.labels) > 0) {
        # "strata(group)" -> "group"
        variable <- gsub(strata.term.labels, pattern = "strata(", replacement = "", fixed = TRUE)[1]
        variable <- gsub(variable, pattern = "[\\) ]", replacement = "")
        cat("The variable argument is missing. Using", variable, "as extracted from strata\n")
      } else {
        # if not then leave variable = NULL
        method <- "single"
      }
    }

    # the tables need groups
    if (method == "single") {
      add.risk.table <- FALSE
      add.cumulative.events <- FALSE
    }

    # ---- Coordinates of the curves ----

    # table with the columns time, variable (group) and surv (survival probability)
    curve <- switch(method,
      single = ggadjustedcurves.single(indata, fit),
      average = ggadjustedcurves.average(indata, fit, variable),
      conditional = suppressWarnings(ggadjustedcurves.conditional(indata, fit, variable, reference)),
      marginal = ggadjustedcurves.marginal(indata, fit, variable)
    )

    # time axis: rounded up to the next multiple of 100, with five steps
    timepoints <- unique(curve$time)
    mintime <- 0
    maxtime <- ceiling(max(timepoints) / 100) * 100
    if (xincrement == "auto") {
      xincrement <- maxtime / 5
    }

    # ---- Statistics written into the plot ----

    # text such as "Concordance = 0.712", filled with spaces up to the given width
    statistic_label <- function(name, value, width) {
      sprintf(paste0("%-", width, "s"), paste0(name, " = ", format(round(value, 3), nsmall = 3)))
    }
    sfit <- summary(fit)
    statistics <- c(
      if (concordance == TRUE) statistic_label("Concordance", sfit$concordance[1], 46),
      if (rsquare == TRUE) statistic_label("R-square", sfit$rsq[1], 49),
      if (L_ratio_test == TRUE) statistic_label("Likelihood ratio test p-value", sfit$logtest[3], 39),
      if (waldtest == TRUE) statistic_label("Wald test p-value", sfit$waldtest[3], 43),
      if (logrank == TRUE) statistic_label("Log-rank test p-value", sfit$sctest[3], 41)
    )

    # one below the other, starting in the upper right corner
    annotations <- list()
    ydecrease <- 0
    for (label in statistics) {
      annotations[[length(annotations) + 1]] <- annotate("text",
        label = label, x = (maxtime - 120), y = (1 - ydecrease)
      )
      ydecrease <- ydecrease + 0.04
    }

    # ---- Plot of the curves ----

    # colors given by the user are assigned to the groups
    if (length(linecolor) == 1 & linecolor[1] == "auto") {
      scale_color_value <- NULL
      table_group_color <- NULL
    } else {
      group <- levels(factor(curve$variable))
      names(linecolor) <- group
      scale_color_value <- scale_colour_manual(values = linecolor)
      table_group_color <- linecolor
    }

    p1 <- ggplot(curve, aes(x = time, y = surv)) +
      geom_step(aes(color = factor(variable)), linewidth = size) +
      labs(color = variable) +
      xlab(xlab) +
      ylab(ylab) +
      ggtitle(plottitle) +
      scale_color_value +
      annotations +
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
    plot <- list(p1)

    # ---- Tables below the curves ----

    # number at risk (events = FALSE) or cumulative number of events (events = TRUE) in each group
    group_table <- function(events) {
      group_formula <- as.formula(paste(as.character(fit$call$formula)[2], "~", variable, sep = " "))
      survival_table(survfit(group_formula, data = indata),
        times = seq(0, maxtime, by = xincrement), events = events,
        labels = levels(factor(indata[, variable])), palette = table_group_color
      ) + theme(
        legend.position = "none",
        plot.margin = unit(c(5.5, 5.5, 5.5, 28), "pt"),
        axis.line = element_blank()
      )
    }
    if (add.risk.table == TRUE) {
      plot[[length(plot) + 1]] <- group_table(events = FALSE)
    }
    if (add.cumulative.events == TRUE) {
      plot[[length(plot) + 1]] <- group_table(events = TRUE)
    }

    # Relative heights: the tables get more space if there are more than two groups; the curves always
    # get at least half of the space that they have with two groups
    extra_groups <- max(0, length(levels(curve$variable)) - 2)
    table_height <- 0.15 + extra_groups * 0.3
    heights <- case_when(
      length(plot) == 1 ~ 1,
      length(plot) == 2 ~ c(max(0.85 - extra_groups * 0.3, 0.425), table_height),
      .default = c(max(0.7 - extra_groups * 0.6, 0.35), table_height, table_height)
    )
    p <- arrange_plots(plotlist = plot, nrow = length(plot), heights = heights)
    return(p)
  }

# Coordinates of the curves, starting with a survival probability of 1 at time 0.
# pred: result of survexp(), lev: names of the groups
curve_table <- function(pred, lev) {
  data.frame(
    time = rep(c(0, pred$time), length(lev)),
    variable = factor(rep(lev, each = 1 + length(pred$time))),
    surv = c(rbind(1, pred$surv))
  )
}

# survexp() can return curves that are not monotonic: if a value is larger than the value before it,
# the value before it (e.g. a leading zero) is set to 1
remove_leading_zeros <- function(surv) {
  if (length(dim(surv)) == 2) {
    for (i in 1:ncol(surv)) {
      for (j in nrow(surv):2) {
        if (surv[j, i] > surv[j - 1, i]) {
          surv[j - 1, i] <- 1
        }
      }
    }
  }
  surv
}

# Average of the predicted curves of the samples in each group
ggadjustedcurves.average <-
  function(data, fit, variable) {
    lev <- sort(unique(data[, variable]))
    pred <- survexp(as.formula(paste("~", variable)),
      data = data,
      ratetable = fit
    )

    curve <- curve_table(pred, lev)
  }

# Curves for a balanced population: each sample is weighted with 1 / probability of its group given the
# other covariates (logistic regression of the group against the reference population)
ggadjustedcurves.conditional <-
  function(data, fit, variable, reference) {
    lev <- sort(unique(data[, variable]))
    reference[, variable] <- "_reference_"
    df0 <- reference
    # model of the group membership given the other covariates
    covariates <- attr(terms(formula(fit), data = data), "term.labels")
    covariates <- covariates[!grepl("^strata\\(", covariates)]
    covariates <- setdiff(covariates, c(variable, paste0("`", variable, "`")))
    form <- paste(variable, "~", if (length(covariates) > 0) paste(covariates, collapse = " + ") else "1")

    # weights of the samples in each group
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

    # weighted model with the group as only variable
    nform <- paste(as.character(formula(fit))[2], "~", variable)
    nfit <- coxph(as.formula(nform), data = data, weights = rwt)

    pred <- survexp(as.formula(paste("~", variable)), data = data, ratetable = nfit)

    pred$surv <- remove_leading_zeros(pred$surv)
    curve <- curve_table(pred, lev)
  }

# Average of the predicted curves if all samples were in the same group, for each group
ggadjustedcurves.marginal <-
  function(data, fit, variable) {
    lev <- sort(unique(data[, variable]))
    # each sample is used once for every group
    ndata <- data[
      rep(1:nrow(data), each = length(lev)),
      setdiff(colnames(data), variable)
    ]
    ndata[, variable] <- rep(lev, nrow(data))

    pred <- survexp(as.formula(paste("~", variable)),
      data = ndata,
      ratetable = fit
    )
    pred$surv <- remove_leading_zeros(pred$surv)
    curve <- curve_table(pred, lev)
  }

# One curve for the whole population
ggadjustedcurves.single <-
  function(data, fit) {
    pred <- survexp(~1, data = data, ratetable = fit)

    curve <- data.frame(
      time = c(0, pred$time),
      variable = "total",
      surv = c(1, pred$surv)
    )
  }

# Forest plot of a Cox model: hazard ratios with 95% intervals and p-values.
# Variables with p < 0.05 are shown in the color sigcolor.
get_forestplot <-
  function(fit, data, xlab = "", ylab = "Hazard Ratio (95% CI)", sigcolor = "red") {
    indata <- .get_data(fit, data)
    fit_summary <- summary(fit)
    coef_table <- fit_summary$coefficients
    # one row per variable of the model
    plotdata <- data.frame(
      predictor = as.character(rownames(coef_table)),
      hazard_ratio = as.numeric(round(coef_table[, 2], 3)),
      # 95% limits, calculated on the log scale
      upper = as.numeric(exp(coef_table[, 1] + 1.96 * coef_table[, 3])),
      lower = as.numeric(exp(coef_table[, 1] - 1.96 * coef_table[, 3])),
      pvalue = as.numeric(round(coef_table[, 5], 3)),
      stringsAsFactors = FALSE
    )
    plotdata$predictor <- factor(plotdata$predictor, levels = plotdata$predictor)
    plotdata[, "sig"] <- ifelse(plotdata$pvalue < 0.05, "Yes", "No")

    # label "hazard ratio (p value ...)" with one to three stars; a stricter threshold replaces the label
    hazard_label <- function(rows, stars) {
      paste0(
        round(plotdata[rows, "hazard_ratio"], 3),
        " (p value ", round(plotdata[rows, "pvalue"], 3), stars, ")"
      )
    }
    plotdata[plotdata$pvalue < 0.05, "annotation"] <- hazard_label(plotdata$pvalue < 0.05, "*")
    plotdata[plotdata$pvalue < 0.01, "annotation"] <- hazard_label(plotdata$pvalue < 0.01, "**")
    plotdata[plotdata$pvalue < 0.001, "annotation"] <- hazard_label(plotdata$pvalue < 0.001, "***")
    not_significant <- is.na(plotdata$annotation)
    plotdata[not_significant, "annotation"] <- hazard_label(not_significant, "")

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
