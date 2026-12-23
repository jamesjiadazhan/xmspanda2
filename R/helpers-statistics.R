# Small statistical helpers that only need base R.

# p-value of a correlation coefficient (Student's t distribution)
cor_pvalue <- function(r, n) {
  2 * pt(abs(sqrt(n - 2) * r / sqrt(1 - r^2)), n - 2, lower.tail = FALSE)
}

# Storey q-values; the proportion of true null hypotheses is estimated with the
# smoother method, or from a single lambda when that is not possible.
storey_qvalues <- function(p) {
  keep <- !is.na(p)
  pval <- p[keep]
  if (length(pval) == 0 || min(pval) < 0 || max(pval) > 1) {
    stop("p-values not in valid range [0, 1].")
  }

  # estimate the proportion of true null hypotheses (pi0) from the number of large p-values
  lambda <- seq(0.05, 0.95, 0.05)
  pi0 <- vapply(lambda, function(l) mean(pval >= l) / (1 - l), numeric(1))
  fit <- try(smooth.spline(lambda, pi0, df = 3), silent = TRUE)
  pi0 <- if (inherits(fit, "try-error")) 0 else min(predict(fit, x = lambda)$y[length(lambda)], 1)
  # the spline failed or gave 0: use only the largest p-value
  if (pi0 <= 0) {
    lambda <- max(pval)
    if (lambda >= 1) stop("The proportion of true null hypotheses can not be estimated.")
    pi0 <- min(mean(pval >= lambda) / (1 - lambda), 1)
  }

  # q-values in the original order; missing p-values stay NA
  m <- length(pval)
  o <- order(pval, decreasing = TRUE)
  p[keep] <- pi0 * pmin(1, cummin(pval[o] * m / (m:1)))[order(o)]
  p
}

# p-values adjusted for multiple testing:
#   "BH", "BY", "bonferroni", "none": stats::p.adjust()
#   "ST": Storey q-values
#   "Strimmer": q-values of the package fdrtool, which also draws fdrtool.pdf
adjust_pvalues <- function(p, fdrmethod) {
  if (fdrmethod == "Strimmer") {
    pdf("fdrtool.pdf")
    on.exit(try(dev.off(), silent = TRUE))
  }
  case_when(
    fdrmethod %in% c("BH", "BY", "bonferroni", "none") ~ p.adjust(p, method = fdrmethod),
    fdrmethod == "ST" ~ storey_qvalues(p),
    fdrmethod == "Strimmer" ~ suppressWarnings(fdrtool(as.vector(p), statistic = "pvalue", verbose = FALSE))$qval,
    .default = stop("Unknown fdrmethod: ", fdrmethod)
  )
}

# Area under the ROC curve and its coordinates. Higher scores are expected for
# the last class; ties are handled as in the Mann-Whitney statistic.
roc_curve <- function(score, class) {
  class <- factor(if (is.data.frame(class)) class[[1]] else class)
  if (nlevels(class) != 2) stop("The ROC curve needs exactly two classes.")
  score <- as.numeric(score)

  # rates for each cutoff, from the highest score to the lowest one
  positive <- class == levels(class)[2]
  cutoffs <- sort(unique(score), decreasing = TRUE)
  tpr <- c(0, vapply(cutoffs, function(x) mean(score[positive] >= x), numeric(1)))
  fpr <- c(0, vapply(cutoffs, function(x) mean(score[!positive] >= x), numeric(1)))
  coordinates <- cbind("False positive rate" = fpr, "True positive rate" = tpr)
  list(auc = two_class_auc(score[!positive], score[positive]), coordinates = coordinates)
}

# AUC from the ranks: probability that a case has a higher value than a control
two_class_auc <- function(controls, cases) {
  ranks <- rank(c(controls, cases))
  n0 <- length(controls)
  n1 <- length(cases)
  (sum(ranks[n0 + seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n0 * n1)
}

# Mean AUC of all pairs of classes (Hand and Till, 2001). The direction of each
# comparison is chosen from the medians.
multiclass_auc <- function(response, predictor, levels = base::levels(as.factor(response))) {
  if (length(unique(response)) < 2) stop("'response' must have at least two levels")
  response <- as.character(response)
  predictor <- as.numeric(predictor)
  levels <- levels[levels %in% response]
  pairs <- combn(levels, 2)
  mean(apply(pairs, 2, function(pair) {
    directed_auc(predictor[response == pair[1]], predictor[response == pair[2]])
  }))
}

# AUC of two classes; the class with the higher median is used as cases
directed_auc <- function(controls, cases) {
  auc <- two_class_auc(controls, cases)
  if (median(controls) <= median(cases)) auc else 1 - auc
}

# Bootstrap confidence interval of the AUC: 2.5%, 50% and 97.5% quantiles
auc_confint <- function(response, predictor, n_boot = 2000) {
  groups <- split(as.numeric(predictor), factor(response))
  if (length(groups) != 2) stop("The confidence interval of the AUC needs exactly two classes.")
  # use the class with the higher median as cases
  flip <- median(groups[[1]]) > median(groups[[2]])
  # bootstrap sample of one class
  draw <- function(x) x[sample.int(length(x), replace = TRUE)]
  auc <- replicate(n_boot, two_class_auc(draw(groups[[1]]), draw(groups[[2]])))
  unname(quantile(if (flip) 1 - auc else auc, c(0.025, 0.5, 0.975)))
}

# Agreement of two partitions, corrected for chance (Hubert and Arabie, 1985)
adjusted_rand_index <- function(x, y) {
  tab <- table(as.vector(x), as.vector(y))
  if (all(dim(tab) == 1)) {
    return(1)
  }
  # number of pairs that are together in both partitions, in x, and in y
  both <- sum(choose(tab, 2))
  rows <- sum(choose(rowSums(tab), 2))
  cols <- sum(choose(colSums(tab), 2))
  expected <- rows * cols / choose(sum(tab), 2)
  (both - expected) / ((rows + cols) / 2 - expected)
}

# Heteroscedasticity-consistent covariance matrix of the coefficients of a
# linear or generalized linear model (sandwich estimator). `type` is the weighting of the residuals; the
# names are the same as in sandwich::vcovHC().
robust_vcov <- function(model, type = "HC3") {
  X <- model.matrix(model)
  X <- X[, !is.na(coef(model)), drop = FALSE]

  # residuals and leverages (h) of the samples
  res <- if (inherits(model, "glm")) {
    as.vector(residuals(model, "working") * weights(model, "working"))
  } else {
    as.vector(residuals(model))
  }
  h <- hatvalues(model)
  n <- length(res)
  p <- as.integer(round(sum(h)))

  # estimated variance of each sample
  omega <- switch(type,
    const = rep(sum(res^2) / (n - ncol(X)), n),
    HC = ,
    HC0 = res^2,
    HC1 = res^2 * n / (n - ncol(X)),
    HC2 = res^2 / (1 - h),
    HC3 = res^2 / (1 - h)^2,
    HC4 = res^2 / (1 - h)^pmin(4, n * h / p),
    HC4m = res^2 / (1 - h)^(pmin(1, n * h / p) + pmin(1.5, n * h / p)),
    HC5 = res^2 / sqrt((1 - h)^pmin(n * h / p, pmax(4, n * 0.7 * max(h) / p))),
    stop("Unknown type of robust covariance matrix: ", type)
  )
  bread <- summary(model)$cov.unscaled
  bread %*% crossprod(sqrt(omega) * X) %*% bread
}

# Tukey-adjusted p-values for all pairwise comparisons of the estimated means of
# a mixed model fitted with nlme (all combinations of the factor levels)
pairwise_lme_pvalues <- function(model, data, factors) {
  # one row for each estimated mean
  grid <- expand.grid(lapply(data[factors], levels))
  X <- model.matrix(delete.response(terms(model)), grid, contrasts.arg = model$contrasts)
  beta <- nlme::fixef(model)
  V <- vcov(model)
  term_df <- model$fixDF$X

  # test the difference of each pair; the smallest degrees of freedom of its terms are used
  pairs <- combn(nrow(grid), 2)
  p <- apply(pairs, 2, function(i) {
    k <- X[i[1], ] - X[i[2], ]
    t_value <- sum(k * beta) / sqrt(c(k %*% V %*% k))
    df <- min(term_df[abs(k) > 1e-4])
    ptukey(sqrt(2) * abs(t_value), nrow(grid), df, lower.tail = FALSE)
  })

  # Names of the comparisons, e.g. "a - b". Labels with "-", "+", "*" or "/" are put in brackets.
  labels <- do.call(paste, lapply(factors, function(f) mean_label(grid[[f]], f)))
  if (any(grepl("[-+*/ ]", labels)) || length(factors) > 1) {
    labels <- ifelse(grepl("[-+*/]", labels), paste0("(", labels, ")"), labels)
  }
  names(p) <- paste(labels[pairs[1, ]], labels[pairs[2, ]], sep = " - ")
  p
}

# Numeric levels are prefixed with the name of the factor
mean_label <- function(x, name) {
  x <- as.character(x)
  if (any(!is.na(suppressWarnings(as.numeric(x))))) paste0(name, x) else x
}

# Outliers in high dimensions (PCOut; Filzmoser, Maronna and Werner, 2008).
# Returns the final weight of each row; 0 marks an outlier.
pcout_weights <- function(x, explained = 0.99, plot = FALSE) {
  x <- as.matrix(x)
  # scale the columns with median and median absolute deviation
  robust_scale <- function(m) scale(m, center = apply(m, 2, median), scale = apply(m, 2, mad))
  # weight of a distance: 1 below the lower limit, 0 above the upper limit, decreasing in between
  biweight <- function(d, lower, upper) {
    w <- (1 - ((d - lower) / (upper - lower))^2)^2
    w[d < lower] <- 1
    w[d > upper] <- 0
    w
  }

  # robust principal components that explain the given proportion of the variance
  x <- robust_scale(x)
  decomposition <- svd(scale(x, TRUE, FALSE))
  variance <- decomposition$d^2 / (nrow(x) - 1)
  n_pc <- which(cumsum(variance) / sum(variance) > explained)[1]
  scores <- robust_scale(x %*% decomposition$v[, seq_len(n_pc), drop = FALSE])

  # location outliers: components with a high kurtosis get more weight
  kurtosis <- abs(colMeans(scores^4) - 3)
  d <- sqrt(rowSums(sweep(scores, 2, kurtosis / sum(kurtosis), "*")^2))
  d_location <- d * sqrt(qchisq(0.5, n_pc)) / median(d)
  w_location <- biweight(d_location, quantile(d_location, 1 / 3), median(d_location) + 2.5 * mad(d_location))

  # scatter outliers: all components have the same weight
  d <- sqrt(rowSums(scores^2))
  d_scatter <- d * sqrt(qchisq(0.5, n_pc)) / median(d)
  w_scatter <- biweight(d_scatter, sqrt(qchisq(0.25, n_pc)), sqrt(qchisq(0.99, n_pc)))

  # combine both weights; samples with a combined weight below 0.25 become 0
  weight <- (w_location + 0.25) * (w_scatter + 0.25) / 1.25^2
  final <- round(weight + 0.25)
  names(final) <- rownames(x)

  if (plot) {
    op <- par(mfrow = c(3, 2), mar = c(4, 4, 2, 2))
    on.exit(par(op))
    panels <- list(
      "Distance (location)" = d_location, "Weight (location)" = w_location,
      "Distance (scatter)" = d_scatter, "Weight (scatter)" = w_scatter,
      "Weight (combined)" = weight, "Final 0/1 weight" = final
    )
    for (label in names(panels)) plot(panels[[label]], xlab = "Index", ylab = label)
  }
  final
}

# Random numbers from a normal distribution truncated from above. Uses log
# probabilities, so limits far in the tail are no problem.
rnorm_below <- function(n, mean, sd, upper) {
  qnorm(log(runif(n)) + pnorm(upper, mean, sd, log.p = TRUE), mean, sd, log.p = TRUE)
}

# Module eigengene: first principal component of the scaled features of a
# module, with the sign of their average
module_eigengene <- function(X) {
  X <- scale(X)
  average <- rowMeans(X, na.rm = TRUE)
  # missing values and constant features do not contribute
  X[!is.finite(X)] <- 0
  eigengene <- svd(t(X), nu = 1, nv = 1)$v[, 1]
  if (isTRUE(cor(average, eigengene) < 0)) -eigengene else eigengene
}

# Merge clusters of variables (columns of X) with correlated eigengenes, as done
# for WGCNA modules. Label 0 is used for unassigned variables.
merge_close_clusters <- function(X, labels, cut_height) {
  X <- as.matrix(X)
  repeat {
    ids <- setdiff(levels(factor(labels)), "0")
    if (length(ids) < 2) {
      return(labels)
    }
    # one column per cluster, in the order of a dendrogram
    eigengenes <- vapply(ids, function(id) {
      module_eigengene(X[, labels == id, drop = FALSE])
    }, numeric(nrow(X)))
    if (length(ids) > 2) {
      ids <- ids[hclust(as.dist(1 - cor(eigengenes)), method = "average")$order]
      eigengenes <- eigengenes[, ids]
    }

    # clusters in the same branch are merged; stop when there is nothing to merge
    branch <- cutree(hclust(as.dist(1 - cor(eigengenes)), method = "average"), h = cut_height)
    if (!anyDuplicated(branch)) {
      return(labels)
    }
    # the merged cluster gets the label of its first member
    for (b in unique(branch)) {
      members <- as.numeric(ids[branch == b])
      labels[labels %in% members] <- members[1]
    }
  }
}

# Random training sets of size `ntrain`, one per row. With strat = TRUE, the
# classes have the same proportions as in all data.
random_training_sets <- function(y, ntrain, niter, strat = TRUE) {
  y <- as.factor(y)
  if (!strat) {
    return(t(replicate(niter, sample(length(y), ntrain))))
  }

  # number of samples from each class, then random members of each class
  sizes <- largest_remainder(c(table(y)) / length(y) * ntrain, ntrain)
  if (any(sizes < 1)) stop("At least one class is not represented in the training sets.")
  sets <- lapply(seq_along(sizes), function(k) {
    members <- which(y == levels(y)[k])
    replicate(niter, members[sample.int(length(members), sizes[k])])
  })
  sets <- lapply(sets, function(s) matrix(s, ncol = niter))
  t(do.call(rbind, sets))
}

# Round so that the sum is `total`: round down, then round up the values with the largest remainders
largest_remainder <- function(x, total) {
  rounded <- floor(x)
  missing <- total - sum(rounded)
  up <- head(order(x - rounded, decreasing = TRUE), max(0, missing))
  rounded[up] <- ceiling(x[up])
  rounded
}
