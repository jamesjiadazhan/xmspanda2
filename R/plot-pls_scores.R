# PLS score plots

# Score plots of the first three components of a PLS model (component 1 vs 2, 1 vs 3, 2 vs 3).
# `plsres` is the PLS model and `plsvar` the variation (in %) explained by each component; the first
# column of `samplelabels` has the classes.
get_plsplots <-
  function(X, plsres, plsvar, samplelabels, filename = NA, ncomp = 5, center = TRUE, scale = TRUE, legendcex = 0.5,
           outloc = getwd(), col_vec = NA, sample.col.opt = "default", alphacol = 0.3, legendlocation = "topright",
           class_levels = NA, pca.cex.val = 0.8, pls.ellipse = TRUE, ellipse.conf.level = 0.95,
           main_text = "PLS-DA score plots", alphabetical.order = FALSE) {
    result <- plsres
    r1 <- plsvar

    # class of every sample, in the order of the input unless alphabetical.order = TRUE
    samplelabels <- as.data.frame(samplelabels)
    samplelabels <- as.factor(samplelabels[, 1])
    if (alphabetical.order == FALSE) {
      samplelabels <- factor_in_order(samplelabels)
    }
    sample_levels <- levels(as.factor(samplelabels))
    if (is_missing(class_levels)) {
      class_levels <- sample_levels
    }

    # one color per class
    col_vec <- palette_colors(sample.col.opt, n_colors = length(class_levels), alphacol = alphacol, custom = "ramp")
    col_per_group <- col_vec[1:length(sample_levels)]

    dir.create(outloc, showWarnings = FALSE)
    setwd(outloc)

    # Score plot of the components a and b
    plot_pair <- function(a, b) {
      plot_scores(result,
        comp = c(a, b), group = as.factor(samplelabels), legend = TRUE,
        ellipse = pls.ellipse, title = main_text, col.per.group = col_per_group,
        X.label = paste0("PLS", a, " (", r1[a], "% variation)"),
        Y.label = paste0("PLS", b, " (", r1[b], "% variation)")
      )
    }

    if (result$ncomp > 1) {
      plot_pair(1, 2)
    }
    if (result$ncomp > 2) {
      plot_pair(1, 3)
      plot_pair(2, 3)
    }
  }
