# Tukey post-hoc tests

# Differences between groups with confidence intervals for one factor; red: adjusted p < 0.05.
# `tukey` is one element of the result of TukeyHSD() (columns diff, lwr, upr, p adj).
plot_tukey_factor <- function(tukey, y_label, cex.plots, legend_size) {
  tukey.out <- as.data.frame(tukey)
  means <- tukey.out$diff
  categories <- row.names(tukey.out)
  ci.low <- tukey.out$lwr
  ci.up <- tukey.out$upr
  padj <- tukey.out$`p adj`

  # 1: significant, 0: not significant
  padjbool <- rep(0, length(padj))
  padjbool <- replace(padjbool, which(padj < 0.05), 1)

  # one row per comparison; cbind() makes text of all columns, so convert the numbers back
  tmp1 <- cbind(categories, means, ci.low, ci.up, padj, padjbool)
  tmp1 <- as.data.frame(tmp1)
  tmp1[, -c(1)] <- apply(tmp1[, -c(1)], 2, function(x) {
    as.numeric(as.character(x))
  })
  tmp1$categories <- factor_in_order(tmp1$categories)

  ggplot(tmp1, aes(y = means, x = categories, colour = factor(padjbool))) +
    geom_point() +
    geom_errorbar(aes(ymin = ci.low, ymax = ci.up), width = 0.1) +
    coord_flip() +
    geom_hline(yintercept = 0, lty = 2, col = "blue") +
    theme_bw() +
    ylab(as.character(y_label)) +
    labs(fill = "p<0.05") +
    theme(
      legend.text = element_text(size = legend_size * cex.plots, color = "black"),
      panel.border = element_blank(), panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.spacing = unit(1, "lines"),
      axis.line = element_line(colour = "black", linewidth = 1),
      axis.text = element_text(size = 9 * cex.plots),
      axis.title = element_text(size = 11 * cex.plots, face = "bold"),
      plot.title = element_text(hjust = 0.5, size = 12 * cex.plots),
      axis.ticks.length = unit(-0.05, "in"),
      axis.text.y = element_text(margin = unit(c(0.3, 0.3, 0.3, 0.3), "cm")),
      axis.text.x = element_text(margin = unit(c(0.3, 0.3, 0.3, 0.3), "cm")),
      axis.ticks.x = element_blank(),
      aspect.ratio = 1,
      legend.background = element_rect(color = "black", fill = "white"),
      strip.background = element_rect(colour = "#f0f0f0", fill = "#f0f0f0"),
      strip.text = element_text(face = "bold")
    ) +
    # the colors belong to the values, also if all or none of the comparisons are significant
    scale_color_manual(
      values = c("0" = "blue", "1" = "red"), breaks = c("0", "1"), labels = c("padj>=0.05", "padj<0.05")
    )
}

# Tukey tests of a two-way ANOVA: one plot for factor 1, factor 2 and their interaction, and the legend
# in the fourth place of the page. `tukey.res` is the result of TukeyHSD(); `y.axis.label` has one label
# per plot.
plotTukeyHSD1 <-
  function(tukey.res,
           x.axis.label = "Comparison",
           y.axis.label = "Effect Size",
           plot.cex.axis = 0.7, var.name = NA) {
    # name of the feature in the titles
    if (!is_missing(var.name)) {
      title.sub <- paste0(" (", var.name, ")")
    } else {
      title.sub <- ""
    }

    # plots without a legend
    res1 <- lapply(1:length(tukey.res), function(j) {
      p1 <- plot_tukey_factor(tukey.res[[j]], y.axis.label[j], plot.cex.axis, legend_size = 10) +
        xlab("Comparison")
      if (j <= 3) {
        p1 <- p1 + ggtitle(paste0("TukeyHSD: Factor ", c("1", "2", "1x2")[j], title.sub))
      }
      p1 + theme(legend.position = "none")
    })

    # the first plot again, only to get the legend
    legend_plot <- plot_tukey_factor(tukey.res[[1]], y.axis.label[1], plot.cex.axis, legend_size = 8) +
      theme(legend.title = element_blank())

    arrange_plots(res1[[1]], res1[[2]], res1[[3]], extract_legend(legend_plot), nrow = 2, ncol = 2)
  }
