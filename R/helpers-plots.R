# Helpers for ggplot2 figures

# Turn a vector of colors into a palette function for discrete_scale(): n -> the first n colors. More
# groups than colors give a warning and NA (no color).
color_palette <- function(values) {
  function(n) {
    if (n > length(values)) {
      warning("This palette has only ", length(values), " colors, but ", n, " are needed.", call. = FALSE)
    }
    unname(values)[seq_len(n)]
  }
}

# Function that finds about n nicely rounded breaks for an axis of a ggplot
pretty_axis_breaks <- function(n = 10) {
  function(x) pretty(x, n)
}

# Black and white theme without grid lines; with a frame around the panels or only the axis lines
theme_simple <- function(base_size = 12, border = FALSE) {
  half_line <- base_size / 2
  theme_bw(base_size = base_size) + theme(
    panel.border = if (border) element_rect(fill = NA, colour = "black", linewidth = 0.7) else element_blank(),
    panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
    axis.line = if (border) element_blank() else element_line(colour = "black", linewidth = 0.5),
    axis.text = element_text(color = "black"), legend.key = element_blank(),
    strip.background = element_rect(fill = "#F2F2F2", colour = "black", linewidth = 0.7),
    plot.margin = margin(half_line, half_line, half_line, half_line), legend.position = "top"
  )
}

# Convert a plot to a grob without opening a new window or an Rplots.pdf file
plot_to_grob <- function(p) {
  if (is.null(p) || inherits(p, "grob")) {
    return(p)
  }
  current <- dev.cur()
  pdf(NULL, width = 6, height = 6)
  hidden <- dev.cur()
  on.exit({
    dev.off(hidden)
    if (current > 1) dev.set(current)
  })
  ggplotGrob(p)
}

# Several plots (or grobs) on one page, filled by row. NULL leaves an empty place.
# The result is a ggplot object. With align = TRUE, the panels are lined up.
arrange_plots <- function(..., plotlist = NULL, ncol = NULL, nrow = NULL, widths = 1, heights = 1, legend = NULL, align = FALSE) {
  # size of the page: as square as possible unless ncol or nrow is given
  plots <- c(list(...), plotlist)
  if (is.null(ncol)) {
    ncol <- if (is.null(nrow)) ceiling(sqrt(length(plots))) else ceiling(length(plots) / nrow)
  }
  if (is.null(nrow)) nrow <- ceiling(length(plots) / ncol)
  grobs <- lapply(plots, function(p) {
    if (!is.null(legend) && is.ggplot(p)) p <- p + theme(legend.position = legend)
    plot_to_grob(p)
  })
  if (align) grobs <- align_grobs(grobs)

  # position of the columns and rows; the page has the coordinates 0 to 1
  widths <- rep_len(widths, ncol) / sum(rep_len(widths, ncol))
  heights <- rep_len(heights, nrow) / sum(rep_len(heights, nrow))
  left <- cumsum(widths) - widths
  bottom <- 1 - cumsum(heights)
  page <- ggplot() +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") +
    theme_void()

  # put each plot into its cell
  for (i in seq_len(min(length(grobs), ncol * nrow))) {
    if (is.null(grobs[[i]])) next
    column <- (i - 1) %% ncol + 1
    row <- (i - 1) %/% ncol + 1
    page <- page + annotation_custom(grobs[[i]],
      xmin = left[column], xmax = left[column] + widths[column],
      ymin = bottom[row], ymax = bottom[row] + heights[row]
    )
  }
  page
}

# Give all plots the same margins and panel sizes, if they have the same structure
align_grobs <- function(grobs) {
  used <- which(!vapply(grobs, is.null, logical(1)))
  for (size in c("widths", "heights")) {
    sizes <- lapply(grobs[used], function(g) g[[size]])
    if (length(unique(lengths(sizes))) == 1) {
      largest <- do.call(grid::unit.pmax, sizes)
      for (i in used) grobs[[i]][[size]] <- largest
    }
  }
  grobs
}

# Text as grob, e.g. for a title above several plots
text_label <- function(label, size = 14, face = "plain", color = "black", y = 0.5) {
  grid::textGrob(label, y = y, gp = grid::gpar(fontsize = size, fontface = face, col = color))
}

# Legend of a plot as grob (empty if the plot has no legend)
extract_legend <- function(p) {
  grobs <- plot_to_grob(p)$grobs
  is_legend <- vapply(grobs, function(g) grepl("^guide-box", g$name) && !inherits(g, "zeroGrob"), logical(1))
  if (any(is_legend)) grobs[[which(is_legend)[1]]] else grid::nullGrob()
}

# Scatter plot with regression line. x, y and group are names of columns in `data`; with a group, there is one
# line (and with facet = TRUE one panel) per group.
scatter_plot <- function(data, x, y, color = "black", group = NULL, palette = NULL,
                         line.color = color, line.fill = "lightgray",
                         conf.int = FALSE, fullrange = FALSE, shape = 20, size = 3,
                         title = NULL, xlab = x, ylab = y, facet = FALSE) {
  if (is.null(group)) {
    p <- ggplot(data, aes(x = .data[[x]], y = .data[[y]])) +
      geom_point(color = color, shape = shape, size = size) +
      geom_smooth(
        method = "lm", formula = y ~ x, se = conf.int, color = line.color, fill = line.fill, fullrange = fullrange
      )
  } else {
    p <- ggplot(data, aes(x = .data[[x]], y = .data[[y]], color = .data[[group]])) +
      geom_point(shape = shape, size = size) +
      geom_smooth(method = "lm", formula = y ~ x, se = conf.int, fill = line.fill, fullrange = fullrange) +
      labs(color = group)
    if (!is.null(palette)) p <- p + scale_color_manual(values = unname(palette))
    if (facet) p <- p + facet_wrap(group, scales = "free")
  }
  p + labs(title = title, x = xlab, y = ylab) + theme_simple(border = facet)
}

# Correlation coefficient and p-value as text, one line per group. Default position: upper left corner.
correlation_label <- function(mapping = NULL, method = "pearson", label.x = NULL, label.y = NULL) {
  layer(
    stat = StatCorrelation, geom = "text", mapping = mapping, position = "identity",
    params = list(method = method, label.x = label.x, label.y = label.y, parse = TRUE, na.rm = FALSE)
  )
}

# ggplot2 statistic for correlation_label(): one label per group
StatCorrelation <- ggproto("StatCorrelation", Stat,
  required_aes = c("x", "y"),
  default_aes = aes(label = after_stat(label), hjust = after_stat(hjust), vjust = after_stat(vjust)),
  dropped_aes = c("x", "y"),
  compute_group = function(data, scales, method = "pearson", label.x = NULL, label.y = NULL) {
    # no correlation if all x values are the same
    if (length(unique(data$x)) < 2) {
      return(data.frame())
    }
    test <- suppressWarnings(cor.test(data$x, data$y, method = method))
    # the label is an R expression (plotmath)
    p_label <- if (test$p.value < 2.2e-16) "italic(p) < 2.2e-16" else paste0("italic(p)~`=`~", signif(test$p.value, 2))
    # the labels of several groups are written below each other
    line <- abs(data$group[1])
    data.frame(
      label = paste0("italic(R)~`=`~", signif(test$estimate, 2), "*`,`~", p_label),
      x = if (is.null(label.x)) scales$x$dimension()[1] else as.numeric(label.x),
      y = if (is.null(label.y)) scales$y$dimension()[2] else as.numeric(label.y),
      hjust = 0, vjust = if (is.null(label.y)) 1.4 * line else 0.5
    )
  }
)

# p-value for the difference between groups: Wilcoxon test for two groups,
# Kruskal-Wallis test for more. With `ref.group`, each group is compared with it.
# If the groups differ from the x axis, one test is done for each x value.
group_pvalue <- function(mapping = NULL, data = NULL, paired = FALSE, ref.group = NULL,
                         label.x = NULL, label.y = NULL, size = 3.88) {
  layer(
    stat = StatGroupPvalue, geom = "text", mapping = mapping, data = data, position = "identity",
    params = list(
      paired = paired, ref.group = ref.group, label.x = label.x, label.y = label.y, size = size, vjust = 0, na.rm = FALSE
    )
  )
}

# ggplot2 statistic for group_pvalue(): one label per panel, x value or compared group
StatGroupPvalue <- ggproto("StatGroupPvalue", Stat,
  required_aes = c("x", "y"),
  default_aes = aes(label = after_stat(label), hjust = after_stat(hjust)),
  compute_panel = function(data, scales, paired = FALSE, ref.group = NULL, label.x = NULL, label.y = NULL) {
    x_value <- as.numeric(data$x)
    y <- if (is.null(label.y)) scales$y$dimension()[2] else as.numeric(label.y)
    if (!is.null(ref.group)) ref.group <- as.numeric(scales$x$map(as.character(ref.group)))
    # hjust: horizontal alignment of the text
    if (all(x_value == data$group)) {
      # the groups are the x axis: one test
      p <- group_test(data$y, x_value, paired, ref.group)
      x <- if (is.null(label.x)) scales$x$dimension()[1] else as.numeric(label.x)
      hjust <- 0.2
    } else {
      # several groups at each x value: one test per x value
      p <- lapply(split(data, x_value), function(d) group_test(d$y, d$group, paired, ref.group))
      x <- rep(sort(unique(x_value)), lengths(p))
      p <- do.call(c, unname(p))
      hjust <- 0.5
    }
    if (!is.null(ref.group)) {
      # one test per group, compared with the reference group
      x <- as.numeric(names(p))
      hjust <- 0.5
    }

    # text such as "p = 0.01" or "p < 2e-16"
    label <- format.pval(p, digits = 2)
    label <- ifelse(startsWith(label, "<"), sub("<", "p < ", label), paste("p =", label))
    data.frame(x = x, y = y, label = label, hjust = hjust, group = -1L)
  }
)

# p-value of the Wilcoxon (two groups) or Kruskal-Wallis test (more groups) for the values y; with a
# reference group, one Wilcoxon p-value for each of the other groups
group_test <- function(y, group, paired = FALSE, ref.group = NULL) {
  values <- split(y, group)
  wilcoxon <- function(a, b) suppressWarnings(wilcox.test(a, b, paired = paired)$p.value)
  if (!is.null(ref.group)) {
    ref <- as.character(ref.group)
    others <- setdiff(names(values), ref)
    return(vapply(values[others], wilcoxon, numeric(1), b = values[[ref]]))
  }
  if (length(values) < 2) stop("At least two groups are needed.")
  if (length(values) == 2) wilcoxon(values[[1]], values[[2]]) else kruskal.test(values)$p.value
}

# Score plot for a PCA or PLS model, with optional 95% confidence ellipses. comp: the two components in
# the plot; ind.names: names of the samples instead of points. PLS models with a numeric response have a
# second panel with the Y scores.
plot_scores <- function(model, comp = c(1, 2), group = NULL, col.per.group = NULL, col = NULL, ind.names = TRUE,
                        ellipse = FALSE, legend = FALSE, title = NULL, X.label = NULL, Y.label = NULL,
                        cex = 1, size.title = rel(1.2)) {
  is_pca <- inherits(model, "xmspanda_pca")
  blocks <- if (is_pca || inherits(model, "xmspanda_plsda")) "X" else c("X", "Y")
  group <- if (is.null(group)) factor(rep("1", nrow(model$X))) else factor(group)
  if (is.null(col.per.group)) col.per.group <- hcl.colors(nlevels(group), "Dark 3")

  # table of the scores: one row per sample and block
  scores <- do.call(rbind, lapply(blocks, function(b) {
    s <- model$variates[[b]][, comp]
    data.frame(
      x = s[, 1], y = s[, 2], group = group, name = rownames(model$X), Block = paste("Block:", b), row.names = NULL
    )
  }))

  # Default label of an axis; for a PCA with the percentage of the explained variance
  axis_label <- function(k) {
    if (is_pca) {
      paste0("PC", k, ": ", round(100 * model$prop_expl_var$X[k]), "% expl. var")
    } else {
      paste0("variate ", k)
    }
  }
  p <- ggplot(scores, aes(x = x, y = y, color = group)) +
    theme_bw() +
    theme(plot.title = element_text(size = size.title, face = "bold", hjust = 0.5)) +
    labs(
      title = title, x = if (is.null(X.label)) axis_label(comp[1]) else X.label,
      y = if (is.null(Y.label)) axis_label(comp[2]) else Y.label, color = "Legend"
    )

  # names or points; colored by group, or all with the color `col`
  if (is.null(col)) {
    p <- p + scale_color_manual(values = setNames(col.per.group[seq_len(nlevels(group))], levels(group)))
    marks <- if (ind.names) {
      geom_text(aes(label = name), size = 3.5 * cex, show.legend = FALSE)
    } else {
      geom_point(size = 2 * cex)
    }
  } else {
    marks <- if (ind.names) {
      geom_text(aes(label = name), size = 1.75 * cex, color = col)
    } else {
      geom_point(size = cex, color = col)
    }
  }
  # points of size 0 give the legend its symbols
  p <- p + geom_point(size = 0, key_glyph = "point") + marks +
    guides(color = guide_legend(override.aes = list(size = 3, shape = 16)))
  if (length(blocks) > 1) p <- p + facet_wrap(~Block, scales = "free")
  if (ellipse) {
    p <- p + geom_path(aes(x = x, y = y, color = group), data = score_ellipses(scores), show.legend = FALSE)
  }
  if (!legend) p <- p + theme(legend.position = "none")
  print(p)
  invisible(p)
}

# Points of the 95% confidence ellipses (bivariate normal distribution) of all groups with at least three
# samples
score_ellipses <- function(scores, level = 0.95, n = 100) {
  parts <- split(scores, list(scores$Block, scores$group), drop = TRUE)
  parts <- parts[vapply(parts, nrow, integer(1)) > 2]
  angle <- seq(0, 2 * pi, length.out = n)
  do.call(rbind, lapply(parts, function(d) {
    # the correlation gives the shape and direction of the ellipse
    shift <- acos(max(-1, min(1, cor(d$x, d$y))))
    radius <- sqrt(qchisq(level, 2))
    data.frame(
      x = mean(d$x) + radius * sd(d$x) * cos(angle + shift / 2),
      y = mean(d$y) + radius * sd(d$y) * cos(angle - shift / 2), group = d$group[1], Block = d$Block[1]
    )
  }))
}

# Box plot, optionally with all points or with lines between paired samples
# (samples in the same order in both groups)
box_plot <- function(data, x, y, color = NULL, palette = NULL, jitter = FALSE, paired = FALSE, title = NULL) {
  data[[x]] <- as.factor(data[[x]])
  mapping <- if (is.null(color)) aes() else aes(color = .data[[color]])
  p <- ggplot(data, aes(x = .data[[x]], y = .data[[y]]))
  if (paired) {
    # the first and second half of the rows are the two groups, so row i belongs to pair i
    data$pair <- rep_len(seq_len(ceiling(nrow(data) / 2)), nrow(data))
    p <- p + geom_boxplot(mapping, width = 0.5, position = "identity") +
      geom_line(aes(group = pair), data = data, color = "gray", linewidth = 0.4) +
      geom_point(mapping, size = 1.2)
  } else {
    # the points show the outliers already
    p <- p + geom_boxplot(mapping, width = 0.7, outlier.shape = if (jitter) NA else 19, position = position_dodge(0.8))
    if (jitter) p <- p + geom_point(mapping, position = position_jitterdodge(jitter.width = 0.4, dodge.width = 0.8))
  }
  if (!is.null(color)) p <- p + labs(color = color)
  if (!is.null(palette)) p <- p + scale_color_manual(values = unname(palette))
  p + labs(title = title, x = if (paired) "Condition" else x, y = if (paired) "Value" else y) + theme_simple()
}

# Plain theme; line, text and fill colors are the same everywhere
theme_plain <- function(base_size = 12, base_family = "") {
  theme_grey(base_size = base_size, base_family = base_family) + theme(
    line = element_line(colour = "black"), rect = element_rect(fill = "white", colour = "black"),
    text = element_text(colour = "black"), axis.text = element_text(colour = "black"), axis.ticks = element_line(colour = "black"),
    panel.background = element_rect(fill = "white", colour = "black"), panel.border = element_rect(fill = NA),
    legend.background = element_rect(colour = NA), strip.background = element_rect(fill = "white", colour = "black"),
    strip.text = element_text(colour = "black")
  )
}

# Distinct colors for clusters (the order used by WGCNA)
cluster_colors <- function(n) {
  colors <- c(
    "turquoise", "blue", "brown", "yellow", "green", "red", "black", "pink",
    "magenta", "purple", "greenyellow", "tan", "salmon", "cyan", "midnightblue", "lightcyan",
    "grey60", "lightgreen", "lightyellow", "royalblue", "darkred", "darkgreen", "darkturquoise", "darkgrey",
    "orange", "darkorange", "white", "skyblue", "saddlebrown", "steelblue", "paleturquoise", "violet",
    "darkolivegreen", "darkmagenta", "sienna3", "yellowgreen", "skyblue3", "plum1", "orangered4", "mediumpurple3",
    "lightsteelblue1", "lightcyan1", "ivory", "floralwhite", "darkorange2", "brown4", "bisque4", "darkslateblue",
    "plum2", "thistle2", "thistle1", "salmon4", "palevioletred3", "navajowhite2", "maroon", "lightpink4",
    "lavenderblush3", "honeydew1", "darkseagreen4", "coral1", "antiquewhite4", "coral2", "mediumorchid", "skyblue2",
    "yellow4", "skyblue1", "plum", "orangered3", "mediumpurple2", "lightsteelblue", "lightcoral", "indianred4",
    "firebrick4", "darkolivegreen4", "brown2", "blue2", "darkviolet", "plum3", "thistle3", "thistle",
    "salmon2", "palevioletred2", "navajowhite1", "magenta4", "lightpink3", "lavenderblush2", "honeydew", "darkseagreen3",
    "coral", "antiquewhite2", "coral3", "mediumpurple4", "skyblue4", "yellow3", "sienna4", "pink4",
    "orangered1", "mediumpurple1", "lightslateblue", "lightblue4", "indianred3", "firebrick3", "darkolivegreen2", "blueviolet",
    "blue4"
  )
  rep_len(colors, n)
}

# Dendrogram with a color bar for the clusters; cluster 0 (not assigned) is grey. `tree` is the result of
# hclust() and `clusters` the numbers of the clusters.
plot_dendrogram_clusters <- function(tree, clusters, main = "") {
  old_par <- par(mar = c(0, 5, 4, 1))
  on.exit({
    layout(1)
    par(old_par)
  })
  layout(matrix(1:2), heights = c(0.8, 0.2))
  plot(tree, main = main, xlab = "", sub = "", cex = 0.7)

  # color bar with the number of the cluster, in the order of the dendrogram
  par(mar = c(1, 5, 0, 1))
  n <- length(tree$order)
  shown <- clusters[tree$order]
  plot(NULL, xlim = c(1, n), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "")
  rect(seq_len(n) - 0.5, 0, seq_len(n) + 0.5, 1, col = c("grey", cluster_colors(max(shown, 1)))[shown + 1], border = NA)
  text(seq_len(n), 0.5, shown, cex = 0.7)
  mtext("Cluster", side = 2, las = 1)
}

# Table below a survival curve: number at risk (or, if events = TRUE, cumulative number of events) of each
# group. `fit` is the result of survfit().
survival_table <- function(fit, times, events = FALSE, labels, palette = NULL) {
  res <- summary(fit, times = times, extend = TRUE)
  # number of the group in each row (there are no strata with only one group)
  group <- if (is.null(res$strata)) rep(1L, length(res$time)) else as.integer(res$strata)
  counts <- if (events) ave(res$n.event, group, FUN = cumsum) else res$n.risk
  data <- data.frame(time = res$time, group = factor(labels[group], levels = labels), count = counts)
  colors <- if (is.null(palette)) hcl.colors(length(labels), "Dark 3") else rep_len(unname(palette), length(labels))
  ggplot(data, aes(x = time, y = group, color = group, label = count)) +
    geom_text(size = 4.5) +
    scale_color_manual(values = colors) +
    scale_y_discrete(limits = rev(labels)) +
    scale_x_continuous(breaks = times) +
    coord_cartesian(xlim = range(times)) +
    labs(title = if (events) "Cumulative number of events" else "Number at risk", x = "Time", y = "") +
    theme_classic(base_size = 12) +
    theme(axis.text = element_text(color = "black"), axis.text.y = element_text(face = "bold", color = "black"))
}
