# Heatmap drawing function

# Heatmap with dendrograms, side colors and a color key. Shortened version of
# heatmap.2() from the gplots package (GPL-2; Gregory R. Warnes and others, based
# on heatmap() of R by Andy Liaw).
# x: numeric matrix. Rowv, Colv: TRUE (cluster the rows/columns), FALSE or a dendrogram. ColSideColors and
# RowSideColors: one color per column/row, e.g. for the classes. Returns the order of the rows and
# columns, the plotted values, the dendrograms and the colors.
heatmap.2 <- function(x, Rowv = TRUE, Colv = TRUE, dendrogram = c("both", "row", "column", "none"),
                      scale = c("none", "row", "column"), breaks, symbreaks = any(x < 0, na.rm = TRUE) || scale != "none",
                      col = "heat.colors", trace = "none", margins = c(5, 5), ColSideColors, RowSideColors,
                      cexRow = 0.2 + 1 / log10(nr), cexCol = 0.2 + 1 / log10(nc), labRow = NULL, labCol = NULL,
                      key = TRUE, keysize = 1.5, key.title = "Color Key", key.xlab = NULL, density.info = "none",
                      symkey = any(x < 0, na.rm = TRUE) || symbreaks, main = NULL, xlab = NULL, ylab = NULL, ...) {
  # ---- Check the input ----

  scale <- match.arg(scale)
  dendrogram <- match.arg(dendrogram)
  if (length(dim(x)) != 2 || !is.numeric(x)) stop("`x' must be a numeric matrix")
  nr <- nrow(x)
  nc <- ncol(x)
  if (nr <= 1 || nc <= 1) stop("`x' must have at least 2 rows and 2 columns")
  if (length(col) == 1 && is.character(col)) col <- get(col, mode = "function")

  # ---- Order of the rows and columns ----

  # Dendrogram for the rows of m: given by the user, from hierarchical clustering, or none
  tree <- function(v, m) {
    if (inherits(v, "dendrogram")) {
      return(v)
    }
    if (isTRUE(v)) {
      return(reorder(as.dendrogram(hclust(dist(m))), rowMeans(m, na.rm = TRUE)))
    }
    NULL
  }
  row_tree <- tree(Rowv, x)
  col_tree <- tree(Colv, t(x))
  rowInd <- if (is.null(row_tree)) nr:1 else order.dendrogram(row_tree)
  colInd <- if (is.null(col_tree)) seq_len(nc) else order.dendrogram(col_tree)
  if (length(rowInd) != nr) stop("Rowv dendrogram doesn't match size of x")
  if (length(colInd) != nc) stop("Colv dendrogram doesn't match size of x")
  # only the dendrograms that were asked for are drawn
  show_row_tree <- dendrogram %in% c("both", "row") && !is.null(row_tree)
  show_col_tree <- dendrogram %in% c("both", "column") && !is.null(col_tree)

  # ---- Labels, scaling and colors ----

  x <- x[rowInd, colInd]
  # Labels of one axis: given by the user (in the original order), names of x, or numbers
  axis_labels <- function(labels, names, index) {
    if (!is.null(labels)) {
      return(labels[index])
    }
    if (is.null(names)) index else names
  }
  labRow <- axis_labels(labRow, rownames(x), rowInd)
  labCol <- axis_labels(labCol, colnames(x), colInd)

  # Z-scores of the rows or columns
  if (scale == "row") {
    x <- t(base::scale(t(x)))
  } else if (scale == "column") {
    x <- base::scale(x)
  }

  # limits of the color classes; a single number of breaks is spread over the range of the values
  if (missing(breaks) || length(breaks) == 0) breaks <- if (is.function(col)) 16 else length(col) + 1
  if (length(breaks) == 1) {
    limits <- if (symbreaks) c(-1, 1) * max(abs(x), na.rm = TRUE) else range(x, na.rm = TRUE)
    breaks <- seq(limits[1], limits[2], length.out = breaks)
  }
  if (is.function(col)) col <- col(length(breaks) - 1)
  # values outside of the breaks get the first or last color
  x[] <- pmin(pmax(x, min(breaks)), max(breaks))

  # ---- Layout of the page ----

  # Order in which the parts are drawn: 1 = heatmap, 2 = row dendrogram, 3 = column dendrogram,
  # 4 = color key. The bars with the side colors are drawn first and shift these numbers.
  lmat <- rbind(4:3, 2:1)
  lhei <- c(keysize, 4)
  lwid <- c(keysize, 4)
  if (!missing(ColSideColors)) {
    if (!is.character(ColSideColors) || length(ColSideColors) != nc) {
      stop("'ColSideColors' must be a character vector of length ncol(x)")
    }
    lmat <- rbind(lmat[1, ] + 1, c(0, 1), lmat[2, ] + 1)
    lhei <- c(lhei[1], 0.2, lhei[2])
  }
  if (!missing(RowSideColors)) {
    if (!is.character(RowSideColors) || length(RowSideColors) != nr) {
      stop("'RowSideColors' must be a character vector of length nrow(x)")
    }
    lmat <- lmat + (lmat > 0)
    lmat <- cbind(lmat[, 1], c(rep(0, nrow(lmat) - 1), 1), lmat[, 2])
    lwid <- c(lwid[1], 0.2, lwid[2])
  }
  # restore the graphical parameters at the end
  op <- par(no.readonly = TRUE)
  on.exit(par(op))
  layout(lmat, widths = lwid, heights = lhei, respect = FALSE)

  # ---- Side colors ----

  if (!missing(RowSideColors)) {
    par(mar = c(margins[1], 0, 0, 0.5))
    image(rbind(seq_len(nr)), col = RowSideColors[rowInd], axes = FALSE)
  }
  if (!missing(ColSideColors)) {
    par(mar = c(0.5, 0, 0, margins[2]))
    image(cbind(seq_len(nc)), col = ColSideColors[colInd], axes = FALSE)
  }

  # ---- Heatmap with labels ----

  par(mar = c(margins[1], 0, 0, margins[2]))
  image(seq_len(nc), seq_len(nr), t(x),
    xlim = 0.5 + c(0, nc), ylim = 0.5 + c(0, nr), axes = FALSE, xlab = "", ylab = "",
    col = col, breaks = breaks, ...
  )
  axis(1, seq_len(nc), labels = labCol, las = 2, line = 0, tick = 0, cex.axis = cexCol, padj = 0)
  axis(4, seq_len(nr), labels = labRow, las = 2, line = 0, tick = 0, cex.axis = cexRow, hadj = 0)
  if (!is.null(xlab)) mtext(xlab, side = 1, line = margins[1] - 1.25)
  if (!is.null(ylab)) mtext(ylab, side = 4, line = margins[2] - 1.25)

  # ---- Dendrograms (or empty plots) and title ----

  par(mar = c(margins[1], 0, 0, 0))
  if (show_row_tree) plot(row_tree, horiz = TRUE, axes = FALSE, yaxs = "i", leaflab = "none") else plot.new()
  par(mar = c(0, 0, if (is.null(main)) 0 else 5, margins[2]))
  if (show_col_tree) plot(col_tree, axes = FALSE, xaxs = "i", leaflab = "none") else plot.new()
  if (!is.null(main)) title(main, cex.main = 1.5 * op[["cex.main"]])

  # ---- Color key ----

  if (key) {
    par(mar = c(5, 4, 2, 1), cex = 0.75, mgp = c(2, 1, 0))
    limits <- range(breaks)
    key_breaks <- breaks
    # symmetric key around zero
    if (symkey) {
      limits <- c(-1, 1) * max(abs(c(x, breaks)), na.rm = TRUE)
      key_breaks[c(1, length(breaks))] <- c(-1, 1) * max(abs(x), na.rm = TRUE)
    }
    # color bar
    z <- seq(limits[1], limits[2], by = min(diff(breaks) / 100))
    image(z = matrix(z, ncol = 1), col = col, breaks = key_breaks, xaxt = "n", yaxt = "n")
    # axis with the values: positions between 0 and 1
    par(usr = c(0, 1, 0, 1))
    ticks <- pretty(breaks)
    axis(1, at = (ticks - limits[1]) / diff(limits), labels = ticks)
    if (is.null(key.xlab)) {
      key.xlab <- switch(scale,
        row = "Row Z-Score",
        column = "Column Z-Score",
        "Value"
      )
    }
    mtext(side = 1, key.xlab, line = par("mgp")[1], padj = 0.5, cex = par("cex") * par("cex.lab"))
    title(key.title)
  } else {
    par(mar = c(0, 0, 0, 0))
    plot.new()
  }
  invisible(list(
    rowInd = rowInd, colInd = colInd, carpet = t(x), rowDendrogram = row_tree, colDendrogram = col_tree,
    breaks = breaks, col = col
  ))
}
