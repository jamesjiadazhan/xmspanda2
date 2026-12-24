# Drawing of networks

# Bipartite network of the associations in a matrix: edges for |value| >= cutoff.
# Shortened version of network() from the mixOmics package (GPL >= 2; Ignacio
# Gonzalez, Kim-Anh Le Cao and others). The rows (x) and columns (y) of the matrix are the two groups of
# nodes; color.node and shape.node have one value for each. The first half of color.edge is for negative
# values, the second half for positive values; the same holds for the color key.
# Returns the igraph object and the matrix.
plot_association_network <- function(mat, cutoff = 0, color.node, shape.node = c("circle", "rectangle"),
                                     color.edge, lty.edge = c("solid", "solid"), lwd.edge = c(1, 1),
                                     cex.node.name = 1, show.color.key = TRUE, keysize = c(1, 1),
                                     keysize.label = 1) {
  largest <- max(abs(mat))
  if (round(largest, 2) == 0) stop("There is no correlation between these variables.", call. = FALSE)
  if (cutoff > largest) {
    stop(
      "The cutoff value of ", cutoff, " is greater than the largest value of the matrix, ", round(largest, 2),
      call. = FALSE
    )
  }

  # ---- Nodes and edges ----

  # one possible edge for each cell of the matrix, row by row
  x_names <- rownames(mat)
  y_names <- colnames(mat)
  nodes <- data.frame(name = c(x_names, y_names), group = rep(c("x", "y"), dim(mat)))
  weight <- as.vector(t(mat))
  edges <- data.frame(from = rep(x_names, each = ncol(mat)), to = rep(y_names, nrow(mat)), weight = weight)

  # Limits of the color classes: symmetric around zero, without the values below the cutoff
  half <- length(color.edge) / 2
  breaks <- if (cutoff == 0) {
    seq(-largest, largest, length.out = 2 * half + 1)
  } else {
    c(seq(-largest, -cutoff, length.out = half + 1)[-(half + 1)], 0, seq(cutoff, largest, length.out = half + 1)[-1])
  }
  # color class of each edge; keep only the edges above the cutoff
  bin <- .bincode(weight, breaks, TRUE, TRUE)
  keep <- abs(weight) >= cutoff
  edges <- edges[keep, ]
  positive <- edges$weight >= 0

  # ---- Graph with colors, shapes and labels ----

  g <- igraph::graph_from_data_frame(edges, directed = FALSE, vertices = nodes)
  is_y <- nodes$group == "y"

  g <- igraph::set_vertex_attr(g, "label.color", value = "black")
  g <- igraph::set_vertex_attr(g, "label.family", value = "sans")
  g <- igraph::set_vertex_attr(g, "label", value = nodes$name)
  g <- igraph::set_vertex_attr(g, "color", value = adjustcolor(color.node, alpha.f = 0.85)[is_y + 1])
  g <- igraph::set_vertex_attr(g, "shape", value = shape.node[is_y + 1])
  g <- igraph::set_edge_attr(g, "label.color", value = "black")
  g <- igraph::set_edge_attr(g, "color", value = color.edge[bin][keep])
  g <- igraph::set_edge_attr(g, "lty", value = ifelse(positive, lty.edge[1], lty.edge[2]))
  g <- igraph::set_edge_attr(g, "width", value = ifelse(positive, lwd.edge[1], lwd.edge[2]))
  # remove the nodes without edges
  g <- igraph::delete_vertices(g, which(igraph::degree(g) == 0))
  g <- igraph::set_vertex_attr(g, "label.cex", value = cex.node.name)
  g <- igraph::set_edge_attr(g, "label.cex", value = min(2.25 / log(igraph::vcount(g)), 1))

  # Node size from the size of the labels, measured in a plot that is not shown
  current <- dev.cur()
  pdf(NULL)
  hidden <- dev.cur()
  par(pty = "s", mar = c(0, 0, 0, 0))
  plot(c(1, 57.5), c(1, 57.5), type = "n", axes = FALSE, xlab = "", ylab = "")
  labels <- paste("", igraph::V(g)$label, "")
  g <- igraph::set_vertex_attr(g, "size", value = strwidth(labels, cex = 2 * cex.node.name) * 2.25)
  g <- igraph::set_vertex_attr(g, "size2", value = strheight(labels, cex = 2 * cex.node.name) * 4.5)
  dev.off(hidden)
  if (current > 1) dev.set(current)

  # ---- Drawing ----

  # force-directed layout with 1 - |value| as edge weights
  positions <- igraph::layout_with_fr(g, weights = 1 - abs(igraph::E(g)$weight))
  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par))

  # color key in the upper left corner of the page
  if (show.color.key) {
    n <- length(color.edge)
    layout(matrix(1:4, 2, byrow = TRUE), widths = c(keysize[1], 4), heights = c(keysize[2], 4), respect = FALSE)
    par(mar = c(5, 4, 2, 1), cex = 0.75)
    # white in the middle for the values below the cutoff
    key_colors <- append(color.edge, "white", after = half)
    image(matrix(seq(0, 1, length.out = n + 1), ncol = 1), col = key_colors, xaxt = "n", yaxt = "n")
    box()
    par(usr = c(0, 1, 0, 1))
    at <- seq(0, 1, length.out = n + 2)
    axis(1,
      at = c(0, at[half + 1], at[half + 2], 1),
      labels = round(c(-largest, -cutoff, cutoff, largest), 2), cex.axis = keysize.label
    )
    title("Color key", font.main = 1, cex.main = keysize.label)
    par(old_par)
    par(new = TRUE)
  }

  # network on the whole page
  par(pty = "s", mar = c(0, 0, 0, 0), mfrow = c(1, 1))
  plot(g, layout = positions)
  mat[abs(mat) < cutoff] <- 0
  invisible(list(gR = g, M = mat, cutoff = cutoff))
}

# Draw a network and write its edges to Tables/<filename>_linkmatrix.txt. df: table of the edges with the
# columns from, to and weight (the correlation). A node name without its numbers (X, Y, Z or W) is the
# type of the node, which sets its color and shape; Xname, Yname, ... are the names of the types in the
# legend. Returns the nodes, the edges, the igraph object and the layout, or NULL if there are no edges.
plot_graph <-
  function(df, net_node_colors = c("orange", "green", "blue", "pink"), graphmethod = "radial", label.cex = 0.3,
           filename = "",
           net_node_shape = c("rectangle", "circle", "triangle", "star", "square", "csquare", "crectangle", "vrectangle"),
           maxnodesperclass = 100, seednum = 100, vertex.size = 6, interactive = TRUE,
           Xname = NA, Yname = NA, Zname = NA, Wname = NA, classname = NA, layout.type = "fr1", mtext.val = NA) {
    # ---- Edges ----

    df <- as.data.frame(df)

    df$from <- as.character(df$from)
    df$to <- as.character(df$to)

    df$weight <- as.numeric(df$weight)

    if (length(which(df$weight == 0)) > 0) {
      df <- df[-which(df$weight == 0), ]
    }

    if (nrow(df) > 0) {
      df <- df[order(df$weight, df$to), ]

      # Remove the letter X (first column) or Y (second column) at the beginning of the names. X1 and Y1
      # are the same feature: both columns have the features of one table (see analysis-diffexp_child.R).
      df$from <- sub("^X", "", df$from)
      df$to <- sub("^Y", "", df$to)

      # ---- Graph and types of the nodes ----

      if (graphmethod == "BAM") {
        check_installed("graph")
        sg <- graph::graphBAM(df)
        nodes_vec <- graph::nodes(sg)
      } else {
        sg <- graph_from_data_frame(d = df, directed = FALSE)
        nodes_vec <- V(sg)$name
      }

      # type of the node: its name without numbers
      nodes_vec_class <- gsub(nodes_vec, pattern = "[0-9]*", replacement = "")

      # color and shape for each type; light blue circles for all other nodes
      nodes_col_vec <- rep("#11BCFF99", length(nodes_vec))
      nodes_shape_vec <- rep("circle", length(nodes_vec))
      if (graphmethod == "BAM") {
        shapes_sel_vec <- c("circle", "ellipse", "box", "rectangle")
      } else {
        shapes_sel_vec <- net_node_shape
      }
      node_types <- c("X", "Y", "Z", "W")
      for (i in 1:length(node_types)) {
        nodes_col_vec[which(nodes_vec_class == node_types[i])] <- net_node_colors[i]
        nodes_shape_vec[which(nodes_vec_class == node_types[i])] <- shapes_sel_vec[i]
      }

      # the same attributes in the format of the graph package
      nAttrs <- list()
      nAttrs$fillcolor <- nodes_col_vec
      names(nAttrs$fillcolor) <- nodes_vec
      nAttrs$shape <- nodes_shape_vec
      names(nAttrs$shape) <- nodes_vec

      # additional shapes for igraph; the triangle clips the edges as a circle
      add_shape("triangle", plot = mytriangle)
      # no clipping, edges will be below the vertices anyway
      add_shape("star", clip = shape_noclip, plot = mystar, parameters = list(vertex.norays = 5))

      nodes <- data.frame(nodes = nodes_vec)
      links <- df[, c(1:2)]
      # layout of the nodes (only for "radial")
      l <- NULL

      if (graphmethod == "radial") {
        # ---- Drawing ----

        # red edges for positive and blue edges for negative correlations
        edge_colors <- rep("blue", length(E(sg)$weight))
        edge_colors[which(E(sg)$weight >= 0)] <- "red"

        V(sg)$color <- nodes_col_vec
        V(sg)$shape <- nodes_shape_vec
        V(sg)$label.cex <- label.cex

        V(sg)$vertex.size <- vertex.size
        E(sg)$color <- edge_colors

        fname1 <- paste0("Tables/", filename, "_linkmatrix.txt")
        write.table(df, file = fname1, sep = "\t", row.names = FALSE)

        # the same seed before the layout and the plot gives the same figure every time
        set.seed(seednum)
        l <- get_layout(sg, layout.type = layout.type)
        set.seed(seednum)
        plot.igraph(sg,
          layout = l, vertex.size = vertex.size, vertex.label = V(sg)$name,
          vertex.label.cex = label.cex, edge.color = edge_colors
        )

        # ---- Text around the plot ----

        header <- case_when(
          !is_missing(classname) ~ paste0("Using samples in class ", classname),
          !is_missing(mtext.val) ~ mtext.val,
          is_missing(maxnodesperclass) ~ "Showing all pairwise correlations",
          .default = paste0("Showing top ", maxnodesperclass, " correlations")
        )
        mtext(header, side = 3, line = 3, cex = if (is_missing(classname)) 1 else 0.6, adj = NA)

        mtext("(Edges) Red: +ve correlation; Blue: -ve correlation", line = 0, side = 1, cex = 0.8, adj = 0)

        # shapes of the node types
        mtext_community <- paste0("(Nodes) ", net_node_shape[1], ": ", Xname, "; ", net_node_shape[2], ": ", Yname)
        if (!is_missing(Zname)) {
          mtext_community <- paste0(mtext_community, "; ", net_node_shape[3], ": ", Zname)
        }
        if (!is_missing(Wname)) {
          mtext_community <- paste0(mtext_community, "; ", net_node_shape[4], ": ", Wname)
        }

        mtext(mtext_community, side = 1, cex = 0.8, line = 1, adj = 0)

        try(mtext(paste0(filename, ".png"), line = 3, cex = 0.6, col = "brown", side = 1, adj = 0), silent = TRUE)

        # ---- Interactive plot ----

        if (!is_missing(maxnodesperclass) && interactive == TRUE) {
          tkid <- tkplot(sg, canvas.width = 1050, canvas.height = 750)

          colnames(links) <- c("from", "to")
          colnames(nodes) <- c("id")

          # color and shape of the nodes by type; the types are in the order of the table
          nodes$color.background <- "green"
          nodes_vec_class <- gsub(nodes[, 1], pattern = "[0-9]+", replacement = "")
          nodes$shape <- "dot"
          nodes$type <- nodes_vec_class
          nodes_vec_class <- unique(nodes_vec_class)

          for (i in 1:length(nodes_vec_class)) {
            nodes$shape[which(nodes$type == nodes_vec_class[i])] <- net_node_shape[i]
            nodes$color.background[which(nodes$type == nodes_vec_class[i])] <- net_node_colors[i]
          }

          nodes$shadow <- TRUE # nodes with a drop shadow
          nodes$title <- nodes$media # text on click
          nodes$label <- nodes$type.label # node label
          nodes$size <- vertex.size
          nodes$borderWidth <- 2

          nodes$color.border <- "black"
          links$color <- edge_colors
        }
      } else {
        # other graph methods ("BAM")
        set.seed(seednum)
        check_installed("Rgraphviz")
        # the drawing needs a graphNEL object and positive weights
        graph_plot <- methods::as(graph::graphBAM(transform(df, weight = abs(weight))), "graphNEL")
        Rgraphviz::plot(graph_plot, nodeAttrs = nAttrs)
      }
      return(list(nodes = nodes, links = links, sg = sg, link_matrix = df, layout_matrix = l))
    } else {
      return(NULL)
    }
  }

# Coordinates of the nodes for a layout method of igraph. fr1, fr2 and fr are the Fruchterman-Reingold layout
# with |r|, 1 - |r| or no weights. Other names: the layout that is stored in the graph (or NULL).
get_layout <-
  function(sg, layout.type = "fr1") {
    # only the chosen layout is computed
    sg$layout <- case_when(
      layout.type == "fr1" ~ layout_with_fr(sg, weights = (abs(E(sg)$weight))),
      layout.type == "fr2" ~ layout_with_fr(sg, weights = (1 - abs(E(sg)$weight))),
      layout.type == "fr" ~ layout_with_fr(sg),
      layout.type == "lgl" ~ layout_with_lgl(sg),
      layout.type == "kk" ~ layout_with_kk(sg),
      layout.type == "drl" ~ layout_with_drl(sg),
      layout.type == "tree" ~ layout_as_tree(sg),
      layout.type == "circle" ~ layout_in_circle(sg),
      layout.type == "sphere" ~ layout_on_sphere(sg),
      layout.type == "nicely" ~ layout_nicely(sg),
      layout.type == "graphopt" ~ layout_with_graphopt(sg),
      layout.type == "randomly" ~ layout_randomly(sg),
      .default = sg$layout
    )
    return(sg$layout)
  }

# Value of a node attribute from the plotting parameters of igraph, for the nodes v
get_vertex_param <- function(params, name, v) {
  value <- params("vertex", name)
  if (length(value) != 1 && !is.null(v)) {
    value <- value[v]
  }
  value
}

# Star shaped nodes; "norays" is the number of rays
mystar <-
  function(coords, v = NULL, params) {
    vertex.color <- get_vertex_param(params, "color", v)
    vertex.size <- 1 / 200 * get_vertex_param(params, "size", v)
    norays <- get_vertex_param(params, "norays", v)

    mapply(coords[, 1], coords[, 2], vertex.color, vertex.size, norays,
      FUN = function(x, y, bg, size, nor) {
        symbols(
          x = x, y = y, bg = bg,
          stars = matrix(c(size, size / 2), nrow = 1, ncol = nor * 2),
          add = TRUE, inches = FALSE
        )
      }
    )
  }

# Triangle shaped nodes
mytriangle <-
  function(coords, v = NULL, params) {
    vertex.color <- get_vertex_param(params, "color", v)
    vertex.size <- 1 / 200 * get_vertex_param(params, "size", v)

    symbols(
      x = coords[, 1], y = coords[, 2], bg = vertex.color,
      stars = cbind(vertex.size, vertex.size, vertex.size),
      add = TRUE, inches = FALSE
    )
  }
