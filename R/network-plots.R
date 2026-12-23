# Drawing of networks

# Bipartite network of the associations in a matrix: edges for |value| >= cutoff.
# Shortened version of network() from the mixOmics package (GPL >= 2; Ignacio
# Gonzalez, Kim-Anh Le Cao and others). Returns the igraph object and the matrix.
plot_association_network <- function(mat, cutoff = 0, color.node, shape.node = c("circle", "rectangle"),
                                     color.edge, lty.edge = c("solid", "solid"), lwd.edge = c(1, 1), cex.node.name = 1,
                                     show.color.key = TRUE, keysize = c(1, 1), keysize.label = 1) {
  largest <- max(abs(mat))
  if (round(largest, 2) == 0) stop("There is no correlation between these variables.", call. = FALSE)
  if (cutoff > largest) {
    stop("The cutoff value of ", cutoff, " is greater than the largest value of the matrix, ", round(largest, 2), call. = FALSE)
  }
  x_names <- rownames(mat)
  y_names <- colnames(mat)
  nodes <- data.frame(name = c(x_names, y_names), group = rep(c("x", "y"), dim(mat)))
  weight <- as.vector(t(mat))
  edges <- data.frame(from = rep(x_names, each = ncol(mat)), to = rep(y_names, nrow(mat)), weight = weight)

  # symmetric color key without the values below the cutoff
  half <- length(color.edge) / 2
  breaks <- if (cutoff == 0) {
    seq(-largest, largest, length.out = 2 * half + 1)
  } else {
    c(seq(-largest, -cutoff, length.out = half + 1)[-(half + 1)], 0, seq(cutoff, largest, length.out = half + 1)[-1])
  }
  bin <- .bincode(weight, breaks, TRUE, TRUE)
  keep <- abs(weight) >= cutoff
  edges <- edges[keep, ]
  positive <- edges$weight >= 0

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
  g <- igraph::delete_vertices(g, which(igraph::degree(g) == 0))
  g <- igraph::set_vertex_attr(g, "label.cex", value = cex.node.name)
  g <- igraph::set_edge_attr(g, "label.cex", value = min(2.25 / log(igraph::vcount(g)), 1))

  # node size from the size of the labels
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

  positions <- igraph::layout_with_fr(g, weights = 1 - abs(igraph::E(g)$weight))
  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par))
  if (show.color.key) {
    n <- length(color.edge)
    layout(matrix(1:4, 2, byrow = TRUE), widths = c(keysize[1], 4), heights = c(keysize[2], 4), respect = FALSE)
    par(mar = c(5, 4, 2, 1), cex = 0.75)
    key_colors <- append(color.edge, "white", after = half)
    image(matrix(seq(0, 1, length.out = n + 1), ncol = 1), col = key_colors, xaxt = "n", yaxt = "n")
    box()
    par(usr = c(0, 1, 0, 1))
    at <- seq(0, 1, length.out = n + 2)
    axis(1, at = c(0, at[half + 1], at[half + 2], 1), labels = round(c(-largest, -cutoff, cutoff, largest), 2), cex.axis = keysize.label)
    title("Color key", font.main = 1, cex.main = keysize.label)
    par(old_par)
    par(new = TRUE)
  }
  par(pty = "s", mar = c(0, 0, 0, 0), mfrow = c(1, 1))
  plot(g, layout = positions)
  mat[abs(mat) < cutoff] <- 0
  invisible(list(gR = g, M = mat, cutoff = cutoff))
}

# Plot of a network with igraph
plot_graph <-
  function(df, net_node_colors = c("orange", "green", "blue", "pink"), graphmethod = "radial", label.cex = 0.3, filename = "",
           net_node_shape = c("rectangle", "circle", "triangle", "star", "square", "csquare", "crectangle", "vrectangle"), maxnodesperclass = 100,
           seednum = 100, vertex.size = 6, interactive = TRUE, Xname = NA, Yname = NA, Zname = NA, Wname = NA, classname = NA, layout.type = "fr1", mtext.val = NA) {
    df <- as.data.frame(df)

    df$from <- as.character(df$from)
    df$to <- as.character(df$to)

    df$weight <- as.numeric(df$weight)

    if (length(which(df$weight == 0)) > 0) {
      df <- df[-which(df$weight == 0), ]
    }

    if (nrow(df) > 0) {
      df <- df[order(df$weight, df$to), ]

      nodes_vec_class <- gsub(df$to, pattern = "[0-9|_|\\.]*", replacement = "")

      df$from <- gsub(df$from, pattern = "X", replacement = "")
      df$to <- gsub(df$to, pattern = "Y", replacement = "")

      dfall <- df

      t1 <- c("X", "Y", "Z", "W")

      if (graphmethod == "BAM") {
        check_installed("graph")
        sg <- graph::graphBAM(df)
        nodes_vec <- graph::nodes(sg)
      } else {
        sg <- graph_from_data_frame(d = df, directed = FALSE)
        nodes_vec <- V(sg)$name
      }
      nodes_vec_class <- gsub(nodes_vec, pattern = "[0-9]*", replacement = "")
      nodes_col_vec <- rep("#11BCFF99", length(nodes_vec))
      nodes_shape_vec <- rep("circle", length(nodes_vec))
      nodes_size_vec <- rep(vertex.size, length(nodes_vec))

      if (graphmethod == "BAM") {
        shapes_sel_vec <- c("circle", "ellipse", "box", "rectangle")
      } else {
        # clips as a circle
        add_shape("triangle", plot = mytriangle)
        # no clipping, edges will be below the vertices anyway
        add_shape("star", clip = shape_noclip, plot = mystar, parameters = list(vertex.norays = 5))

        shapes_sel_vec <- net_node_shape
      }

      for (t1_ind in 1:length(t1)) {
        nodes_col_vec[which(nodes_vec_class == t1[t1_ind])] <- net_node_colors[t1_ind]

        nodes_shape_vec[which(nodes_vec_class == t1[t1_ind])] <- shapes_sel_vec[t1_ind]
      }

      nAttrs <- list()
      nAttrs$fillcolor <- nodes_col_vec
      names(nAttrs$fillcolor) <- nodes_vec
      nAttrs$shape <- nodes_shape_vec
      names(nAttrs$shape) <- nodes_vec
      # clips as a circle
      add_shape("triangle", plot = mytriangle)
      # no clipping, edges will be below the vertices anyway
      add_shape("star", clip = shape_noclip, plot = mystar, parameters = list(vertex.norays = 5))

      if (graphmethod == "radial") {
        edge_colors <- rep("blue", length(E(sg)$weight))
        edge_colors[which(E(sg)$weight >= 0)] <- "red"

        V(sg)$color <- nodes_col_vec
        V(sg)$shape <- nodes_shape_vec
        V(sg)$label.cex <- label.cex

        V(sg)$vertex.size <- vertex.size
        E(sg)$color <- edge_colors

        set.seed(seednum)

        fname1 <- paste("Tables/", filename, "_linkmatrix.txt", sep = "")
        write.table(df, file = fname1, sep = "\t", row.names = FALSE)

        {
          set.seed(seednum)

          l <- get_layout(sg, layout.type = layout.type)

          set.seed(seednum)

          check_plot <- plot.igraph(sg, layout = l, vertex.size = vertex.size, vertex.label = V(sg)$name, vertex.label.cex = label.cex, edge.color = edge_colors)

          if (is(check_plot, "try-error")) {
            set.seed(seednum)
            sg$layout <- l
            set.seed(seednum)

            plot.igraph(sg, layout = l, vertex.size = vertex.size, vertex.label = V(sg)$name, vertex.label.cex = label.cex, edge.color = edge_colors)
          }

          if (is_missing(classname)) {
            if (is_missing(maxnodesperclass)) {
              if (!is_missing(mtext.val)) {
                mtext(mtext.val, side = 3, line = 3, cex = 1, adj = NA)
              } else {
                mtext("Showing all pairwise correlations", side = 3, line = 3, cex = 1, adj = NA)
              }
            } else {
              if (!is_missing(mtext.val)) {
                mtext(mtext.val, side = 3, line = 3, cex = 1, adj = NA)
              } else {
                mtext(paste("Showing top ", maxnodesperclass, " correlations", sep = ""), side = 3, line = 3, cex = 1, adj = NA)
              }
            }
          } else {
            mtext(paste("Using samples in class ", classname, sep = ""), side = 3, line = 3, cex = 0.6, adj = NA)
          }

          mtext("(Edges) Red: +ve correlation; Blue: -ve correlation", line = 0, side = 1, cex = 0.8, adj = 0)

          mtext_community <- paste("(Nodes) ", net_node_shape[1], ": ", Xname, "; ", net_node_shape[2], ": ", Yname, sep = "")
          if (!is_missing(Zname)) {
            mtext_community <- paste(mtext_community, "; ", net_node_shape[3], ": ", Zname, sep = "")
          }
          if (!is_missing(Wname)) {
            mtext_community <- paste(mtext_community, "; ", net_node_shape[4], ": ", Wname, sep = "")
          }

          mtext(mtext_community, side = 1, cex = 0.8, line = 1, adj = 0)

          filename_text <- paste(filename, ".png", sep = "")
          try(mtext(filename_text, line = 3, cex = 0.6, col = "brown", side = 1, adj = 0), silent = TRUE)
        }
        nodes <- V(sg)$name
        nodes <- as.data.frame(nodes)
        links <- df[, c(1:2)]
        links <- as.data.frame(links)

        if (!is_missing(maxnodesperclass)) {
          if (interactive == TRUE) {
            tkid <- tkplot(sg, canvas.width = 1050, canvas.height = 750)

            colnames(links) <- c("from", "to")
            colnames(nodes) <- c("id")

            nodes$color.background <- "green"
            nodes_vec_class <- gsub(nodes[, 1], pattern = "[0-9]+", replacement = "")
            nodes$shape <- "dot"
            nodes$type <- nodes_vec_class
            nodes_vec_class <- unique(nodes_vec_class)

            for (i in 1:length(unique(nodes_vec_class))) {
              nodes$shape[which(nodes$type == nodes_vec_class[i])] <- net_node_shape[i]
              nodes$color.background[which(nodes$type == nodes_vec_class[i])] <- net_node_colors[i]
            }

            nodes$shadow <- TRUE # Nodes will drop shadow
            nodes$title <- nodes$media # Text on click
            nodes$label <- nodes$type.label # Node label
            nodes$size <- vertex.size
            nodes$borderWidth <- 2 # Node border width

            nodes$color.border <- "black"
            links$color <- edge_colors
          }
        }
      } else {
        set.seed(seednum)
        plot(sg, nodeAttrs = nAttrs)
      }
      return(list(nodes = nodes, links = links, sg = sg, link_matrix = df, layout_matrix = l))
    } else {
      return(NULL)
    }
  }

# Layout by name
get_layout <-
  function(sg, layout.type = "fr1") {
    layout_type <- layout.type
    if (layout_type == "fr1") {
      sg$layout <- layout_with_fr(sg, weights = (abs(E(sg)$weight)))
    } else {
      if (layout_type == "fr2") {
        sg$layout <- layout_with_fr(sg, weights = (1 - abs(E(sg)$weight)))
      } else {
        if (layout_type == "fr") {
          sg$layout <- layout_with_fr(sg)
        } else {
          if (layout_type == "lgl") {
            sg$layout <- layout_with_lgl(sg)
          } else {
            if (layout_type == "kk") {
              sg$layout <- layout_with_kk(sg)
            } else {
              if (layout_type == "drl") {
                sg$layout <- layout_with_drl(sg)
              } else {
                if (layout_type == "tree") {
                  sg$layout <- layout_as_tree(sg)
                } else {
                  if (layout_type == "circle") {
                    sg$layout <- layout_in_circle(sg)
                  } else {
                    if (layout_type == "sphere") {
                      sg$layout <- layout_on_sphere(sg)
                    } else {
                      if (layout_type == "nicely") {
                        sg$layout <- layout_nicely(sg)
                      } else {
                        if (layout_type == "graphopt") {
                          sg$layout <- layout_with_graphopt(sg)
                        } else {
                          if (layout_type == "randomly") {
                            sg$layout <- layout_randomly(sg)
                          }
                        }
                      }
                    }
                  }
                }
              }
            }
          }
        }
      }
    }

    return(sg$layout)
  }

# Star shaped nodes
mystar <-
  function(coords, v = NULL, params) {
    vertex.color <- params("vertex", "color")
    if (length(vertex.color) != 1 && !is.null(v)) {
      vertex.color <- vertex.color[v]
    }
    vertex.size <- 1 / 200 * params("vertex", "size")
    if (length(vertex.size) != 1 && !is.null(v)) {
      vertex.size <- vertex.size[v]
    }
    norays <- params("vertex", "norays")
    if (length(norays) != 1 && !is.null(v)) {
      norays <- norays[v]
    }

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
    vertex.color <- params("vertex", "color")
    if (length(vertex.color) != 1 && !is.null(v)) {
      vertex.color <- vertex.color[v]
    }
    vertex.size <- 1 / 200 * params("vertex", "size")
    if (length(vertex.size) != 1 && !is.null(v)) {
      vertex.size <- vertex.size[v]
    }

    symbols(
      x = coords[, 1], y = coords[, 2], bg = vertex.color,
      stars = cbind(vertex.size, vertex.size, vertex.size),
      add = TRUE, inches = FALSE
    )
  }
