# Differential networks and network centrality

# Differential network analysis: builds one correlation network per class, and ranks the features by the
# change of their centrality between the first class (reference) and each other class. Input: feature
# table (mz, time, samples) and class labels (sample ID, one or two factors), as tables (X, Y) or as
# files. sigfeatsind: rows of the selected features. Returns a table with the change in centrality and the
# rank of all features, and the same table for the selected features.
diffrank_eval <-
  function(feature_table_file = NA, class_labels_file = NA, X = NA, Y = NA, sigfeats = NA,
           sigfeatsind = NA, cor.method = "pearson", num_nodes = 2, abs.cor.thresh = 0.4, pvalue.thresh = 0.005,
           cor.fdrthresh = 0.2, fdrmethod = "Strimmer", degree.centrality.method = "eigenvector", alphabetical.order = FALSE,
           node_names = NA, plot_graph_bool = FALSE, networktype = "complete") {
    check_installed("WGCNA")

    # ---- Input data ----

    if (typeof(X) == "logical") {
      data_matrix <- read.table(feature_table_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
    } else {
      data_matrix <- X
    }
    if (typeof(Y) == "logical") {
      classlabels <- read.table(class_labels_file, sep = "\t", header = TRUE)
    } else {
      classlabels <- Y
    }

    classlabels <- as.data.frame(classlabels)

    # with two factors, the classes are the combinations of both; keep the order of the input file unless
    # alphabetical.order = TRUE
    if (alphabetical.order == FALSE) {
      classlabels[, 2] <- factor_in_order(classlabels[, 2])
      if (dim(classlabels)[2] > 2) {
        classlabels[, 3] <- factor_in_order(classlabels[, 3])
      }
    }
    if (dim(classlabels)[2] > 2) {
      classgroup <- paste0(classlabels[, 2], ":", classlabels[, 3])
    } else {
      classgroup <- classlabels[, 2]
    }
    if (alphabetical.order == FALSE) {
      classgroup <- factor_in_order(classgroup)
    }
    class_labels_levels <- levels(as.factor(classgroup))

    # the table starts either with "Name" or with mz and time
    cnames <- tolower(colnames(data_matrix))
    check_names <- grep(cnames, pattern = "^name$")
    if (length(check_names) > 0) {
      if (check_names == 1) {
        named_table <- separate_name_column(data_matrix, cnames)
        data_matrix <- named_table$table
      }
    } else {
      if (!identical(cnames[1:2], c("mz", "time"))) {
        stop(
          "Invalid feature table format. The format should be either Name in column A or ",
          "mz and time in columns A and B. Please check example files."
        )
      }
    }

    # names of the nodes: mz_time, or the names of the features if there are no mz and time
    if (length(check_names) > 0 && !("mz" %in% cnames)) {
      rnames <- as.character(named_table$names$Name)
    } else {
      rnames <- paste(data_matrix$mz, data_matrix$time, sep = "_")
    }

    data_matrix_orig <- data_matrix
    data_matrix <- data_matrix[, -c(1:2)]

    rnamesAB <- gsub(pattern = "NA_NA", replacement = NA, x = rnames)
    rnamesAB <- na.omit(rnamesAB)

    # ---- Soft threshold of WGCNA ----

    # power for the correlations (6 if none is found); it is only passed on, the networks do not use it
    data_matrix_all <- t(data_matrix)

    powers <- c(c(1:10), seq(from = 12, to = 20, by = 2))
    sft <- WGCNA::pickSoftThreshold(data = data_matrix_all, dataIsExpr = TRUE, powerVector = powers, verbose = 0)
    power_val <- sft$powerEstimate

    if (is_missing(power_val)) {
      power_val <- 6
    }

    # table for the results; sig_status: 1 = selected feature
    sig_status <- rep(0, dim(data_matrix_orig)[1])

    colors_met <- cbind(data_matrix_orig[, c(1:2)], sig_status)

    colors_met <- as.data.frame(colors_met)

    colors_met$sig_status[sigfeatsind] <- 1

    colnames(colors_met) <- c("mz", "time", "sig_status")

    # stops if mz or time are not numeric
    paste(round(colors_met$mz, 4), round(colors_met$time, 0), sep = "_")

    # ---- One network per class ----

    cl <- start_workers(max(2, detectCores() * 0.5))

    # adjacency matrices: the correlations of all features in class i; weak correlations are 0
    adj_mat_list <- workers_lapply(cl, 1:length(class_labels_levels), function(i, data_matrix, abs.cor.thresh, cor.method,
                                                                               pvalue.thresh, power_val,
                                                                               class_labels_levels, classgroup) {
      print(i)
      # samples in rows, features in columns
      data_matrix_list <- t(data_matrix[, which(classgroup == class_labels_levels[i])])

      if (networktype == "complete") {
        simmat <- suppressWarnings(cor(data_matrix_list, method = cor.method, use = "p"))
      } else {
        # partial correlations
        simmat <- suppressWarnings(corpcor::pcor.shrink(data_matrix_list))

        simmat <- replace(simmat, which(simmat > 1), 1)
        simmat <- replace(simmat, which(simmat < (-1)), -1)
      }

      if (length(which(is.na(simmat))) > 0) {
        # no correlation could be calculated, e.g. for features without variation
        simmat <- replace(simmat, which(is.na(simmat)), 0)
        file_suffix <- ""
      } else {
        file_suffix <- paste0(".corthresh", abs.cor.thresh)
      }
      simmat <- round(simmat, 3)
      simmat[which(abs(simmat) < abs.cor.thresh)] <- 0
      rownames(simmat) <- rnamesAB
      colnames(simmat) <- rnamesAB

      # table of the selected features
      simmat_sig <- simmat[sigfeatsind, sigfeatsind]
      fname <- paste0("Tables/cor.matrix.selectedfeatures.class", class_labels_levels[i], file_suffix, ".txt")
      write.table(simmat_sig, file = fname, sep = "\t")

      return(simmat)
    },
    data_matrix = data_matrix, abs.cor.thresh = abs.cor.thresh, cor.method = cor.method,
    pvalue.thresh = pvalue.thresh, power_val = power_val,
    class_labels_levels = class_labels_levels, classgroup = classgroup
    )

    stop_workers(cl)

    # ---- Number of connections per class ----

    if (plot_graph_bool == TRUE) {
      pdf("Figures/DiNa_graphs.pdf")
    }

    # correlations above the threshold; every pair of features is counted twice
    count_connections_perclass <- lapply(1:length(class_labels_levels), function(i) {
      print(i)

      diag(adj_mat_list[[i]]) <- 0

      length(which(abs(adj_mat_list[[i]]) > abs.cor.thresh))
    })

    count_connections_perclass <- unlist(count_connections_perclass)

    names(count_connections_perclass) <- class_labels_levels

    if (plot_graph_bool == TRUE) {
      barplot(count_connections_perclass,
        main = paste0("total # of connections per class\n |r| threshold: ", abs.cor.thresh),
        horiz = TRUE, las = 2, cex.text = 0.7, col = "#69b3a2", xlab = "Number of connections",
        cex.lab = 0.7, cex.axis = 0.7, cex.names = 0.5
      )
      par(mfrow = c(2, 2))
    }

    # ---- Change in centrality ----

    # The first class is used as reference. One vector per other class; NA for a class without connections
    diffrank_list <- lapply(2:length(class_labels_levels), function(i) {
      if (count_connections_perclass[i] > 0) {
        diffRank(adj_mat_list[[1]], adj_mat_list[[i]],
          degree.centrality.method = degree.centrality.method,
          class_labels = c(class_labels_levels[1], class_labels_levels[i]), node_names = node_names,
          plot_graph_bool = plot_graph_bool, ignore.edge.weights = FALSE
        )
      } else {
        rep(NA, nrow(adj_mat_list[[1]]))
      }
    })
    if (plot_graph_bool == TRUE) {
      dev.off()
    }

    diffrank_mat <- do.call("cbind", diffrank_list)

    # rank 1: largest change in centrality; with several comparisons, the maximum of each feature is used
    if (length(class_labels_levels) > 2) {
      diffrank_res <- apply(diffrank_mat, 1, function(x) {
        max(x, na.rm = TRUE)
      })

      diffrank_res_rank <- rank(-1 * diffrank_res)
      colnames_vec <- c(
        "mz", "time", "sigstatus", "Max.Delta.Centrality", "DiffRank",
        paste0("DiffRank.", class_labels_levels[1], "vs", class_labels_levels[-1])
      )
      colors_met_all <- cbind(colors_met, diffrank_res, diffrank_res_rank, diffrank_mat)
    } else {
      diffrank_res <- diffrank_mat

      diffrank_res_rank <- rank(-1 * diffrank_res)

      colnames_vec <- c("mz", "time", "sigstatus", "Delta.Centrality", "DiffRank")
      colors_met_all <- cbind(colors_met, diffrank_res, diffrank_res_rank)
    }

    colors_met_all <- as.data.frame(colors_met_all)
    colnames(colors_met_all) <- colnames_vec

    # ---- Tables and bar plots ----

    sub_colors_met <- {}
    if (!is_missing(sigfeats)) {
      sub_colors_met <- colors_met_all[sigfeatsind, ]
    }

    # change in centrality of every comparison
    colnames(diffrank_mat) <- paste0("DiffRank.", class_labels_levels[1], "vs", class_labels_levels[-1])

    rownames(diffrank_mat) <- rownames(adj_mat_list[[1]])
    write.table(diffrank_mat, file = "Tables/DiNA_pairwisedeltacentrality.txt", sep = "\t", row.names = TRUE)

    if (plot_graph_bool == TRUE) {
      pdf("Figures/DiNA_delta_centrality.pdf")

      # one plot per comparison, one bar per feature
      for (i in 1:ncol(diffrank_mat)) {
        try(barplot(diffrank_mat[, i],
          main = paste0("", colnames(diffrank_mat)[i]),
          horiz = TRUE, las = 2, cex.text = 0.7, col = "#69b3a2",
          xlab = paste0("Delta centrality (", degree.centrality.method, ")"),
          cex.lab = 0.7, cex.axis = 0.7, cex.names = 0.5, xlim = c(0, 1)
        ), silent = TRUE)
      }

      dev.off()
    }

    return(list(all = colors_met_all, sigfeats = sub_colors_met))
  }

# Change in the centrality of the nodes between two networks, given as adjacency matrices with the same nodes.
# degree.centrality.method: "betweenness" or "eigenvector" (difference of the centralities), or "hybrid.DBC"
# or "hybrid.DEC" (betweenness or eigenvector centrality combined with the changes of the connections, see
# the DiffRank algorithm). Optionally draws both networks. Returns one value per node.
diffRank <-
  function(adjMtrxSample1, adjMtrxSample2, degree.centrality.method = "eigenvector", node_names = NA, class_labels = c(1, 2),
           plot_graph_bool = FALSE, label.cex = 0.5, vertex.size = 0.7, ignore.edge.weights = FALSE) {
    # number of nodes
    N <- dim(adjMtrxSample1)[1]

    # no connections of a node with itself
    diag(adjMtrxSample1) <- 0
    diag(adjMtrxSample2) <- 0

    if (!is_missing(node_names)) {
      rownames(adjMtrxSample1) <- node_names
      colnames(adjMtrxSample1) <- node_names
      rownames(adjMtrxSample2) <- node_names
      colnames(adjMtrxSample2) <- node_names
    }

    # one graph for each condition, with or without the correlations as weights
    if (ignore.edge.weights == FALSE) {
      graph1 <- graph_from_adjacency_matrix(adjMtrxSample1, mode = "undirected", weighted = TRUE)
      graph2 <- graph_from_adjacency_matrix(adjMtrxSample2, mode = "undirected", weighted = TRUE)
    } else {
      graph1 <- graph_from_adjacency_matrix(adjMtrxSample1, mode = "undirected")
      graph2 <- graph_from_adjacency_matrix(adjMtrxSample2, mode = "undirected")
    }

    # ---- Network plots ----

    if (plot_graph_bool == TRUE) {
      # Draw a network with the nodes in a circle; red edges: positive, blue edges: negative correlations.
      # The colors of the nodes are the communities (groups of connected nodes), which are returned.
      plot_network <- function(graph, label) {
        edge_colors <- rep("blue", length(E(graph)$weight))
        edge_colors[which(E(graph)$weight >= 0)] <- "red"
        V(graph)$label.cex <- label.cex
        V(graph)$vertex.size <- vertex.size
        E(graph)$color <- edge_colors

        edge_weights <- if (ignore.edge.weights == FALSE) abs(E(graph)$weight) else NA
        communities <- cluster_fast_greedy(graph, weights = edge_weights)

        set.seed(555)
        plot.igraph(graph,
          main = paste0(label, "\nclustering coefficient: ", round(transitivity(graph), 3)),
          vertex.label = V(graph)$name, vertex.label.cex = label.cex, edge.color = edge_colors,
          vertex.size = vertex.size, layout = layout_in_circle(graph, order = V(graph)),
          vertex.color = membership(communities)
        )
        communities
      }
      c1 <- plot_network(graph1, class_labels[1])
      c2 <- plot_network(graph2, class_labels[2])

      # dendrograms of the communities
      set.seed(555)
      try(plot_dendrogram(c1, cex = label.cex), silent = TRUE)

      set.seed(555)
      try(plot_dendrogram(c2, cex = label.cex), silent = TRUE)
    }

    # ---- Change in centrality ----

    # Absolute difference of the betweenness between the two networks
    betweenness_change <- function() {
      betweennessGraph1 <- betweenness(graph1, directed = FALSE, weights = abs(E(graph1)$weight), normalized = TRUE)
      betweennessGraph2 <- betweenness(graph2, directed = FALSE, weights = abs(E(graph2)$weight), normalized = TRUE)
      abs(betweennessGraph1 - betweennessGraph2)
    }

    # Absolute difference of the eigenvector centrality between the two networks
    eigenvector_change <- function() {
      eigenGraph1 <- eigen_centrality(graph1, directed = FALSE, weights = abs(E(graph1)$weight))$vector
      eigenGraph2 <- eigen_centrality(graph2, directed = FALSE, weights = abs(E(graph2)$weight))$vector
      abs(eigenGraph1 - eigenGraph2)
    }

    if (degree.centrality.method == "betweenness") {
      solution <- betweenness_change()
    } else if (degree.centrality.method == "eigenvector") {
      solution <- eigenvector_change()
    } else if (degree.centrality.method %in% c("hybrid.DBC", "hybrid.DEC")) {
      DBC <- if (degree.centrality.method == "hybrid.DBC") betweenness_change() else eigenvector_change()

      # changes of the connections of each node, divided by their sum; nodes without changes get equal values
      Delta_C_i <- abs(adjMtrxSample1 - adjMtrxSample2)

      Delta_C_i <- apply(Delta_C_i, 1, function(x) {
        if (sum(x, na.rm = TRUE) == 0) {
          x <- rep(1 / N, length(x))
        }
        x <- x / sum(x)
        return(x)
      })

      Delta_C_i <- t(Delta_C_i)

      # Start with the same value for all nodes. Repeat until the solution does not change any more: the
      # sum of the squared differences between two steps is not larger than eps.
      error <- 100
      eps <- 0.001
      lambda <- 0.5
      solution <- array(1 / N, dim = c(N, 1))
      while (error > eps) {
        formerSoulution <- solution

        # new value of a node: average of its change in centrality (weight 1 - lambda) and of the values of
        # the nodes to which its connections changed (weight lambda)
        for (v in 1:N) {
          s <- sum(Delta_C_i[, v] * solution)
          solution[v] <- (1 - lambda) * DBC[v] + lambda * s
        }
        error <- sum((formerSoulution - solution)^2)
      }
    }

    return(solution)
  }

# Degree centrality (sum of the connections of each feature) with WGCNA soft thresholds, for all samples
# and for each class. Same input as diffrank_eval(). Writes the tables to Tables/ and returns them for all
# features and for the selected features (rows sigfeatsind; only if sigfeats is given).
degree_eval <-
  function(feature_table_file = NA, class_labels_file = NA, X = NA, Y = NA, sigfeats = NA, sigfeatsind = NA) {
    check_installed("WGCNA")

    # ---- Input data ----

    if (typeof(X) == "logical") {
      data_matrix <- read.table(feature_table_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
    } else {
      data_matrix <- X
    }
    if (typeof(Y) == "logical") {
      classlabels <- read.table(class_labels_file, sep = "\t", header = TRUE)
    } else {
      classlabels <- Y
    }

    classlabels <- as.data.frame(classlabels)

    # with two factors, the classes are the combinations of both
    if (dim(classlabels)[2] > 2) {
      classgroup <- paste0(classlabels[, 2], ":", classlabels[, 3])
    } else {
      classgroup <- classlabels[, 2]
    }
    class_labels_levels <- levels(as.factor(classgroup))

    data_matrix_orig <- data_matrix
    data_matrix <- data_matrix[, -c(1:2)]

    data_matrix_all <- t(data_matrix)

    # power for the correlations, so that the network is approximately scale-free; 6 if none is found
    powers <- c(c(1:10), seq(from = 12, to = 20, by = 2))
    sft <- WGCNA::pickSoftThreshold(data = data_matrix_all, dataIsExpr = TRUE, powerVector = powers, verbose = 0)
    power_val <- sft$powerEstimate

    if (is_missing(power_val)) {
      power_val <- 6
    }

    # ---- Degree of all samples ----

    degree_overall <- WGCNA::softConnectivity(datExpr = data_matrix_all, power = power_val, minNSamples = 10)
    degree_overall <- replace(degree_overall, which(degree_overall < 0), 0)

    # sig_status: 1 = selected feature
    sig_status <- rep(0, dim(data_matrix_orig)[1])

    colors_met_all <- cbind(data_matrix_orig[, c(1:2)], degree_overall, sig_status)
    colors_met_all <- as.data.frame(colors_met_all)
    colnames(colors_met_all) <- c("mz", "time", "degree_overall", "sig_status")
    colors_met_all$sig_status[sigfeatsind] <- 1

    # ---- Degree for each class ----

    # adds the columns DegreeClass1, DegreeClass2, ...
    for (i in 1:length(class_labels_levels)) {
      class_data <- t(data_matrix[, which(classgroup == class_labels_levels[i])])
      class_degree <- WGCNA::softConnectivity(datExpr = class_data, power = power_val, minNSamples = 2)
      class_degree <- replace(class_degree, which(class_degree < 0), 0)
      colors_met_all <- cbind(colors_met_all, class_degree)
    }
    colors_met_all <- as.data.frame(colors_met_all)
    colnames(colors_met_all) <- c(
      "mz", "time", "degree_overall", "sig_status", paste0("DegreeClass", 1:length(class_labels_levels))
    )

    # ---- Tables ----

    write.table(colors_met_all, file = "Tables/Degree_eval_allfeats.txt", sep = "\t", row.names = FALSE)

    sub_colors_met <- {}

    if (typeof(sigfeats) != "logical") {
      sub_colors_met <- colors_met_all[sigfeatsind, ]
      write.table(sub_colors_met, file = "Tables/Degree_eval_selectfeats.txt", sep = "\t", row.names = FALSE)
    }

    return(list(all = colors_met_all, sigfeats = sub_colors_met))
  }
