# Differential networks and network centrality

# Builds one network per class and ranks the features by their change in centrality
diffrank_eval <-
  function(feature_table_file = NA, class_labels_file = NA, X = NA, Y = NA, sigfeats = NA,
           sigfeatsind = NA, cor.method = "pearson", num_nodes = 2, abs.cor.thresh = 0.4, pvalue.thresh = 0.005,
           cor.fdrthresh = 0.2, fdrmethod = "Strimmer", degree.centrality.method = "eigenvector", alphabetical.order = FALSE,
           node_names = NA, plot_graph_bool = FALSE, networktype = "complete") {
    check_installed(c("WGCNA", "circlize"))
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

    if (dim(classlabels)[2] > 2) {
      if (alphabetical.order == FALSE) {
        classlabels[, 2] <- factor(classlabels[, 2], levels = unique(classlabels[, 2]))
        classlabels[, 3] <- factor(classlabels[, 3], levels = unique(classlabels[, 3]))
      }

      classgroup <- paste(classlabels[, 2], ":", classlabels[, 3], sep = "")
    } else {
      if (alphabetical.order == FALSE) {
        classlabels[, 2] <- factor(classlabels[, 2], levels = unique(classlabels[, 2]))
      }

      classgroup <- classlabels[, 2]
    }

    classlabels <- as.data.frame(classlabels)

    if (alphabetical.order == FALSE) {
      classgroup <- factor(classgroup, levels = unique(classgroup))
      class_labels_levels <- levels(as.factor(classgroup))
    } else {
      class_labels_levels <- levels(as.factor(classgroup))
    }

    rnames <- paste(data_matrix$mz, data_matrix$time, sep = "_")

    data_matrix_orig <- data_matrix

    cnames <- colnames(data_matrix)
    cnames <- tolower(cnames)

    check_names <- grep(cnames, pattern = "^name$")

    if (length(check_names) > 0) {
      if (check_names == 1) {
        check_names1 <- grep(cnames, pattern = "^mz$")
        check_names2 <- grep(cnames, pattern = "^time$")

        if (length(check_names1) < 1 & length(check_names2) < 1) {
          mz <- seq(1.00001, nrow(data_matrix) + 1, 1)
          time <- seq(1.01, nrow(data_matrix) + 1, 1.00)
          check_ind <- gregexpr(cnames, pattern = "^name$")
          check_ind <- which(check_ind > 0)
          data_matrix <- as.data.frame(data_matrix)

          Name <- as.character(data_matrix[, check_ind])
          name <- Name
          data_matrix <- cbind(mz, time, data_matrix[, -check_ind])
          names_with_mz_time <- cbind(Name, mz, time)

          names_with_mz_time <- as.data.frame(names_with_mz_time)
          data_matrix <- as.data.frame(data_matrix)

          write.table(names_with_mz_time, file = "Name_mz_time_mapping.txt", sep = "\t", row.names = FALSE)
        } else {
          if (length(check_names1) > 0 & length(check_names2) > 0) {
            check_ind <- gregexpr(cnames, pattern = "^name$")
            check_ind <- which(check_ind > 0)
            Name <- as.character(data_matrix[, check_ind])
            name <- Name
            data_matrix <- data_matrix[, -check_ind]
            names_with_mz_time <- cbind(Name, data_matrix$mz, data_matrix$time)
            colnames(names_with_mz_time) <- c("Name", "mz", "time")
            names_with_mz_time <- as.data.frame(names_with_mz_time)
            data_matrix <- as.data.frame(data_matrix)
            write.table(names_with_mz_time, file = "Name_mz_time_mapping.txt", sep = "\t", row.names = FALSE)
          }
        }
      }
    } else {
      check_names1 <- grep(cnames[1], pattern = "^mz$")
      check_names2 <- grep(cnames[2], pattern = "^time$")
      if (length(check_names1) < 1 || length(check_names2) < 1) {
        stop("Invalid feature table format. The format should be either Name in column A or mz and time in columns A and B. Please check example files.")
      }

      data_matrix <- data_matrix[, -c(1:2)]
    }

    rnamesAB <- gsub(pattern = "NA_NA", replacement = NA, x = rnames)
    rnamesAB <- na.omit(rnamesAB)

    nSets <- length(class_labels_levels)
    multiExpr <- vector(mode = "list", length = nSets)
    data_matrix_list <- new("list")
    num_samps_groups <- new("list")
    degree_list <- new("list")

    data_matrix_all <- t(data_matrix)

    powers <- c(c(1:10), seq(from = 12, to = 20, by = 2))
    sft <- WGCNA::pickSoftThreshold(data = data_matrix_all, dataIsExpr = TRUE, powerVector = powers, verbose = 0)
    power_val <- sft$powerEstimate

    if (is_missing(power_val)) {
      power_val <- 6
    }

    sig_status <- rep(0, dim(data_matrix_orig)[1])

    colors_met <- cbind(data_matrix_orig[, c(1:2)], sig_status)

    colors_met <- as.data.frame(colors_met)

    colors_met$sig_status[sigfeatsind] <- 1

    colnames(colors_met) <- c("mz", "time", "sig_status")

    colnames_vec <- c("mz", "time", "sig_status")

    sig_ind <- which(colors_met$sig_status == 1)

    names <- paste(round(colors_met$mz, 4), round(colors_met$time, 0), sep = "_")

    cl <- start_workers(max(2, detectCores() * 0.5))

    adj_mat_list <- workers_lapply(cl, 1:length(class_labels_levels), function(i, data_matrix, abs.cor.thresh, cor.method, pvalue.thresh, power_val, class_labels_levels, classgroup) {
      print(i)
      data_matrix_list <- t(data_matrix[, which(classgroup == class_labels_levels[i])])
      num_samps_groups <- dim(data_matrix_list)[1]

      num_nodes <- worker_count()

      if (networktype == "complete") {
        simmat <- suppressWarnings(cor(data_matrix_list, method = cor.method, use = "p"))
      } else {
        simmat <- suppressWarnings(corpcor::pcor.shrink(data_matrix_list))

        simmat <- replace(simmat, which(simmat > 1), 1)
        simmat <- replace(simmat, which(simmat < (-1)), -1)
      }
      if (length(which(is.na(simmat) == TRUE)) > 0) {
        simmat <- replace(simmat, which(is.na(simmat) == TRUE), 0)

        cor_vec <- seq(0, 1, 0.01)

        simmat[which(abs(simmat) < abs.cor.thresh)] <- 0

        rownames(simmat) <- rnamesAB
        colnames(simmat) <- rnamesAB

        fname <- paste("Tables/cor.matrix.allfeatures.class", class_labels_levels[i], ".txt", sep = "")

        simmat_sig <- simmat[sigfeatsind, sigfeatsind]

        fname <- paste("Tables/cor.matrix.selectedfeatures.class", class_labels_levels[i], ".txt", sep = "")
        write.table(simmat_sig, file = fname, sep = "\t")

        power_val <- 1
        # adjacency matrix for all features
        ADJdataOne <- simmat
      } else {
        simmat <- round(simmat, 3)

        pearson_resvec <- as.vector(simmat)

        cor_vec <- seq(0, 1, 0.01)

        simmat[which(abs(simmat) < abs.cor.thresh)] <- 0

        rownames(simmat) <- rnamesAB
        colnames(simmat) <- rnamesAB

        fname <- paste("Tables/cor.matrix.allfeatures.class", class_labels_levels[i], ".corthresh", abs.cor.thresh, ".txt", sep = "")

        simmat_sig <- simmat[sigfeatsind, sigfeatsind]

        fname <- paste("Tables/cor.matrix.selectedfeatures.class", class_labels_levels[i], ".corthresh", abs.cor.thresh, ".txt", sep = "")
        write.table(simmat_sig, file = fname, sep = "\t")

        power_val <- 1
        # adjacency matrix for all features
        ADJdataOne <- simmat
      }

      return(ADJdataOne)
    },
    data_matrix = data_matrix, abs.cor.thresh = abs.cor.thresh, cor.method = cor.method, pvalue.thresh = pvalue.thresh, power_val = power_val,
    class_labels_levels = class_labels_levels, classgroup = classgroup
    )

    stop_workers(cl)

    if (plot_graph_bool == TRUE) {
      pdf("Figures/DiNa_graphs.pdf")
    }

    count_connections_perclass <- lapply(1:length(class_labels_levels), function(i) {
      print(i)

      diag(adj_mat_list[[i]]) <- 0

      length(which(abs(adj_mat_list[[i]]) > abs.cor.thresh))
    })

    count_connections_perclass <- unlist(count_connections_perclass)

    names(count_connections_perclass) <- class_labels_levels

    if (plot_graph_bool == TRUE) {
      barplot(count_connections_perclass,
        main = paste("total # of connections per class\n |r| threshold: ", abs.cor.thresh, sep = ""),
        horiz = TRUE, las = 2, cex.text = 0.7, col = "#69b3a2", xlab = "Number of connections", cex.lab = 0.7, cex.axis = 0.7, cex.names = 0.5
      )
      par(mfrow = c(2, 2))
    }

    if (min(count_connections_perclass, na.rm = TRUE) > 0) {
      ignore.edge.weights <- FALSE
    } else {
      ignore.edge.weights <- TRUE
    }

    ignore.edge.weights <- FALSE

    # the first class is used as reference
    diffrank_list <- lapply(2:length(class_labels_levels), function(i) {
      if (count_connections_perclass[i] > 0) {
        # Returns delta centrality between groups
        res <- diffRank(adj_mat_list[[1]], adj_mat_list[[i]],
          degree.centrality.method = degree.centrality.method,
          class_labels = c(class_labels_levels[1], class_labels_levels[i]), node_names = node_names, plot_graph_bool = plot_graph_bool, ignore.edge.weights = ignore.edge.weights
        )

        return(res)
      } else {
        res <- rep(NA, nrow(adj_mat_list[[1]]))
      }
    })
    if (plot_graph_bool == TRUE) {
      dev.off()
    }

    diffrank_mat <- do.call("cbind", diffrank_list)

    if (length(class_labels_levels) > 2) {
      diffrank_res <- apply(diffrank_mat, 1, function(x) {
        max(x, na.rm = TRUE)
      })

      diffrank_res_rank <- rank(-1 * diffrank_res)
      colnames_vec <- c("mz", "time", "sigstatus", "Max.Delta.Centrality", "DiffRank", paste("DiffRank.", class_labels_levels[1], "vs", class_labels_levels[-1], sep = ""))
      colors_met_all <- cbind(colors_met, diffrank_res, diffrank_res_rank, diffrank_mat)
    } else {
      diffrank_res <- diffrank_mat

      diffrank_res_rank <- rank(-1 * diffrank_res)

      colnames_vec <- c("mz", "time", "sigstatus", "Delta.Centrality", "DiffRank")
      colors_met_all <- cbind(colors_met, diffrank_res, diffrank_res_rank)
    }

    colors_met_all <- as.data.frame(colors_met_all)
    colnames(colors_met_all) <- colnames_vec

    sub_colors_met <- {}
    if (!is_missing(sigfeats)) {
      sub_colors_met <- colors_met_all[sigfeatsind, ]
    }

    colnames(diffrank_mat) <- paste("DiffRank.", class_labels_levels[1], "vs", class_labels_levels[-1], sep = "")

    rownames(diffrank_mat) <- rownames(adj_mat_list[[1]])
    write.table(diffrank_mat, file = "Tables/DiNA_pairwisedeltacentrality.txt", sep = "\t", row.names = TRUE)

    if (plot_graph_bool == TRUE) {
      pdf("Figures/DiNA_delta_centrality.pdf")

      for (i in 1:ncol(diffrank_mat)) {
        try(barplot(diffrank_mat[, i],
          main = paste("", colnames(diffrank_mat)[i], sep = ""),
          horiz = TRUE, las = 2, cex.text = 0.7, col = "#69b3a2", xlab = paste("Delta centrality (", degree.centrality.method, ")", sep = ""),
          cex.lab = 0.7, cex.axis = 0.7, cex.names = 0.5, xlim = c(0, 1)
        ), silent = TRUE)
      }

      dev.off()
    }

    return(list(all = colors_met_all, sigfeats = sub_colors_met))
  }

# Differential ranking of the nodes of two networks
diffRank <-
  function(adjMtrxSample1, adjMtrxSample2, degree.centrality.method = "eigenvector", node_names = NA, class_labels = c(1, 2),
           plot_graph_bool = FALSE, label.cex = 0.5, vertex.size = 0.7, ignore.edge.weights = FALSE) {
    # N is the number if genes in the sample.
    N <- dim(adjMtrxSample1)[1]

    diag(adjMtrxSample1) <- 0
    diag(adjMtrxSample2) <- 0

    if (!is_missing(node_names)) {
      rownames(adjMtrxSample1) <- node_names
      colnames(adjMtrxSample1) <- node_names
      rownames(adjMtrxSample2) <- node_names
      colnames(adjMtrxSample2) <- node_names
    }

    if (ignore.edge.weights == FALSE) {
      # Create a graph from the dataset; one graph for each condition.
      graph1 <- graph_from_adjacency_matrix(adjMtrxSample1, mode = "undirected", weighted = TRUE)
      graph2 <- graph_from_adjacency_matrix(adjMtrxSample2, mode = "undirected", weighted = TRUE)
    } else {
      graph1 <- graph_from_adjacency_matrix(adjMtrxSample1, mode = "undirected")
      graph2 <- graph_from_adjacency_matrix(adjMtrxSample2, mode = "undirected")
    }

    if (plot_graph_bool == TRUE) {
      edge_colors <- rep("blue", length(E(graph1)$weight))
      edge_colors[which(E(graph1)$weight >= 0)] <- "red"
      V(graph1)$label.cex <- label.cex

      V(graph1)$vertex.size <- vertex.size
      E(graph1)$color <- edge_colors

      if (ignore.edge.weights == FALSE) {
        c1 <- cluster_fast_greedy(graph1, weights = abs(E(graph1)$weight))
        c2 <- cluster_fast_greedy(graph2, weights = abs(E(graph2)$weight))
      } else {
        c1 <- cluster_fast_greedy(graph1, weights = NA)
        c2 <- cluster_fast_greedy(graph2, weights = NA)
      }
      # clustering coefficient
      cc1 <- transitivity(graph1)

      cc2 <- transitivity(graph2)
      plot.layout.type <- "circular"

      if (plot.layout.type == "circular") {
        # layout circular
        coords1 <- layout_in_circle(graph1, order = V(graph1))
        coords2 <- layout_in_circle(graph2, order = V(graph2))

        main_graph1 <- paste(class_labels[1], "\nclustering coefficient: ", round(cc1, 3), sep = "")
        main_graph2 <- paste(class_labels[2], "\nclustering coefficient: ", round(cc2, 3), sep = "")

        set.seed(555)
        plot.igraph(graph1,
          main = main_graph1, vertex.label = V(graph1)$name, vertex.label.cex = label.cex, edge.color = edge_colors,
          vertex.size = vertex.size, layout = coords1, vertex.color = membership(c1)
        )

        edge_colors <- rep("blue", length(E(graph2)$weight))
        edge_colors[which(E(graph2)$weight >= 0)] <- "red"

        V(graph2)$label.cex <- label.cex
        V(graph2)$vertex.size <- vertex.size
        E(graph2)$color <- edge_colors
        set.seed(555)
        plot.igraph(graph2,
          main = main_graph2, vertex.label = V(graph2)$name, vertex.label.cex = label.cex, edge.color = edge_colors,
          vertex.size = vertex.size, layout = coords2, vertex.color = membership(c2)
        )
      } else {
        gm1 <- as_edgelist(graph1, names = FALSE)
        gm1 <- cbind(gm1, as.matrix(E(graph1)$weight))
        colnames(gm1) <- c("X", "Y", "weight")
        gm1 <- as.data.frame(gm1)
        set.seed(555)
        circlize::chordDiagram(gm1, annotationTrack = "grid", preAllocateTracks = list(track.height = 0.1))

        gm2 <- as_edgelist(graph2, names = FALSE)
        gm2 <- cbind(gm2, as.matrix(E(graph2)$weight))
        colnames(gm2) <- c("X", "Y", "weight")
        gm2 <- as.data.frame(gm2)
        set.seed(555)
        circlize::chordDiagram(gm2, annotationTrack = "grid", preAllocateTracks = list(track.height = 0.1))
      }
      set.seed(555)
      try(plot_dendrogram(c1, cex = label.cex), silent = TRUE)

      set.seed(555)
      try(plot_dendrogram(c2, cex = label.cex), silent = TRUE)
    }

    if (degree.centrality.method == "betweenness") {
      betweennessGraph1 <- betweenness(graph1, directed = FALSE, weights = abs(E(graph1)$weight), normalized = TRUE)
      betweennessGraph2 <- betweenness(graph2, directed = FALSE, weights = abs(E(graph2)$weight), normalized = TRUE)
      solution <- abs(betweennessGraph1 - betweennessGraph2)
    } else {
      if (degree.centrality.method == "eigenvector") {
        eigenGraph1 <- eigen_centrality(graph1, directed = FALSE, weights = abs(E(graph1)$weight))$vector
        eigenGraph2 <- eigen_centrality(graph2, directed = FALSE, weights = abs(E(graph2)$weight))$vector
        solution <- abs(eigenGraph1 - eigenGraph2)
      } else {
        if (degree.centrality.method == "hybrid.DBC" | degree.centrality.method == "hybrid.DEC") {
          if (degree.centrality.method == "hybrid.DBC") {
            betweennessGraph1 <- betweenness(graph1, directed = FALSE, weights = abs(E(graph1)$weight), normalized = TRUE)
            betweennessGraph2 <- betweenness(graph2, directed = FALSE, weights = abs(E(graph2)$weight), normalized = TRUE)

            DBC <- abs(betweennessGraph1 - betweennessGraph2)
          } else {
            eigenGraph1 <- eigen_centrality(graph1, directed = FALSE, weights = abs(E(graph1)$weight))$vector
            eigenGraph2 <- eigen_centrality(graph2, directed = FALSE, weights = abs(E(graph2)$weight))$vector

            DBC <- abs(eigenGraph1 - eigenGraph2)
          }
          # Create and initialize Delta_C_i
          Delta_C_i <- abs(adjMtrxSample1 - adjMtrxSample2)

          Delta_C_i <- apply(Delta_C_i, 1, function(x) {
            if (sum(x, na.rm = TRUE) == 0) {
              x <- rep(1 / N, length(x))
            }
            x <- x / sum(x)
            return(x)
          })

          Delta_C_i <- t(Delta_C_i)
          error <- 100
          count <- 1
          eps <- 0.001
          lambda <- 0.5

          # Create and initialize solution array to 1/N.
          # solution contains the ranks for all genes.
          solution <- array(1 / N, dim = c(N, 1))
          solutionEachIteration <- solution

          # eps (EPSILON) is a value of the difference between 2 consecutive solutions to stop the iterations.
          # Do iterate while the difference between 2 consecutive solutions is not that much big (> eps).
          while (error > eps) {
            count <- count + 1

            # Keep the previous solution
            formerSoulution <- solution

            # Find a new solution.
            for (v in 1:N) {
              s <- sum(Delta_C_i[, v] * solution) # Solution, is the (Pi ) in this case
              solution[v] <- (1 - lambda) * DBC[v] + lambda * s
            }
            solution <- unlist(solution)
            solutionEachIteration <- array(c(solutionEachIteration, solution), dim = c(N, count))

            # find the error to stop the iteration, the error in this case that there no significant difference between the old and the new solution
            error <- sum((formerSoulution - solution)^2)
          }
        }
      }
    }

    return(solution)
  }

# Degree centrality with WGCNA soft thresholds
degree_eval <-
  function(feature_table_file = NA, class_labels_file = NA, X = NA, Y = NA, sigfeats = NA, sigfeatsind = NA) {
    check_installed("WGCNA")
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

    if (dim(classlabels)[2] > 2) {
      classgroup <- paste(classlabels[, 2], ":", classlabels[, 3], sep = "")
    } else {
      classgroup <- classlabels[, 2]
    }
    classlabels <- as.data.frame(classlabels)

    class_labels_levels <- levels(as.factor(classgroup))

    rnames <- paste(data_matrix$mz, data_matrix$time, sep = "_")

    data_matrix_orig <- data_matrix
    data_matrix <- data_matrix[, -c(1:2)]

    rnamesAB <- gsub(pattern = "NA_NA", replacement = NA, x = rnames)
    rnamesAB <- na.omit(rnamesAB)

    nSets <- length(class_labels_levels)
    multiExpr <- vector(mode = "list", length = nSets)
    data_matrix_list <- new("list")
    num_samps_groups <- new("list")
    degree_list <- new("list")

    data_matrix_all <- t(data_matrix)

    powers <- c(c(1:10), seq(from = 12, to = 20, by = 2))
    sft <- WGCNA::pickSoftThreshold(data = data_matrix_all, dataIsExpr = TRUE, powerVector = powers, verbose = 0)
    power_val <- sft$powerEstimate

    if (is_missing(power_val)) {
      power_val <- 6
    }

    degree_overall <- WGCNA::softConnectivity(datExpr = data_matrix_all, power = power_val, minNSamples = 10)
    degree_overall <- replace(degree_overall, which(degree_overall < 0), 0)

    sig_status <- rep(0, dim(data_matrix_orig)[1])

    colors_met <- cbind(data_matrix_orig[, c(1:2)], degree_overall, sig_status)

    colors_met <- as.data.frame(colors_met)

    colors_met$sig_status[sigfeatsind] <- 1

    colnames(colors_met) <- c("mz", "time", "degree_overall", "sig_status")

    colnames_vec <- c("mz", "time", "degree_overall", "sig_status")

    colors_met_all <- colors_met

    colors_met <- colors_met[order(colors_met$degree_overall, decreasing = TRUE), ]

    sig_ind <- which(colors_met$sig_status == 1)

    names <- paste(round(colors_met$mz, 3), round(colors_met$time, 0), sep = "_")

    names <- paste(round(colors_met$mz, 4), sep = "_")

    for (i in 1:length(class_labels_levels)) {
      data_matrix_list[[i]] <- t(data_matrix[, which(classgroup == class_labels_levels[i])])
      num_samps_groups[[i]] <- dim(data_matrix_list[[i]])[1]
      multiExpr[[i]] <- list(data = as.data.frame(data_matrix_list[[i]]))
      rownames(multiExpr[[i]]$data) <- c(paste(rep(class_labels_levels[i], num_samps_groups[[i]]), seq(1, num_samps_groups[[i]]), sep = ""))

      degree_list[[i]] <- WGCNA::softConnectivity(datExpr = data_matrix_list[[i]], power = power_val, minNSamples = 2)
      colnames_vec <- c(colnames_vec, paste("DegreeClass", i, sep = ""))

      degree_list[[i]] <- replace(degree_list[[i]], which(degree_list[[i]] < 0), 0)

      colors_met <- cbind(data_matrix_orig[, c(1:2)], degree_list[[i]], sig_status)

      colors_met <- as.data.frame(colors_met)

      colors_met_all <- cbind(colors_met_all, degree_list[[i]])

      colors_met$sig_status[sigfeatsind] <- 1

      colnames(colors_met) <- c("mz", "time", "DegreeClass", "sig_status")

      colors_met <- as.data.frame(colors_met)

      colors_met <- colors_met[order(colors_met$DegreeClass, decreasing = TRUE), ]

      sig_ind <- which(colors_met$sig_status == 1)

      names <- paste(round(colors_met$mz, 4), sep = "_")

      mainlab <- paste("Class ", i, " degree distribution", sep = "")
    }

    colors_met_all <- as.data.frame(colors_met_all)
    colnames(colors_met_all) <- colnames_vec

    write.table(colors_met_all, file = "Tables/Degree_eval_allfeats.txt", sep = "\t", row.names = FALSE)

    sub_colors_met <- {}

    if (typeof(sigfeats) != "logical") {
      sub_colors_met <- colors_met_all[sigfeatsind, ]
      write.table(sub_colors_met, file = "Tables/Degree_eval_selectfeats.txt", sep = "\t", row.names = FALSE)
    }

    return(list(all = colors_met_all, sigfeats = sub_colors_met))
  }
