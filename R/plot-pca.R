# Principal component analysis

# Fits a PCA and draws a scree plot, score plots of the first components, the scores of every sample and the
# loadings. X: features in rows, samples in columns. samplelabels: classes in the first column.
# do_pca_anova = TRUE tests if the scores differ between the classes; for this, classlabelsorig has the
# columns sample ID and one or two factors, and paireddesign the subject IDs of repeated measurements.
# Returns the PCA model, the p-values of the components and the number of components in the plots.
get_pca <-
  function(X, samplelabels, legendlocation = "topright", filename = NA, ncomp = 5, pcacenter = TRUE, pcascale = TRUE,
           legendcex = 0.5, outloc = getwd(), col_vec = NA, sample.col.opt = "default", alphacol = 0.3,
           class_levels = NA, pca.cex.val = 3, pca.ellipse = TRUE,
           ellipse.conf.level = 0.95, samplenames = FALSE, do_pca_anova = FALSE, paireddesign = NA, pairedanalysis = FALSE,
           classlabelsorig = NA, alphabetical.order = FALSE, analysistype = "oneway", lme.modeltype = "RI") {
    # ---- Input data ----

    # samples in rows, features in columns
    X <- as.matrix(t(X))
    if (is.null(colnames(X))) {
      colnames(X) <- paste0("V", seq_len(ncol(X)))
    }
    if (is.null(rownames(X))) {
      rownames(X) <- seq_len(nrow(X))
    }

    par(mfrow = c(1, 1), family = "sans", cex = 0.9)

    # class of every sample, in the order of the input unless alphabetical.order = TRUE
    samplelabels <- as.data.frame(samplelabels)
    samplelabels <- paste0("", as.factor(samplelabels[, 1]))
    if (alphabetical.order == FALSE) {
      samplelabels <- factor_in_order(samplelabels)
    }
    t1 <- table(samplelabels)
    class_labels_levels <- levels(as.factor(samplelabels))

    # table with the factors, in the same order as the samples
    if (is_missing(classlabelsorig)) {
      classlabelsorig <- data.frame(SampleID = rownames(X), Class = samplelabels)
    } else {
      classlabelsorig <- classlabelsorig[match(rownames(X), classlabelsorig[, 1]), ]
    }

    # ---- PCA model ----

    if (pcascale == "pareto") {
      # Pareto scaling: divide by the square root of the standard deviation
      X <- apply(X, 2, function(x) {
        (x - mean(x, na.rm = TRUE)) / sqrt(sd(x, na.rm = TRUE))
      })
      pcascale <- FALSE
    } else if (pcascale %in% c("uv", "autoscale")) {
      pcascale <- TRUE
    }

    ncomp <- min(c(10, dim(X)[1], dim(X)[2]))
    result <- fit_pca(X, ncomp = ncomp, center = pcacenter, scale = pcascale)

    # scree plot: percentage of the variance explained by each component, with a line at 10%
    r1 <- round(result$prop_expl_var$X, 2) * 100
    barplot(r1,
      beside = TRUE, main = "% variation explained by each component", ylab = "% variation",
      col = c("#0072B2"), cex.main = 0.7, ylim = range(pretty(c(0, max(r1))))
    )
    abline(h = 10, lty = 5, lwd = 2)

    # plot the components that explain more than 10%, but at least two
    ncomp_plot <- max(2, length(which(r1 > 10)))

    # ---- Colors ----

    col_vec <- palette_colors(sample.col.opt, n_colors = length(class_labels_levels), alphacol = alphacol, custom = "ramp")

    dir.create(outloc, showWarnings = FALSE)
    setwd(outloc)

    # colors of the samples (col) and of the classes (col_per_group)
    col <- rep(col_vec[1:length(t1)], t1)
    col_per_group <- {}
    for (p1 in 1:length(class_labels_levels)) {
      col[which(samplelabels == class_labels_levels[p1])] <- col_vec[p1]
      col_per_group <- c(col_per_group, col_vec[p1])
    }

    # ---- Tests for differences of the scores between the classes ----

    pc_pval_single <- {}

    if (do_pca_anova == TRUE) {
      scores_res <- result$x
      dtemp <- cbind(classlabelsorig, scores_res)
      dtemp <- as.data.frame(dtemp)

      if (dim(classlabelsorig)[2] == 2) {
        # Multivariate ANOVA with two components; the p-values are not shown in the plots or returned.
        # The tests are kept because they stop with an error if there are fewer than three components.
        pair_pvalue <- function(i, j) {
          anova(lm(cbind(scores_res[, i], scores_res[, j]) ~ samplelabels))[[6]][2]
        }
        pair_pvalue(1, 2)
        pair_pvalue(1, 3)
        pair_pvalue(2, 3)

        if (is_missing(paireddesign)) {
          # one-way ANOVA for each of the first five components, or all components in the plots
          pc_pval_single <- lapply(1:min(max(5, ncomp_plot), ncol(scores_res)), function(pcn1) {
            anova(lm(scores_res[, pcn1] ~ samplelabels))[[5]][1]
          })
        } else {
          # one-way ANOVA with repeated measurements; the scores start in column 3
          pc_pval_single <- lapply(3:ncol(dtemp), function(pcn1) {
            dataA <- cbind(dtemp[, pcn1], dtemp[, c(2)])
            colnames(dataA) <- c("Response", "Factor1")
            diffexplmonewayanovarepeat(dataA = dataA, subject_inf = paireddesign, modeltype = lme.modeltype)$mainpvalues
          })
        }
      } else if (dim(classlabelsorig)[2] >= 2) {
        # two-way ANOVA, with or without repeated measurements; the scores start in column 4
        pc_pval_single <- lapply(4:ncol(dtemp), function(pcn1) {
          dataA <- cbind(dtemp[, pcn1], dtemp[, c(2:3)])
          colnames(dataA) <- c("Response", "Factor1", "Factor2")
          dataA$Response <- dtemp[, pcn1]

          if (is_missing(paireddesign)) {
            pc1_res <- diffexplmtwowayanova(dataA = dataA)
          } else {
            pc1_res <- diffexplmtwowayanovarepeat(dataA = dataA, subject_inf = paireddesign, modeltype = lme.modeltype)
          }
          pc1_res$mainpvalues
        })
      }

      pc_pval_single <- round(unlist(pc_pval_single), 3)
    }

    # ---- Pairwise score plots ----

    # leave 10% of the page on the right side for the legend
    w <- 0.1
    par(omd = c(0, 1 - w, 0, 1), cex.main = 0.7)

    # Score plot of two components, first with the names of the samples and then with points
    plot_pair <- function(comp) {
      for (with_names in c(TRUE, FALSE)) {
        plot_scores(result,
          comp = comp, group = as.factor(samplelabels), legend = TRUE, ellipse = pca.ellipse,
          title = paste0("PCA using ", filename, if (with_names) "features (with names)" else "features"),
          col.per.group = col_per_group, ind.names = with_names
        )
      }
    }

    plot_pair(c(1, 2))
    if (ncomp_plot > 2) {
      plot_pair(c(1, 3))
      plot_pair(c(2, 3))
    }

    # ---- Scores of every sample, one plot per component ----

    # long table of the scores (all components in the plots, at least five if available)
    Class <- samplelabels
    if (ncol(result$x) > 5) {
      melted <- cbind(Class, melt_matrix(result$x[, 1:max(5, min(ncomp_plot, ncol(result$x)))]))
    } else {
      melted <- cbind(Class, melt_matrix(result$x))
    }
    colnames(melted) <- c("Class", "Samples", "Var2", "PCscore")
    melted$Samples <- seq(1, nrow(result$x))

    lapply(1:min(ncomp_plot, ncol(result$x)), function(i) {
      pcname <- paste0("PC", i)
      melted_pc1 <- melted[which(melted$Var2 == pcname), ]

      main_text <- paste0("PC score plots using ", filename, " features after preprocessing")
      if (do_pca_anova == TRUE) {
        main_text <- paste0(
          main_text, "\np-value for differences between groups  using ", pcname,
          "\n p=", round(pc_pval_single[i], 3)
        )
      }

      w <- 0.1
      par(omd = c(0, 1 - w, 0, 1), cex.main = 0.7)

      # one vertical line per sample
      plot(as.vector(melted_pc1[, 4]),
        col = c(col), main = main_text, ylab = paste0(pcname, "score"), xlab = "Sample",
        type = "h", lwd = 2, cex.main = 0.7
      )
      legend(par("usr")[2], par("usr")[4],
        bty = "n", xpd = NA, unique(melted_pc1$Class), col = col_per_group,
        pch = rep(19, length(col_per_group)), pt.cex = 0.6, title = "Class", cex = 0.8
      )
    })

    # ---- Loadings ----

    loadings <- result$loadings$X
    if (ncol(loadings) > ncomp_plot) {
      df.prcomp <- as.data.frame(loadings[, c(1:ncomp_plot)])
    } else {
      df.prcomp <- as.data.frame(loadings)
    }
    var_names <- rownames(loadings)
    loadings_title <- "variable loadings for PCs"

    # with many features, show the 30 features with the largest absolute loadings
    if (nrow(loadings) >= 30) {
      max.abs.loading <- apply(df.prcomp, 1, function(x) max(abs(x), na.rm = TRUE))
      top <- order(max.abs.loading, decreasing = TRUE)[1:30]
      df.prcomp <- df.prcomp[top, ]
      var_names <- var_names[top]
      loadings_title <- "top 30 variable loadings for PCs"
    }
    df.prcomp$varName <- var_names
    df.long.prcomp <- loadings_to_long(df.prcomp)

    # one panel per component
    p <- ggplot(df.long.prcomp, aes(x = varName, y = loading, ymax = loading)) +
      geom_point() +
      geom_linerange(aes(ymin = 0)) +
      facet_wrap(~PC, nrow = 1) +
      coord_flip() +
      ggtitle(loadings_title) +
      theme_bw() +
      theme(
        panel.border = element_blank(), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.spacing = unit(1, "lines"),
        axis.line = element_line(colour = "black", linewidth = 1),
        legend.background = element_rect(color = "black", fill = "white"),
        strip.background = element_rect(colour = "#f0f0f0", fill = "#f0f0f0")
      )
    print(p)

    return(list("result" = result, "pca_pval_vec" = pc_pval_single, "numcomp_plot" = ncomp_plot))
  }
