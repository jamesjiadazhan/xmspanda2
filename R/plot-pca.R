# Principal component analysis

# Fits the PCA and draws scree, score and loading plots with tests between groups
get_pca <-
  function(X, samplelabels, legendlocation = "topright", filename = NA, ncomp = 5, pcacenter = TRUE, pcascale = TRUE, legendcex = 0.5,
           outloc = getwd(), col_vec = NA, sample.col.opt = "default", alphacol = 0.3, class_levels = NA, pca.cex.val = 3, pca.ellipse = TRUE,
           ellipse.conf.level = 0.95, samplenames = FALSE, do_pca_anova = FALSE, paireddesign = NA, pairedanalysis = FALSE,
           classlabelsorig = NA, alphabetical.order = FALSE, analysistype = "oneway", lme.modeltype = "RI") {
    X <- as.matrix(t(X))
    if (is.null(colnames(X))) {
      colnames(X) <- paste("V", seq_len(ncol(X)), sep = "")
    }
    if (is.null(rownames(X))) {
      rownames(X) <- seq_len(nrow(X))
    }

    par(mfrow = c(1, 1), family = "sans", cex = 0.9)
    pch.val <- 19

    samplelabels <- as.data.frame(samplelabels)

    samplelabels <- paste("", as.factor(samplelabels[, 1]), sep = "")

    if (alphabetical.order == FALSE) {
      samplelabels <- factor(samplelabels, levels = unique(samplelabels))
    }

    if (analysistype == "twowayrepeat" | analysistype == "2wayrepeat" | analysistype == "onewayrepeat" | analysistype == "1wayrepeat") {
      pairedanalysis <- TRUE
    }

    if (is_missing(classlabelsorig)) {
      classlabelsorig <- data.frame(SampleID = rownames(X), Class = samplelabels)
    } else {
      classlabelsorig <- classlabelsorig[match(rownames(X), classlabelsorig[, 1]), ]
    }

    if (alphabetical.order == FALSE) {
      samplelabels <- factor(samplelabels, levels = unique(samplelabels))
    }
    l2 <- levels(as.factor(samplelabels))

    col_all <- topo.colors(256)

    t1 <- table(samplelabels)
    if (is_missing(class_levels)) {
      l1 <- levels(as.factor(samplelabels))
    } else {
      l1 <- class_levels
    }
    l1 <- levels(as.factor(samplelabels))
    if (pcascale == "pareto") {
      X <- apply(X, 2, function(x) {
        y <- (x - mean(x, na.rm = TRUE)) / sqrt(sd(x, na.rm = TRUE))
        return(y)
      })

      pcascale <- FALSE
    } else {
      if (pcascale == "uv" || pcascale == "autoscale") {
        pcascale <- TRUE
      }
    }

    class_labels_levels <- l1

    ncomp <- min(c(10, dim(X)[1], dim(X)[2]))

    result <- fit_pca(X, ncomp = ncomp, center = pcacenter, scale = pcascale)

    fname1 <- paste("pcares", filename, ".Rda", sep = "")

    # proportion of the variance explained by each component
    r1 <- round(result$prop_expl_var$X, 2) * 100

    barplot(r1, beside = TRUE, main = "% variation explained by each component", ylab = "% variation", col = c("#0072B2"), cex.main = 0.7, ylim = range(pretty(c(0, max(r1)))))
    abline(h = 10, lty = 5, lwd = 2)

    ncomp_plot <- max(2, length(which(r1 > 10)))
    numcomp_plot <- ncomp_plot

    if (is_missing(col_vec)) {
      col_vec <- c(
        "mediumpurple4", "mediumpurple1", "blueviolet", "darkblue", "blue", "cornflowerblue", "cyan4", "skyblue",
        "darkgreen", "seagreen1", "green", "yellow", "orange", "pink", "coral1", "palevioletred2",
        "red", "saddlebrown", "brown", "brown3", "white", "darkgray", "aliceblue",
        "aquamarine", "aquamarine3", "bisque", "burlywood1", "lavender", "khaki3", "black"
      )
    }

    if (sample.col.opt[1] == "default") {
      col_vec <- c(
        "#CC0000", "#AAC000", "blue", "mediumpurple4", "mediumpurple1", "blueviolet", "cornflowerblue", "cyan4", "skyblue",
        "darkgreen", "seagreen1", "green", "yellow", "orange", "pink", "coral1", "palevioletred2",
        "red", "saddlebrown", "brown", "brown3", "white", "darkgray", "aliceblue",
        "aquamarine", "aquamarine3", "bisque", "burlywood1", "lavender", "khaki3", "black"
      )
    } else {
      if (sample.col.opt[1] == "topo") {
        col_vec <- topo.colors(length(class_labels_levels), alpha = alphacol)
      } else {
        if (sample.col.opt[1] == "heat") {
          col_vec <- heat.colors(length(class_labels_levels), alpha = alphacol)
        } else {
          if (sample.col.opt[1] == "rainbow") {
            col_vec <- rainbow(length(class_labels_levels), start = 0, end = alphacol)
          } else {
            if (sample.col.opt[1] == "terrain") {
              col_vec <- cm.colors(length(class_labels_levels), alpha = alphacol)
            } else {
              if (sample.col.opt[1] == "colorblind") {
                if (length(class_labels_levels) < 9) {
                  col_vec <- c("#0072B2", "#E69F00", "#009E73", "#56B4E9", "#D55E00", "#CC79A7", "#E64B35FF", "grey57")
                } else {
                  col_vec <- c(
                    "#0072B2", "#E69F00", "#009E73", "#56B4E9", "#D55E00", "#CC79A7", "#E64B35B2", "#4DBBD5B2", "#00A087B2", "#3C5488B2", "#F39B7FB2", "#8491B4B2", "#91D1C2B2", "#DC0000B2", "#7E6148B2",
                    "#374E55B2", "#DF8F44B2", "#00A1D5B2", "#B24745B2", "#79AF97B2", "#6A6599B2", "#80796BB2", "#0073C2B2", "#EFC000B2", "#868686B2", "#CD534CB2", "#7AA6DCB2", "#003C67B2", "grey57"
                  )
                }
              } else {
                check_brewer <- grep(pattern = "brewer", x = sample.col.opt)

                if (length(check_brewer) > 0) {
                  sample.col.opt_temp <- gsub(x = sample.col.opt, pattern = "brewer.", replacement = "")
                  col_vec <- colorRampPalette(brewer_palette(sample.col.opt_temp))(length(class_labels_levels))
                } else {
                  if (sample.col.opt[1] == "journal") {
                    col_vec <- c(
                      "#0072B2", "#E69F00", "#009E73", "#56B4E9", "#D55E00", "#CC79A7", "#E64B35FF", "#3C5488FF", "#F39B7FFF",
                      "#8491B4FF", "#91D1C2FF", "#DC0000FF", "#B09C85FF", "#5F559BFF",
                      "#808180FF", "#20854EFF", "#FFDC91FF", "#B24745FF",
                      "#374E55FF", "#8F7700FF", "#5050FFFF", "#6BD76BFF",
                      "#E64B3519", "#4DBBD519", "#631879E5", "grey75"
                    )
                    if (length(class_labels_levels) < 8) {
                      col_vec <- c("#0072B2", "#E69F00", "#009E73", "#56B4E9", "#D55E00", "#CC79A7", "grey75")
                    } else {
                      if (length(class_labels_levels) <= 28) {
                        col_vec <- c(
                          "#0072B2", "#E69F00", "#009E73", "#56B4E9", "#D55E00", "#CC79A7", "#E64B35FF", "#3C5488FF", "#F39B7FFF",
                          "#8491B4FF", "#91D1C2FF", "#DC0000FF", "#B09C85FF", "#5F559BFF",
                          "#808180FF", "#20854EFF", "#FFDC91FF", "#B24745FF",
                          "#374E55FF", "#8F7700FF", "#5050FFFF", "#6BD76BFF", "#8BD76BFF",
                          "#E64B3519", "#9DBBD0FF", "#631879E5", "#666666", "grey75"
                        )
                      } else {
                        colfunc <- colorRampPalette(c("#0072B2", "#E69F00", "#009E73", "#56B4E9", "#D55E00", "#CC79A7", "grey75"))
                        col_vec <- colfunc(length(class_labels_levels))

                        col_vec <- col_vec[sample(col_vec)]
                      }
                    }
                  } else {
                    if (length(sample.col.opt) == 1) {
                      col_vec <- rep(sample.col.opt, length(class_labels_levels))
                    } else {
                      if (length(sample.col.opt) >= length(class_labels_levels)) {
                        col_vec <- sample.col.opt
                        col_vec <- rep(col_vec, length(class_labels_levels))
                      } else {
                        colfunc <- colorRampPalette(sample.col.opt)
                        col_vec <- colfunc(length(class_labels_levels))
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

    l1 <- gsub(x = l1, pattern = "Class", replacement = "")

    dir.create(outloc, showWarnings = FALSE)
    setwd(outloc)

    fname <- paste("PCA_eval", filename, ".tiff", sep = "")
    ## 1) raw data
    col <- rep(col_vec[1:length(t1)], t1)

    ## Choose different size of points
    cex <- rep(pca.cex.val, dim(X)[1])
    ## Choose the form of the points (square, circle, triangle and diamond-shaped

    pch_vec <- rep(seq(0, 25), 2)
    pch <- rep(pch_vec[1:length(t1)], t1)

    cex <- pca.cex.val
    cex.plots <- pca.cex.val
    col_per_group <- {}
    pch_per_group <- {}
    for (p1 in 1:length(l1)) {
      col[which(samplelabels == l1[p1])] <- col_vec[p1]
      pch[which(samplelabels == l1[p1])] <- pch_vec[p1]

      col_per_group <- c(col_per_group, col_vec[p1])
      pch_per_group <- c(pch_per_group, pch_vec[p1])
    }
    pch <- pch_per_group

    main_text <- paste("Pairwise PC score plots using ", filename, " features after preprocessing", sep = "")

    legendcex <- 0.7

    {
      pc_pval_single <- {}

      if (do_pca_anova == TRUE) {
        scores_res <- result$x

        if (dim(classlabelsorig)[2] == 2) {
          dtemp <- cbind(classlabelsorig, scores_res)
          dtemp <- as.data.frame(dtemp)

          pc1_pval <- anova(lm(cbind(scores_res[, 1], scores_res[, 2]) ~ samplelabels))

          pc1_pval <- pc1_pval[[6]][2]
          pc2_pval <- anova(lm(cbind(scores_res[, 1], scores_res[, 3]) ~ samplelabels))

          pc2_pval <- pc2_pval[[6]][2]

          pc3_pval <- anova(lm(cbind(scores_res[, 2], scores_res[, 3]) ~ samplelabels))
          pc3_pval <- pc3_pval[[6]][2]
          if (is_missing(paireddesign)) {
            testname <- "one-way ANOVA"
            pc_pval_single <- lapply(1:min(5, ncol(scores_res)), function(pcn1) {
              pc1_only <- anova(lm(scores_res[, pcn1] ~ samplelabels))
              pc1_only <- pc1_only[[5]][1]
              return(pc1_only)
            })

            pc_pval_single <- unlist(pc_pval_single)
          } else {
            testname <- "one-way ANOVA with repeated measures"

            # one-way ANOVA repeat
            pc_pval_single <- lapply(3:ncol(dtemp), function(pcn1) {
              dataA <- cbind(dtemp[, pcn1], dtemp[, c(2)])

              colnames(dataA) <- c("Response", "Factor1")

              pc1_res <- diffexplmonewayanovarepeat(dataA = dataA, subject_inf = paireddesign, modeltype = lme.modeltype)

              return(pc1_res$mainpvalues)
            })

            pc_pval_single <- unlist(pc_pval_single)
          }
        } else {
          dtemp <- cbind(classlabelsorig, scores_res)
          dtemp <- as.data.frame(dtemp)

          if (dim(classlabelsorig)[2] >= 2) {
            if (!is_missing(paireddesign)) {
              testname <- "two-way ANOVA with repeated measures in one factor"
              # two-way ANOVA repeat
              pc_pval_single <- lapply(4:ncol(dtemp), function(pcn1) {
                dataA <- cbind(dtemp[, pcn1], dtemp[, c(2:3)])

                colnames(dataA) <- c("Response", "Factor1", "Factor2")

                dataA$Response <- dtemp[, pcn1]

                pc1_res <- diffexplmtwowayanovarepeat(dataA = dataA, subject_inf = paireddesign, modeltype = lme.modeltype)

                return(pc1_res$mainpvalues)
              })
              pc_pval_single <- unlist(pc_pval_single)
            } else {
              testname <- "two-way ANOVA"
              # two-way ANOVA
              pc_pval_single <- lapply(4:ncol(dtemp), function(pcn1) {
                dataA <- cbind(dtemp[, pcn1], dtemp[, c(2:3)])

                colnames(dataA) <- c("Response", "Factor1", "Factor2")

                dataA$Response <- dtemp[, pcn1]

                pc1_res <- diffexplmtwowayanova(dataA = dataA)

                return(pc1_res$mainpvalues)
              })
              pc_pval_single <- unlist(pc_pval_single)
            }
          }
        }

        if (dim(classlabelsorig)[2] == 2) {
          pc_pval_vec <- c(pc1_pval, pc2_pval, pc3_pval)
        }

        pc_pval_single <- round(pc_pval_single, 3)
      }

      if (dim(classlabelsorig)[2] == 2) {
        if (do_pca_anova == TRUE) {
          main_text <- paste("Pairwise PC score plots using ", filename, " features\np-value for differences between groups using PC1 and PC2 in a multivariate\n ANOVA model=", round(pc_pval_vec[1], 3), sep = "")
        }
      }

      # calculate right margin width in ndc
      w <- 0.1
      par(omd = c(0, 1 - w, 0, 1), cex.main = 0.7)

      iqr_xlim <- 0.1 * sd(result$variates$X[, 1], na.rm = TRUE)
      iqr_ylim <- 0.1 * sd(result$variates$X[, 2], na.rm = TRUE)

      plot_scores(result,
        comp = c(1, 2), group = as.factor(samplelabels), legend = TRUE,
        ellipse = pca.ellipse,
        title = paste("PCA using ", filename, "features (with names)", sep = ""), col.per.group = col_per_group
      )

      plot_scores(result,
        comp = c(1, 2), group = as.factor(samplelabels), legend = TRUE, ellipse = pca.ellipse, title = paste("PCA using ", filename, "features", sep = ""), col.per.group = col_per_group, ind.names = FALSE
      )

      if (ncomp_plot > 2) {
        if (dim(classlabelsorig)[2] == 2) {
          if (do_pca_anova == TRUE) {
            main_text <- paste("Pairwise PC score plots using ", filename, " features after preprocessing\np-value for overall differences between groups using PC1 and PC3 in a multivariate\n ANOVA model=", round(pc2_pval, 3), sep = "")
          }
        }

        w <- 0.1
        par(omd = c(0, 1 - w, 0, 1), cex.main = 0.7)

        iqr_xlim <- 0.1 * sd(result$variates$X[, 1], na.rm = TRUE)
        iqr_ylim <- 0.1 * sd(result$variates$X[, 3], na.rm = TRUE)

        plot_scores(result,
          comp = c(1, 3), group = as.factor(samplelabels), legend = TRUE, ellipse = pca.ellipse,
          title = paste("PCA using ", filename, "features (with names)", sep = ""), col.per.group = col_per_group
        )

        plot_scores(result,
          comp = c(1, 3), group = as.factor(samplelabels), legend = TRUE, ellipse = pca.ellipse,
          title = paste("PCA using ", filename, "features", sep = ""), col.per.group = col_per_group, ind.names = FALSE
        )

        w <- 0.1
        par(omd = c(0, 1 - w, 0, 1), cex.main = 0.7)

        iqr_xlim <- 0.1 * sd(result$variates$X[, 2], na.rm = TRUE)
        iqr_ylim <- 0.1 * sd(result$variates$X[, 3], na.rm = TRUE)

        if (dim(classlabelsorig)[2] == 2) {
          if (do_pca_anova == TRUE) {
            main_text <- paste("Pairwise PC score plots using ", filename, " features after preprocessing\np-value for overall differences between groups using PC2 and PC3 in a multivariate\n ANOVA model=", round(pc3_pval, 3), sep = "")
          }
        }

        if (dim(classlabelsorig)[2] == 2) {
          if (do_pca_anova == TRUE) {
            main_text <- paste("Pairwise PC score plots using ", filename, " features after preprocessing\np-value for overall differences between groups using PC2 and PC3 in a multivariate\n ANOVA model=", round(pc3_pval, 3), sep = "")
          }
        }

        plot_scores(result, comp = c(2, 3), group = as.factor(samplelabels), legend = TRUE, ellipse = pca.ellipse, title = paste("PCA using ", filename, "features (with names)", sep = ""), col.per.group = col_per_group)
        plot_scores(result, comp = c(2, 3), group = as.factor(samplelabels), legend = TRUE, ellipse = pca.ellipse, title = paste("PCA using ", filename, "features", sep = ""), col.per.group = col_per_group, ind.names = FALSE)
      }
    }

    Class <- samplelabels

    if (ncol(result$x) > 5) {
      melted <- cbind(Class, melt_matrix(result$x[, 1:5]))
    } else {
      melted <- cbind(Class, melt_matrix(result$x))
    }

    colnames(melted) <- c("Class", "Samples", "Var2", "PCscore")
    melted$Samples <- seq(1, nrow(result$x))

    testname <- ""
    lapply(1:min(ncomp_plot, ncol(result$x)), function(i) {
      pcname <- paste("PC", i, sep = "")
      melted_pc1 <- melted[which(melted$Var2 == pcname), ]

      melted_pc1

      if (do_pca_anova == TRUE) {
        main_text <- paste("PC score plots using ", filename, " features after preprocessing\np-value for differences between groups ", testname, " using ", pcname, "\n", testname, " p=", round(pc_pval_single[i], 3), sep = "")
      } else {
        main_text <- paste("PC score plots using ", filename, " features after preprocessing", sep = "")
      }

      w <- 0.1
      par(omd = c(0, 1 - w, 0, 1), cex.main = 0.7)

      ylab1 <- paste(pcname, "score", sep = "")
      (plot(as.vector(melted_pc1[, 4]), col = c(col), main = main_text, ylab = ylab1, xlab = "Sample", type = "h", lwd = 2, cex.main = 0.7))

      le1 <- (legend(par("usr")[2], par("usr")[4], bty = "n", xpd = NA, unique(melted_pc1$Class), col = col_per_group, pch = rep(19, length(col_per_group)), pt.cex = 0.6, title = "Class", cex = 0.8))
    })

    if (nrow(result$loadings$X) < 30) {
      if (ncol(result$loadings$X) > ncomp_plot) {
        df.prcomp <- as.data.frame(result$loadings$X[, c(1:ncomp_plot)])
      } else {
        df.prcomp <- as.data.frame(result$loadings$X)
      }
      df.prcomp$varName <- rownames(result$loadings$X)
      df.long.prcomp <- loadings_to_long(df.prcomp)
      cex.plots <- 0.8
      p <- ggplot(df.long.prcomp, aes(x = varName, y = loading, ymax = loading)) +
        geom_point() +
        geom_linerange(aes(ymin = 0)) +
        facet_wrap(~PC, nrow = 1) +
        coord_flip() +
        ggtitle("variable loadings for PCs")

      p <- p + theme_bw() + theme(
        panel.border = element_blank(), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.spacing = unit(1, "lines"),
        axis.line = element_line(colour = "black", linewidth = 1),
        legend.background = element_rect(color = "black", fill = "white"),
        strip.background = element_rect(colour = "#f0f0f0", fill = "#f0f0f0")
      )

      print(p)
    } else {
      if (ncol(result$loadings$X) > ncomp_plot) {
        df.prcomp <- as.data.frame(result$loadings$X[, c(1:ncomp_plot)])
      } else {
        df.prcomp <- as.data.frame(result$loadings$X)
      }
      max.abs.loading <- apply(df.prcomp, 1, function(x) {
        return(max(abs(x), na.rm = TRUE))
      })

      max.abs.loading <- unlist(max.abs.loading)
      df.prcomp <- df.prcomp[order(max.abs.loading, decreasing = TRUE)[1:30], ]

      df.prcomp$varName <- rownames(result$loadings$X[order(max.abs.loading, decreasing = TRUE)[1:30], ])
      df.long.prcomp <- loadings_to_long(df.prcomp)

      p <- ggplot(df.long.prcomp, aes(x = varName, y = loading, ymax = loading)) +
        geom_point() +
        geom_linerange(aes(ymin = 0)) +
        facet_wrap(~PC, nrow = 1) +
        coord_flip() +
        ggtitle("top 30 variable loadings for PCs")
      p <- p + theme_bw() + theme(
        panel.border = element_blank(), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.spacing = unit(1, "lines"),
        axis.line = element_line(colour = "black", linewidth = 1),
        legend.background = element_rect(color = "black", fill = "white"),
        strip.background = element_rect(colour = "#f0f0f0", fill = "#f0f0f0")
      )

      print(p)
    }

    return(list("result" = result, "pca_pval_vec" = pc_pval_single, "numcomp_plot" = ncomp_plot))
  }
