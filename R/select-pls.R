# Feature selection with PLS, sparse PLS and orthogonal PLS

# Response of the PLS model from the table of class labels (Y).
# Unpaired data: column 1 = class or numeric outcome. Paired data: column 1 = subject,
# column 2 = factor 1, column 3 (optional) = factor 2; two factors are combined into one class.
# Returns the numeric response (Y) and the class labels (Yclass).
get_pls_response <- function(Y, pairedanalysis, analysismode, alphabetical.order) {
  # without alphabetical order, the classes are in the order of the samples
  if (pairedanalysis == FALSE) {
    Yclass <- Y[, 1]

    if (analysismode == "regression") {
      Y <- as.numeric(Y[, 1])
    } else {
      if (alphabetical.order == FALSE) {
        Y[, 1] <- factor_in_order(Y[, 1])
        Yclass <- Y[, 1]
      }
      Y <- as.numeric(as.factor(Y[, 1]))
    }
  } else if (dim(Y)[2] > 2) {
    if (analysismode == "classification") {
      if (alphabetical.order == FALSE) {
        Y[, 2] <- factor_in_order(Y[, 2])
        Y[, 3] <- factor_in_order(Y[, 3])
      }

      Yclass <- as.factor(Y[, 2]):as.factor(Y[, 3])
      Y <- as.numeric(as.factor(Yclass))
    } else {
      Yclass <- Y[, 3]
      Y <- as.numeric(Yclass)
    }
  } else {
    if (analysismode == "classification" && alphabetical.order == FALSE) {
      Y[, 2] <- factor_in_order(Y[, 2])
    }

    Yclass <- Y[, 2]
    Y <- as.numeric(Y[, 2])
  }

  list(Y = Y, Yclass = Yclass)
}

# Number of components: numcomp, or the best number up to numcomp if optselect = TRUE.
# The result is at least 2.
get_pls_ncomp <- function(X, Y, Yclass, numcomp, kfold, analysismode, optselect) {
  if (dim(X)[2] > 1) {
    if (optselect == TRUE) {
      if (analysismode == "classification") {
        set.seed(123)
        opt_comp <- choose_pls_lda_ncomp(Xtrain = X, Ytrain = Yclass, ncomp = c(1:numcomp), nruncv = kfold, alpha = 2 / 3)
      } else if (analysismode == "regression") {
        set.seed(123)
        opt_comp <- choose_pls_ncomp(Xtrain = X, Ytrain = Y, ncomp = c(1:numcomp), nruncv = kfold, alpha = 2 / 3)
      }
    } else {
      opt_comp <- numcomp
    }
  }

  if (opt_comp < 2) {
    opt_comp <- 2
  }
  opt_comp
}

# Fit a PLS model (regression) or a PLS-DA model (classification). The model is sparse if keepX,
# the number of features to keep in each component, is given.
# repeatmeasures = TRUE uses the variation within the subjects.
fit_pls_model <- function(X, Y, Yclass, classlabels, ncomp, keepX = NULL, analysismode, repeatmeasures) {
  sparse <- !is.null(keepX)

  if (analysismode == "regression") {
    if (repeatmeasures == TRUE) {
      # the sparse model takes the subjects from column 2, the other model from column 1
      fit_pls(X, Y, ncomp = ncomp, keepX = keepX, subject = classlabels[, if (sparse) 2 else 1])
    } else {
      fit_pls(X, Y, ncomp = ncomp, keepX = keepX)
    }
  } else if (repeatmeasures == TRUE) {
    multilevel_plsda(X, Y = classlabels[, -c(1)], subject = classlabels[, 1], ncomp = ncomp, keepX = keepX)
  } else {
    fit_plsda(X, if (sparse) Y else Yclass, ncomp = ncomp, keepX = keepX)
  }
}

# Row numbers of the features that are selected in at least one component.
# selected: logical matrix with features in rows and components in columns
selected_in_any_component <- function(selected, ncomp) {
  good_feats <- {}
  for (c1 in 1:ncomp) {
    good_feats <- c(good_feats, which(selected[, c1]))
  }
  unique(good_feats)
}

# Number of features per component (5, 10, ... up to keepX) with the best cross-validated accuracy.
# final_model = FALSE is used for the permutation test: the smaller number is kept if two
# numbers are equally good.
choose_pls_keepX <- function(X, Yclass, classlabels, ncomp, keepX, kfold, evalmethod, repeatmeasures, final_model) {
  best_cv_res <- c(0)
  best_kvec <- c(5)

  for (kvec in seq(5, keepX, 5)) {
    # the class labels are used here, not their numeric codes
    linn.pls <- fit_pls_model(
      X,
      Y = Yclass, Yclass = Yclass, classlabels = classlabels, ncomp = ncomp, keepX = rep(kvec, ncomp),
      analysismode = "classification", repeatmeasures = repeatmeasures
    )
    good_feats <- selected_in_any_component(linn.pls$loadings$X != 0, ncomp)

    if (length(good_feats) > 1) {
      if (final_model) {
        cv_res <- try(plsda_cv(v = kfold, x = X[, good_feats], y = Yclass, ncomp = ncomp, errortype = evalmethod), silent = TRUE)
        better <- cv_res$mean_acc >= best_cv_res
      } else {
        cv_res <- plsda_cv(v = kfold, x = X[, good_feats], y = Yclass, ncomp = ncomp, errortype = evalmethod)
        better <- cv_res$mean_acc > best_cv_res
      }

      if (better) {
        best_cv_res <- cv_res$mean_acc
        best_kvec <- kvec
      }
    } else {
      print("Too few variables to perfrom CV.")
    }
  }

  best_kvec
}

# Chooses the number of components, fits the model, selects features by VIP or by non-zero loadings and
# draws the score plots.
# X: features in rows, samples in columns. Y: class labels, see get_pls_response().
# Returns the model, the VIP scores (sparse models: loadings), the R2 and Q2 values (regression only),
# the number of components and the row numbers of the selected features.
do_plsda <-
  function(X, Y, oscmode = "pls", numcomp = 3, kfold = 10, evalmethod = "CV", keepX = 15, sparseselect = FALSE,
           analysismode = "classification", vip.thresh = 1, sample.col.opt = "default",
           sample.col.vec = c("red", "green", "blue", "purple"), scoreplot_legend = TRUE, feat_names = NA,
           pairedanalysis = FALSE, optselect = FALSE, class_labels_levels_main = NA, legendlocation = "bottomleft",
           plotindiv = TRUE, pls.vip.selection = "max", output.device.type = "pdf", plots.res = 600,
           plots.width = 8, plots.height = 8, plots.type = "cairo", pls.ellipse = TRUE, alphabetical.order = FALSE) {
    # ---- Input data ----

    repeatmeasures <- pairedanalysis

    # not more features per component than there are in the data
    num_var <- dim(X)[1]
    if (keepX > num_var) {
      keepX <- num_var
    }

    # samples in rows
    X <- t(X)

    Y <- as.data.frame(Y)
    classlabels <- Y
    response <- get_pls_response(Y, pairedanalysis, analysismode, alphabetical.order)
    Y <- response$Y
    Yclass <- response$Yclass

    class_labels_levels <- levels(as.factor(Yclass))

    # ---- Colors of the groups ----

    alphacol <- 0.3
    col_vec <- palette_colors(sample.col.opt, n_colors = length(class_labels_levels), alphacol = alphacol, custom = "ramp")

    # ---- Number of components ----

    suppressWarnings(dir.create("Tables", showWarnings = FALSE))
    opt_comp <- get_pls_ncomp(X, Y, Yclass, numcomp, kfold, analysismode, optselect)

    # ---- Remove orthogonal variation ----

    if (oscmode %in% c("o1pls", "o2pls")) {
      X <- remove_orthogonal_variation(X, Y)

      # the accuracy is not used, but this call changes the state of the random number generator
      if (analysismode == "classification") {
        plsda_cv(v = kfold, x = X, y = Yclass, ncomp = opt_comp, errortype = evalmethod)
      }
    }

    # ---- Fit the model and select features ----

    if (sparseselect == TRUE) {
      # number of features to keep in each component
      if (analysismode == "classification" && optselect == TRUE) {
        keepX <- choose_pls_keepX(X, Yclass, classlabels, opt_comp, keepX, kfold, evalmethod, repeatmeasures, final_model = TRUE)
      }

      linn.pls <- fit_pls_model(
        X, Y, Yclass, classlabels,
        ncomp = opt_comp, keepX = rep(keepX, opt_comp), analysismode = analysismode, repeatmeasures = repeatmeasures
      )

      # sparse PLS: select the features with a non-zero loading
      linn.vip <- linn.pls$loadings$X
      good_feats <- selected_in_any_component(linn.vip != 0, opt_comp)
    } else {
      # other analysis modes stop with an error below because there is no model
      if (analysismode %in% c("regression", "classification")) {
        linn.pls <- fit_pls_model(
          X, Y, Yclass, classlabels,
          ncomp = opt_comp, analysismode = analysismode, repeatmeasures = repeatmeasures
        )
      }

      linn.vip <- vip_scores(linn.pls)

      # PLS: VIP above the threshold in at least one component ("max") or on average
      if (pls.vip.selection == "max") {
        good_feats <- selected_in_any_component(linn.vip > vip.thresh, opt_comp)
      } else {
        good_feats <- unique(which(apply(linn.vip, 1, mean) > vip.thresh))
      }
    }

    # ---- R2 and Q2 of regression models ----

    v1 <- {}

    if (length(good_feats) > 1) {
      if (analysismode != "classification") {
        print(paste0(oscmode, " PLS evaluation using all variables"))

        linn.pls2 <- fit_pls(X, Y, ncomp = opt_comp)

        # k-fold cross-validation for more than 30 samples, otherwise leave-one-out
        use_kfold <- length(Y) > 30
        if (use_kfold) {
          plot_title <- "PLS leave-one-out validation diagnostics using all features"
        } else {
          plot_title <- "PLS loo validation diagnostics \n using all features"
          print("PLS loo validation diagnostics using all features")
        }

        v1 <- try(pls_performance(linn.pls2, folds = if (use_kfold) kfold else length(Y)), silent = TRUE)

        if (!is(v1, "try-error")) {
          # rows: statistics, columns: components
          r2_q2_valid_res <- v1
          if (nrow(r2_q2_valid_res) > 0) {
            rownames(r2_q2_valid_res) <- c("R2", "Q2", "MSEP")
          }
          colnames(r2_q2_valid_res) <- paste0("PLScomp", seq(1, opt_comp))

          if (use_kfold) {
            write.table(r2_q2_valid_res, file = "Tables/pls_r2_q2_res_usingallfeatures.txt", sep = "\t", row.names = TRUE)
          }

          # barplot of R2 and Q2; the legend is in the right margin
          if (plotindiv == TRUE) {
            w <- 0.1
            par(omd = c(0, 1 - w, 0, 1), cex.main = 0.7)
            barplot(r2_q2_valid_res[1:2, ],
              beside = TRUE, main = plot_title, ylab = "Variation",
              col = c("darkgrey", "lightgrey")
            )
            legend(par("usr")[2], par("usr")[4],
              bty = "n", xpd = NA, c("R2", "Q2"), col = c("darkgrey", "lightgrey"),
              pch = c(19), pt.cex = 0.6, title = "", cex = 0.8
            )
          }
        }
      }
    } else {
      print("No variables selected.")
    }

    # ---- Score plots ----

    # contribution of each component in percent
    SS <- get_plscompvar(linn.pls, nvar = dim(X)[2], opt_comp)
    pls_var <- round(100 * SS / (sum(SS)), 2)

    if (output.device.type != "pdf") {
      try(dev.off(), silent = TRUE)
    }

    if (analysismode == "classification" && plotindiv == TRUE) {
      # one color per sample: the colors are repeated by the size of the classes
      class_sizes <- table(as.factor(Yclass))
      col.stimu <- rep(col_vec[1:length(class_sizes)], class_sizes)

      if (output.device.type != "pdf") {
        pdf("Figures/PLS_pairwise_component_plots.pdf", width = plots.width, height = plots.height)
      }

      get_plsplots(X,
        plsres = linn.pls, plsvar = pls_var, samplelabels = Yclass, filename = NA, ncomp = opt_comp,
        center = TRUE, scale = TRUE, legendcex = 0.5, outloc = getwd(), col_vec = col.stimu,
        sample.col.opt = sample.col.opt, alphacol = 0.3, legendlocation = "topright",
        class_levels = class_labels_levels, pls.ellipse = pls.ellipse, alphabetical.order = alphabetical.order
      )

      if (output.device.type != "pdf") {
        try(dev.off(), silent = TRUE)
      }
    }

    # ---- Tables and return value ----

    write.table(linn.pls$variates$X, file = "Tables/pls_scores.txt", sep = "\t")
    write.table(linn.pls$loadings$X, file = "Tables/pls_loadings.txt", sep = "\t")

    return(list(
      "model" = linn.pls, "vip_res" = linn.vip, "valid_res" = v1, "cv_res" = NULL, "opt_comp" = opt_comp,
      "selected_variables" = good_feats, "bad_variables" = NULL
    ))
  }

# The same model as in do_plsda(), without feature selection, plots and tables. Used for the
# permutation test, where Y contains shuffled class labels.
# Returns the model and the VIP scores (sparse models: loadings).
do_plsda_rand <-
  function(X, Y, oscmode = "pls", numcomp = 3, kfold = 10, evalmethod = "CV", keepX = 15, sparseselect = FALSE,
           analysismode = "classification", vip.thresh = 1, sample.col.opt = "default",
           sample.col.vec = c("red", "green", "blue", "purple"), scoreplot_legend = TRUE, feat_names = NA,
           pairedanalysis = FALSE, optselect = FALSE, class_labels_levels_main = NA, legendlocation = "bottomleft",
           plotindiv = TRUE, alphabetical.order = FALSE) {
    # ---- Input data ----

    repeatmeasures <- pairedanalysis

    # not more features per component than there are in the data
    num_var <- dim(X)[1]
    if (keepX > num_var) {
      keepX <- num_var
    }

    # samples in rows
    X <- t(X)

    Y <- as.data.frame(Y)
    classlabels <- Y
    response <- get_pls_response(Y, pairedanalysis, analysismode, alphabetical.order)
    Y <- response$Y
    Yclass <- response$Yclass

    opt_comp <- get_pls_ncomp(X, Y, Yclass, numcomp, kfold, analysismode, optselect)

    # ---- Remove orthogonal variation ----

    if (oscmode %in% c("o1pls", "o2pls")) {
      X <- remove_orthogonal_variation(X, Y)

      # the accuracy is not used, but this call changes the state of the random number generator
      if (analysismode == "classification") {
        plsda_cv(v = kfold, x = X, y = Yclass, ncomp = opt_comp, errortype = evalmethod)
      }
    }

    # ---- Fit the model ----

    if (sparseselect == TRUE) {
      # number of features to keep in each component
      if (analysismode == "classification" && optselect == TRUE) {
        keepX <- choose_pls_keepX(X, Yclass, classlabels, opt_comp, keepX, kfold, evalmethod, repeatmeasures, final_model = FALSE)
      }

      linn.pls <- fit_pls_model(
        X, Y, Yclass, classlabels,
        ncomp = opt_comp, keepX = rep(keepX, opt_comp), analysismode = analysismode, repeatmeasures = repeatmeasures
      )
      linn.vip <- linn.pls$loadings$X
    } else {
      linn.pls <- fit_pls_model(
        X, Y, Yclass, classlabels,
        ncomp = opt_comp, analysismode = analysismode, repeatmeasures = repeatmeasures
      )
      linn.vip <- vip_scores(linn.pls)
    }

    return(list("model" = linn.pls, "vip_res" = linn.vip))
  }

# Variation of Y explained by each of the first h components: squared Y loadings (first h values)
# times the sum of squares of the scores
get_plscompvar <-
  function(p2, nvar, h) {
    b <- c(p2$loadings$Y)[1:h]
    T <- p2$variates$X[, 1:h]
    SS <- b^2 * colSums(T^2)

    return(SS)
  }

# Variable importance in projection (VIP) of all features, calculated from the loadings and scores
# of the first h components. Returns one value per feature.
get_VIPmulticomp <-
  function(loadings.X, loadings.Y, scores.X, nvar, h) {
    # variation of Y explained by each component
    b <- c(loadings.Y)[1:h]
    T <- scores.X[, 1:h]
    SS <- b^2 * colSums(T^2)

    W <- loadings.X[, 1:h]
    W <- as.data.frame(W)
    nvar <- nrow(W)

    # squared weights of each feature, weighted by the explained variation of the components
    Wnorm2 <- colSums(W^2)
    pls_vec <- lapply(1:nvar, function(j) {
      return(sqrt(nrow(W) * sum((W[j, ]^2 / Wnorm2) * (SS / sum(SS)))))
    })
    pls_vec <- unlist(pls_vec)
    return(pls_vec)
  }
