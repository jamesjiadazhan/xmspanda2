# Principal component analysis and partial least squares. The fitted objects
# have the elements X, Y, ncomp, variates$X, variates$Y, loadings$X, loadings$Y,
# so all plotting and export functions can use them in the same way.

# Names of the components: comp1, comp2, ...
component_names <- function(n) paste0("comp", seq_len(n))

# PCA of a table with samples in rows and variables in columns. Missing values are allowed.
# x and variates$X are the scores, rotation and loadings$X the loadings.
fit_pca <- function(X, ncomp = 2, center = TRUE, scale = TRUE) {
  X <- as.matrix(X)
  if (is.null(rownames(X))) rownames(X) <- seq_len(nrow(X))
  if (is.null(colnames(X))) colnames(X) <- paste0("V", seq_len(ncol(X)))
  if (ncomp > min(dim(X))) stop("use smaller 'ncomp'", call. = FALSE)
  X <- scale(X, center = center, scale = scale)
  if (scale && any(!is.finite(attr(X, "scaled:scale")) | attr(X, "scaled:scale") == 0)) {
    stop("PCA: remove the features without any variation, or set scale = FALSE.", call. = FALSE)
  }

  if (anyNA(X)) {
    res <- nipals_pca(X, ncomp)
  } else {
    res <- svd(X, nu = 0, nv = ncomp)
  }

  # scores (missing values count as 0) and the proportion of the variance of each component
  pc <- paste0("PC", seq_len(ncomp))
  loadings <- res$v
  dimnames(loadings) <- list(colnames(X), pc)
  scores <- replace(X, is.na(X), 0) %*% loadings
  dimnames(scores) <- list(rownames(X), pc)
  sdev <- setNames(res$d[seq_len(ncomp)] / sqrt(max(1, nrow(X) - 1)), pc)
  explained <- sdev^2 / (sum(X^2, na.rm = TRUE) / max(1, nrow(X) - 1))
  structure(
    list(
      X = X, ncomp = ncomp, sdev = sdev, loadings = list(X = loadings), variates = list(X = scores),
      prop_expl_var = list(X = explained), cum.var = cumsum(explained), rotation = loadings, x = scores
    ),
    class = "xmspanda_pca"
  )
}

# PCA for a scaled matrix with missing values (NIPALS algorithm). Returns the loadings (v) and the
# singular values (d) like svd().
nipals_pca <- function(X, ncomp, max_iter = 500, tol = 1e-9) {
  observed <- !is.na(X)
  if (any(colSums(observed) == 0) || any(rowSums(observed) == 0)) {
    stop("PCA: some rows or columns have only missing values.", call. = FALSE)
  }
  # start with the variable that has the fewest missing values
  start <- which.max(colSums(observed))
  X[!observed] <- 0
  loadings <- matrix(0, ncol(X), ncomp)
  scores <- matrix(0, nrow(X), ncomp)
  for (h in seq_len(ncomp)) {
    score <- X[, start]
    loading <- rep(1 / ncol(X)^1.5, ncol(X))
    # estimate loadings and scores from each other until they do not change
    for (i in seq_len(max_iter)) {
      previous <- loading
      loading <- unit_vector(c(crossprod(X, score)) / c(crossprod(observed, score^2)))
      score <- c(X %*% loading) / c(observed %*% loading^2)
      if (sum((loading - previous)^2) <= tol) break
    }
    # remove this component before the next one is calculated
    X <- (X - tcrossprod(score, loading)) * observed
    loadings[, h] <- loading
    scores[, h] <- score
  }
  list(v = loadings, d = sqrt(colSums(scores^2)))
}

# Center and (optionally) scale the columns; columns without variation become 0
scale_columns <- function(X, scale = TRUE) {
  X <- scale(as.matrix(X), center = TRUE, scale = scale)
  X[is.nan(X)] <- 0
  X
}

# Vector with length 1 and the same direction
unit_vector <- function(x) x / sqrt(sum(x^2))

# Keep the n largest absolute values and shrink them by the largest dropped one
soft_threshold <- function(x, n) {
  size <- abs(x)
  selected <- rank(size, ties.method = "max") > length(x) - n
  if (all(selected)) {
    return(x)
  }
  ifelse(selected, sign(x) * (size - max(size[!selected])), 0)
}

# (Sparse) PLS regression of the columns of Y on X. keepX is the number of
# variables with a non-zero loading in each component. With `subject`, only the
# within-subject variation is used (repeated measures).
fit_pls <- function(X, Y, ncomp = 2, keepX = NULL, subject = NULL, scale = TRUE, tol = 1e-6, max_iter = 100) {
  # check the input and add missing names
  X <- as.matrix(X)
  Y <- as.matrix(Y)
  if (is.null(colnames(X))) colnames(X) <- paste0("X", seq_len(ncol(X)))
  if (is.null(colnames(Y))) colnames(Y) <- if (ncol(Y) == 1) "Y" else paste0("Y", seq_len(ncol(Y)))
  if (is.null(rownames(X))) rownames(X) <- seq_len(nrow(X))
  rownames(Y) <- rownames(X)
  if (!is.numeric(X) || !is.numeric(Y)) stop("'X' and 'Y' must be numeric.", call. = FALSE)
  if (anyNA(X)) stop("PLS: missing values have to be replaced first.", call. = FALSE)
  if (ncomp > min(dim(X))) stop("'ncomp' should not be larger than ", min(dim(X)), call. = FALSE)

  if (!is.null(subject)) {
    X <- within_subject_variation(X, data.frame(subject))
    Y <- within_subject_variation(Y, data.frame(subject))
  }
  X <- scale_columns(X, scale)
  Y <- scale_columns(Y, scale)
  sparse <- !is.null(keepX)
  keepX <- if (sparse) pmin(rep_len(keepX, ncomp), ncol(X)) else rep(ncol(X), ncomp)

  # empty matrix with one column per component and the rows (margin 1) or columns (margin 2) of M
  new_matrix <- function(M, margin) {
    matrix(NA_real_, dim(M)[margin], ncomp,
      dimnames = list(dimnames(M)[[margin]], component_names(ncomp))
    )
  }
  # loadings of X (a) and Y (b), scores of X (t) and Y (u)
  a <- new_matrix(X, 2)
  b <- new_matrix(Y, 2)
  t <- new_matrix(X, 1)
  u <- new_matrix(Y, 1)
  Xh <- X
  Yh <- Y
  for (h in seq_len(ncomp)) {
    # start values of the loadings: first singular vectors of the covariance of X and Y
    start <- svd(crossprod(Xh, Yh), nu = 1, nv = 1)
    ah <- start$u[, 1]
    bh <- start$v[, 1]
    th <- Xh %*% ah
    uh <- Yh %*% bh
    # improve loadings and scores until they do not change; small loadings of X become 0
    for (i in seq_len(max_iter + 1)) {
      a_old <- ah
      b_old <- bh
      ah <- unit_vector(soft_threshold(c(crossprod(Xh, uh)), keepX[h]))
      th <- Xh %*% ah
      bh <- unit_vector(c(crossprod(Yh, th)))
      uh <- Yh %*% bh
      if (max(sum((ah - a_old)^2), sum((bh - b_old)^2)) < tol) break
    }
    a[, h] <- ah
    b[, h] <- bh
    t[, h] <- th
    u[, h] <- uh
    # deflation (regression mode): remove this component from X and Y
    Xh <- Xh - th %*% (crossprod(th, Xh) / sum(th^2))
    Yh <- Yh - th %*% (crossprod(th, Yh) / sum(th^2))
  }
  structure(
    list(
      X = X, Y = Y, ncomp = ncomp, keepX = if (sparse) keepX, variates = list(X = t, Y = u),
      loadings = list(X = a, Y = b), scale = scale
    ),
    class = "xmspanda_pls"
  )
}

# (Sparse) PLS discriminant analysis: PLS with one 0/1 column per class as Y
fit_plsda <- function(X, Y, ncomp = 2, keepX = NULL) {
  Y <- factor(Y)
  if (nlevels(Y) < 2) stop("'Y' should be a factor with more than one level", call. = FALSE)
  indicator <- vapply(levels(Y), function(l) as.numeric(Y == l), numeric(length(Y)))
  model <- fit_pls(X, indicator, ncomp = ncomp, keepX = keepX)
  model$class <- Y
  class(model) <- c("xmspanda_plsda", class(model))
  model
}

# (s)PLS-DA for repeated measures: uses the within-subject variation. Y has one
# or two columns (factors).
multilevel_plsda <- function(X, Y, subject, ncomp, keepX = NULL) {
  Y <- as.data.frame(Y)
  X_within <- within_subject_variation(X, data.frame(subject, Y))
  fit_plsda(X_within, factor(apply(Y, 1, paste, collapse = ".")), ncomp = ncomp, keepX = keepX)
}

# Remove the variation between subjects (first column of `design`). With two more
# columns, the variation is split for a two-factor design.
within_subject_variation <- function(X, design) {
  X <- as.matrix(X)
  subject <- factor(design[, 1])
  if (any(table(subject) == 1)) {
    stop("Multilevel analysis can only be performed when all samples are repeated at least once.", call. = FALSE)
  }
  # matrix like X with the mean of the group of each row
  group_means <- function(group) {
    group <- factor(group)
    rowsum(X, group)[as.character(group), , drop = FALSE] / as.vector(table(group)[as.character(group)])
  }
  if (ncol(design) < 3) {
    res <- X - group_means(subject)
  } else {
    # also remove the interaction of the subject with each factor, but keep the effects of the factors
    res <- X + group_means(subject) -
      group_means(paste0(subject, design[, 2])) - group_means(paste0(subject, design[, 3])) +
      group_means(design[, 2]) + group_means(design[, 3])
    res <- sweep(res, 2, 2 * colMeans(X))
  }
  dimnames(res) <- dimnames(X)
  res
}

# Variable importance in projection, one column per component
vip_scores <- function(model) {
  weights <- model$loadings$X
  # variance of Y explained by each component
  explained <- colSums(cor(model$Y, model$variates$X)^2)
  # squared weights, averaged over the components 1 to h
  vip <- vapply(seq_len(model$ncomp), function(h) {
    k <- seq_len(h)
    c(weights[, k, drop = FALSE]^2 %*% explained[k]) / sum(explained[k])
  }, numeric(nrow(weights)))
  vip <- sqrt(nrow(weights) * matrix(vip, nrow(weights)))
  dimnames(vip) <- dimnames(weights)
  vip
}

# Predicted Y for new samples (array: samples, columns of Y, components), and
# their scores
predict.xmspanda_pls <- function(object, newdata, ...) {
  # scale the new data like the training data
  X <- object$X
  Y <- object$Y
  newdata <- as.matrix(newdata)
  newdata <- sweep(newdata, 2, attr(X, "scaled:center"))
  if (object$scale) {
    newdata <- sweep(newdata, 2, attr(X, "scaled:scale"), "/")
    newdata[!is.finite(newdata)] <- 0
  }

  # weights (W) and the regression coefficients of X (P) and Y (C) on the scores
  scores <- object$variates$X
  W <- object$loadings$X
  P <- crossprod(X, scores) %*% diag(1 / colSums(scores^2), object$ncomp)
  C <- crossprod(Y, scores) %*% diag(1 / colSums(scores^2), object$ncomp)

  # prediction with the components 1 to h, in the original units of Y
  sd_y <- if (object$scale) attr(Y, "scaled:scale") else rep(1, ncol(Y))
  res <- vapply(seq_len(object$ncomp), function(h) {
    k <- seq_len(h)
    projection <- W[, k, drop = FALSE] %*% solve(crossprod(P[, k, drop = FALSE], W[, k, drop = FALSE]))
    fitted <- newdata %*% projection %*% t(C[, k, drop = FALSE])
    sweep(sweep(fitted, 2, sd_y, "*"), 2, attr(Y, "scaled:center"), "+")
  }, matrix(0, nrow(newdata), ncol(Y)))
  list(
    predict = array(res, c(nrow(newdata), ncol(Y), object$ncomp)),
    variates = newdata %*% W %*% solve(crossprod(P, W))
  )
}

# Class of new samples: class with the nearest center in the space of the first
# `ncomp` components. The distance is the "mahalanobis.dist" of mixOmics: with
# several components, the squared products with all other centers are added.
predict.xmspanda_plsda <- function(object, newdata, ncomp = object$ncomp, ...) {
  k <- seq_len(ncomp)
  train <- object$variates$X[, k, drop = FALSE]
  new_scores <- NextMethod()$variates[, k, drop = FALSE]
  group <- object$class
  # centers of the classes and pooled covariance matrix of the scores
  centers <- rowsum(train, group) / as.vector(table(group))
  pooled <- crossprod(train - centers[as.integer(group), , drop = FALSE]) / nrow(train)
  inverse <- solve(pooled)
  # row number of the nearest center for each new sample
  nearest <- apply(new_scores, 1, function(x) {
    difference <- sweep(centers, 2, x)
    products <- difference %*% inverse %*% t(difference)
    which.min(if (ncomp > 1) rowSums(products^2) else diag(products))
  })
  factor(levels(group)[nearest], levels = levels(group))
}

# Cross-validated R2, Q2 and mean squared error of prediction per component, for
# a model with a single response
pls_performance <- function(model, folds) {
  n <- nrow(model$X)
  X <- unclass(model$X)
  Y <- unclass(model$Y)
  ncomp <- model$ncomp
  # row numbers of the test samples in each fold; leave-one-out if there are not enough samples
  if (folds >= n) {
    folds <- as.list(seq_len(n))
  } else {
    folds <- split(sample(seq_len(n)), rep(seq_len(folds), length.out = n))
  }

  # residual sum of squares of the model with 0, 1, 2, ... components
  rss <- c(n - 1, numeric(ncomp))
  residual <- Y
  for (h in seq_len(ncomp)) {
    score <- model$variates$X[, h]
    residual <- residual - score %*% crossprod(score, residual) / sum(score^2)
    rss[h + 1] <- sum(residual^2)
  }

  # Predict the samples of each fold. The components are fitted one after the other to the data that is
  # left (deflation), so `observed` has the residuals before each component.
  predicted <- observed <- matrix(NA_real_, n, ncomp)
  for (omit in folds) {
    X_train <- X[-omit, , drop = FALSE]
    Y_train <- Y[-omit, , drop = FALSE]
    X_test <- X[omit, , drop = FALSE]
    Y_test <- Y[omit, , drop = FALSE]
    for (h in seq_len(ncomp)) {
      # variables without variation in the training samples can not be used
      varying <- apply(X_train, 2, var) > .Machine$double.eps
      fold_model <- fit_pls(X_train[, varying, drop = FALSE], Y_train, ncomp = 1, scale = model$scale)
      Y_hat <- predict.xmspanda_pls(fold_model, X_test[, varying, drop = FALSE])$predict[, , 1]
      score <- fold_model$variates$X[, 1]
      Y_score <- fold_model$variates$Y[, 1]
      observed[omit, h] <- Y_test
      predicted[omit, h] <- Y_hat

      # remove the component from the training and test samples
      loading <- crossprod(X_train, Y_score) / sum(Y_score^2)
      test_score <- X_test[, varying, drop = FALSE] %*% fold_model$loadings$X[, 1]
      X_train <- X_train - score %*% t(loading)
      X_test <- X_test - test_score %*% t(loading)
      Y_train <- Y_train - score %*% crossprod(score, Y_train) / sum(score^2)
      Y_test <- Y_test - Y_hat
    }
  }

  # PRESS: sum of the squared prediction errors
  press <- colSums((observed - predicted)^2)
  rbind(R2 = c(cor(Y, predicted))^2, Q2 = 1 - press / rss[seq_len(ncomp)], MSEP = press / n)
}

# Remove the variation of X that is orthogonal to a numeric response (orthogonal
# signal correction with one component)
remove_orthogonal_variation <- function(X, y) {
  # weights, scores and loadings of the first PLS component
  Xc <- scale(X, scale = FALSE)
  w <- unit_vector(c(crossprod(Xc, y - mean(y))))
  score <- c(Xc %*% w)
  p <- c(crossprod(Xc, score)) / sum(score^2)
  # part of the loadings that is orthogonal to the weights
  w_orthogonal <- p - sum(w * p) * w
  t_orthogonal <- X %*% w_orthogonal
  X - tcrossprod(t_orthogonal, crossprod(X, t_orthogonal) / sum(t_orthogonal^2))
}

# PLS regression with the SIMPLS algorithm (de Jong, 1993) and weights of length 1.
# Returns the weights (R), scores, regression coefficients of Y on the scores (Q) and the column means.
simpls <- function(X, Y, ncomp) {
  X <- as.matrix(X)
  Y <- as.matrix(Y)
  mean_x <- colMeans(X)
  mean_y <- colMeans(Y)
  X <- sweep(X, 2, mean_x)
  Y <- sweep(Y, 2, mean_y)
  # S: covariance of X and Y, R: weights, V: orthogonal basis of the loadings
  S <- crossprod(X, Y)
  R <- V <- matrix(0, ncol(X), ncomp)
  scores <- matrix(0, nrow(X), ncomp)
  Q <- matrix(0, ncol(Y), ncomp)
  for (h in seq_len(ncomp)) {
    r <- if (ncol(Y) == 1) S[, 1] else S %*% eigen(crossprod(S), symmetric = TRUE)$vectors[, 1]
    r <- unit_vector(c(r))
    score <- c(X %*% r)
    loading <- c(crossprod(X, score)) / sum(score^2)
    if (h > 1) loading <- loading - c(V %*% crossprod(V, loading))
    V[, h] <- unit_vector(loading)
    # remove the direction of this component from the covariance
    S <- S - V[, h] %*% crossprod(V[, h], S)
    R[, h] <- r
    scores[, h] <- score
    Q[, h] <- crossprod(Y, score) / sum(score^2)
  }
  list(R = R, scores = scores, Q = Q, mean_x = mean_x, mean_y = mean_y)
}

# Classification with PLS dimension reduction followed by linear discriminant
# analysis (Boulesteix, 2004). With nruncv > 0, the number of components (up to
# ncomp) is chosen with random splits of the training data.
pls_lda <- function(Xtrain, Ytrain, Xtest, ncomp, nruncv = 0) {
  Ytrain <- as.factor(Ytrain)
  if (nruncv > 0) ncomp <- choose_pls_lda_ncomp(Xtrain, Ytrain, seq_len(ncomp), nruncv)
  # a single test sample can be given as vector
  if (is.null(dim(Xtest))) Xtest <- matrix(Xtest, nrow = 1)
  indicator <- vapply(levels(Ytrain), function(l) as.numeric(Ytrain == l), numeric(length(Ytrain)))
  # one column is redundant with two classes
  if (nlevels(Ytrain) == 2) indicator <- matrix(as.integer(Ytrain), ncol = 1)

  # the scores of the components are the variables of the discriminant analysis
  model <- simpls(Xtrain, indicator, ncomp)
  train <- as.data.frame(model$scores)
  test <- as.data.frame(sweep(as.matrix(Xtest), 2, model$mean_x) %*% model$R)
  classifier <- MASS::lda(train, grouping = Ytrain)
  list(predclass = predict(classifier, test)$class, ncomp = ncomp, model = model, classifier = classifier)
}

# Random splits used to choose the number of components: each column has the rows of one training set
training_splits <- function(n, n_run, alpha) {
  as.data.frame(vapply(seq_len(n_run), function(i) sample(n, floor(n * alpha)), integer(floor(n * alpha))))
}

# Number of PLS components with the smallest classification error in `nruncv`
# random splits
choose_pls_lda_ncomp <- function(Xtrain, Ytrain, ncomp, nruncv = 20, alpha = 2 / 3) {
  if (identical(as.numeric(ncomp), 1)) {
    return(1)
  }
  # rows: numbers of components, columns: random splits
  errors <- vapply(training_splits(nrow(Xtrain), nruncv, alpha), function(id) {
    vapply(ncomp, function(h) {
      res <- pls_lda(Xtrain[id, , drop = FALSE], Ytrain[id], Xtrain[-id, , drop = FALSE], ncomp = h)
      as.numeric(sum(res$predclass != Ytrain[-id]))
    }, numeric(1))
  }, numeric(length(ncomp)))
  ncomp[which.min(rowMeans(errors))]
}

# The same for a numeric response, using the squared prediction error
choose_pls_ncomp <- function(Xtrain, Ytrain, ncomp, nruncv = 20, alpha = 2 / 3) {
  if (identical(as.numeric(ncomp), 1)) {
    return(1)
  }
  # rows: numbers of components, columns: random splits
  errors <- vapply(training_splits(nrow(Xtrain), nruncv, alpha), function(id) {
    model <- simpls(Xtrain[id, , drop = FALSE], Ytrain[id], max(ncomp))
    vapply(ncomp, function(h) {
      k <- seq_len(h)
      # The mean is subtracted h times, not once, as in plsgenomics::pls.regression.cv().
      # This favors models with few components. It is kept so that results of
      # xmsPANDA can be reproduced; use `model$mean_x` for the usual prediction error.
      scores <- sweep(Xtrain[-id, , drop = FALSE], 2, h * model$mean_x) %*% model$R
      sum((Ytrain[-id] - model$mean_y - scores[, k, drop = FALSE] %*% model$Q[1, k])^2)
    }, numeric(1))
  }, numeric(length(ncomp)))
  ncomp[which.min(rowMeans(errors))]
}
