# run everything in the current session
options(xmspanda2.cores = 1)
data(exh1n1, package = "xmspanda2")

test_that("optional arguments of any type can be tested", {
  expect_true(xmspanda2:::is_missing(NA))
  expect_true(xmspanda2:::is_missing(NULL))
  expect_false(xmspanda2:::is_missing(data.frame(a = NA)))
  expect_false(xmspanda2:::is_missing(c(NA, 1)))
})

test_that("case_when returns the first match and evaluates nothing else", {
  sign_of <- function(x) {
    xmspanda2:::case_when(x < 0 ~ "negative", x > 0 ~ c("positive", "large"), x == 99 ~ stop("not evaluated"), .default = "zero")
  }
  expect_identical(sign_of(-1), "negative")
  expect_identical(sign_of(1), c("positive", "large"))
  expect_identical(sign_of(0), "zero")
  expect_true(is.na(xmspanda2:::case_when(FALSE ~ 1)))
})

test_that("get_hca accepts tables with names, mz and time", {
  X <- exh1n1$Xmat[1:20, ]
  X <- cbind(Name = X$Name, mz = 100 + 1:20, time = 1:20, X[, -1])
  out <- file.path(tempdir(), "hca")
  dir.create(out, showWarnings = FALSE)
  wd <- setwd(out)
  on.exit(setwd(wd))
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  res <- suppressWarnings(get_hca(X = X, Y = exh1n1$Ymat, parentoutput_dir = out))
  expect_type(res, "list")
})

test_that("diffexp.lite selects features and restores the session", {
  wd <- getwd()
  res <- suppressWarnings(diffexp.lite(
    Xmat = exh1n1$Xmat[1:200, ], Ymat = exh1n1$Ymat, outloc = file.path(tempdir(), "lite"), featselmethod = "limma",
    fdrmethod = "none"
  ))
  expect_true(nrow(res$diffexp_metabs) > 0)
  expect_identical(getwd(), wd)
})

test_that("functional class scoring finds pathways", {
  target <- data.frame(XID = unique(xmspanda2::kegg_hsa$XID)[1:100], Statistic = seq(0.001, 0.9, length.out = 100))
  res <- get_fcs(target, database = "pathway", type.statistic = "pvalue", itrs = 20, numnodes = 1)
  expect_true(all(c("SetID", "SetName", "p.MaxMean") %in% colnames(res)))
})

test_that("PCA matches prcomp", {
  X <- as.matrix(iris[1:4])
  model <- xmspanda2:::fit_pca(X, ncomp = 2)
  reference <- prcomp(X, scale. = TRUE)
  expect_equal(abs(unname(model$variates$X)), abs(unname(reference$x[, 1:2])))
  expect_equal(unname(model$sdev), reference$sdev[1:2])
})

test_that("PLS-DA separates the classes and ranks the variables", {
  set.seed(1)
  class <- factor(rep(c("a", "b", "c"), each = 15))
  X <- matrix(rnorm(45 * 30), 45, dimnames = list(NULL, paste0("v", 1:30)))
  X[, 1:3] <- X[, 1:3] + 3 * as.integer(class)
  model <- xmspanda2:::fit_plsda(X, class, ncomp = 2)
  # mixOmics (mahalanobis.dist) also classifies 42 of these 45 samples correctly
  expect_equal(sum(predict(model, X) == class), 42)
  vip <- xmspanda2:::vip_scores(model)
  expect_setequal(order(vip[, 1], decreasing = TRUE)[1:3], 1:3)
  expect_equal(unname(colSums(vip^2)), c(30, 30))

  sparse <- xmspanda2:::fit_plsda(X, class, ncomp = 2, keepX = c(3, 5))
  expect_equal(unname(colSums(sparse$loadings$X != 0)), c(3, 5))
})

test_that("a missing optional package is reported by name", {
  expect_error(xmspanda2:::check_installed("notAPackage"), "notAPackage")
})

test_that("p-values are drawn in plots, also at positions from summary()", {
  data <- data.frame(group = rep(c("a", "b"), each = 5), value = c(1, 3, 4, 5, 6, 2, 4, 7, 9, 11))
  top <- max(data$value) + summary(data$value)[5]
  p <- ggplot2::ggplot(data, ggplot2::aes(group, value)) +
    xmspanda2:::group_pvalue(ggplot2::aes(group = group), label.x = 0.5, label.y = top)
  label <- ggplot2::layer_data(p, 1)
  expected <- suppressWarnings(wilcox.test(value ~ group, data = data)$p.value)
  expect_equal(label$y, unname(as.numeric(top)))
  expect_equal(label$label, paste("p =", format.pval(expected, digits = 2)))
})

test_that("similar clusters are merged with similarity.matrix = \"TOM\"", {
  skip_if_not_installed("WGCNA")
  data(exh1n1)
  n_clusters <- vapply(c(0.05, 0.3), function(height) {
    folder <- tempfile()
    dir.create(folder)
    old <- setwd(folder)
    on.exit(setwd(old))
    capture.output(suppressMessages(suppressWarnings(get_hca(
      X = exh1n1$Xmat[1:150, ], Y = exh1n1$Ymat, parentoutput_dir = folder,
      similarity.matrix = "TOM", mergeCutHeight = height, newdevice = TRUE
    ))))
    file <- list.files(folder, "Clustering_based_sorted", recursive = TRUE, full.names = TRUE)
    length(unique(read.table(file, sep = "\t", header = TRUE)[[1]]))
  }, numeric(1))
  expect_lt(n_clusters[2], n_clusters[1])
})

# survival data of 60 patients; m1 changes the risk, m2 is noise. Sample IDs are not in alphabetical order
survival_example <- function() {
  set.seed(3)
  n <- 60
  ids <- paste0("S", 1:n)
  X <- data.frame(Name = c("m1", "m2"), matrix(rnorm(2 * n), 2, dimnames = list(NULL, ids)))
  risk <- as.numeric(X[1, -1])
  Y <- data.frame(SID = ids, time = round(rexp(n, exp(risk) / 500)) + 1, status = rbinom(n, 1, 0.8), age = rnorm(n, 60, 8))
  list(X = X, Y = Y, risk = risk)
}

test_that("survival models use the right samples and correct confidence limits", {
  skip_if_not_installed("survival")
  d <- survival_example()
  pdf(NULL)
  on.exit(graphics.off())
  expected <- summary(survival::coxph(survival::Surv(time, status) ~ risk + age, data = cbind(d$Y, risk = d$risk)))
  run <- function(Y) suppressWarnings(get_survivalanalysis(d$X, Y, GroupBy.variable = "none", newdevice = FALSE))

  res <- run(d$Y)
  expect_equal(ncol(res), 7)
  expect_equal(unname(unlist(res[1, 1:5])), unname(expected$coefficients[1, ]), tolerance = 1e-6)
  expect_equal(unname(unlist(res[1, 6:7])), unname(expected$conf.int[1, 3:4]), tolerance = 1e-3)

  # the order of the samples does not matter
  expect_equal(run(d$Y[sample(nrow(d$Y)), ]), res, tolerance = 1e-6)
})

test_that("limma2wayrepeat tests the two factors, not the subjects", {
  set.seed(5)
  labels <- expand.grid(time = c("T0", "T1"), subject = paste0("P", 1:12))
  labels$group <- ifelse(as.integer(labels$subject) <= 6, "A", "B")
  labels$id <- paste0(labels$subject, labels$time)
  x <- matrix(rnorm(20 * 24, 20), 20, dimnames = list(NULL, labels$id))
  x <- x + matrix(rnorm(20 * 12), 20)[, as.integer(labels$subject)]
  x[1, labels$group == "B"] <- x[1, labels$group == "B"] + 8
  x[2, labels$time == "T1"] <- x[2, labels$time == "T1"] + 8
  out <- file.path(tempdir(), "limma2wayrepeat")
  capture.output(suppressWarnings(diffexp(
    Xmat = data.frame(mz = 100 + 1:20, time = 1:20, x, check.names = FALSE),
    Ymat = labels[, c("id", "subject", "group", "time")], parentoutput_dir = out, featselmethod = "limma2wayrepeat",
    pairedanalysis = TRUE, input.intensity.scale = "log2", normalization.method = "none", fdrmethod = "none",
    foldchangethresh = 0, generate.boxplots = FALSE, plots.res = 72
  )))
  file <- list.files(out, "limma_2wayposthoc_pvalues.txt", recursive = TRUE, full.names = TRUE)
  res <- read.table(file, sep = "\t", header = TRUE, check.names = FALSE)

  # the same model fitted directly with limma
  group <- factor(labels$group)
  time <- factor(labels$time)
  contrasts(group) <- contr.sum(2)
  contrasts(time) <- contr.sum(2)
  design <- model.matrix(~ group * time)
  correlation <- limma::duplicateCorrelation(round(x, 5), design, block = labels$subject)$consensus
  fit <- limma::eBayes(limma::lmFit(round(x, 5), design, block = labels$subject, correlation = correlation)[, -1])
  expect_equal(res[["Factor1A-B"]], unname(fit$p.value[, 1]), tolerance = 1e-3)
  expect_equal(res[["Factor2T0-T1"]], unname(fit$p.value[, 2]), tolerance = 1e-3)
  expect_equal(res$P.value, unname(fit$F.p.value), tolerance = 1e-3)
  expect_false(any(grepl("P[0-9]+-", names(res))))
})

test_that("pages with four plots show all features", {
  X <- exh1n1$Xmat[1:4, ]
  drawn <- 0
  local_mocked_bindings(arrange_plots = function(...) {
    drawn <<- drawn + sum(vapply(list(...), ggplot2::is.ggplot, TRUE))
    ggplot2::ggplot()
  }, .package = "xmspanda2")
  out <- file.path(tempdir(), "boxplots")
  dir.create(out, showWarnings = FALSE)
  wd <- setwd(out)
  on.exit(setwd(wd))
  suppressWarnings(get_boxplots(X = X, Y = exh1n1$Ymat, parentoutput_dir = out, multiple.figures.perpanel = TRUE))
  expect_equal(drawn, 4)
})

# ---- Bugs fixed in version 2.2.0 ----

# feature table with random intensities (features in rows, samples S1, S2, ... in columns)
random_features <- function(n_features, n_samples, mean = 20) {
  x <- matrix(rnorm(n_features * n_samples, mean), n_features, dimnames = list(NULL, paste0("S", seq_len(n_samples))))
  data.frame(mz = 100 + seq_len(n_features), time = 10 * seq_len(n_features), x)
}

# run code in a new folder without showing plots or text; returns the value
quietly_in_folder <- function(code, folder = tempfile()) {
  dir.create(folder, showWarnings = FALSE)
  old <- setwd(folder)
  on.exit(setwd(old))
  pdf(NULL)
  on.exit(graphics.off(), add = TRUE)
  capture.output(suppressMessages(suppressWarnings(value <- code)))
  value
}

test_that("all imputation methods replace the missing values", {
  set.seed(1)
  X <- random_features(40, 12)
  X[3, 5] <- X[10, 8] <- X[20, 14] <- 0
  complete <- setdiff(1:40, c(3, 10, 20))
  for (method in c("randomforest", "QRILC", "bpca", "featuremean")) {
    if (method == "bpca") skip_if_not_installed("pcaMethods")
    res <- quietly_in_folder(data_preprocess(
      Xmat = X, Ymat = data.frame(SampleID = names(X)[-(1:2)], Class = rep(c("a", "b"), 6)), parentoutput_dir = tempfile(),
      num_replicates = 1, summarize.replicates = FALSE, summary.na.replacement = method, missing.val = 0,
      all.missing.thresh = 0.5, group.missing.thresh = NA, normalization.method = "none", input.intensity.scale = "log2"
    ))$data_matrix_afternorm_scaling
    expect_identical(colnames(res), colnames(X), info = method)
    expect_true(all(is.finite(as.matrix(res)) & as.matrix(res) > 0), info = method)
    expect_equal(as.matrix(res[complete, ]), as.matrix(X[complete, ]), tolerance = 1e-4, ignore_attr = TRUE, info = method)
  }
})

test_that("MARS uses the model with the smallest GCV", {
  skip_if_not_installed("earth")
  set.seed(1)
  X <- random_features(10, 80)
  x <- as.matrix(X[, -(1:2)]) - 20
  y <- x[1, ] * x[2, ] * 3 + rnorm(80, sd = 0.2)
  res <- quietly_in_folder(do_mars(x, data.frame(y), analysismode = "regression", kfold = 5))
  data <- data.frame(y, t(x))
  gcv <- vapply(1:3, function(degree) earth::earth(y ~ ., data = data, degree = degree)$gcv, numeric(1))
  expect_gt(max(gcv), min(gcv))
  expect_equal(res$mars_model$gcv, min(gcv))
})

test_that("the nearest feature is the best match", {
  a <- data.frame(mz = 200, time = 50)
  b <- data.frame(mz = c(200.0015, 200.0001), time = c(50, 52))
  res <- find.Overlapping.mzs(a, b, mz.thresh = 10, time.thresh = 10, use.best.match = TRUE)
  expect_equal(res$index.B, 2)
})

test_that("use.unique.mz removes only features that match another feature of the same table", {
  a <- data.frame(mz = c(100, 200, 200.0001), time = c(10, 20, 20))
  res <- quietly_in_folder(getVenn(a, "a", a, "b", mz.thresh = 10, time.thresh = 10, xMSanalyzer.outloc = tempdir(), use.unique.mz = TRUE))
  expect_equal(nrow(res$common), 1)
  expect_equal(res$common$index.A, 1)
})

test_that("fold changes are matched by mz and time", {
  features <- data.frame(mz = c(100, 200, 300), time = c(1, 2, 3))
  fold_changes <- data.frame(mz = c(300, 100, 200), time = c(3, 1, 2), foldchange = c(3, 1, 2))
  expect_equal(xmspanda2:::match_foldchange(fold_changes, features), 1:3)
  expect_error(xmspanda2:::match_foldchange(fold_changes[1:2, ], features), "not the same")
})

test_that("ROC curves have the right area under the curve", {
  set.seed(2)
  X <- random_features(3, 40)
  class <- rep(c("b", "a"), each = 20)
  X[1, 3:22] <- X[1, 3:22] + 1
  auc_of <- function(score) unname(wilcox.test(score[class == "b"], score[class == "a"])$statistic) / 400
  # one feature: the AUC of the logistic regression is the AUC of the intensities
  for (increment in c(TRUE, FALSE)) {
    res <- quietly_in_folder(get_roc(X, data.frame(class), classifier = "logitreg", rocfeatlist = 1, rocfeatincrement = increment))
    expect_equal(unname(res$auc), auc_of(as.numeric(X[1, -(1:2)])))
  }
  svm <- quietly_in_folder(get_roc(X, data.frame(class), rocfeatlist = 1:3, rocfeatincrement = FALSE))
  expect_gt(svm$auc, 0.7)

  three <- data.frame(rep(c("a", "b", "c", "a"), 10))
  expect_null(quietly_in_folder(get_roc(X, three, rocfeatlist = 1:3))$roc)
  expect_error(quietly_in_folder(get_roc(X, three, classifier = "logitreg", rocfeatlist = 1:3)), "two classes")
})

test_that("runlmreg writes the selected features and names the columns correctly", {
  set.seed(3)
  X <- random_features(20, 30)
  Y <- as.numeric(X[5, -(1:2)]) + rnorm(30, sd = 0.1)
  folder <- tempfile()
  res <- quietly_in_folder(runlmreg(X, Y, fdrmethod = "BH"), folder)
  selected <- read.table(file.path(folder, "lmregresults.selectedfeatures.txt"), sep = "\t", header = TRUE)
  all_features <- read.table(file.path(folder, "lmregresults.allfeatures.txt"), sep = "\t", header = TRUE)
  expect_equal(nrow(all_features), 20)
  expect_equal(nrow(selected), length(res$selected.index))
  expect_equal(res$selected.index[1], 5)
  expected <- apply(X[, -(1:2)], 1, function(x) summary(lm(x ~ Y))$coefficients[2, 4])
  expect_equal(all_features$P.value, unname(expected), tolerance = 1e-3)
  expect_true(all(all_features$FDR.adjusted.P.value >= all_features$P.value))
})

test_that("stable features are found by all methods of this package", {
  skip_if_not_installed("CMA")
  skip_if_not_installed("ROSE")
  skip_if_not_installed("Boruta")
  set.seed(4)
  X <- random_features(25, 30)
  labels <- data.frame(SampleID = names(X)[-(1:2)], Class = rep(c("a", "b", "c"), each = 10))
  two <- 1:20
  # features 1 and 2 separate all classes
  X[1:2, -(1:2)] <- X[1:2, -(1:2)] + rep(c(0, 6, 12), each = 20)
  select <- function(method, samples = 1:30, ...) {
    quietly_in_folder(nefs(
      X = X[, c(1:2, samples + 2)], Y = labels[samples, ], feat.sel.methods = method, num.var.sel = 2, kfold = 5, outloc = tempfile(), ...
    ))$selected.features.index
  }
  for (method in c("pls", "opls", "lmreg", "rferadial")) {
    expect_true(all(1:2 %in% select(method, two)), info = method)
  }
  # methods of CMA with three classes
  expect_equal(select("limma"), 1:2)
  # other settings
  expect_equal(select("limma", two, aggregation.method = "all"), 1:2)
  expect_equal(select(NA, two), 1:25)
  expect_equal(select("limma", two, good_feats_index = c(4, 7)), c(4, 7))
  # test set with other features in another order
  test_set <- X[c(9, 2, 1, 5), c(1:2, two + 2)]
  expect_equal(select("limma", two, Xtest = test_set, Ytest = labels[two, ]), 1:2)
})

test_that("correlations of +0.5 and -0.5 are not lost, also with one selected feature", {
  set.seed(5)
  base <- rnorm(60)
  x <- rbind(base, -base, matrix(rnorm(6 * 60), 6))
  x[3, ] <- base + rnorm(60, sd = 0.3)
  X <- data.frame(mz = 101:108, time = 1:8, x)
  run <- function(sub) {
    folder <- tempfile()
    quietly_in_folder(xmspanda2:::do_cor(X,
      subindex = sub, outloc = folder, networkscope = "all", cor.method = "pearson", abs.cor.thresh = 0.4,
      cor.fdrthresh = NA, max.cor.num = 100, net_node_colors = c("green", "red"), net_legend = FALSE, num_nodes = 1
    ))
    file <- list.files(folder, "_mzlabels.txt", recursive = TRUE, full.names = TRUE)
    read.table(file, sep = "\t", header = TRUE, check.names = FALSE)
  }
  both <- run(1:2)
  expect_equal(nrow(both), 1)
  expect_equal(sum(both), 0, tolerance = 1e-3)
  expect_equal(dim(run(1)), c(2, 1))
})

test_that("compounds of KEGG pathways get their mass and formula", {
  skip_if_not_installed("KEGGREST")
  local_mocked_bindings(
    keggList = function(...) c("path:hsa00010" = "Glycolysis"),
    keggLink = function(...) c("path:map00010" = "cpd:C00022", "path:map00010" = "cpd:C00031"),
    keggGet = function(dbentries) {
      id <- sub("cpd:", "", dbentries)
      list(list(ENTRY = id, NAME = id, EXACT_MASS = if (id == "C00022") "88.016", FORMULA = "X", COMPOUND = c(C00022 = "Pyruvate", C00031 = "Glucose")))
    }, .package = "KEGGREST"
  )
  expect_error(get_kegg_compounds(database = "other"), "Invalid database")
  local_mocked_bindings(Sys.sleep = function(...) NULL, .package = "base")
  res <- quietly_in_folder(get_kegg_compounds(database = "pathway"))
  expect_setequal(names(res), c("XID", "SetID", "Name", "ExactMass", "Formula"))
})

test_that("line plots and PCA plots work for simple designs", {
  X <- exh1n1$Xmat[1:2, ]
  Y <- exh1n1$Ymat[, 1:2]
  plots <- quietly_in_folder(get_lineplots(X = X, Y = Y, parentoutput_dir = tempdir(), alphabetical.order = FALSE))
  shapes <- ggplot2::layer_data(plots[[1]]$plot_res, 1)$shape
  expect_false(anyNA(shapes))
  expect_type(quietly_in_folder(get_pcascoredistplots(
    X = exh1n1$Xmat[1:50, ], Y = Y, parentoutput_dir = tempdir(), sample.col.opt = "black", newdevice = FALSE
  )), "list")
})

test_that("get_lineplots leaves the graphics device of the user open", {
  old <- setwd(tempdir())
  graphics.off()
  pdf(NULL)
  on.exit({
    graphics.off()
    setwd(old)
  })
  capture.output(suppressWarnings(get_lineplots(X = exh1n1$Xmat[1:2, ], Y = exh1n1$Ymat[, 1:2], parentoutput_dir = tempdir(), newdevice = FALSE)))
  expect_gt(dev.cur(), 1)
})

test_that("networks can be drawn with Rgraphviz and keep the names of the nodes", {
  skip_if_not_installed("graph")
  skip_if_not_installed("Rgraphviz")
  edges <- data.frame(from = c("XXanthine", "X1"), to = c("Y2", "YTYR"), weight = c(0.9, -0.8))
  for (method in c("radial", "BAM")) {
    dir.create(folder <- tempfile())
    dir.create(file.path(folder, "Tables"))
    res <- quietly_in_folder(xmspanda2:::plot_graph(edges, graphmethod = method, interactive = FALSE), folder)
    expect_setequal(res$nodes[[1]], c("Xanthine", "1", "2", "TYR"))
  }
})

# diffexp() without plots that are not needed; returns the output folder
run_diffexp <- function(X, Y, method, ...) {
  out <- tempfile()
  quietly_in_folder(diffexp(
    Xmat = X, Ymat = Y, parentoutput_dir = out, featselmethod = method, input.intensity.scale = "log2",
    normalization.method = "none", fdrmethod = "none", foldchangethresh = 0, generate.boxplots = FALSE, plots.res = 72,
    kfold = 5, ...
  ))
  out
}
read_result <- function(folder, file) {
  file <- list.files(folder, file, recursive = TRUE, full.names = TRUE)
  read.table(file[1], sep = "\t", header = TRUE, check.names = FALSE)
}

test_that("sparse orthogonal PLS selects by loadings, and permutation tests give probabilities", {
  set.seed(6)
  X <- random_features(30, 24)
  X[1:3, 3:14] <- X[1:3, 3:14] + 4
  Y <- data.frame(SampleID = names(X)[-(1:2)], Class = rep(c("a", "b"), each = 12))
  out <- run_diffexp(X, Y, "o1spls", max_varsel = 5, optselect = FALSE, pls.permut.count = 4)
  expect_true("Loading (absolute)" %in% names(read_result(out, "o1spls_variable_importance.txt")))
  prob <- read_result(out, "vip_res.txt")$rand_pls_sel_prob
  expect_true(all(prob >= 0 & prob <= 1) && any(prob > 0))
})

test_that("PLS with repeated measurements uses the subjects", {
  set.seed(7)
  X <- random_features(30, 24)
  subject <- rep(1:12, 2)
  # large differences between the subjects, small differences between the time points
  X[, -(1:2)] <- X[, -(1:2)] + matrix(rnorm(30 * 12, sd = 8), 30)[, subject]
  X[1:3, 15:26] <- X[1:3, 15:26] + 4
  Y <- data.frame(SampleID = names(X)[-(1:2)], Subject = paste0("P", subject), Class = rep(c("T0", "T1"), each = 12))
  for (method in c("plsrepeat", "splsrepeat")) {
    out <- run_diffexp(X, Y, method, pairedanalysis = TRUE, max_varsel = 5, max_comp_sel = 1, optselect = FALSE, pls.permut.count = 3)
    res <- read_result(out, paste0(method, "_variable_importance.txt"))
    expect_setequal(round(res$mz[order(-res[[1]])][1:3]), 101:103)
  }
})

test_that("result tables with names have the right headers", {
  set.seed(8)
  X <- random_features(20, 18)
  Y <- data.frame(SampleID = names(X)[-(1:2)], Class = rep(c("a", "b", "c"), each = 6))
  X[1, 9:14] <- X[1, 9:14] + 8
  out <- run_diffexp(data.frame(Name = paste0("met", 1:20), X[, -(1:2)]), Y, "lm1wayanova")
  res <- read_result(out, "anova.*osthoc.*txt")
  expect_true("Name" %in% names(res))
  expect_true("met1" %in% res$Name)
  # the values below the names of the samples are the intensities
  row <- which(res$Name == "met1")
  expect_equal(unlist(res[row, names(X)[-(1:2)]]), unlist(X[1, -(1:2)]), tolerance = 1e-3)
})

test_that("features with the same mz and different times are all analyzed", {
  set.seed(9)
  for (mode in c("classification", "regression")) {
    X <- random_features(20, 20)
    X$mz[2] <- X$mz[1]
    outcome <- if (mode == "regression") rnorm(20) else rep(c("a", "b"), each = 10)
    signal <- if (mode == "regression") 3 * outcome else rep(c(0, 5), each = 10)
    X[2, -(1:2)] <- X[2, -(1:2)] + signal
    Y <- data.frame(SampleID = names(X)[-(1:2)], Class = outcome)
    out <- run_diffexp(X, Y, "lmreg", analysismode = mode)
    res <- read_result(out, "lmregresults_allfeatures.txt")
    expect_equal(nrow(res), 20)
    # the signal belongs to the second feature
    p <- res[order(res$P.value), ]
    expect_equal(c(p$mz[1], p$time[1]), c(101, 20))
  }
})

test_that("the selected features are the significant ones if the table is not sorted by mz", {
  set.seed(10)
  X <- random_features(30, 20)
  X[c(2, 9, 25), 13:22] <- X[c(2, 9, 25), 13:22] + 8
  Y <- data.frame(SampleID = names(X)[-(1:2)], Class = rep(c("a", "b"), each = 10))
  signal <- round(X$mz[c(2, 9, 25)])
  for (method in c("limma", "RF", "rfesvm", "pls")) {
    if (method == "RF") skip_if_not_installed("randomForest")
    out <- run_diffexp(X[sample(30), ], Y, method, pvalue.thresh = 1e-6, fdrthresh = 1e-6, max_varsel = 3, optselect = FALSE)
    all_features <- read_result(out, "results_allfeatures.txt")
    selected <- read_result(out, "results_selectedfeatures.txt")
    expect_true(all(signal %in% round(selected$mz)))
    # the statistics of the selected features are the best ones, and the tables have no extra columns
    expect_setequal(round(all_features$mz[order(all_features$diffexp_rank)][1:3]), signal)
    expect_lt(ncol(all_features), 40)
    if (method == "limma") expect_setequal(round(selected$mz), signal)
  }
  # the same for regression
  outcome <- rnorm(20)
  X[4, -(1:2)] <- X[4, -(1:2)] + 5 * outcome
  Y$Class <- outcome
  out <- run_diffexp(X[30:1, ], Y, "lmreg", analysismode = "regression", pvalue.thresh = 1e-6, fdrthresh = 1e-6)
  expect_equal(round(read_result(out, "results_selectedfeatures.txt")$mz), round(X$mz[4]))
})

test_that("mixed models with a numeric outcome: failed features do not change the other p-values", {
  set.seed(11)
  X <- random_features(12, 24)
  outcome <- rnorm(24)
  # no variation: the model with random slopes cannot be fitted
  X[2, -(1:2)] <- 20
  subject <- rep(paste0("P", 1:8), each = 3)
  # the outcome is associated with feature 5; level and slope differ between the subjects
  X[5, -(1:2)] <- 20 + rep(rnorm(8), each = 3) + rep(rnorm(8, mean = 4), each = 3) * outcome + rnorm(24, sd = 0.5)
  Y <- data.frame(SampleID = names(X)[-(1:2)], Subject = subject, Response = outcome)
  out <- run_diffexp(X, Y, "lmregrepeat", analysismode = "regression", pairedanalysis = TRUE, lme.modeltype = "lme.RIRS")
  res <- read_result(out, "lmregrepeatresults_allfeatures.txt")
  expect_gt(length(unique(res$pvalues)), 5)
  expect_equal(round(res$mz[which.min(res$pvalues)]), 105)
  expected <- diffexplmregrepeat(data.frame(Response = as.numeric(X[5, -(1:2)]), Factor1 = outcome), subject)
  expect_equal(min(res$pvalues), unname(expected[1]), tolerance = 0.01)
  expect_length(diffexplmregrepeat(data.frame(Response = rep(20, 24), Factor1 = outcome), subject), 4)
})
