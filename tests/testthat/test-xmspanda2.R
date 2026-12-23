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
