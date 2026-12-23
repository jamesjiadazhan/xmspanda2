# General helpers: arguments, folders, optional packages and worker processes

# TRUE when an optional argument was not supplied, i.e. it is NULL, empty or a
# single NA. Safe for vectors, matrices, data frames and S4 objects, unlike
# `is.na(x) == TRUE`, which is an error inside `if ()` since R 4.2.
is_missing <- function(x) {
  length(x) == 0 || (is.atomic(x) && length(x) == 1 && is.na(x))
}

# Factor whose levels are in the order in which they appear in x (factor() sorts them)
factor_in_order <- function(x) {
  factor(x, levels = unique(x))
}

# Record / restore the working directory, warning level and sink depth so that
# the top-level functions leave the user's session as they found it.
save_session <- function() {
  list(wd = getwd(), warn = getOption("warn"), sinks = sink.number())
}

restore_session <- function(state) {
  close_sinks(state)
  options(warn = state$warn)
  setwd(state$wd)
}

close_sinks <- function(state) {
  while (sink.number() > state$sinks) sink()
}

# Create an output directory and return its absolute path.
make_output_dir <- function(path) {
  dir.create(path, showWarnings = FALSE, recursive = TRUE)
  normalizePath(path)
}

# Absolute path for an input file; NA and non-character values are returned as is.
absolute_path <- function(path) {
  if (is.character(path) && !is_missing(path)) normalizePath(path, mustWork = FALSE) else path
}

# Load one of the data sets shipped with the package.
load_reference <- function(name) {
  env <- new.env()
  suppressWarnings(utils::data(list = name, package = "xmspanda2", envir = env))
  if (!exists(name, envir = env, inherits = FALSE)) {
    stop("Reference database '", name, "' is not included in xmspanda2.", call. = FALSE)
  }
  env[[name]]
}

# Stop with an installation hint if an optional package is not available.
check_installed <- function(pkgs) {
  absent <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(absent) > 0) {
    stop(
      "This analysis needs the following optional package(s): ", paste(absent, collapse = ", "),
      '.\nInstall with: BiocManager::install(c("', paste(absent, collapse = '", "'), '"))',
      call. = FALSE
    )
  }
}

# Packages that are only needed for some methods. Checked before an analysis
# starts, so that it does not stop halfway.
check_method_packages <- function(featselmethod = NULL, analysismode = "classification", pairedanalysis = FALSE,
                                  normalization = NULL, na.replacement = NULL, networktype = NULL, similarity.matrix = NULL,
                                  classifier = NULL, WGCNAmodules = FALSE, differential.network = FALSE, globalclustering = FALSE,
                                  balance.classes = FALSE, pca.diagnostics = FALSE) {
  method <- tolower(featselmethod)
  classifier <- tolower(classifier)
  limma_repeated <- any(grepl("^limma.*repeat", method)) || (isTRUE(pairedanalysis) && any(grepl("^limma", method)))
  needed <- c(
    Boruta = "rf" %in% method && analysismode == "classification",
    randomForest = ("rf" %in% method && analysismode != "classification") || "randomforest" %in% na.replacement ||
      any(c("rf", "randomforest") %in% classifier),
    party = any(c("rfcond", "rfconditional") %in% method) || "cforest" %in% classifier,
    stepPlr = "plr" %in% classifier,
    earth = "mars" %in% method,
    pamr = "pamr" %in% method,
    statmod = limma_repeated,
    vsn = "vsn_norm" %in% normalization,
    sva = "sva_norm" %in% normalization,
    impute = "knn" %in% na.replacement,
    pcaMethods = "bpca" %in% na.replacement || isTRUE(pca.diagnostics),
    corpcor = "GGM" %in% networktype,
    GeneNet = "GGM" %in% networktype,
    WGCNA = "TOM" %in% similarity.matrix || isTRUE(WGCNAmodules) || isTRUE(differential.network),
    corrplot = isTRUE(WGCNAmodules),
    mclust = isTRUE(globalclustering),
    ROSE = isTRUE(balance.classes)
  )
  check_installed(names(needed)[needed])
}

# Parallel helpers. The number of worker processes is capped by
# options(xmspanda2.cores = n); with n = 1 everything runs in the current session.
worker_count <- function(default = detectCores() * 0.5) {
  max(1, floor(min(default, getOption("xmspanda2.cores", Inf))))
}

start_workers <- function(n = detectCores() * 0.5) {
  n <- worker_count(n)
  if (n > 1) makeCluster(n) else NULL
}

stop_workers <- function(cl) {
  if (!is.null(cl)) stopCluster(cl)
}

workers_lapply <- function(cl, X, fun, ...) {
  if (is.null(cl)) lapply(X, fun, ...) else parLapply(cl, X, fun, ...)
}

workers_sapply <- function(cl, X, FUN, ...) {
  if (is.null(cl)) sapply(X, FUN, ...) else parSapply(cl, X, FUN, ...)
}

workers_apply <- function(cl, X, MARGIN, FUN, ...) {
  if (is.null(cl)) apply(X, MARGIN, FUN, ...) else parApply(cl, X, MARGIN, FUN, ...)
}

workers_rapply <- function(cl, x, FUN, ...) {
  if (is.null(cl)) {
    c(apply(x, 1, FUN, ...))
  } else {
    parRapply(cl, x, FUN, ...)
  }
}

# Colors of an RColorBrewer palette; the name is not case sensitive
brewer_palette <- function(name, n = 10) {
  palettes <- RColorBrewer::brewer.pal.info
  name <- sub("^brewer\\.", "", name[1])
  id <- match(tolower(name), tolower(rownames(palettes)))
  if (is.na(id)) stop("Unknown RColorBrewer palette: ", name)
  brewer.pal(min(n, palettes$maxcolors[id]), rownames(palettes)[id])
}

# One-line text version of an argument for the log of the input parameters
format_argument <- function(x) {
  if (is.null(x)) {
    "NULL"
  } else if (is.atomic(x)) {
    paste(x, collapse = ";")
  } else {
    paste0("<", class(x)[1], ">")
  }
}

# Keep correlations below 1: the network uses 1 - |r| as edge weights, which have
# to be positive
cap_correlations <- function(mat) {
  mat <- as.matrix(mat)
  mat[] <- pmax(pmin(mat, 0.9999), -0.9999)
  mat
}

# q-values of correlations; fdrtool fails when there are only a few of them
correlation_qvalues <- function(r, p) {
  res <- try(suppressWarnings(fdrtool(as.vector(r), statistic = "correlation", verbose = FALSE, plot = FALSE)), silent = TRUE)
  if (is(res, "try-error")) p.adjust(as.vector(p), method = "BH") else res$qval
}

# Value of the first rule whose condition is TRUE; replaces long if / else if chains.
# Same notation as dplyr::case_when(), but for single conditions:
#   case_when(x < 0 ~ "negative", x > 0 ~ "positive", .default = "zero")
# Only the value that is returned is evaluated, so the values can also be color
# vectors, plots or fitted models. Conditions are checked from top to bottom.
case_when <- function(..., .default = NA) {
  rules <- as.list(substitute(list(...)))[-1]
  caller <- parent.frame()
  for (rule in rules) {
    if (eval(rule[[2]], caller)) {
      return(eval(rule[[3]], caller))
    }
  }
  .default
}
