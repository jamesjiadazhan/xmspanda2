# Helper functions for the two comparison documents. They only call diffexp() and read its result files.

# ---- Example data (examples_and_manual.zip in this repository) ----
example_folder <- tempfile("examples")
unzip("../examples_and_manual.zip", exdir = example_folder)
read_example <- function(name) {
  file <- list.files(example_folder, paste0("^", name, "$"), recursive = TRUE, full.names = TRUE)
  read.table(file[1], sep = "\t", header = TRUE, check.names = FALSE)
}

# ---- Run diffexp() ----
# Returns the tables of all features and of the selected features, the output folder, and the lines of the
# log file. The messages on the screen are not shown.
run_diffexp <- function(X, Y, method, ...) {
  folder <- tempfile("results")
  old_folder <- getwd()
  on.exit(setwd(old_folder))
  settings <- list(
    Xmat = X, Ymat = Y, parentoutput_dir = paste0(folder, "/"), featselmethod = method,
    normalization.method = "log2transform", summary.na.replacement = "knn", all.missing.thresh = NA, group.missing.thresh = NA,
    fdrmethod = "none", fdrthresh = 0.05, pvalue.thresh = 0.05, foldchangethresh = 0,
    kfold = 5, num_nodes = 1, plots.res = 100, output.device.type = "png", hca_type = "two-way", aggregation.method = "none",
    pls_vip_thresh = 1, optselect = FALSE, numtrees = 500
  )
  extra <- list(...)
  settings[names(extra)] <- extra
  set.seed(1)
  # hide the messages; the original diffexp() closes some output connections of the caller, so open several
  open_sinks <- sink.number()
  for (i in 1:10) sink(nullfile())
  try(suppressWarnings(suppressMessages(do.call(diffexp, settings))), silent = TRUE)
  while (sink.number() > open_sinks) sink()
  while (length(dev.list()) > 0) dev.off()

  read_result <- function(pattern) {
    file <- list.files(folder, pattern, recursive = TRUE, full.names = TRUE)
    if (length(file) == 0) return(NULL)
    read.table(file[1], sep = "\t", header = TRUE, check.names = FALSE)
  }
  log_file <- list.files(folder, "^Log.txt$", recursive = TRUE, full.names = TRUE)
  list(
    all = read_result("results_allfeatures.txt$"), selected = read_result("results_selectedfeatures.txt$"),
    folder = folder, log = if (length(log_file) > 0) readLines(log_file[1], warn = FALSE)
  )
}

feature_id <- function(table) paste(table$mz, table$time, sep = "_")
n_rows <- function(table) if (is.null(table)) 0 else nrow(table)

# ---- Tables and plots ----
# -log10(p) of every feature; the color shows if diffexp() reported the feature as selected
plot_selection <- function(result, threshold = 0.05) {
  data <- result$all
  data$Reported <- ifelse(feature_id(data) %in% feature_id(result$selected), "selected", "not selected")
  data$Reported <- factor(data$Reported, levels = c("selected", "not selected"))
  data$rank <- rank(data$P.value, ties.method = "first")
  ggplot2::ggplot(data, ggplot2::aes(rank, -log10(P.value), color = Reported, shape = Reported)) +
    ggplot2::geom_hline(yintercept = -log10(threshold), linetype = "dashed", color = "grey40") +
    ggplot2::geom_point(size = 2.2) +
    ggplot2::scale_color_manual(values = c("selected" = "#D55E00", "not selected" = "#0072B2"), drop = FALSE) +
    ggplot2::scale_shape_manual(values = c("selected" = 16, "not selected" = 1), drop = FALSE) +
    ggplot2::labs(x = "Features, sorted by p-value", y = "-log10(p-value)", color = "Reported as", shape = "Reported as") +
    ggplot2::theme_bw(base_size = 12)
}

# copy a figure of diffexp() next to the document; for pdf files, the first page with the pdftoppm program
package_figure <- function(result, name, copy_as, page = 1) {
  file <- list.files(result$folder, name, recursive = TRUE, full.names = TRUE)[1]
  target <- paste0(knitr::opts_chunk$get("fig.path"), copy_as)
  dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
  if (grepl("[.]pdf$", file)) {
    system2("pdftoppm", c("-png", "-singlefile", "-r", "80", "-f", page, shQuote(file), shQuote(sub("[.]png$", "", target))))
  } else {
    file.copy(file, target, overwrite = TRUE)
  }
  knitr::include_graphics(target)
}

# collect the numbers for the summary at the end
summary_values <- data.frame()
add_to_summary <- function(what, value) {
  summary_values <<- rbind(summary_values, data.frame(Result = what, Value = as.character(value)))
}
