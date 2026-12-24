# Helpers of diffexp.child()

# ---- Figures ----

# Open a figure file. Nothing is opened when all figures go to one pdf file
# (output.device.type = "pdf"). The size and resolution are the plots.* variables of the
# calling function.
open_figure <- function(file, device = "png", type = NULL, settings = parent.frame()) {
  force(settings)
  setting <- function(name) get(name, envir = settings)
  if (setting("output.device.type") == "pdf") {
    return(invisible())
  }
  if (device == "pdf") {
    pdf(file, width = setting("plots.width"), height = setting("plots.height"))
  } else {
    if (is.null(type)) type <- setting("plots.type")
    png(file, width = setting("plots.width"), height = setting("plots.height"), res = setting("plots.res"), type = type, units = "in")
  }
}

# Close the figure file that was opened with open_figure()
close_figure <- function(settings = parent.frame()) {
  if (get("output.device.type", envir = settings) != "pdf") {
    try(dev.off(), silent = TRUE)
  }
}

# Bar plot of the variable importance (random forest, MARS)
plot_importance <- function(importance, main, ylab) {
  par(mar = c(10, 7, 4, 2))
  barplot(importance,
    xlab = "", main = main, cex.axis = 0.9, cex.names = 0.9, ylab = "", las = 2,
    ylim = range(pretty(c(0, importance)))
  )
  title(ylab = ylab, cex.lab = 1.5, line = 4.5)
}

# First page of the pdf files with PCA results
plot_pca_intro <- function(title) {
  plot(0:10, type = "n", xaxt = "n", yaxt = "n", bty = "n", xlab = "", ylab = "")
  text(5, 8, title)
  text(5, 7, "The figures include: ")
  text(5, 6, "a. pairwise PC score plots ")
  text(5, 5, "b. scores for individual samples on each PC")
  text(5, 4, "c. Lineplots using PC scores for data with repeated measurements")
}

# Histogram and QQ plot of p-values, with a test for the uniform distribution
plot_pvalue_distribution <- function(pvalues) {
  par(mfrow = c(1, 2))
  ks_pvalue <- round(ks.test(pvalues, "punif", 0, 1)$p.value, 3)
  hist(as.numeric(pvalues),
    main = paste0("Distribution of pvalues\n", "Kolmogorov-Smirnov test for uniform distribution, p=", ks_pvalue),
    cex.main = 0.75, xlab = "pvalues"
  )

  # genomic inflation factor: observed / expected median of the chi-squared statistics
  inflation <- round(median(qchisq(1 - pvalues, 1)) / qchisq(0.5, 1), 2)
  plot(-log10(1:length(pvalues) / length(pvalues)), -log10(sort(pvalues)),
    main = paste0("QQplot pvalues", "\np-value inflation factor: ", inflation, " (no inflation: close to 1; bias: greater than 1)"),
    xlab = "Expected -log10pvalue", ylab = "Observed -logpvalue", cex.main = 0.75
  )
  abline(0, 1, col = "brown")
}

# ---- Feature table and class labels ----

# Remove spaces and brackets from names, and replace other separators by "_"
clean_names <- function(x) {
  x <- gsub(x, pattern = "[\\s]*", replacement = "", perl = TRUE)
  x <- gsub(x, pattern = "[(|)|\\[|\\]]", replacement = "", perl = TRUE)
  gsub(x, pattern = "\\||-|;|,|\\.", replacement = "_", perl = TRUE)
}

# Bring a feature table into the format mz, time, samples. The names of the features are
# either in the first column ("Name", with or without mz and time), or made from mz and time.
# Returns the table, the names with mz and time (also written to Name_mz_time_mapping.txt), and
# the position of the "Name" column.
split_feature_names <- function(X, time_digits, unique_names = FALSE) {
  colnames(X) <- clean_names(colnames(X))
  cnames <- tolower(colnames(X))
  name_column <- grep(cnames, pattern = "^name$")
  names_with_mz_time <- NULL

  if (length(name_column) > 0) {
    if (name_column == 1) {
      has_mz <- "mz" %in% cnames
      has_time <- "time" %in% cnames
      Name <- as.character(X[, name_column])
      if (!has_mz && !has_time) {
        # only names: number the features instead of using mz and time
        if (unique_names && anyDuplicated(Name) > 0) {
          stop("Duplicate variable names are not allowed.")
        }
        X <- as.data.frame(X)
        mz <- seq(1.00001, nrow(X) + 1, 1)
        time <- seq(1.01, nrow(X) + 1, 1.00)
        X <- cbind(mz, time, X[, -name_column])
        names_with_mz_time <- cbind(Name, mz, time)
      } else if (has_mz && has_time) {
        X <- X[, -name_column]
        names_with_mz_time <- cbind(Name, X$mz, X$time)
      }
    }
  } else {
    # no names: the first two columns have to be mz and time
    if (!identical(cnames[1:2], c("mz", "time"))) {
      stop("Invalid feature table format. The format should be either Name in column A or mz and time in columns A and B. Please check example files.")
    }
    X[, 1] <- round(X[, 1], 5)
    X[, 2] <- round(X[, 2], time_digits)
    Name <- paste0(X[, 1], "_", X[, 2])
    if (anyDuplicated(Name) > 0) {
      stop("Duplicate variable names are not allowed.")
    }
    names_with_mz_time <- cbind(Name, X$mz, X$time)
  }

  if (!is.null(names_with_mz_time)) {
    colnames(names_with_mz_time) <- c("Name", "mz", "time")
    names_with_mz_time <- as.data.frame(names_with_mz_time)
    X <- as.data.frame(X)
    write.table(names_with_mz_time, file = "Name_mz_time_mapping.txt", sep = "\t", row.names = FALSE)
  }
  list(table = X, names_with_mz_time = names_with_mz_time, name_column = name_column)
}

# Stop unless the samples have the same names and the same order in the feature table and in
# the class labels file
check_sample_names <- function(table_names, label_names) {
  if (anyDuplicated(label_names) > 0) {
    stop("Duplicate sample IDs are not allowed. Please represent replicates by _1,_2,_3.")
  }
  # R adds an "X" to column names that start with a number
  if (grepl("^[0-9]", label_names[1]) && grepl("^X[0-9]*", table_names[1])) {
    label_names <- paste0("X", label_names)
  }
  if (anyNA(match(table_names, label_names)) || !all(table_names == label_names)) {
    message_text <- paste0(
      "Sample names do not match between feature table and class labels files.\n",
      " Please try replacing any \"-\" with \".\" in sample names."
    )
    print(message_text)
    print("Sample names in feature table")
    print(head(table_names))
    print("Sample names in classlabels file")
    print(head(label_names))
    stop(message_text, " Please try again.")
  }
}

# Order of the samples and groups. Alphabetical order: sort the samples by the factors (columns
# `factors`) and then by subject. Otherwise: keep the order of the input file.
arrange_samples <- function(samples, factors, alphabetical, subject = NULL) {
  if (alphabetical) {
    keys <- lapply(c(factors, subject), function(i) samples[, i])
    return(samples[do.call(order, keys), ])
  }
  for (i in factors) {
    samples[, i] <- factor_in_order(samples[, i])
  }
  samples
}

# Split a table with class labels and intensities after the last "Factor" (or "Response") column
split_samples <- function(samples, label = "^Factor") {
  last <- max(grep(label, colnames(samples)))
  list(labels = samples[, 1:last], data = samples[, -c(1:last)])
}

# Text that lists the levels of a factor
factor_message <- function(number, x) {
  paste0("Factor ", number, " levels: ", paste(levels(factor(x)), collapse = ","))
}

# ---- Statistics ----

# Contrasts of a factor for limma, with names such as "A-B". "contr.sum": compare with the
# mean of the groups; "contr.treatment": compare with the first group.
limma_contrasts <- function(x, type) {
  groups <- levels(factor(x))
  if (type == "contr.sum") {
    contrasts <- contr.sum(length(groups))
    label <- function(x) paste(names(x[which(abs(x) == 1)]), collapse = "-")
  } else {
    contrasts <- contr.treatment(length(groups))
    label <- function(x) paste(names(x[1]), names(x[which(abs(x) == 1)]), sep = "-")
  }
  rownames(contrasts) <- groups
  colnames(contrasts) <- apply(contrasts, 2, label)
  contrasts
}

# Linear models with limma, optionally robust. For repeated measurements, `subjects` are the
# subject IDs and `correlation` is the correlation within the subjects.
fit_limma <- function(data, design, robust, subjects = NULL, correlation = NULL) {
  method <- if (robust) "robust" else "ls"
  if (is.null(subjects)) {
    lmFit(data, design, method = method)
  } else {
    lmFit(data, design, block = subjects, correlation = correlation, method = method)
  }
}

# Table with the response (intensities of one feature) in the first column and the factors or
# covariates in the other columns
response_table <- function(intensity, covariates, factor_names = FALSE) {
  if (factor_names) {
    colnames(covariates) <- paste0("Factor", seq_len(ncol(covariates)))
  }
  data <- cbind(intensity, covariates)
  colnames(data)[1] <- "Response"
  data
}

# p-values of a t or Wilcoxon test between two groups, for every feature
two_group_pvalues <- function(data, groups, group_names, test, num_nodes, ...) {
  cl <- start_workers(num_nodes)
  on.exit(stop_workers(cl))
  unlist(workers_apply(cl, data, 1, function(intensity, groups, group_names, test, ...) {
    x <- intensity[which(groups == group_names[1])]
    y <- intensity[which(groups == group_names[2])]
    test(x = x, y = y, alternative = "two.sided", ...)$p.value
  }, groups, group_names, test, ...))
}

# Fit a model (e.g. diffexplmonewayanovarepeat) for every feature. `covariates` are the factors
# of the samples.
fit_each_feature <- function(data, covariates, model, num_nodes, ...) {
  cl <- start_workers(num_nodes)
  on.exit(stop_workers(cl))
  workers_apply(cl, data, 1, function(intensity, covariates, model, ...) {
    model(dataA = response_table(intensity, covariates, factor_names = TRUE), ...)
  }, covariates, model, ...)
}

# Collect the results of the ANOVA models of all features: p-values of the factors (`main`) and
# of the comparisons between groups (`posthoc`), one row per feature. If drop_failed = TRUE,
# features without a p-value are left out and listed in `failed`.
collect_anova_results <- function(results, posthoc = "posthoc", drop_failed = FALSE) {
  results <- unname(results)
  failed <- integer()
  if (drop_failed) {
    failed <- which(vapply(results, function(x) is.na(x$mainpvalues[1]), logical(1)))
    if (length(failed) > 0) results <- results[-failed]
  }
  list(
    main = do.call(rbind, lapply(results, function(x) x$mainpvalues)),
    posthoc = do.call(rbind, lapply(results, function(x) x[[posthoc]])),
    failed = failed
  )
}

# TRUE for the methods that select features by p-values
uses_pvalues <- function(method) {
  method %in% c(
    "limma", "limma2way", "lmreg", "lmregrepeat", "ttest", "wilcox",
    "lm1wayanova", "lm2wayanova", "lm1wayanovarepeat", "lm2wayanovarepeat"
  )
}

# Smallest value in every row
row_min <- function(x) {
  apply(x, 1, function(x) min(x, na.rm = TRUE))
}

# -log10 of p-values; the constant avoids infinite values
minus_log10 <- function(pvalues) {
  (-1) * log((pvalues + (10^-20)), 10)
}

# Largest difference (with its sign) between the group means of one feature
largest_difference <- function(x) {
  differences <- unlist(lapply(seq_along(x), function(i) x[i] - x[-i]))
  differences[which.max(abs(differences))[1]]
}

# Round up to a "nice" number, e.g. 873 to 1000
round_up_nice <- function(x, nice = c(1, 2, 4, 5, 6, 8, 10)) {
  magnitude <- 10^floor(log10(x))
  magnitude * nice[which(x <= magnitude * nice)[1]]
}

# ---- Tables ----

# Write a table; without the mz and time columns if the features have names
write_named_table <- function(table, file, has_names) {
  if (has_names) {
    mz_time <- which(colnames(table) %in% c("mz", "time"))
    if (length(mz_time) > 0) {
      table <- table[, -mz_time]
    }
  }
  write.table(table, file = file, sep = "\t", row.names = FALSE)
}

# Text that identifies the features of a table. The mz alone is not enough, because different features
# (e.g. isomers) can have the same mz.
feature_id <- function(table) {
  paste(table$mz, table$time, sep = "_")
}

# Sort a table by mz and time
sort_by_mz_time <- function(table) {
  table[order(as.numeric(as.character(table$mz)), as.numeric(as.character(table$time))), ]
}
