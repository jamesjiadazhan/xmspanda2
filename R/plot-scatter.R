# Scatter plots

# Scatter plots of a numeric outcome (y axis) against each feature (x axis), with regression line and
# correlation coefficient. X: feature table (mz, time, samples; or Name, samples). Y: sample ID and outcome.
# `group_by_mat` (sample ID, group) shows groups of samples in separate colors, and in separate panels if
# multiple.facets = TRUE.
get_scatter_plots <-
  function(X = NA, Y = NA, feature_table_file, parentoutput_dir,
           class_labels_file, group_by_mat_file = NA, scatterplot.col.opt = "journal",
           alphacol = 0.3, newdevice = TRUE, cex.plots = 0.6, replace.by.NA = FALSE,
           pairedanalysis = FALSE, filename = "", ylabel = "Response",
           alphabetical.order = FALSE, name = NA, add.jitter = TRUE,
           add.pvalues = TRUE, xlabel = "Predictor", ellipse = FALSE,
           ypos.adj.factor = 0.5, group_by_mat = NA, cor.method = "pearson", multiple.facets = TRUE,
           conf.int = TRUE,
           ...) {
    # ---- Input data ----

    if (is_missing(X[1])) {
      data_matrix <- read.table(feature_table_file, sep = "\t", header = TRUE)
    } else {
      data_matrix <- X
    }
    if (is_missing(Y[1])) {
      classlabels <- read.table(class_labels_file, sep = "\t", header = TRUE)
    } else {
      classlabels <- Y
    }
    if (!is_missing(group_by_mat_file[1])) {
      group_by_mat <- read.table(group_by_mat_file, sep = "\t", header = TRUE)
    }

    col_vec <- palette_colors(scatterplot.col.opt, n_colors = 1, alphacol = alphacol, custom = "ramp")

    # the table starts either with "Name" or with mz and time
    cnames <- tolower(colnames(data_matrix))
    check_names <- grep(cnames, pattern = "^name$")
    if (length(check_names) > 0) {
      if (check_names == 1) {
        has_mz <- length(grep(cnames, pattern = "^mz$")) > 0
        has_time <- length(grep(cnames, pattern = "^time$")) > 0
        if (!has_mz && !has_time) {
          # only names: number the features instead of using mz and time
          mz <- seq(1.00001, nrow(data_matrix) + 1, 1)
          time <- seq(1.01, nrow(data_matrix) + 1, 1)
          X <- as.data.frame(data_matrix)
          Name <- as.character(X[, check_names])
          X <- cbind(mz, time, X[, -check_names])
          names_with_mz_time <- cbind(Name, mz, time)
          names_with_mz_time <- as.data.frame(names_with_mz_time)
          write.table(names_with_mz_time, file = "Stage1/Name_mz_time_mapping.txt", sep = "\t", row.names = FALSE)
          X <- as.data.frame(X)
        } else if (has_mz && has_time) {
          Name <- as.character(X[, check_names])
          X <- X[, -check_names]
          names_with_mz_time <- cbind(Name, X$mz, X$time)
          colnames(names_with_mz_time) <- c("Name", "mz", "time")
          names_with_mz_time <- as.data.frame(names_with_mz_time)
          X <- as.data.frame(X)
          write.table(names_with_mz_time, file = "Stage1/Name_mz_time_mapping.txt", sep = "\t", row.names = FALSE)
        }
      }
    } else if (!identical(cnames[1:2], c("mz", "time"))) {
      stop(
        "Invalid feature table format. The format should be either Name in column A or ",
        "mz and time in columns A and B. Please check example files."
      )
    }

    dir.create(parentoutput_dir, showWarnings = FALSE)
    setwd(parentoutput_dir)

    data_matrix <- X
    mzvec <- data_matrix[, 1]
    timevec <- data_matrix[, 2]
    goodfeats <- as.matrix(data_matrix[, -c(1:2)])
    rm(X)
    rm(Y)

    # numeric outcome
    class_vec <- classlabels[, 2]

    if (newdevice == TRUE) {
      pdf(paste0("scatterplots", filename, ".pdf"))
    }
    par(mfrow = c(1, 1), family = "sans", cex = cex.plots)

    # ---- One plot per feature ----

    lapply(1:dim(goodfeats)[1], function(m) {
      # title: name given by the user, name in the feature table, or mz and time
      mzname <- case_when(
        !is_missing(name) ~ as.character(name[m]),
        length(check_names) > 0 && check_names == 1 ~ as.character(names_with_mz_time[m, 1]),
        .default = paste0("mz_time: ", round(mzvec[m], 5), "_", round(timevec[m], 2))
      )

      # table for the plot: sample ID, outcome ("Class") and intensity ("Feature")
      temp_dm <- cbind(colnames(goodfeats), class_vec, as.vector(t(goodfeats[m, ])))
      temp_dm <- as.data.frame(temp_dm)
      colnames(temp_dm) <- c("SID", "Class", "Feature")
      temp_dm$Class <- as.numeric(as.character(temp_dm$Class))
      temp_dm$Feature <- as.numeric(as.character(temp_dm$Feature))

      par(mfrow = c(1, 1), family = "sans", cex = cex.plots)
      w <- 0.1
      par(omd = c(0, 1 - w, 0, 1), cex.main = 0.7)

      # add the groups
      if (!is_missing(group_by_mat[1])) {
        colnames(group_by_mat) <- c("SID", "GroupBy")
        temp_dm <- merge(temp_dm, group_by_mat, by = "SID")
      }
      temp_dm <- as.data.frame(temp_dm)

      if (is_missing(group_by_mat[1])) {
        # height of the correlation label: maximum + part of the distance between median and third quartile
        s1 <- summary(temp_dm$Feature)
        sadj <- (s1[5] - s1[3]) * ypos.adj.factor
        p <- scatter_plot(temp_dm,
          y = "Class", x = "Feature", conf.int = conf.int,
          title = mzname, xlab = xlabel, ylab = ylabel,
          color = col_vec[1], shape = 20, size = 3,
          line.color = "black", line.fill = "lightgray"
        ) +
          theme(plot.title = element_text(hjust = 0.5, size = 10)) +
          correlation_label(method = cor.method, label.y = max(temp_dm$Feature + (sadj)))
      } else {
        # one regression line and one correlation per group
        temp_dm$GroupBy <- as.factor(temp_dm$GroupBy)
        p <- scatter_plot(temp_dm,
          y = "Class", x = "Feature", conf.int = conf.int,
          title = mzname, xlab = xlabel, ylab = ylabel, group = "GroupBy", facet = multiple.facets == TRUE,
          palette = col_vec, fullrange = TRUE, shape = 20, size = 3
        ) +
          theme(plot.title = element_text(hjust = 0.5, size = 10)) +
          correlation_label(method = cor.method, aes(color = GroupBy))
      }
      suppressMessages(print(p))
    })

    if (newdevice == TRUE) {
      dev.off()
    }
  }
