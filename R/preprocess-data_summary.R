# Descriptive statistics

# Handle the columns "Name", "mz" and "time" of a feature table (names are not case sensitive).
# Accepted tables: "Name" in column 1 (with or without mz and time), or mz and time in columns 1 and 2.
# The names are written to Name_mz_time_mapping.txt in the working directory. Returns a list:
#   table:       the table without "Name"; columns 1 and 2 are mz and time
#   mapping:     table with Name, mz and time; NULL if the feature table has no names
#   name_column: position of the "Name" column
# row_names = TRUE: use the names as row names if the table has no mz and time.
split_name_column <- function(data_matrix, row_names = FALSE) {
  cnames <- tolower(colnames(data_matrix))
  name_column <- grep(cnames, pattern = "^name$")
  names_with_mz_time <- NULL

  if (length(name_column) > 0) {
    if (name_column == 1) {
      has_mz <- length(grep(cnames, pattern = "^mz$")) > 0
      has_time <- length(grep(cnames, pattern = "^time$")) > 0

      if (!has_mz && !has_time) {
        # only names: number the features instead of using mz and time
        mz <- seq(1.00001, nrow(data_matrix) + 1, 1)
        time <- seq(1.01, nrow(data_matrix) + 1, 1.00)
        data_matrix <- as.data.frame(data_matrix)
        Name <- as.character(data_matrix[, name_column])
        if (row_names) {
          rownames(data_matrix) <- Name
        }
        data_matrix <- cbind(mz, time, data_matrix[, -name_column])
        names_with_mz_time <- cbind(Name, mz, time)
      } else if (has_mz && has_time) {
        Name <- as.character(data_matrix[, name_column])
        data_matrix <- data_matrix[, -name_column]
        names_with_mz_time <- cbind(Name, data_matrix$mz, data_matrix$time)
        colnames(names_with_mz_time) <- c("Name", "mz", "time")
      }
    }
  } else if (!identical(cnames[1:2], c("mz", "time"))) {
    stop(
      "Invalid feature table format. The format should be either Name in column A or mz and time in columns A and B. ",
      "Please check example files."
    )
  }

  if (!is.null(names_with_mz_time)) {
    names_with_mz_time <- as.data.frame(names_with_mz_time)
    data_matrix <- as.data.frame(data_matrix)
    write.table(names_with_mz_time, file = "Name_mz_time_mapping.txt", sep = "\t", row.names = FALSE)
  }
  list(table = data_matrix, mapping = names_with_mz_time, name_column = name_column)
}

# Mean, standard deviation, number of samples and standard error of the intensities in one group
summarize_group <- function(x) {
  x <- as.numeric(as.character(x))
  c(mean = mean(x), sd = sd(x), n = length(x), se = sd(x) / sqrt(length(x)))
}

# Mean, standard deviation, standard error and 95% confidence interval of each feature, by group.
# Input: feature table (X or feature_table_file) and class labels (Y or class_labels_file). The table
# is written to data_summary.txt, in the folder "Tables" if it exists. Many arguments are not used;
# they are the same as in get_lineplots().
get_data_summary <-
  function(X = NA, Y = NA, feature_table_file = NA, parentoutput_dir = NA,
           class_labels_file = NA, alphacol = 0.3, col_vec = NA, pairedanalysis = FALSE,
           point.cex.val = 4, legendlocation = "topright", pca.ellipse = TRUE,
           ellipse.conf.level = 0.95, filename = "all", newdevice = FALSE,
           lineplot.col.opt = c("grey57"), ylabel = "Intensity", error.bar = TRUE,
           cex.plots = 0.8,
           lineplot.lty.option = c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash"),
           timeseries.lineplots = FALSE, name = NA, study.design = "oneway",
           alphabetical.order = TRUE, output.format = "pdf",
           multiple.figures.perpanel = TRUE, sizeval = 1.5, plot.height = 8, plot.width = 8) {
    analysistype <- study.design

    # ---- Read the feature table and the class labels ----

    if (is_missing(parentoutput_dir)) {
      parentoutput_dir <- getwd()
    }
    if (typeof(X) == "logical") {
      data_matrix <- read.table(feature_table_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
    } else {
      data_matrix <- X
    }
    if (typeof(Y) == "logical") {
      classlabels_orig <- read.table(class_labels_file, sep = "\t", header = TRUE)
    } else {
      classlabels_orig <- Y
    }

    # the names in the table replace the argument "name"
    features <- split_name_column(data_matrix)
    data_matrix <- features$table
    if (!is.null(features$mapping)) {
      name <- features$mapping$Name
    }

    par(mfrow = c(1, 1), family = "sans", cex = cex.plots)
    dir.create(parentoutput_dir, showWarnings = FALSE)
    setwd(parentoutput_dir)

    # intensities: features in rows, samples in columns; features without names are called "mz_time"
    data_m <- as.matrix(data_matrix[, -c(1:2)])
    if (is_missing(name[1])) {
      rnames <- paste(data_matrix[, 1], data_matrix[, 2], sep = "_")
    } else {
      rnames <- name
    }
    rownames(data_m) <- rnames

    # ---- Groups of the samples ----

    # keep the order of the groups in the input file
    two_factors <- dim(classlabels_orig)[2] > 2 && analysistype %in% c("twoway", "twowayrepeat", "twowayanova")
    if (alphabetical.order == FALSE) {
      classlabels_orig[, 2] <- factor_in_order(classlabels_orig[, 2])
      if (two_factors) {
        classlabels_orig[, 3] <- factor_in_order(classlabels_orig[, 3])
      }
    }

    # two-way designs: a group is a combination of the levels of both factors, e.g. "A:B"
    if (two_factors) {
      classgroup <- paste0(classlabels_orig[, 2], ":", classlabels_orig[, 3])
    } else {
      classgroup <- classlabels_orig[, 2]
    }

    if (newdevice == TRUE) {
      pdf(paste0("timeseriesplots", filename, ".pdf"))
    }

    # The colors are not used here, but the call has to stay: with more than 28 groups, the "journal"
    # palette draws random numbers, and later random numbers would change.
    if (!is_missing(lineplot.col.opt)) {
      palette_colors(lineplot.col.opt,
        n_colors = length(levels(as.factor(classlabels_orig[, 2]))), alphacol = alphacol, custom = "ramp",
        n_groups = length(levels(as.factor(classgroup)))
      )
    }

    # ---- Statistics by group ----

    # myData_sum has one row per group. After the columns with the groups, there are four columns
    # for each feature: mean, sd, n and se (see summarize_group()).
    if (dim(data_m)[1] >= 1) {
      if (dim(classlabels_orig)[2] > 2) {
        # two factors, or one factor and time
        myData <- cbind(
          as.data.frame(classgroup), as.data.frame(classlabels_orig[, 2]), as.data.frame(classlabels_orig[, 3]),
          t(data_m)
        )
        myData <- as.data.frame(myData)

        if (alphabetical.order == FALSE) {
          myData[, 2] <- factor_in_order(myData[, 2])
          myData[, 3] <- factor_in_order(myData[, 3])
        }

        myData_sum <- do.call(data.frame, aggregate(list(myData[, -c(1:3)]),
          by = list(myData[, 2], myData[, 3]), FUN = summarize_group
        ))

        if (output.format == "pdf") {
          par(mfrow = c(2, 4), family = "sans", cex = cex.plots)
        }

        # one table per feature, with the 95% confidence interval of the mean
        first_columns <- seq(3, dim(myData_sum)[2], 4)
        summary_tables <- lapply(first_columns, function(pc) {
          df.summary <- myData_sum[, c(pc:(pc + 3), 1, 2)]
          colnames(df.summary) <- c("Intensity", "sd", "number", "se", "Class", "time")
          ymax <- df.summary$Intensity + 1.96 * df.summary$se
          ymin <- df.summary$Intensity - 1.96 * df.summary$se

          feature <- rnames[which(first_columns == pc)]
          res <- cbind(feature, df.summary[, c("Class", "time", "number", "Intensity", "sd", "se")], ymin, ymax)
          colnames(res) <- c(
            "Name", "Class", "time", "Number of subjects", "mean", "Std.deviation", "Std.error",
            "lower.limit.95%CI", "upper.limit.95%CI"
          )
          return(res)
        })
      } else {
        # one-way anova or one-way with repeated measures
        myData <- cbind(as.data.frame(classgroup), as.data.frame(classlabels_orig[, 2]), t(data_m))
        myData <- as.data.frame(myData)

        if (alphabetical.order == FALSE) {
          myData[, 2] <- factor_in_order(myData[, 2])
        }

        myData_sum <- do.call(data.frame, aggregate(list(myData[, -c(1:2)]),
          by = list(myData[, 2]), FUN = summarize_group
        ))

        # one table per feature, with the 95% confidence interval of the mean
        first_columns <- seq(2, dim(myData_sum)[2], 4)
        summary_tables <- lapply(first_columns, function(pc) {
          df.summary <- myData_sum[, c(pc:(pc + 3), 1)]
          colnames(df.summary) <- c("Intensity", "sd", "number", "se", "Class")
          ymax <- df.summary$Intensity + 1.96 * df.summary$se
          ymin <- df.summary$Intensity - 1.96 * df.summary$se

          feature <- rnames[which(first_columns == pc)]
          res <- cbind(feature, df.summary[, c("Class", "number", "Intensity", "sd", "se")], ymin, ymax)
          colnames(res) <- c(
            "Name", "Class", "Number of subjects", "mean", "Std.deviation", "Std.error",
            "lower.limit.95%CI", "upper.limit.95%CI"
          )
          return(res)
        })
      }

      # ---- Write the table ----

      var_sum_mat <- bind_results(summary_tables)
      output_file <- if (dir.exists("Tables")) "Tables/data_summary.txt" else "data_summary.txt"
      write.table(var_sum_mat, file = output_file, sep = "\t", row.names = FALSE)
    }
  }

# Mean without missing values
do_mean <-
  function(x) {
    mean(x, na.rm = TRUE)
  }

# Relative standard deviation in percent
do_rsd <-
  function(x) {
    100 * (sd(x, na.rm = TRUE) / mean(x, na.rm = TRUE))
  }
