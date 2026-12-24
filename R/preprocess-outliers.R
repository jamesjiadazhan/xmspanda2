# Outliers

# Positions of the values outside the Tukey fences: more than iqr.multiplier interquartile ranges below
# the first or above the third quartile
tukey_outliers <- function(x, iqr.multiplier) {
  iqr_val <- quantile(x, 0.75) - quantile(x, 0.25)
  upper_limit <- quantile(x, 0.75) + iqr.multiplier * (iqr_val)
  lower_limit <- quantile(x, 0.25) - iqr.multiplier * (iqr_val)
  which(x > upper_limit | x < lower_limit)
}

# Find outlying samples. data_matrix: features in rows, samples in columns; the columns
# column.rm.index are not used. Methods (outlier.method):
# "pcout": weights of the PCOut algorithm for the first ncomp principal components
# "sumtukey": Tukey fences for the total signal of each sample
# "pcatukey": Tukey fences for the first principal component
# "MDchisq": robust distances of the first ncomp components, chi-squared test (p < pthresh)
# Writes the names of the outliers to Potential.Outliers.txt and returns them.
outlier_detect <-
  function(data_matrix, ncomp = 2, pthresh = 0.005, outlier.method = c("pcout", "sumtukey", "pcatukey", "MDchisq"),
           column.rm.index = NA, iqr.multiplier = 1.5) {
    outlier.method <- outlier.method[1]
    if (!(outlier.method %in% c("pcout", "sumtukey", "pcatukey", "MDchisq"))) {
      stop("Invalid outlier.method: ", outlier.method, ". Please use pcout, sumtukey, pcatukey or MDchisq.")
    }

    if (!is_missing(column.rm.index)) {
      data_matrix <- data_matrix[, -c(column.rm.index)]
    }
    cnames <- colnames(data_matrix)

    # ---- Find the outliers ----

    if (outlier.method == "sumtukey") {
      total_signal <- apply(data_matrix, 2, function(x) {
        sum(x, na.rm = TRUE)
      })
      cnames <- cnames[tukey_outliers(total_signal, iqr.multiplier)]
    } else {
      # the other methods use the scores of the principal components (samples in rows)
      p1 <- fit_pca(t(data_matrix), center = TRUE, scale = TRUE, ncomp = ncomp)
      U3 <- p1$variates$X

      if (outlier.method == "MDchisq") {
        check_installed("robust")
        dist2 <- robust::covRob(p1$variates$X, estim = "pairwiseGK")$dist
        pval <- pchisq(dist2, df = ncomp, lower.tail = FALSE)
        is.out <- (pval < (pthresh))

        # score plot with the outliers in brown
        col <- rep("blue", length(is.out))
        col[is.out == TRUE] <- "brown"
        plot_scores(p1,
          col = col, cex = 2,
          title = paste0("Outlier (brown dots) detection using PCA and ChiSq test (p<", pthresh, ")"),
          size.title = 8
        )
        cnames <- cnames[which(is.out == TRUE)]
      } else if (outlier.method == "pcout") {
        # outliers have the weight 0
        weights <- pcout_weights(U3, plot = TRUE)
        cnames <- names(weights)[weights == 0]
      } else if (outlier.method == "pcatukey") {
        cnames <- cnames[tukey_outliers(U3[, 1], iqr.multiplier)]
      }
    }

    # ---- Print and save the names ----

    if (length(cnames) > 0) {
      print(paste0("Potential outliers: ", paste0(cnames, collapse = ";")))
    } else {
      print("No outliers detected.")
    }

    if (dir.exists("Tables")) {
      write.table(cnames, file = "Tables/Potential.Outliers.txt", sep = "\t", row.names = FALSE)
    } else {
      write.table(cnames, file = "Potential.Outliers.txt", sep = "\t", row.names = FALSE)
    }
    return(cnames)
  }

# Replace the values of a vector outside the Tukey fences by the fence or by NA
replace_outliers <-
  function(cdata, replace.by.NA = FALSE, iqr.multiplier = 1.5) {
    # elements 2 and 5 of the summary are the first and the third quartile
    data_sum <- summary(cdata, na.rm = TRUE)
    iqr_value <- data_sum[5] - data_sum[2]
    upper_limit <- data_sum[5] + iqr.multiplier * iqr_value
    lower_limit <- data_sum[2] - (iqr.multiplier * iqr_value)

    if (!is_missing(iqr_value)) {
      if (length(which(cdata < lower_limit)) > 0) {
        cdata[which(cdata < lower_limit)] <- if (replace.by.NA == TRUE) NA else lower_limit
      }

      if (length(which(cdata > upper_limit)) > 0) {
        cdata[which(cdata > upper_limit)] <- if (replace.by.NA == TRUE) NA else upper_limit
      }
    }

    return(cdata)
  }
