# Outliers

# Find outlying samples with PCOut, total signal, first principal component or robust distances
outlier_detect <-
  function(data_matrix, ncomp = 2, pthresh = 0.005, outlier.method = c("pcout", "sumtukey", "pcatukey", "MDchisq"), column.rm.index = NA, iqr.multiplier = 1.5) {
    outlier.method <- outlier.method[1]
    cnames <- {}
    if (outlier.method == "sumtukey") {
      if (!is_missing(column.rm.index)) {
        s2 <- apply(data_matrix[, -c(column.rm.index)], 2, function(x) {
          sum(x, na.rm = TRUE)
        })
        cnames <- colnames(data_matrix[, -c(column.rm.index)])
      } else {
        s2 <- apply(data_matrix, 2, function(x) {
          sum(x, na.rm = TRUE)
        })
        cnames <- colnames(data_matrix)
      }

      iqr_val <- quantile(s2, 0.75) - quantile(s2, 0.25)
      upper_limit <- quantile(s2, 0.75) + iqr.multiplier * (iqr_val)
      lower_limit <- quantile(s2, 0.25) - iqr.multiplier * (iqr_val)
      cnames <- cnames[which(s2 > upper_limit | s2 < lower_limit)]
    } else {
      if (!is_missing(column.rm.index)) {
        p1 <- fit_pca(t(data_matrix[, -c(column.rm.index)]), center = TRUE, scale = TRUE, ncomp = ncomp)
        cnames <- colnames(data_matrix[, -c(column.rm.index)])
      } else {
        p1 <- fit_pca(t(data_matrix), center = TRUE, scale = TRUE, ncomp = ncomp)
        cnames <- colnames(data_matrix)
      }
      U3 <- p1$variates$X

      if (outlier.method == "MDchisq") {
        check_installed("robust")
        dist2 <- robust::covRob(p1$variates$X, estim = "pairwiseGK")$dist
        pval <- pchisq(dist2, df = ncomp, lower.tail = FALSE)
        is.out <- (pval < (pthresh))
        col <- rep("blue", length(is.out))
        col[is.out == TRUE] <- "brown"
        plot_scores(p1, col = col, cex = 2, title = paste("Outlier (brown dots) detection using PCA and ChiSq test (p<", pthresh, ")", sep = ""), size.title = 8)
        cnames <- cnames[which(is.out == TRUE)]
      } else {
        if (outlier.method == "pcout") {
          weights <- pcout_weights(U3, plot = TRUE)
          cnames <- names(weights)[weights == 0]
        } else {
          if (outlier.method == "pcatukey") {
            s2 <- U3[, 1]
            iqr_val <- quantile(s2, 0.75) - quantile(s2, 0.25)
            upper_limit <- quantile(s2, 0.75) + iqr.multiplier * (iqr_val)
            lower_limit <- quantile(s2, 0.25) - iqr.multiplier * (iqr_val)
            cnames1 <- cnames[which(s2 > upper_limit | s2 < lower_limit)]

            cnames <- cnames1
          } else {
          }
        }
      }
    }
    if (length(cnames) > 0) {
      print(paste("Potential outliers: ", paste(cnames, sep = "", collapse = ";"), sep = ""))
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

# Replace values outside the Tukey fences by the fence or by NA
replace_outliers <-
  function(cdata, replace.by.NA = FALSE, iqr.multiplier = 1.5) {
    data_sum <- summary(cdata, na.rm = TRUE)
    iqr_value <- data_sum[5] - data_sum[2]
    upper_limit <- data_sum[5] + iqr.multiplier * iqr_value
    lower_limit <- data_sum[2] - (iqr.multiplier * iqr_value)

    if (!is_missing(iqr_value)) {
      if (length(which(cdata < lower_limit) == TRUE) > 0) {
        if (replace.by.NA == TRUE) {
          cdata[which(cdata < lower_limit)] <- NA
        } else {
          cdata[which(cdata < lower_limit)] <- lower_limit
        }
      }

      if (length(which(cdata > upper_limit) == TRUE) > 0) {
        if (replace.by.NA == TRUE) {
          cdata[which(cdata > upper_limit)] <- NA
        } else {
          cdata[which(cdata > upper_limit)] <- upper_limit
        }
      }
    }

    return(cdata)
  }
