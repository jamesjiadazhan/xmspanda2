# Adjusted p-values

# Adjusted p-values for one or several columns of p-values
get_fdr_adjusted_pvalue <-
  function(data_matrix, filename = NA, fdrmethod = "BH") {
    toMatch <- c("P.value", "p.value", "pvalue", "Pvalue", "p-value", "P-value")

    if (!is_missing(filename)) {
      f1 <- read.table(filename, sep = "\t", header = TRUE)

      pval_columns <- unique(grep(paste(toMatch, collapse = "|"), colnames(f1), value = FALSE))

      cnames1 <- colnames(f1)

      pvalues_matrix <- as.data.frame(f1[, pval_columns])

      colnames(pvalues_matrix) <- cnames1[pval_columns]
    } else {
      pval_columns <- unique(grep(paste(toMatch, collapse = "|"), colnames(data_matrix), value = FALSE))

      cnames1 <- colnames(data_matrix)

      pvalues_matrix <- as.data.frame(data_matrix[, pval_columns])

      colnames(pvalues_matrix) <- cnames1[pval_columns]
    }

    if (is.vector(pvalues_matrix) == TRUE) {
      pvalues_matrix <- as.data.frame(pvalues_matrix)

      fdr_res <- get_fdr_adjusted_pvalue_child(pvalues_matrix[, 1], fdrmethod)
    } else {
      if (ncol(pvalues_matrix) >= 1) {
        fdr_res <- apply(pvalues_matrix, 2, get_fdr_adjusted_pvalue_child, fdrmethod)
      }
    }
    cnames1 <- colnames(fdr_res)

    cnames1 <- gsub(cnames1, pattern = paste(toMatch, collapse = "|"), replacement = "FDR.adjusted.pvalue")

    colnames(fdr_res) <- cnames1

    return(fdr_res)
  }

# Adjusted p-values with the chosen method (BH, Storey, Strimmer, Bonferroni, ...)
get_fdr_adjusted_pvalue_child <-
  function(pvalues_vec, fdrmethod = "BH") {
    pvalues1 <- pvalues_vec
    if (fdrmethod == "none") {
      fdr_adjust_pvalue1 <- pvalues1
    }

    if (fdrmethod == "BH") {
      fdr_adjust_pvalue1 <- p.adjust(pvalues1, method = "BH")
    } else {
      if (fdrmethod == "ST") {
        fdr_adjust_pvalue1 <- storey_qvalues(pvalues1)
      } else {
        if (fdrmethod == "Strimmer") {
          pdf("fdrtool.pdf")
          fdr_adjust_pvalue1 <- suppressWarnings(fdrtool(as.vector(pvalues1), statistic = "pvalue", verbose = FALSE))
          fdr_adjust_pvalue1 <- fdr_adjust_pvalue1$qval
          try(dev.off(), silent = TRUE)
        } else {
          if (fdrmethod == "BY") {
            fdr_adjust_pvalue1 <- p.adjust(pvalues1, method = "BY")
          } else {
            if (fdrmethod == "bonferroni") {
              fdr_adjust_pvalue1 <- p.adjust(pvalues1, method = "bonferroni")
            }
          }
        }
      }
    }

    return(fdr_adjust_pvalue1)
  }
