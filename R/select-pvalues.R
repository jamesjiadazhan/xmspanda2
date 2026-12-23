# Adjusted p-values

# Adjusted p-values for one or several columns of p-values.
# The p-values are in the columns of data_matrix with "p.value" (or a similar text) in their names. If
# filename is given, the table is read from this file instead.
# fdrmethod: see adjust_pvalues(). Returns a matrix with the adjusted p-values; in the column names,
# "p.value" is replaced by "FDR.adjusted.pvalue".
get_fdr_adjusted_pvalue <-
  function(data_matrix, filename = NA, fdrmethod = "BH") {
    if (!is_missing(filename)) {
      data_matrix <- read.table(filename, sep = "\t", header = TRUE)
    }

    # find the columns with p-values
    pvalue_pattern <- "P.value|p.value|pvalue|Pvalue|p-value|P-value"
    pval_columns <- grep(pvalue_pattern, colnames(data_matrix))
    pvalues_matrix <- as.data.frame(data_matrix[, pval_columns])
    colnames(pvalues_matrix) <- colnames(data_matrix)[pval_columns]

    if (ncol(pvalues_matrix) >= 1) {
      fdr_res <- apply(pvalues_matrix, 2, adjust_pvalues, fdrmethod)
    }
    colnames(fdr_res) <- gsub(colnames(fdr_res), pattern = pvalue_pattern, replacement = "FDR.adjusted.pvalue")

    return(fdr_res)
  }
