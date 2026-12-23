# Helpers for tables

# Combine a list of vectors or tables into one data frame; columns are matched
# by name and missing ones are filled with NA. Names of the list are kept in the
# column ".id".
bind_results <- function(x) {
  x <- x[lengths(x) > 0]
  if (length(x) == 0) {
    return(data.frame())
  }
  ids <- names(x)
  tables <- lapply(x, function(el) {
    if (is.data.frame(el)) {
      return(el)
    }
    if (is.null(dim(el))) el <- rbind(el)
    if (is.null(colnames(el))) colnames(el) <- seq_len(ncol(el))
    as.data.frame(el, stringsAsFactors = FALSE)
  })
  columns <- unique(unlist(lapply(tables, names)))
  tables <- lapply(tables, function(el) {
    el[setdiff(columns, names(el))] <- NA
    el[columns]
  })
  res <- do.call(rbind, unname(tables))
  rownames(res) <- NULL
  if (!is.null(ids)) {
    res <- cbind(.id = rep(ids, vapply(tables, nrow, integer(1))), res, stringsAsFactors = FALSE)
  }
  res
}

# Matrix to long format: one line per cell, column by column
melt_matrix <- function(x, value.name = "value") {
  dim_labels <- function(labels, n) if (is.null(labels)) seq_len(n) else type_label(labels)
  type_label <- function(labels) {
    values <- utils::type.convert(labels, as.is = TRUE)
    if (is.character(values)) factor(labels, levels = unique(labels)) else values
  }
  res <- data.frame(
    Var1 = rep(dim_labels(rownames(x), nrow(x)), times = ncol(x)),
    Var2 = rep(dim_labels(colnames(x), ncol(x)), each = nrow(x)),
    value = as.vector(x)
  )
  names(res)[3] <- value.name
  res
}

# Loadings of the components (columns "PC1", "PC2", ...) in long format
loadings_to_long <- function(x) {
  pcs <- grep("^PC", names(x), value = TRUE)
  data.frame(
    varName = rep(x$varName, length(pcs)), PC = rep(pcs, each = nrow(x)),
    loading = unlist(x[pcs], use.names = FALSE)
  )
}
