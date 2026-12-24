# Installs the original xmsPANDA 1.3.2, so that it can be compared with xmspanda2 in a current version of R.
#
# Usage: Rscript install_original.R <folder with the xmsPANDA 1.3.2 source> <library folder>
#
# The source is at https://github.com/kuppal2/xmsPANDA. Its dependencies (e.g. mixOmics) have to be
# installed. The code of the analyses is not changed. Two technical changes are made in a copy:
#
# 1. In R 4.2 and newer, if() stops if the condition has more than one value. Older versions of R used the
#    first value. Every condition is put into first_value(), which does the same.
# 2. The functions of the package "parallel" run in the current R session instead of in worker processes.

args <- commandArgs(TRUE)
copy <- file.path(tempfile("original"), "xmsPANDA")
dir.create(dirname(copy), recursive = TRUE)
file.copy(args[1], dirname(copy), recursive = TRUE)
if (basename(args[1]) != "xmsPANDA") file.rename(file.path(dirname(copy), basename(args[1])), copy)

# put first_value() around the conditions of if and while, and around both sides of && and ||
wrap <- function(code) {
  if (is.call(code)) {
    for (i in seq_along(code)) {
      if (!identical(code[[i]], quote(expr = )) && !is.null(code[[i]]) && !is.pairlist(code[[i]])) {
        code[[i]] <- wrap(code[[i]])
      }
    }
    name <- if (is.name(code[[1]])) as.character(code[[1]]) else ""
    if (name %in% c("if", "while")) code[[2]] <- call("first_value", code[[2]])
    if (name %in% c("&&", "||")) code[2:3] <- lapply(code[2:3], function(x) call("first_value", x))
  }
  code
}
for (file in list.files(file.path(copy, "R"), pattern = "[.][Rr]$", full.names = TRUE)) {
  code <- parse(file, keep.source = FALSE)
  writeLines(unlist(lapply(code, function(x) deparse(wrap(x), width.cutoff = 120))), file)
}

writeLines('
first_value <- function(x) if (length(x) > 1) x[[1]][1] else x
makeCluster <- function(...) list()
stopCluster <- function(...) invisible()
clusterExport <- function(...) invisible()
clusterEvalQ <- function(cl, expr) invisible(eval(substitute(expr), globalenv()))
parLapply <- function(cl, X, fun, ...) lapply(X, fun, ...)
parSapply <- function(cl, X, FUN, ...) sapply(X, FUN, ...)
parApply <- function(cl, X, MARGIN, FUN, ...) apply(X, MARGIN, FUN, ...)
parRapply <- function(cl, x, FUN, ...) unlist(apply(x, 1, FUN, ..., simplify = FALSE), use.names = FALSE)
', file.path(copy, "R", "zz_compatibility.R"))

dir.create(args[2], recursive = TRUE, showWarnings = FALSE)
install.packages(copy, lib = args[2], repos = NULL, type = "source", INSTALL_opts = c("--no-docs", "--no-test-load"))
