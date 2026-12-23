# Helpers shared by diffexp() and diffexp.lite()

# Run diffexp.child() for one feature selection method. All its arguments are taken from
# the variables with the same names in the calling function.
run_diffexp_child <- function(method, settings = parent.frame()) {
  arguments <- setdiff(names(formals(diffexp.child)), c("facet.ncol", "..."))
  values <- mget(arguments, envir = settings)
  values$featselmethod <- method
  do.call("diffexp.child", values)
}

# Write the input parameters to a csv file. `labels` are the names of variables in the
# calling function; a colon at the end of a label is only for display.
write_input_parameters <- function(labels, file, settings = parent.frame()) {
  values <- mget(sub(":$", "", labels), envir = settings)
  # a path that was not given stays empty (NA)
  text <- vapply(values, format_argument, character(1))
  if (labels[1] == "feature_table_file:") text[1] <- as.character(values[[1]])
  parameters <- data.frame(labels, unname(text))
  colnames(parameters) <- c("InputParameter:", "Value")
  write.csv(parameters, file = file, row.names = FALSE)
}

# Study design that belongs to a feature selection method
get_study_design <- function(method) {
  case_when(
    method %in% c("limma2way", "lm2wayanova", "spls2way") ~ "twowayanova",
    method %in% c("limma2wayrepeat", "lm2wayanovarepeat", "spls2wayrepeat") ~ "twowayrepeat",
    method %in% c("limma1wayrepeat", "lm1wayanovarepeat", "spls1wayrepeat") ~ "onewayrepeat",
    .default = "oneway"
  )
}

# Use one palette when several "brewer." palettes are given (e.g. the default argument),
# and replace the name of the palette by its colors
get_study_colors <- function(color.palette, alpha.col) {
  if (length(grep(color.palette, pattern = "brewer.")) > 1) {
    color.palette <- color.palette[1]
  }
  get_hexcolors_for_palettes(color.palette = color.palette, alpha.col = alpha.col[1])
}

# Short names of the mixed models: "RI" (random intercept) and "RIRS" (random intercept
# and random slope)
get_lme_modeltype <- function(modeltype) {
  case_when(
    modeltype[1] == "RI" ~ "lme.RI",
    modeltype[1] == "RIRS" ~ "lme.RIRS",
    .default = modeltype[1]
  )
}

# Print the running time and describe the output folders in ReadMe.txt
finish_analysis <- function(time_start, output_dir, hint = "") {
  time_taken <- round(Sys.time() - time_start, 2)
  cat(paste0("**Program ended successfully in ", time_taken, " ", units(time_taken), ".", hint, "**"), sep = "\n")

  stages <- rbind(
    s1 = "Stage 1 results: Includes raw (original) and preprocessed (filtered,normalized, and imputed) data tables",
    s2 = paste(
      "Stage 2 results: Feature selection & evaluation results for each method.",
      "The following files and folders are generated for each method::",
      "A) *selected.features.final.txt file includes final table of selected features;",
      "B) Figures subfolder: includes Manhattan plots, boxplots, HCA heatmap, and other figures, and",
      "C) Tables sub-folder: includes data files with feature selection results for all features,",
      "PCA (and PLS) scores and loadings, HCA clusters, k-fold CV results, and other tables.."
    )
  )
  setwd(output_dir)
  write.table(stages, file = "ReadMe.txt", sep = "\t", row.names = FALSE)
}
