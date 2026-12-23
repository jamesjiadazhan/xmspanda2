# Helper functions of server.R
# The full app and the lite app have the same copy of this file.

# ---- Checks of the inputs ----

# TRUE for the text "TRUE" (the select boxes return text), FALSE for any other text
as_flag <- function(value) {
  if (value == "TRUE") TRUE else FALSE
}

# The value of an input, or the default if the input is empty
value_or_default <- function(value, default) {
  if (shiny::isTruthy(value)) value else default
}

# The value of a numeric input. Stops with a message if the input is empty
required_number <- function(value, label) {
  if (is.na(value)) {
    stop(paste0("Please enter the correct value for '", label, "'."))
  }
  value
}

# Close the old alert and, if there is a message, show a new one.
# Returns TRUE if the input is fine (no message), otherwise FALSE
show_alert <- function(session, alert_id, message = NULL, close_id = alert_id) {
  closeAlert(session, close_id)
  if (is.null(message)) {
    return(TRUE)
  }
  createAlert(session, "alert", alert_id, title = "Argument Input Error", content = message, append = TRUE)
  FALSE
}

# Check that a numeric input is not empty and, if min and max are given, that it is inside this range.
# The ID of the alert is "<input id>Alert". Returns TRUE if the input is fine, otherwise FALSE
check_number <- function(session, input, id, label, min = NULL, max = NULL, close_id = paste0(id, "Alert")) {
  value <- input[[id]]
  message <- NULL
  if (is.na(value)) {
    message <- paste0("'", label, "' argument can't be empty.")
  } else if (!is.null(min) && (value < min | value > max)) {
    message <- paste0("'", label, "' argument should be not smaller than ", min, " or larger than ", max, ".")
  }
  show_alert(session, paste0(id, "Alert"), message, close_id)
}

# ---- Uploaded files ----

# Is the uploaded file a csv file or a tab-delimited text file?
is_text_file <- function(file) {
  file$type == "text/csv" || file$type == "text/plain"
}

# Stop with a message in the app if the data file is missing or has the wrong format
validate_data_file <- function(file) {
  shiny::validate(
    need(file, "No data file was provided. Please upload your data file."),
    need(is_text_file(file), "The format of data file is not correct. Please upload the file with correct format.")
  )
}

# Read an uploaded file: tab-delimited text or csv. Returns NULL for other file types
read_uploaded_file <- function(file) {
  if (file$type == "text/plain") {
    read.delim(file$datapath, header = TRUE, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
  } else if (file$type == "text/csv") {
    read.csv(file$datapath, header = TRUE, sep = ",", stringsAsFactors = FALSE, check.names = FALSE)
  } else {
    NULL
  }
}

# ---- Output folders and downloads ----

# Name of an output folder: prefix + current date and time (without "-", ":" and spaces)
dated_folder <- function(prefix) {
  paste0(prefix, gsub("[-: ]", "", Sys.time()))
}

# Go to the output folder and pack all files into <folder name>.zip
zip_results <- function(folder) {
  setwd(folder)
  zip(zipfile = paste0(basename(folder), ".zip"), files = ".")
}

# Download handler for the zip file made by zip_results().
# get_folder is the reactive that returns the output folder
download_zip <- function(get_folder) {
  force(get_folder)
  downloadHandler(
    filename = function() {
      paste0(basename(get_folder()), ".zip")
    },
    content = function(file) {
      file.copy(paste0(get_folder(), "/", basename(get_folder()), ".zip"), file)
    },
    contentType = "application/zip"
  )
}

# Path of the PDF files in the output folder
find_result_pdf <- function(folder) {
  pdf_files <- list.files(folder, ".pdf", recursive = FALSE, full.names = FALSE)
  pdf_path <- normalizePath(file.path(folder, pdf_files))
  print(paste("file exists:", file.exists(pdf_path)))
  list(src = pdf_path)
}

# ---- Tables ----

# HTML link to a page of the KEGG website, shown as the ID of the pathway or module
kegg_link <- function(id, query, page = "show_pathway") {
  paste0("<a target='_blank' href='https://www.genome.jp/kegg-bin/", page, "?", query, "'>", id, "</a>")
}

# Choices for the number of rows per page. Tables with more than 1000 rows can also be shown completely
page_lengths <- function(n_rows) {
  c(5, 10, 50, 100, 500, 1000, if (n_rows > 1000) n_rows)
}

# Read one of the example files of the help page
read_example <- function(filename) {
  read.delim(file.path("example_data", filename),
    sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE
  )
}

# First 5 rows and 6 columns of an example feature table. The seventh column is named "..."
shorten_feature_table <- function(feature_table) {
  feature_table <- feature_table[1:5, 1:7]
  colnames(feature_table) <- c(colnames(feature_table)[1:6], "...")
  feature_table
}

# First 8 rows of each of two groups. group_column holds the group of each row
first_rows_of_groups <- function(data, group_column, group1, group2) {
  rbind(head(data[group_column == group1, ], 8), head(data[group_column == group2, ], 8))
}
