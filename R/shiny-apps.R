# Shiny apps

# Starts the app in the given folder of the installed package
run_shiny_app <- function(folder) {
  check_installed(c(
    "shiny", "shinyjs", "shinyBS", "shinyWidgets", "shinycssloaders",
    "colourpicker", "DT", "plotly", "R.utils"
  ))

  appDir <- system.file(folder, package = "xmspanda2")
  if (appDir == "") {
    stop("Could not find the ", folder, " directory. Try re-installing `xmspanda2`.", call. = FALSE)
  }

  shiny::runApp(appDir, display.mode = "normal")
}

# Start the full app
runApp.xmsPANDA <-
  function() {
    run_shiny_app("shinyapp")
  }

# Start the lite app
runApp.xmsPANDALite <-
  function() {
    run_shiny_app("shinyappLite")
  }
