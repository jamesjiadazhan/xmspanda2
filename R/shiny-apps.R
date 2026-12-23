# Shiny apps

# Start the full app
runApp.xmsPANDA <-
  function() {
    check_installed(c("shiny", "shinyjs", "shinyBS", "shinyWidgets", "shinycssloaders", "colourpicker", "DT", "plotly", "R.utils"))

    appDir <- system.file("shinyapp", package = "xmspanda2")
    if (appDir == "") {
      stop("Could not find the shinyapp directory. Try re-installing `xmspanda2`.", call. = FALSE)
    }

    shiny::runApp(appDir, display.mode = "normal")
  }

# Start the lite app
runApp.xmsPANDALite <-
  function() {
    check_installed(c("shiny", "shinyjs", "shinyBS", "shinyWidgets", "shinycssloaders", "colourpicker", "DT", "plotly", "R.utils"))

    appDir <- system.file("shinyappLite", package = "xmspanda2")
    if (appDir == "") {
      stop("Could not find the shinyappLite directory. Try re-installing `xmspanda2`.", call. = FALSE)
    }

    shiny::runApp(appDir, display.mode = "normal")
  }
