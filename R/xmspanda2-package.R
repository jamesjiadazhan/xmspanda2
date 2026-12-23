# Start-up message and access to the data of a model fit

.get_data <-
  function(fit, data = NULL, complain = FALSE) {
    if (is.null(data)) {
      if (complain) {
        warning("The `data` argument is not provided. Data will be extracted from model fit.")
      }
      data <- eval(fit$call$data)
    }
    data
  }

.onAttach <-
  function(libname, pkgname) {
    packageStartupMessage("xmspanda2 v", utils::packageVersion(pkgname), " successfully loaded.")
  }
