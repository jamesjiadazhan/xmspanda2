# Start-up message and access to the data of a model fit

# Data used to fit a model: the argument `data`, or if it is NULL, the data in the call of the model.
# complain = TRUE gives a warning in the second case.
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

# Message with the version when the package is attached with library()
.onAttach <-
  function(libname, pkgname) {
    packageStartupMessage("xmspanda2 v", utils::packageVersion(pkgname), " successfully loaded.")
  }
