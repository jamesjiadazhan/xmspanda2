# Installs xmspanda2 and the packages it needs.
# "xmspanda2" is the path to the folder of the package source.
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")

# TRUE also installs the packages for the optional methods and the Shiny apps.
# Without them, xmspanda2 tells you what to install when you choose such a method.
optional_packages <- FALSE

deps <- read.dcf("xmspanda2/DESCRIPTION", fields = c("Imports", if (optional_packages) "Suggests"))
deps <- trimws(gsub("\\(.*?\\)", "", unlist(strsplit(deps, ","))))
missing_packages <- setdiff(deps, rownames(installed.packages()))
if (length(missing_packages) > 0) BiocManager::install(missing_packages, update = FALSE)

install.packages("xmspanda2", repos = NULL, type = "source")

# library(xmspanda2)
# runApp.xmsPANDALite() # Lite version
# runApp.xmsPANDA()     # full version
