# Install required CRAN packages for SASHIMI Web V2
pkgs <- c("spatstat", "spdep", "ape", "dplyr", "survival", "jsonlite")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  install.packages(missing, repos = "https://cloud.r-project.org")
} else {
  message("All required R packages are already installed.")
}
