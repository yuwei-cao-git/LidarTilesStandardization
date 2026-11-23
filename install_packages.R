#!/usr/bin/env Rscript
# Installs core CRAN dependencies; sf/lidR can require system-level dependencies.
packages <- c("lidR", "sf", "jsonlite", "logger", "data.table", "dbscan", "Rcpp")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
cat("Installed packages checked: ", paste(packages, collapse = ", "), "\n", sep = "")
