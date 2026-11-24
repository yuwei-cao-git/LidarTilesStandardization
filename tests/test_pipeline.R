#!/usr/bin/env Rscript
# Integration test: requires lidR, RCSF and the bundled lidR sample dataset.
arg_file <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (!length(arg_file)) stop("Run with Rscript tests/test_pipeline.R")
repo <- normalizePath(file.path(dirname(sub("^--file=", "", arg_file[[1]])), ".."))
source(file.path(repo, "local", "processing.R"), local = TRUE)
if (!requireNamespace("lidR", quietly = TRUE) || !requireNamespace("RCSF", quietly = TRUE)) {
  stop("Integration test requires lidR and RCSF: Rscript install_packages.R")
}
file <- system.file("extdata", "Topography.laz", package = "lidR")
if (!nzchar(file)) stop("Cannot find lidR Topography.laz example for integration test.")
las <- lidR::readLAS(file)
if (is.null(las) || nrow(las@data) == 0L) stop("Invalid test LAS sample.")

# Classification-only run checks that CSF produces class 2 and does not change Z.
classified <- process_las(las, sor = FALSE, ground_classify = TRUE, normalize = "none")
stopifnot(classified$report$ground_classification$enabled,
          classified$report$ground_classification$ground_points > 0L,
          isTRUE(all.equal(las@data$Z, classified$las@data$Z)))

# Full pipeline (SOR quantile -> remove class 18 -> CSF -> IDW normalization).
normalized <- process_las(las, sor = TRUE, sor_k = 20L, sor_m = 0.9995,
                          normalize = "ground", max_sor_removed = 0.5)
stopifnot(normalized$report$sor$quantile,
          identical(normalized$report$normalization$algorithm, "lidR::knnidw(k=10,p=2)"),
          normalized$report$normalization$applied,
          normalized$report$ground_classification$ground_points >= 10L,
          all(is.finite(normalized$las@data$Z)),
          !any(normalized$las@data$Classification == 18L, na.rm = TRUE))
cat("lidR CSF + KNN-IDW pipeline integration test passed.\n")
