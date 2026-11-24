#!/usr/bin/env Rscript
# Pure helper tests; full lidR/CSF pipeline integration is in test_pipeline.R.
arg_file <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (!length(arg_file)) stop("Run with Rscript tests/test_processing.R")
repo <- normalizePath(file.path(dirname(sub("^--file=", "", arg_file[[1]])), ".."))
source(file.path(repo, "local", "processing.R"), local = TRUE)

stopifnot(isTRUE(validate_preprocessing_options()))
stopifnot(inherits(try(validate_preprocessing_options(sor_m = 2), silent = TRUE), "try-error"))
stopifnot(inherits(try(validate_preprocessing_options(normalize = "z-min"), silent = TRUE), "try-error"))
stopifnot(inherits(try(validate_preprocessing_options(sor_k = 0), silent = TRUE), "try-error"))
stopifnot(inherits(try(validate_preprocessing_options(max_sor_removed = 1), silent = TRUE), "try-error"))
n <- count_negative_z(c(-20, -0.01, 0, 2, 10))
stopifnot(n$count == 2L, n$minimum == -20, n$maximum == 10,
          isTRUE(all.equal(n$fraction, .4)))
cat("Preprocessing helper tests passed.\n")
