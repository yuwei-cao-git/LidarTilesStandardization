#!/usr/bin/env Rscript
# Unit tests for the new non-Docker point processing functions.
# Run: Rscript tests/test_processing.R  (requires dbscan)
source(file.path("local", "processing.R"))
if (!requireNamespace("dbscan", quietly = TRUE)) stop("Install dbscan first")
set.seed(42)
near <- matrix(stats::rnorm(600, sd = 0.2), ncol = 3)
xyz <- rbind(near, c(150, 150, 150))
mask <- sor_keep_mask(xyz, k = 10, sd_multiplier = 2)
stopifnot(length(mask) == nrow(xyz), !mask[[nrow(xyz)]], sum(mask[seq_len(nrow(xyz)-1L)]) > 180)
stopifnot(identical(shift_z_to_zero(c(100, 103, 105)), c(0, 3, 5)))
stopifnot(inherits(try(sor_keep_mask(xyz, k = nrow(xyz)), silent = TRUE), "try-error"))
stopifnot(inherits(try(shift_z_to_zero(c(NA_real_, 2)), silent = TRUE), "try-error"))
cat("All point processing unit tests passed.\n")
