#!/usr/bin/env Rscript
# Tests for the dependency-free local CLI parser. No LiDAR packages required.
arg_file <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (!length(arg_file)) stop("Run test with Rscript tests/test_cli.R")
repo <- normalizePath(file.path(dirname(sub("^--file=", "", arg_file[[1]])), ".."))
source(file.path(repo, "local", "cli.R"), local = TRUE)

assert_error <- function(args) {
  got_error <- inherits(try(parse_local_args(args), silent = TRUE), "try-error")
  stopifnot(got_error)
}

x <- parse_local_args(c("--dataset-path", "tree.laz", "--output-dir=out"))
stopifnot(x$method == "single_file", x$collection_action == "check",
          x$normalize == "none", !x$sor, x$sor_k == 20L,
          !x$export_ply, x$workers == 1L)

y <- parse_local_args(c("--dataset_path=folder", "--output_dir", "out",
                        "--method", "collection", "--collection-action", "standardize",
                        "--sor", "--sor-k", "15", "--sor-sd-multiplier", "1.5",
                        "--normalize", "ground", "--continue-on-error",
                        "--workers", "4", "--export-ply", "--ply-xy-origin", "collection"))
stopifnot(y$sor, y$sor_k == 15L, y$sor_sd_multiplier == 1.5,
          y$normalize == "ground", y$collection_action == "standardize",
          y$continue_on_error, y$export_ply, y$workers == 4L,
          y$ply_xy_origin == "collection")

z <- parse_local_args(c("--dataset-path", "tree.las", "--output-dir", "out",
                        "--removeable-attributes", "ScanAngle", "UserData"))
stopifnot(identical(z$removeable_attributes, c("ScanAngle", "UserData")))

assert_error(character(0))
assert_error(c("--dataset-path", "tree.laz"))
assert_error(c("--dataset-path", "tree.laz", "--output-dir", "out", "--sor-k", "abc"))
assert_error(c("--dataset-path", "tree.laz", "--output-dir", "out", "--normalize", "bad"))
assert_error(c("--dataset-path", "tree.laz", "--output-dir", "out", "--unknown"))
assert_error(c("--dataset-path", "tree.laz", "--output-dir", "out", "--sor=true"))
assert_error(c("--dataset-path", "tree.laz", "--output-dir", "out", "--workers", "0"))
assert_error(c("--dataset-path", "tree.laz", "--output-dir", "out", "--ply-xy-origin", "bad"))

cat("Local CLI parser tests passed.\n")
