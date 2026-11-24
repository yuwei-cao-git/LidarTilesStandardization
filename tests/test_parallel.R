#!/usr/bin/env Rscript
# Tests PSOCK scheduler/subprocess capture without requiring lidar packages.
arg_file <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (!length(arg_file)) stop("Run test with Rscript tests/test_parallel.R")
repo <- normalizePath(file.path(dirname(sub("^--file=", "", arg_file[[1]])), ".."))
source(file.path(repo, "local", "parallel.R"), local = TRUE)
root <- tempfile(pattern = "test_parallel_")
dir.create(root)
standardized <- file.path(root, "standardized")
dir.create(standardized)
script <- file.path(root, "mock_worker.R")
writeLines(c(
  'args <- commandArgs(trailingOnly = TRUE)',
  'extract <- function(flag) args[[which(args == flag)[[1]] + 1L]]',
  'input <- extract("--dataset-path")',
  'out <- extract("--output-dir")',
  'stem <- sub("\\\\.la[sz]$", "", basename(input))',
  'file.create(file.path(out, paste0(stem, ".laz")))',
  'file.create(file.path(out, paste0(stem, ".json")))',
  'if ("--export-ply" %in% args) file.create(file.path(out, paste0(stem, ".ply")))',
  'cat("mock processed", input, "\\n")'
), script)
config <- list(root_output = root, standardized_dir = standardized,
               script_path = script, rscript_path = file.path(R.home("bin"), "Rscript"),
               min_density = 10L, sor = FALSE, sor_k = 20L,
               sor_m = 0.9995, ground_classify = TRUE,
               max_sor_removed = .5,
               normalize = "none", overwrite = FALSE,
               removeable_attributes = character(0), export_ply = TRUE,
               ply_xy_origin = "collection", origin_x = 1000, origin_y = 2000)
files <- c(file.path(root, "one.las"), file.path(root, "two.laz"))
ans <- process_collection_parallel(files, config, workers = 2L, continue_on_error = FALSE)
stopifnot(length(ans) == 2L, all(vapply(ans, function(x) isTRUE(x$success), logical(1))),
          all(file.exists(vapply(ans, function(x) x$ply, character(1)))))
unlink(root, recursive = TRUE)
cat("Parallel subprocess scheduling tests passed.\n")
