#!/usr/bin/env Rscript
# Optional integration smoke test: a small plot is SKIPPED, not a failure.
script_arg <- grep('^--file=', commandArgs(trailingOnly = FALSE), value = TRUE)
stopifnot(length(script_arg) == 1L)
test_file <- normalizePath(sub('^--file=', '', script_arg[[1]]))
repo_dir <- dirname(dirname(test_file))
if (!requireNamespace('lidR', quietly = TRUE) ||
    !requireNamespace('jsonlite', quietly = TRUE)) {
  stop('Install the extension dependencies including lidR and jsonlite first.')
}
root <- tempfile('3dtrees_min_points_')
dir.create(root)
on.exit(unlink(root, recursive = TRUE, force = TRUE), add = TRUE)
infile <- file.path(root, 'small_plot.las')
outdir <- file.path(root, 'out')
# 100 valid, non-collinear synthetic XYZ points: deliberately below 2,000.
set.seed(42)
data <- data.frame(
  X = 1000 + runif(100, 0, 10),
  Y = 2000 + runif(100, 0, 10),
  Z = 200 + runif(100, 0, 4)
)
las <- lidR::LAS(data)
lidR::writeLAS(las, infile)
rscript <- file.path(R.home('bin'), 'Rscript')
args <- c(shQuote(file.path(repo_dir, 'run_local.R')),
          '--method', 'single_file',
          '--dataset-path', shQuote(infile),
          '--output-dir', shQuote(outdir),
          '--raw-plots', '--min-points', '2000', '--normalize', 'none')
log <- suppressWarnings(system2(rscript, args = args, stdout = TRUE, stderr = TRUE))
status <- attr(log, 'status')
if (is.null(status)) status <- 0L
if (status != 0L) stop('Runner failed:\n', paste(log, collapse = '\n'))
record <- file.path(outdir, 'small_plot.skip.json')
stopifnot(file.exists(record))
info <- jsonlite::fromJSON(record)
stopifnot(identical(info$status, 'skipped'))
stopifnot(isTRUE(info$input_points == 100))
stopifnot(!file.exists(file.path(outdir, 'small_plot.laz')))
stopifnot(!file.exists(file.path(outdir, 'small_plot.ply')))
cat('PASS: 100-point plot skipped with no LAZ/PLY\n')
