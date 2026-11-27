#!/usr/bin/env Rscript
# Base-R CLI test. Run from any working directory.
script_arg <- grep('^--file=', commandArgs(trailingOnly = FALSE), value = TRUE)
stopifnot(length(script_arg) == 1L)
test_file <- normalizePath(sub('^--file=', '', script_arg[[1]]))
repo_dir <- dirname(dirname(test_file))
source(file.path(repo_dir, 'local', 'cli.R'))

make_opts <- function(extra = character()) {
  parse_local_args(c('--dataset-path', 'example.laz', '--output-dir', 'output',
                     '--raw-plots', extra))
}
stopifnot(identical(make_opts()$min_points, 2000L))
stopifnot(identical(make_opts(c('--min-points', '0'))$min_points, 0L))
stopifnot(identical(make_opts(c('--min-points=3000'))$min_points, 3000L))
invalid <- try(make_opts(c('--min-points', '-1')), silent = TRUE)
stopifnot(inherits(invalid, 'try-error'))
cat('PASS: --min-points CLI parsing and validation\n')
