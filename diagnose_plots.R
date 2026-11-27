#!/usr/bin/env Rscript
# Inspect cropped LAS/LAZ plots without running SOR or ground classification.
# Usage: Rscript diagnose_plots.R RAW_DIR [SUB_DIR] [--max N]
argv <- commandArgs(trailingOnly = TRUE)
if (!length(argv) || any(argv %in% c("-h", "--help"))) {
  cat("Usage: Rscript diagnose_plots.R RAW_DIR [SUB_DIR] [--max N]\n")
  quit(save = "no", status = if (length(argv)) 0L else 1L)
}
limit <- Inf
if ("--max" %in% argv) {
  j <- match("--max", argv)
  if (j == length(argv)) stop("--max needs a positive integer")
  limit <- as.integer(argv[[j + 1L]])
  if (is.na(limit) || limit <= 0) stop("--max needs a positive integer")
  argv <- argv[-c(j, j + 1L)]
}
if (!length(argv) || length(argv) > 2L) stop("Expected one or two directory paths.")
if (!all(dir.exists(argv))) stop("One or more input directories do not exist.")
suppressPackageStartupMessages(library(lidR))

inspect_file <- function(filepath, folder) {
  dat <- lidR::readLAS(filepath)
  if (is.null(dat) || nrow(dat@data) == 0L) stop("Empty/unreadable point cloud")
  hdr <- lidR::readLASheader(filepath)
  b0 <- sf::st_bbox(hdr)
  b1 <- sf::st_bbox(dat)
  d <- dat@data
  n <- nrow(d)
  z <- as.numeric(d$Z)
  if (any(!is.finite(z))) stop("Non-finite Z")
  sample_idx <- if (n > 50000L) {
    set.seed(42L)
    sample.int(n, 50000L)
  } else seq_len(n)
  xy <- as.matrix(d[sample_idx, c("X", "Y"), with = FALSE])
  xyz <- as.data.frame(d[sample_idx, c("X", "Y", "Z"), with = FALSE])
  n_unique_xy <- nrow(unique(as.data.frame(xy)))
  n_unique_xyz <- nrow(unique(xyz))
  hull_vertices <- if (n_unique_xy < 3) {
    n_unique_xy
  } else tryCatch(length(grDevices::chull(xy[, 1], xy[, 2])),
                  error = function(e) NA_integer_)
  classvec <- d$Classification
  cvals <- if (is.null(classvec)) integer(0) else as.integer(classvec)
  # header bbox can differ slightly due coordinate quantization;
  # >1 cm difference is worth inspecting for a cropped LAS/LAZ.
  bbox_error <- max(abs(as.numeric(b0[c("xmin", "ymin", "xmax", "ymax")]) -
                        as.numeric(b1[c("xmin", "ymin", "xmax", "ymax")])))
  data.frame(directory = basename(folder), file = basename(filepath),
             status = "OK", points = n,
             z_min = min(z), z_max = max(z), z_negative = sum(z < 0),
             z_above_2 = sum(z > 2),
             ground_class_2 = sum(cvals == 2L, na.rm = TRUE),
             noise_class_18 = sum(cvals == 18L, na.rm = TRUE),
             unique_xy_sample = n_unique_xy,
             unique_xyz_sample = n_unique_xyz,
             checked_sample = length(sample_idx),
             hull_vertices_sample = hull_vertices,
             header_bbox_error_m = bbox_error,
             error = "", stringsAsFactors = FALSE)
}
for (folder in argv) {
  files <- sort(list.files(folder, full.names = TRUE,
                           pattern = "\\.la[sz]$", ignore.case = TRUE))
  if (is.finite(limit)) files <- head(files, limit)
  cat("Inspecting ", length(files), " files in ", folder, "\n", sep = "")
  results <- lapply(files, function(filepath) {
    tryCatch(inspect_file(filepath, folder), error = function(e) {
      data.frame(directory = basename(folder), file = basename(filepath),
                 status = "FAILED", points = NA_integer_, z_min = NA_real_,
                 z_max = NA_real_, z_negative = NA_integer_, z_above_2 = NA_integer_,
                 ground_class_2 = NA_integer_, noise_class_18 = NA_integer_,
                 unique_xy_sample = NA_integer_, unique_xyz_sample = NA_integer_,
                 checked_sample = NA_integer_, hull_vertices_sample = NA_integer_,
                 header_bbox_error_m = NA_real_, error = conditionMessage(e),
                 stringsAsFactors = FALSE)
    })
  })
  if (!length(results)) next
  out <- do.call(rbind, results)
  output_path <- file.path(getwd(), paste0(basename(folder), "_diagnostics.csv"))
  utils::write.csv(out, output_path, row.names = FALSE, na = "")
  cat("  Wrote: ", output_path, "\n", sep = "")
  suspects <- out$status != "OK" | (!is.na(out$hull_vertices_sample) & out$hull_vertices_sample < 3L) |
    (!is.na(out$header_bbox_error_m) & out$header_bbox_error_m > 0.01)
  cat("  Suspect/read-error plots: ", sum(suspects), "\n", sep = "")
  if (any(suspects)) print(out[suspects, c("file", "status", "hull_vertices_sample", "header_bbox_error_m", "error")], row.names = FALSE)
}
