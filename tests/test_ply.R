#!/usr/bin/env Rscript
# Byte-level binary little-endian XYZ float32 PLY tests (base R only).
arg_file <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (!length(arg_file)) stop("Run with Rscript tests/test_ply.R")
repo <- normalizePath(file.path(dirname(sub("^--file=", "", arg_file[[1]])), ".."))
source(file.path(repo, "local", "ply.R"), local = TRUE)

# Centre of bounding box: X=102.5, Y=602.5; Z preserved (including negatives).
data <- data.frame(X = c(100, 102.5, 105), Y = c(600, 601, 605),
                   Z = c(-20, 14, 12), Intensity = c(50L, 100L, 120L))
path <- tempfile(fileext = ".ply")
report <- write_xyz_ply(data, path, xy_origin = "file", normalization = "ground")
stopifnot(report$vertex_count == 3L, report$dtype == "float32",
          report$z_method == "ground_knnidw", report$z_shift == 0,
          report$x_origin == 102.5, report$y_origin == 602.5,
          report$negative_z_points == 1L, file.exists(path))

con <- file(path, "rb")
header <- character(0)
repeat {
  ln <- readLines(con, n = 1L, warn = FALSE)
  if (!length(ln)) stop("Missing PLY header terminator.")
  header <- c(header, ln)
  if (identical(ln, "end_header")) break
}
stopifnot(identical(header[1], "ply"),
          "format binary_little_endian 1.0" %in% header,
          "element vertex 3" %in% header,
          identical(grep("^property ", header, value = TRUE),
                    c("property float x", "property float y", "property float z")))
payload <- readBin(con, numeric(), n = 9L, size = 4L, endian = "little")
close(con)
stopifnot(length(payload) == 9L,
          isTRUE(all.equal(payload, c(-2.5,-2.5,-20, 0,-1.5,14, 2.5,2.5,12), tolerance = 1e-6)))

# Collection: one shared XY centre, so relative separation is preserved.
path2 <- tempfile(fileext = ".ply")
report2 <- write_xyz_ply(data.frame(X = 110, Y = 620, Z = -2), path2,
                         xy_origin = "collection", origin_x = 105,
                         origin_y = 610, normalization = "none")
stopifnot(report2$x_origin == 105, report2$y_origin == 610,
          report2$z_method == "unchanged")
con <- file(path2, "rb")
repeat {
  line <- readLines(con, 1L, warn = FALSE)
  if (!length(line)) stop("Missing PLY header")
  if (identical(line, "end_header")) break
}
stopifnot(identical(readBin(con, numeric(), n = 3L, size = 4L, endian = "little"),
                    c(5, 10, -2)))
close(con)
stopifnot(inherits(try(write_xyz_ply(data, path), silent = TRUE), "try-error"))
stopifnot(inherits(try(write_xyz_ply(data, tempfile(fileext = ".ply"),
                                      xy_origin = "collection"), silent = TRUE), "try-error"))
unlink(c(path, path2))
cat("PLY tests passed (float32, XYZ only, centred XY, unchanged Z).\n")
