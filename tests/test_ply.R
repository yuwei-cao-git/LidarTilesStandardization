#!/usr/bin/env Rscript
# Byte-level tests for binary little-endian XYZ float32 PLY (base R only).
arg_file <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (!length(arg_file)) stop("Run test with Rscript tests/test_ply.R")
repo <- normalizePath(file.path(dirname(sub("^--file=", "", arg_file[[1]])), ".."))
source(file.path(repo, "local", "ply.R"), local = TRUE)

data <- data.frame(X = c(100, 102.5, 105), Y = c(600, 601, 605), Z = c(10, 14, 12),
                   Intensity = c(50L, 100L, 120L))
path <- tempfile(fileext = ".ply")
report <- write_xyz_ply(data, path, xy_origin = "file", normalization = "none")
stopifnot(report$vertex_count == 3L, report$dtype == "float32",
          report$z_method == "ply_z_min", file.exists(path))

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
payload <- readBin(con, numeric(), n = 9, size = 4L, endian = "little")
close(con)
stopifnot(length(payload) == 9L,
          isTRUE(all.equal(payload, c(0,0,0, 2.5,1,4, 5,5,2), tolerance = 1e-6)))

# Simulated second tile sharing collection XY origin: relative separation kept.
path2 <- tempfile(fileext = ".ply")
report2 <- write_xyz_ply(data.frame(X = c(110), Y = c(620), Z = c(20)), path2,
                         xy_origin = "collection", origin_x = 100,
                         origin_y = 600, normalization = "none")
stopifnot(report2$x_origin == 100, report2$y_origin == 600)
con <- file(path2, "rb")
repeat { if (identical(readLines(con, 1L, warn = FALSE), "end_header")) break }
stopifnot(identical(readBin(con, numeric(), n = 3L, size = 4L, endian = "little"),
                    c(10,20,0)))
close(con)
stopifnot(inherits(try(write_xyz_ply(data, path), silent = TRUE), "try-error"))
stopifnot(inherits(try(write_xyz_ply(data, tempfile(fileext = ".ply"),
                                      xy_origin = "collection"), silent = TRUE), "try-error"))
unlink(c(path, path2))
cat("PLY tests passed (float32, XYZ only, XY origins, Z-min).\n")
