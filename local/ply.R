# XYZ-only binary little-endian PLY output (3 x float32 per point).
# XY subtracts file-centre or shared collection-centre; Z is never shifted here.
# LAS normalized Z is preserved, including negative values for quality control.

write_xyz_ply <- function(las, path, xy_origin = "file", origin_x = NA_real_,
                          origin_y = NA_real_, normalization = "none",
                          overwrite = FALSE, chunk_size = 100000L,
                          input_pre_normalized = FALSE) {
  points <- if (inherits(las, "LAS")) las@data else if (is.data.frame(las)) las else NULL
  if (is.null(points) || nrow(points) < 1L) {
    stop("PLY export requires a nonempty LAS or XYZ data.frame.")
  }
  if (!all(c("X", "Y", "Z") %in% names(points))) stop("PLY requires X, Y and Z.")
  if (!xy_origin %in% c("file", "collection")) {
    stop("PLY xy_origin must be 'file' or 'collection'.")
  }
  if (!normalization %in% c("none", "ground")) {
    stop("PLY normalization must be 'none' or 'ground'.")
  }
  if (file.exists(path) && !overwrite) stop("PLY exists (use --overwrite): ", path)
  if (length(chunk_size) != 1L || !is.numeric(chunk_size) || !is.finite(chunk_size) ||
      chunk_size < 1L || chunk_size != as.integer(chunk_size)) {
    stop("chunk_size must be a positive integer.")
  }

  n <- nrow(points)
  extents <- c(min(points$X), max(points$X), min(points$Y), max(points$Y),
               min(points$Z), max(points$Z))
  if (!all(is.finite(extents))) {
    stop("PLY export requires finite XYZ coordinates.")
  }
  if (xy_origin == "file") {
    # Use the midpoint of the XY bounding box (not mean point position).
    # Use a numerically stable calculation for large map coordinates.
    origin_x <- extents[[1]] + (extents[[2]] - extents[[1]]) / 2
    origin_y <- extents[[3]] + (extents[[4]] - extents[[3]]) / 2
  } else if (length(origin_x) != 1L || length(origin_y) != 1L ||
             !is.finite(origin_x) || !is.finite(origin_y)) {
    stop("Collection XY centre requires finite origin_x and origin_y.")
  }

  header <- paste0(
    "ply\n",
    "format binary_little_endian 1.0\n",
    "comment 3DTrees XYZ export: XY centre-shifted, Z preserved\n",
    "element vertex ", n, "\n",
    "property float x\n",
    "property float y\n",
    "property float z\n",
    "end_header\n"
  )
  header_raw <- charToRaw(header)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  temp <- tempfile(pattern = ".tmp_xyz_", tmpdir = dirname(path), fileext = ".ply")
  con <- file(temp, open = "wb")
  con_open <- TRUE
  on.exit({
    if (con_open) try(close(con), silent = TRUE)
    if (file.exists(temp)) unlink(temp)
  }, add = TRUE)
  writeBin(header_raw, con)

  for (start in seq.int(1L, n, by = as.integer(chunk_size))) {
    last <- min(n, start + as.integer(chunk_size) - 1L)
    ids <- start:last
    block <- cbind(as.numeric(points$X[ids]) - origin_x,
                   as.numeric(points$Y[ids]) - origin_y,
                   as.numeric(points$Z[ids]))
    if (any(!is.finite(block)) || any(abs(block) > 3.402823466e38)) {
      stop("PLY coordinates are non-finite or outside float32 range.")
    }
    # R matrices are column-major, hence transpose to interleave XYZ per vertex.
    writeBin(as.double(t(block)), con, size = 4L, endian = "little")
  }
  close(con)
  con_open <- FALSE
  expected <- as.numeric(length(header_raw)) + as.numeric(n) * 3 * 4
  actual <- file.info(temp)$size
  if (!isTRUE(all.equal(actual, expected, tolerance = 0))) {
    stop("PLY byte-count mismatch: expected ", expected, ", got ", actual)
  }
  if (file.exists(path)) unlink(path)
  if (!file.rename(temp, path)) stop("Failed to commit PLY file: ", path)

  list(enabled = TRUE, file = basename(path), format = "binary_little_endian",
       vertex_count = as.integer(n), vertex_properties = c("x", "y", "z"),
       dtype = "float32", point_stride_bytes = 12L,
       xy_origin = xy_origin, x_origin = as.numeric(origin_x),
       y_origin = as.numeric(origin_y), xy_transform = "subtract_bounding_box_centre",
       z_method = if (input_pre_normalized) "pre_normalized_input_preserved" else if (normalization == "ground") "ground_knnidw" else "unchanged",
       z_shift = 0,
       negative_z_points = as.integer(sum(points$Z < 0)),
       warning = if (normalization == "none" && !input_pre_normalized) {
         "Z is unnormalized input Z; PLY writer does not change it. Use --normalize ground for heights above ground."
       } else NULL)
}
