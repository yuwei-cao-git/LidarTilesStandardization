# XYZ-only binary PLY export for 3DTrees local extension.
# Vertex payload is 3 interleaved IEEE-754 32-bit floats per point, little-endian.
# No RGB, normals, classification, faces, or LAS-specific attributes are written.

write_xyz_ply <- function(las, path, xy_origin = "file", origin_x = NA_real_,
                          origin_y = NA_real_, normalization = "none",
                          overwrite = FALSE, chunk_size = 100000L) {
  # Accept a plain data.frame as well, so byte-level tests do not require lidR.
  points <- if (inherits(las, "LAS")) las@data else if (is.data.frame(las)) las else NULL
  if (is.null(points) || nrow(points) < 1L) {
    stop("PLY export requires a nonempty lidR LAS object or XYZ data.frame.")
  }
  if (!xy_origin %in% c("file", "collection")) {
    stop("PLY xy_origin must be 'file' or 'collection'.")
  }
  if (!normalization %in% c("none", "ground", "z-min")) {
    stop("PLY normalization must be 'none', 'ground', or 'z-min'.")
  }
  if (file.exists(path) && !overwrite) stop("PLY file already exists: ", path)
  if (!is.numeric(chunk_size) || length(chunk_size) != 1L ||
      !is.finite(chunk_size) || chunk_size < 1 || chunk_size != as.integer(chunk_size)) {
    stop("chunk_size must be a positive integer.")
  }

  n <- nrow(points)
  if (!all(c("X", "Y", "Z") %in% names(points))) stop("LAS lacks XYZ coordinates.")
  min_x <- min(points$X)
  min_y <- min(points$Y)
  min_z <- min(points$Z)
  if (!all(is.finite(c(min_x, min_y, min_z))) ||
      !all(is.finite(c(max(points$X), max(points$Y), max(points$Z))))) {
    stop("PLY export requires finite XYZ coordinates.")
  }
  if (xy_origin == "file") {
    origin_x <- min_x
    origin_y <- min_y
  } else {
    if (length(origin_x) != 1L || length(origin_y) != 1L ||
        !is.finite(origin_x) || !is.finite(origin_y)) {
      stop("Collection XY origin requires finite origin_x and origin_y.")
    }
    if (min_x < origin_x - 1e-6 || min_y < origin_y - 1e-6) {
      warning("Some standardized coordinates precede the collection XY origin; ",
              "this can happen if upstream CRS repair changes tile coordinates.")
    }
  }

  # When LAS normalization was already performed, preserve the normalized Z.
  # Otherwise shift Z so the minimum is zero for PLY only (NOT a DTM).
  ply_z_shift <- if (normalization == "none") min_z else 0
  z_method <- if (normalization == "none") "ply_z_min" else if (normalization == "ground") {
    "ground_tin"
  } else "z_min"
  header <- paste0(
    "ply\n",
    "format binary_little_endian 1.0\n",
    "comment 3DTrees XYZ export; coordinates are translated/normalized\n",
    "element vertex ", n, "\n",
    "property float x\n",
    "property float y\n",
    "property float z\n",
    "end_header\n"
  )
  header_raw <- charToRaw(header)
  parent_dir <- dirname(path)
  dir.create(parent_dir, recursive = TRUE, showWarnings = FALSE)
  temp <- tempfile(pattern = ".tmp_xyz_", tmpdir = parent_dir, fileext = ".ply")
  con <- file(temp, open = "wb")
  con_open <- TRUE
  on.exit({
    if (con_open) try(close(con), silent = TRUE)
    if (file.exists(temp)) unlink(temp)
  }, add = TRUE)
  writeBin(header_raw, con)

  for (start in seq.int(1L, n, by = as.integer(chunk_size))) {
    stop_at <- min(n, start + as.integer(chunk_size) - 1L)
    inds <- start:stop_at
    block <- cbind(
      as.numeric(points$X[inds]) - origin_x,
      as.numeric(points$Y[inds]) - origin_y,
      as.numeric(points$Z[inds]) - ply_z_shift
    )
    if (any(!is.finite(block)) || any(abs(block) > 3.402823466e38)) {
      stop("PLY XYZ contains non-finite values or exceeds float32 range.")
    }
    # R matrices are column-major; transposing gives interleaved XYZ triples.
    writeBin(as.double(t(block)), con, size = 4L, endian = "little")
  }
  close(con)
  con_open <- FALSE
  expected_bytes <- as.numeric(length(header_raw)) + as.numeric(n) * 12
  actual_bytes <- file.info(temp)$size
  if (!isTRUE(all.equal(actual_bytes, expected_bytes, tolerance = 0))) {
    stop("Unexpected PLY size: expected ", expected_bytes, " bytes, got ", actual_bytes, ".")
  }
  if (file.exists(path)) unlink(path)
  if (!file.rename(temp, path)) stop("Failed to commit PLY: ", path)
  list(
    enabled = TRUE,
    file = basename(path),
    format = "binary_little_endian",
    vertex_count = as.integer(n),
    vertex_properties = c("x", "y", "z"),
    dtype = "float32",  # binary PLY 'float' maps to numpy.float32
    point_stride_bytes = 12L,
    xy_origin = xy_origin,
    x_origin = as.numeric(origin_x),
    y_origin = as.numeric(origin_y),
    z_method = z_method,
    z_shift = as.numeric(ply_z_shift),
    warning = if (z_method == "ply_z_min") {
      "Z was minimum-shifted only for PLY; this is not height above terrain."
    } else NULL
  )
}
