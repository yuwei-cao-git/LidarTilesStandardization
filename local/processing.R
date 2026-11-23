# Additional point-cloud processing for the original 3dtrees-pc-standard tool.
# Authors of this extension should be credited separately from the upstream project.

# Statistical Outlier Removal: mean distance to k distinct nearest neighbours.
# This pure function is unit-testable without constructing a LAS object.
sor_keep_mask <- function(xyz, k = 20L, sd_multiplier = 2) {
  xyz <- as.matrix(xyz)
  if (!is.numeric(xyz) || ncol(xyz) != 3L || any(!is.finite(xyz))) {
    stop("SOR requires a finite numeric N x 3 XYZ matrix.")
  }
  n <- nrow(xyz)
  if (length(k) != 1L || is.na(k) || k != as.integer(k) || k < 1L || k >= n) {
    stop(sprintf("SOR k must be an integer between 1 and n_points-1 (n=%d).", n))
  }
  if (length(sd_multiplier) != 1L || !is.finite(sd_multiplier) || sd_multiplier < 0) {
    stop("SOR standard-deviation multiplier must be finite and non-negative.")
  }
  distances <- dbscan::kNN(xyz, k = as.integer(k), search = "kdtree")$dist
  if (is.null(dim(distances))) distances <- matrix(distances, ncol = as.integer(k))
  mean_distances <- rowMeans(distances)
  mu <- mean(mean_distances)
  sigma <- stats::sd(mean_distances)
  cutoff <- mu + sd_multiplier * sigma
  keep <- mean_distances <= cutoff
  attr(keep, "details") <- list(
    neighbours = as.integer(k),
    std_multiplier = as.numeric(sd_multiplier),
    mean_neighbour_distance = as.numeric(mu),
    sd_neighbour_distance = as.numeric(sigma),
    threshold = as.numeric(cutoff),
    points_removed = as.integer(sum(!keep)),
    points_kept = as.integer(sum(keep))
  )
  keep
}

# Minimum Z shifting is NOT terrain normalization. This function is intentionally
# separate from lidR's ground-based normalization.
shift_z_to_zero <- function(z) {
  if (!is.numeric(z) || length(z) == 0L || any(!is.finite(z))) {
    stop("Z values must be non-empty, numeric and finite.")
  }
  z - min(z)
}

process_las <- function(las, sor = FALSE, sor_k = 20L,
                        sor_sd_multiplier = 2, normalize = "none",
                        max_sor_removed = 0.5) {
  if (!inherits(las, "LAS") || nrow(las@data) == 0L) {
    stop("Input must be a nonempty lidR LAS object.")
  }
  if (!normalize %in% c("none", "ground", "z-min")) {
    stop("Normalization must be 'none', 'ground', or 'z-min'.")
  }
  if (!is.finite(max_sor_removed) || max_sor_removed < 0 || max_sor_removed >= 1) {
    stop("max_sor_removed must be in [0,1).")
  }
  before_n <- nrow(las@data)
  before_z <- range(las@data$Z)
  details <- list(enabled = isTRUE(sor), points_removed = 0L)

  if (isTRUE(sor)) {
    xyz <- as.matrix(las@data[, c("X", "Y", "Z"), with = FALSE])
    mask <- sor_keep_mask(xyz, sor_k, sor_sd_multiplier)
    details <- c(list(enabled = TRUE), attr(mask, "details"))
    fraction_removed <- sum(!mask) / length(mask)
    if (fraction_removed > max_sor_removed) {
      stop(sprintf("SOR would remove %.1f%% of points; exceeds --max-sor-removed=%.1f%%. No filtered output written.",
                   100 * fraction_removed, 100 * max_sor_removed))
    }
    if (sum(mask) < 3L) stop("SOR would leave fewer than 3 points.")
    # Updating the LAS object recomputes bounding box, count, and header information.
    las@data <- las@data[as.vector(mask), ]
    las <- lidR::las_update(las)
  }

  normalized <- list(method = normalize, applied = FALSE, z_shift = NULL,
                     meaning = if (normalize == "ground") "height above TIN ground" else if (normalize == "z-min") "shift minimum Z to zero; not ground normalization" else "unchanged")
  if (normalize == "ground") {
    if (!"Classification" %in% names(las@data)) {
      stop("Ground normalization requires LAS Classification with class 2 ground points.")
    }
    ground <- which(!is.na(las@data$Classification) & las@data$Classification == 2L)
    if (length(ground) < 3L) {
      stop("Ground normalization requires at least three class-2 ground points.")
    }
    ground_xy <- as.matrix(las@data[ground, c("X", "Y"), with = FALSE])
    if (nrow(unique(as.data.frame(ground_xy))) < 3L || qr(cbind(ground_xy[, 1], ground_xy[, 2], 1))$rank < 3L) {
      stop("Ground points must have at least three noncollinear XY positions.")
    }
    # tin() is documented by lidR; the input must already be ground-classified.
    las <- lidR::normalize_height(las, lidR::tin(), use_class = 2L)
    if (is.null(las) || nrow(las@data) == 0L || any(!is.finite(las@data$Z))) {
      stop("Ground interpolation failed or produced invalid Z coordinates.")
    }
    normalized$applied <- TRUE
    normalized$ground_points <- as.integer(length(ground))
    normalized$algorithm <- "lidR::tin()"
  } else if (normalize == "z-min") {
    z_shift <- min(las@data$Z)
    las@data$Z <- shift_z_to_zero(las@data$Z)
    las <- lidR::las_update(las)
    normalized$applied <- TRUE
    normalized$z_shift <- as.numeric(z_shift)
  }
  list(las = las, report = list(
    points_before = as.integer(before_n),
    points_after = as.integer(nrow(las@data)),
    z_range_before = as.numeric(before_z),
    z_range_after = as.numeric(range(las@data$Z)),
    sor = details, normalization = normalized,
    warning = if (normalize != "none") "The output Z coordinate is no longer the original elevation. Preserve the source file for geospatial analyses requiring original heights." else NULL
  ))
}
