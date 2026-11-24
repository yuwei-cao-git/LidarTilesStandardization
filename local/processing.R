# Optional preprocessing for the upstream 3DTrees LAS/LAZ standardizer.
# Sequence: classify noise (SOR quantile) -> remove ASPRS class 18 ->
# classify ground (CSF) -> height-normalize using KNN + IDW.
# Both single-file and collection-standardize modes call this function.

validate_preprocessing_options <- function(sor_k = 20L, sor_m = 0.9995,
                                           max_sor_removed = 0.5,
                                           normalize = "none") {
  if (length(sor_k) != 1L || is.na(sor_k) || !is.numeric(sor_k) ||
      !is.finite(sor_k) || sor_k != as.integer(sor_k) || sor_k < 1L) {
    stop("--sor-k must be a positive integer.")
  }
  # quantile=TRUE means 'm' is a probability, NOT a standard-deviation multiplier.
  if (length(sor_m) != 1L || !is.numeric(sor_m) ||
      !is.finite(sor_m) || sor_m <= 0 || sor_m >= 1) {
    stop("--sor-m must be strictly between 0 and 1 (quantile threshold).")
  }
  if (length(max_sor_removed) != 1L || !is.numeric(max_sor_removed) ||
      !is.finite(max_sor_removed) || max_sor_removed < 0 || max_sor_removed >= 1) {
    stop("--max-sor-removed must be in [0, 1).")
  }
  if (length(normalize) != 1L || !normalize %in% c("none", "ground")) {
    stop("--normalize must be 'none' or 'ground'. Z-min shifting has been removed.")
  }
  invisible(TRUE)
}

count_negative_z <- function(z) {
  if (any(!is.finite(z))) stop("Coordinates contain non-finite Z values.")
  list(count = as.integer(sum(z < 0)),
       fraction = as.numeric(mean(z < 0)),
       minimum = as.numeric(min(z)),
       maximum = as.numeric(max(z)))
}

process_las <- function(las, sor = FALSE, sor_k = 20L, sor_m = 0.9995,
                        ground_classify = FALSE, normalize = "none",
                        max_sor_removed = 0.5) {
  validate_preprocessing_options(sor_k, sor_m, max_sor_removed, normalize)
  if (!inherits(las, "LAS") || nrow(las@data) == 0L) {
    stop("Input must be a nonempty lidR LAS object.")
  }
  if (any(!is.finite(as.matrix(las@data[, c("X", "Y", "Z"), with = FALSE])))) {
    stop("Input contains non-finite XYZ coordinates.")
  }

  before_n <- nrow(las@data)
  before_z <- range(las@data$Z)
  sor_details <- list(enabled = isTRUE(sor), algorithm = "lidR::sor",
                      k = as.integer(sor_k), m = as.numeric(sor_m),
                      quantile = TRUE, noise_class = 18L,
                      points_removed = 0L)

  if (isTRUE(sor)) {
    if (before_n <= as.integer(sor_k)) {
      stop(sprintf("SOR needs more than %d points (found %d).", sor_k, before_n))
    }
    # The requested SOR is quantile-based, not the older custom SD cutoff.
    # lidR assigns ASPRS class 18 to detected noise.
    las <- lidR::classify_noise(
      las, lidR::sor(k = as.integer(sor_k), m = sor_m, quantile = TRUE)
    )
    classes <- las@data$Classification
    noise <- !is.na(classes) & classes == 18L
    n_removed <- sum(noise)
    sor_details$points_removed <- as.integer(n_removed)
    sor_details$fraction_removed <- as.numeric(n_removed / before_n)
    if (n_removed / before_n > max_sor_removed) {
      stop(sprintf("SOR would remove %.2f%% of points; limit is %.2f%%.",
                   100 * n_removed / before_n, 100 * max_sor_removed))
    }
    if (before_n - n_removed < 10L) {
      stop("SOR leaves fewer than 10 points; cannot safely continue.")
    }
    if (n_removed > 0L) {
      las@data <- las@data[!noise, ]
      las <- lidR::las_update(las)
    }
  }

  # 'ground' normalization always reclassifies the ground via CSF first,
  # even if the input already contains class 2. --ground-classify can also
  # classify without changing Z (for validation workflows).
  do_ground_classify <- isTRUE(ground_classify) || normalize == "ground"
  ground_details <- list(enabled = do_ground_classify,
                         algorithm = if (do_ground_classify) "lidR::csf()" else NULL,
                         parameters = if (do_ground_classify) "lidR defaults" else NULL,
                         ground_class = 2L, ground_points = NULL)
  if (do_ground_classify) {
    if (!requireNamespace("RCSF", quietly = TRUE)) {
      stop("CSF ground classification needs R package 'RCSF'. Run Rscript install_packages.R.")
    }
    las <- lidR::classify_ground(las, lidR::csf())
    if (is.null(las) || nrow(las@data) == 0L) {
      stop("CSF classification failed or returned an empty point cloud.")
    }
    n_ground <- sum(!is.na(las@data$Classification) & las@data$Classification == 2L)
    ground_details$ground_points <- as.integer(n_ground)
    if (n_ground == 0L) stop("CSF found no ground points (class 2).")
  }

  normalized <- list(method = normalize, applied = FALSE,
                     algorithm = if (normalize == "ground") "lidR::knnidw(k=10,p=2)" else NULL,
                     k = if (normalize == "ground") 10L else NULL,
                     p = if (normalize == "ground") 2 else NULL)
  if (normalize == "ground") {
    n_ground <- sum(!is.na(las@data$Classification) & las@data$Classification == 2L)
    if (n_ground < 10L) {
      stop(sprintf("KNN-IDW with k=10 needs at least 10 class-2 ground points (found %d).", n_ground))
    }
    las <- lidR::normalize_height(
      las, lidR::knnidw(k = 10L, p = 2), use_class = 2L
    )
    if (is.null(las) || nrow(las@data) == 0L || any(!is.finite(las@data$Z))) {
      stop("KNN-IDW height normalization failed or produced non-finite Z values.")
    }
    normalized$applied <- TRUE
  }

  negative <- count_negative_z(las@data$Z)
  if (normalize == "ground" && negative$minimum < -0.5) {
    warning(sprintf("Normalized Z minimum is %.3f m (%d points below 0). Examine CSF ground classifications/IDW surface before filtering.",
                    negative$minimum, negative$count), call. = FALSE)
  }
  list(las = las, report = list(
    points_before = as.integer(before_n),
    points_after = as.integer(nrow(las@data)),
    z_range_before = as.numeric(before_z),
    z_range_after = as.numeric(range(las@data$Z)),
    sor = sor_details,
    ground_classification = ground_details,
    normalization = normalized,
    negative_heights = negative,
    warning = if (normalize == "ground") {
      "Z is height relative to the estimated ground, not original elevation. Negative heights are preserved for QC and PLY export."
    } else NULL
  ))
}
