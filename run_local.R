#!/usr/bin/env Rscript
# Local, non-Docker entry point; designed to be placed in the root of the
# 3dTrees-earth/3dtrees-pc-standard repository, alongside src/ and geodata/.

local_script_dir <- function() {
  cmd <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(cmd) == 0L) stop("Run this file with Rscript run_local.R.")
  dirname(normalizePath(sub("^--file=", "", cmd[[1]]), mustWork = TRUE))
}
repo_dir <- local_script_dir()
src_dir <- file.path(repo_dir, "src")
geodata_dir <- file.path(repo_dir, "geodata")
# Parse options before loading native packages, or checking upstream files.
# This also ensures --help works without a full installation.
source(file.path(repo_dir, "local", "cli.R"), local = TRUE)
opts <- parse_local_args()

for (p in c(file.path(src_dir, "run_single.R"),
            file.path(src_dir, "run_collection.R"),
            file.path(src_dir, "helper_functions.R"),
            file.path(repo_dir, "local", "processing.R"),
            file.path(repo_dir, "local", "ply.R"),
            file.path(repo_dir, "local", "parallel.R"))) {
  if (!file.exists(p)) stop("Required file is missing: ", p)
}
required <- c("lidR", "sf", "jsonlite", "logger", "data.table")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install missing R packages: ", paste(missing, collapse = ", "))
if ((opts$normalize == "ground" || opts$ground_classify) &&
    !requireNamespace("RCSF", quietly = TRUE)) {
  stop("CSF classification requires R package RCSF. Run: Rscript install_packages.R")
}
suppressPackageStartupMessages({library(lidR); library(sf); library(logger); library(data.table)})
source(file.path(src_dir, "helper_functions.R"), local = TRUE)
source(file.path(repo_dir, "local", "processing.R"), local = TRUE)
source(file.path(repo_dir, "local", "ply.R"), local = TRUE)
source(file.path(repo_dir, "local", "parallel.R"), local = TRUE)

if (!file.exists(opts$dataset_path)) stop("Input does not exist: ", opts$dataset_path)
if (opts$method == "single_file" && dir.exists(opts$dataset_path)) stop("Single-file mode needs an LAS/LAZ file.")
if (opts$method == "collection" && !dir.exists(opts$dataset_path)) stop("Collection mode needs a folder.")
if (opts$method == "single_file" && !grepl("\\.la[sz]$", opts$dataset_path, ignore.case = TRUE)) stop("Input must be .las or .laz.")
if (opts$method == "collection" && opts$collection_action == "check" &&
    (opts$sor || opts$ground_classify || opts$normalize != "none" || opts$export_ply)) {
  stop("Collection check is read-only. Use --collection-action standardize for preprocessing and PLY export.")
}
if (opts$workers > 1L && !(opts$method == "collection" && opts$collection_action == "standardize")) {
  stop("--workers > 1 is supported only in collection standardize mode.")
}
if (opts$method == "single_file" && opts$export_ply && opts$ply_xy_origin == "collection" &&
    (is.na(opts$ply_origin_x) || is.na(opts$ply_origin_y))) {
  stop("Collection PLY XY origin needs both --ply-origin-x and --ply-origin-y.")
}
if (xor(is.na(opts$approx_lon), is.na(opts$approx_lat))) stop("Use --approx-lon and --approx-lat together.")
if (!is.na(opts$approx_lon) && (!is.finite(opts$approx_lon) || abs(opts$approx_lon) > 180)) stop("Invalid longitude.")
if (!is.na(opts$approx_lat) && (!is.finite(opts$approx_lat) || abs(opts$approx_lat) > 90)) stop("Invalid latitude.")
validate_preprocessing_options(opts$sor_k, opts$sor_m, opts$max_sor_removed, opts$normalize)
dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
output_folder <- normalizePath(opts$output_dir, mustWork = TRUE)
input_path <- normalizePath(opts$dataset_path, mustWork = TRUE)
if (opts$method == "collection" && identical(input_path, output_folder) && opts$collection_action == "standardize") {
  stop("Collection output directory must differ from the source directory.")
}

# Upstream R sources reference geodata through the Docker-only /src/geodata
# location. Change exactly that string in memory; the upstream source on disk
# remains unchanged. Also keeps the upstream Docker workflow unaffected.
run_upstream <- function(filename, target_env = parent.frame()) {
  lines <- readLines(file.path(src_dir, filename), warn = FALSE, encoding = "UTF-8")
  actual_dir <- gsub("\\\\", "/", normalizePath(geodata_dir, mustWork = TRUE))
  lines <- gsub("/src/geodata/", paste0(actual_dir, "/"), lines, fixed = TRUE)
  eval(parse(text = lines, keep.source = FALSE), envir = target_env)
  invisible(NULL)
}

args <- list(
  min_density = opts$min_density,
  removeable_attributes = opts$removeable_attributes,
  approx_lon = opts$approx_lon,
  approx_lat = opts$approx_lat,
  output_dir = output_folder
)

write_json_atomic <- function(x, path) {
  temporary <- tempfile(pattern = ".tmp_metadata_", tmpdir = dirname(path), fileext = ".json")
  on.exit(unlink(temporary), add = TRUE)
  jsonlite::write_json(x, temporary, pretty = TRUE, auto_unbox = TRUE, na = "null", null = "null")
  if (file.exists(path)) unlink(path)
  if (!file.rename(temporary, path)) stop("Could not commit JSON metadata: ", path)
}

# Ensure WGS84 hull describes the post-SOR XY extent, not just the original.
refresh_wgs84_hull <- function(las, hull_path) {
  if (!file.exists(hull_path)) return(invisible(FALSE))
  xy <- as.matrix(las@data[, c("X", "Y"), with = FALSE])
  if (nrow(xy) < 3L) stop("Cannot construct hull with fewer than three points.")
  indices <- chull(xy)
  if (length(indices) < 3L) stop("Cannot construct hull from collinear XY points.")
  ring <- rbind(xy[indices, , drop = FALSE], xy[indices[[1]], , drop = FALSE])
  hull <- sf::st_sf(geometry = sf::st_sfc(sf::st_polygon(list(ring)), crs = sf::st_crs(las)))
  hull <- sf::st_transform(hull, 4326)
  temp <- tempfile(pattern = ".tmp_hull_", tmpdir = dirname(hull_path), fileext = ".geojson")
  on.exit(unlink(temp), add = TRUE)
  suppressWarnings(sf::st_write(hull, temp, quiet = TRUE, delete_dsn = TRUE))
  if (file.exists(hull_path)) unlink(hull_path)
  if (!file.rename(temp, hull_path)) stop("Could not commit updated hull GeoJSON.")
  invisible(TRUE)
}

process_one <- function(filepath) {
  oldwd <- getwd()
  on.exit(setwd(oldwd), add = TRUE)
  f <- filepath
  fname <- sub("\\.la[sz]$", "", basename(filepath), ignore.case = TRUE)
  dest_dir <- if (opts$method == "collection") file.path(output_folder, "standardized") else output_folder
  dir.create(dest_dir, recursive = TRUE, showWarnings = FALSE)
  output_folder <- normalizePath(dest_dir, mustWork = TRUE)
  target <- file.path(output_folder, paste0(fname, ".laz"))
  metapath <- file.path(output_folder, paste0(fname, ".json"))
  if (normalizePath(filepath, mustWork = TRUE) == normalizePath(target, mustWork = FALSE)) {
    stop("Refusing to overwrite the input file: ", filepath)
  }
  plypath <- file.path(output_folder, paste0(fname, ".ply"))
  if (!opts$overwrite && opts$export_ply && file.exists(plypath)) {
    stop("PLY output already exists (use --overwrite): ", plypath)
  }
  if (!opts$overwrite && (file.exists(target) || file.exists(metapath))) {
    stop("Output exists (use --overwrite to replace): ", target)
  }
  if (!opts$overwrite && file.exists(file.path(output_folder, paste0(fname, ".log.jsonl")))) {
    stop("Log already exists; use --overwrite to replace.")
  }

  # Original single-file validation/standardization, including CRS/extra-bytes.
  run_upstream("run_single.R", target_env = environment())
  if (!file.exists(target)) stop("The upstream standardizer did not produce: ", target)
  if (opts$sor || opts$ground_classify || opts$normalize != "none") {
    las <- lidR::readLAS(target)
    result <- process_las(las, sor = opts$sor, sor_k = opts$sor_k,
                          sor_m = opts$sor_m, ground_classify = opts$ground_classify,
                          normalize = opts$normalize, max_sor_removed = opts$max_sor_removed)
    temp <- tempfile(pattern = ".tmp_processed_", tmpdir = output_folder, fileext = ".laz")
    on.exit(unlink(temp), add = TRUE)
    lidR::writeLAS(result$las, temp)
    # Force readback to detect invalid or incompletely written output.
    verify <- lidR::readLAS(temp)
    if (is.null(verify) || nrow(verify@data) != nrow(result$las@data)) {
      stop("Processed LAZ verification failed, original standardized LAZ left intact.")
    }
    rm(verify)
    if (file.exists(target)) unlink(target)
    if (!file.rename(temp, target)) stop("Could not commit processed LAZ: ", target)
    las <- result$las
    report <- result$report
    if (opts$sor) refresh_wgs84_hull(las, file.path(output_folder, paste0(fname, "_convex_hull_wgs84.GeoJSON")))
  } else {
    las <- lidR::readLAS(target)
    report <- list(points_before = as.integer(nrow(las@data)),
                   points_after = as.integer(nrow(las@data)),
                   sor = list(enabled = FALSE, points_removed = 0L),
                   ground_classification = list(enabled = FALSE),
                   normalization = list(method = "none", applied = FALSE),
                   negative_heights = count_negative_z(las@data$Z))
  }
  ply_report <- list(enabled = FALSE)
  if (opts$export_ply) {
    # In a collection, use one common XY centre so tile placement survives.
    # In a separate worker, the collection centre is passed via CLI options.
    xy_mode <- if (opts$ply_xy_origin == "auto") {
      if (opts$method == "collection") "collection" else "file"
    } else opts$ply_xy_origin
    origin <- if (opts$method == "collection" && xy_mode == "collection") {
      collection_xy_origin
    } else {
      c(x = opts$ply_origin_x, y = opts$ply_origin_y)
    }
    ply_report <- write_xyz_ply(
      las, plypath, xy_origin = xy_mode,
      origin_x = unname(origin[[1L]]), origin_y = unname(origin[[2L]]),
      normalization = opts$normalize, overwrite = opts$overwrite
    )
  }
  metadata <- if (file.exists(metapath)) jsonlite::fromJSON(metapath, simplifyVector = FALSE) else list()
  metadata$after_processing <- las_info(las)
  metadata$processing <- report
  metadata$processing$upstream_project <- "https://github.com/3dTrees-earth/3dtrees-pc-standard"
  metadata$processing$runner <- "run_local.R"
  metadata$ply_export <- ply_report
  write_json_atomic(metadata, metapath)
  list(file = basename(filepath), output = target, points_before_processing = report$points_before,
       points_after_processing = report$points_after, sor_removed = report$sor$points_removed,
       normalization = opts$normalize,
       ply = if (opts$export_ply) plypath else NULL, success = TRUE)
}

# Derive shared bounding-box XY centre from the collection check's convex
# hull coordinates (not LAS header values). Shared centre preserves tile layout.
collection_center_from_hulls <- function(infos) {
  if (!length(infos)) stop("Collection contains no valid tile hulls.")
  xs <- vapply(infos, function(z) {
    h <- z$concave_hull
    if (is.null(h) || !"X" %in% names(h)) stop("Missing tile hull X values.")
    min(as.numeric(h$X))
  }, numeric(1))
  ys <- vapply(infos, function(z) {
    h <- z$concave_hull
    if (is.null(h) || !"Y" %in% names(h)) stop("Missing tile hull Y values.")
    min(as.numeric(h$Y))
  }, numeric(1))
  max_xs <- vapply(infos, function(z) max(as.numeric(z$concave_hull$X)), numeric(1))
  max_ys <- vapply(infos, function(z) max(as.numeric(z$concave_hull$Y)), numeric(1))
  out <- c(x = min(xs) + (max(max_xs) - min(xs)) / 2,
           y = min(ys) + (max(max_ys) - min(ys)) / 2)
  if (any(!is.finite(out))) stop("Collection XY centre could not be calculated.")
  out
}

if (opts$method == "single_file") {
  result <- process_one(input_path)
  cat("Completed: ", result$output, "\n", sep = "")
  if (opts$export_ply) cat("PLY: ", result$ply, "\n", sep = "")
} else {
  files <- list.files(input_path, pattern = "\\.la[sz]$", ignore.case = TRUE, full.names = TRUE)
  if (!length(files)) stop("No .las/.laz files found in collection directory.")
  bases <- tolower(sub("\\.la[sz]$", "", basename(files), ignore.case = TRUE))
  if (anyDuplicated(bases)) stop("Duplicate LAS/LAZ basenames would collide in output. Rename input files.")

  # Run the original collection check once (read-only, currently serial).
  f <- input_path
  run_upstream("run_collection.R", target_env = environment())
  cat("Upstream collection check written: ", file.path(output_folder, "collection_summary.json"), "\n", sep = "")
  if (opts$collection_action == "standardize") {
    xy_mode <- if (opts$ply_xy_origin == "auto") "collection" else opts$ply_xy_origin
    if (opts$export_ply && xy_mode == "collection" && !isTRUE(homogeneous_crs)) {
      stop("Shared collection PLY XY origin requires a homogeneous source CRS. ",
           "Reproject inputs to a common metric CRS or use --ply-xy-origin file.")
    }
    collection_xy_origin <- if (opts$export_ply && xy_mode == "collection") {
      collection_center_from_hulls(files_info)
    } else c(x = NA_real_, y = NA_real_)
    # The original collection script leaves its last loaded LAS in 'las'.
    # Discard it before launching multiple memory-intensive worker processes.
    if (exists("las", inherits = FALSE)) rm(las)
    invisible(gc(verbose = FALSE))
    if (opts$export_ply && xy_mode == "collection") {
      cat(sprintf("Shared PLY XY centre: X=%.10f, Y=%.10f\n",
                  collection_xy_origin[[1]], collection_xy_origin[[2]]))
    }

    if (opts$workers == 1L) {
      results <- list()
      for (i in seq_along(files)) {
        cat(sprintf("[%d/%d] %s\n", i, length(files), basename(files[[i]])))
        entry <- tryCatch(process_one(files[[i]]), error = function(e) {
          message("ERROR in ", basename(files[[i]]), ": ", conditionMessage(e))
          list(file = basename(files[[i]]), success = FALSE, error = conditionMessage(e))
        })
        results[[length(results) + 1L]] <- entry
        if (!isTRUE(entry$success) && !opts$continue_on_error) break
      }
    } else {
      standardized_dir <- file.path(output_folder, "standardized")
      dir.create(standardized_dir, recursive = TRUE, showWarnings = FALSE)
      config <- list(
        root_output = output_folder,
        standardized_dir = normalizePath(standardized_dir, mustWork = TRUE),
        script_path = file.path(repo_dir, "run_local.R"),
        rscript_path = file.path(R.home("bin"), "Rscript"),
        min_density = opts$min_density,
        sor = opts$sor,
        sor_k = opts$sor_k,
        sor_m = opts$sor_m,
        ground_classify = opts$ground_classify,
        max_sor_removed = opts$max_sor_removed,
        normalize = opts$normalize,
        overwrite = opts$overwrite,
        removeable_attributes = opts$removeable_attributes,
        export_ply = opts$export_ply,
        ply_xy_origin = xy_mode,
        origin_x = unname(collection_xy_origin[[1]]),
        origin_y = unname(collection_xy_origin[[2]])
      )
      actual_workers <- min(opts$workers, length(files))
      cat(sprintf("Processing %d files with %d independent R processes.\n", length(files), actual_workers))
      results <- process_collection_parallel(files, config, actual_workers,
                                             continue_on_error = opts$continue_on_error)
      for (j in seq_along(results)) {
        z <- results[[j]]
        cat(sprintf("[%d/%d] %s: %s\n", j, length(files), z$file,
                    if (isTRUE(z$success)) "OK" else paste0("FAILED (", z$error, ")")))
      }
    }

    failures <- sum(!vapply(results, function(z) isTRUE(z$success), logical(1)))
    # Enrich parallel worker results with processing statistics from JSON.
    for (i in seq_along(results)) {
      z <- results[[i]]
      if (isTRUE(z$success) && !is.null(z$metadata) && file.exists(z$metadata)) {
        entry <- jsonlite::fromJSON(z$metadata, simplifyVector = FALSE)
        z$points_before_processing <- entry$processing$points_before
        z$points_after_processing <- entry$processing$points_after
        z$sor_removed <- entry$processing$sor$points_removed
        z$normalization <- entry$processing$normalization$method
        z$ground_points <- entry$processing$ground_classification$ground_points
        z$negative_heights <- entry$processing$negative_heights$count
        results[[i]] <- z
      }
    }
    write_json_atomic(list(
      source_directory = input_path,
      upstream_collection_summary = "collection_summary.json",
      upstream_summary_is_pre_processing = TRUE,
      requested_files = length(files),
      attempted_files = length(results),
      processed_files = sum(vapply(results, function(z) isTRUE(z$success), logical(1))),
      failed_files = failures,
      workers_requested = opts$workers,
      workers_used = min(opts$workers, length(files)),
      ply_export = opts$export_ply,
      ply_xy_origin = if (opts$export_ply) xy_mode else NULL,
      ply_collection_origin = if (opts$export_ply && xy_mode == "collection") {
        list(x = unname(collection_xy_origin[[1]]), y = unname(collection_xy_origin[[2]]))
      } else NULL,
      files = results
    ), file.path(output_folder, "collection_processing_summary.json"))
    if (failures > 0L) stop(sprintf("%d file(s) failed. See collection_processing_summary.json", failures))
  }
}
