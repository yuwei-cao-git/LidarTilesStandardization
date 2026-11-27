# Dependency-free CLI argument parsing for the non-Docker 3DTrees runner.
# It intentionally does not depend on R's argparse (or its Python bridge).

local_help <- function() {
  cat(paste(c(
    "3DTrees local LAS/LAZ validation, standardization and optional processing",
    "",
    "Usage:",
    "  Rscript run_local.R --dataset-path PATH --output-dir DIR [options]",
    "  Rscript run_local.R --help",
    "",
    "Required:",
    "  --dataset-path PATH             Input LAS/LAZ file or folder",
    "  --output-dir DIR                Output folder (created if needed)",
    "",
    "Processing modes:",
    "  --method single_file|collection Default: single_file",
    "  --collection-action check|standardize",
    "                                Default: check (upstream read-only check)",
    "",
    "Upstream standardizer options:",
    "  --min-density INTEGER          Default: 10 points/m2",
    "  --removeable-attributes [NAMES ...]",
    "                                Names of removable LAS attributes",
    "  --approx-lon NUMBER            Optional WGS84 longitude for collection",
    "  --approx-lat NUMBER            Optional WGS84 latitude for collection",
    "",
    "Optional processing (only for single_file or collection standardize):",
    "  --sor                          Classify SOR noise (class 18), then remove",
    "  --sor-k INTEGER                Number of nearest neighbours; default: 20",
    "  --sor-m NUMBER                 SOR quantile cutoff; default: 0.9995",
    "                                quantile=TRUE (fixed, not an SD multiplier)",
    "  --max-sor-removed NUMBER       Maximum allowed removal fraction; default: 0.5",
    "  --ground-classify              Run CSF ground classification (defaults)",
    "                                Automatically enabled by --normalize ground",
    "  --normalize none|ground        Default: none",
    "                                ground uses CSF followed by KNN-IDW k=10 p=2",
    "  --export-ply                   Write an additional binary XYZ float32 .ply",
    "                                PLY preserves LAS Z exactly; no Z-min shift",
    "  --ply-xy-origin auto|file|collection",
    "                                Default: auto (file-centre in single; shared collection-centre)",
    "",
    "Behavior:",
    "  --overwrite                    Replace existing outputs (not input files)",
    "  --continue-on-error            In collection standardize, process remaining files",
    "  --workers INTEGER              Parallel collection standardization processes (default: 1)",
    "  --min-points INTEGER           Skip plot files with < N input points (default: 2000)",
    "                                Plot modes only; use 0 to disable",
    "  --raw-plots                    Process cropped raw plots directly: skip the",
    "                                tile-level geometry report and upstream",
    "                                coordinate repair, but run SOR/CSF/KNN-IDW",
    "  --pre-normalized-plots         Skip tile-level collection and upstream plot checks;",
    "                                preserve already-normalized Z; optional SOR only",
    "  -h, --help                     Print this help and exit",
    "",
    "Options accept --name value or --name=value; --name_with_underscores works too.",
    "",
    "Examples:",
    "  Rscript run_local.R --method single_file --dataset-path tree.laz --output-dir out --sor",
    "  Rscript run_local.R --method collection --collection-action standardize \\",
    "    --dataset-path tiles --output-dir out --sor --normalize ground \\",
    "    --workers 4 --export-ply",
    "  Rscript run_local.R --method collection --dataset-path tiles --output-dir out",
    ""
  ), collapse = "\n"))
  invisible(NULL)
}

parse_local_args <- function(argv = commandArgs(trailingOnly = TRUE)) {
  # Handle help before loading lidR/sf and even before checking the repository
  # folder. This also avoids an argparse/Python output-parsing bug on --help.
  if (any(argv %in% c("--help", "-h"))) {
    local_help()
    quit(save = "no", status = 0L, runLast = FALSE)
  }

  defaults <- list(
    dataset_path = NULL,
    output_dir = NULL,
    method = "single_file",
    collection_action = "check",
    min_density = 10L,
    removeable_attributes = character(0),
    approx_lon = NA_real_,
    approx_lat = NA_real_,
    sor = FALSE,
    sor_k = 20L,
    sor_m = 0.9995,
    ground_classify = FALSE,
    max_sor_removed = 0.5,
    normalize = "none",
    overwrite = FALSE,
    continue_on_error = FALSE,
    workers = 1L,
    min_points = 2000L,
    pre_normalized_plots = FALSE,
    raw_plots = FALSE,
    export_ply = FALSE,
    ply_xy_origin = "auto",
    ply_origin_x = NA_real_,   # internal: used by subprocess worker
    ply_origin_y = NA_real_    # internal: used by subprocess worker
  )
  types <- c(
    "dataset-path" = "string", "output-dir" = "string", "method" = "string",
    "collection-action" = "string", "min-density" = "integer",
    "removeable-attributes" = "words", "approx-lon" = "double",
    "approx-lat" = "double", "sor" = "flag", "sor-k" = "integer",
    "sor-m" = "double", "ground-classify" = "flag",
    "max-sor-removed" = "double",
    "normalize" = "string", "overwrite" = "flag",
    "continue-on-error" = "flag", "workers" = "integer",
    "min-points" = "integer",
    "pre-normalized-plots" = "flag", "raw-plots" = "flag",
    "export-ply" = "flag", "ply-xy-origin" = "string",
    "ply-origin-x" = "double", "ply-origin-y" = "double"
  )
  opts <- defaults
  idx <- 1L
  while (idx <= length(argv)) {
    token <- argv[[idx]]
    if (!startsWith(token, "--")) {
      stop("Unexpected argument: ", token, ". Use --help to see valid options.")
    }
    equals <- regexpr("=", token, fixed = TRUE)[[1]]
    has_equals <- equals > 0L
    raw_name <- if (has_equals) substr(token, 3L, equals - 1L) else substring(token, 3L)
    name <- gsub("_", "-", raw_name, fixed = TRUE)
    if (!name %in% names(types)) {
      stop("Unknown option --", raw_name, ". Use --help to see valid options.")
    }
    kind <- unname(types[[name]])
    key <- gsub("-", "_", name, fixed = TRUE)
    if (kind == "flag") {
      if (has_equals) stop("--", name, " is a switch; do not pass a value.")
      opts[[key]] <- TRUE
    } else if (kind == "words") {
      if (has_equals) {
        value <- substring(token, equals + 1L)
        if (nzchar(value)) opts[[key]] <- c(opts[[key]], value)
      } else {
        while (idx < length(argv) && !startsWith(argv[[idx + 1L]], "--")) {
          idx <- idx + 1L
          opts[[key]] <- c(opts[[key]], argv[[idx]])
        }
      }
    } else {
      if (has_equals) {
        value <- substring(token, equals + 1L)
      } else {
        if (idx >= length(argv) || startsWith(argv[[idx + 1L]], "--")) {
          stop("Missing value for --", name, ".")
        }
        idx <- idx + 1L
        value <- argv[[idx]]
      }
      if (!nzchar(value)) stop("Empty value for --", name, ".")
      if (kind == "integer") {
        if (!grepl("^[+-]?[0-9]+$", value)) stop("--", name, " must be an integer.")
        parsed <- suppressWarnings(as.integer(value))
        if (is.na(parsed)) stop("--", name, " is outside the integer range.")
      } else if (kind == "double") {
        parsed <- suppressWarnings(as.numeric(value))
        if (is.na(parsed) || !is.finite(parsed)) stop("--", name, " must be a finite number.")
      } else {
        parsed <- value
      }
      opts[[key]] <- parsed
    }
    idx <- idx + 1L
  }
  if (is.null(opts$dataset_path) || is.null(opts$output_dir)) {
    stop("Both --dataset-path and --output-dir are required. Run --help for usage.")
  }
  if (!opts$method %in% c("single_file", "collection")) {
    stop("--method must be 'single_file' or 'collection'.")
  }
  if (!opts$collection_action %in% c("check", "standardize")) {
    stop("--collection-action must be 'check' or 'standardize'.")
  }
  if (!opts$normalize %in% c("none", "ground")) {
    stop("--normalize must be 'none' or 'ground'. Z-min is no longer supported.")
  }
  if (!is.finite(opts$sor_m) || opts$sor_m <= 0 || opts$sor_m >= 1) {
    stop("--sor-m must be strictly between 0 and 1 (quantile threshold).")
  }
  if (!opts$ply_xy_origin %in% c("auto", "file", "collection")) {
    stop("--ply-xy-origin must be auto, file or collection.")
  }
  if (opts$workers < 1L) stop("--workers must be a positive integer.")
  if (opts$min_points < 0L) stop("--min-points must be zero or a positive integer.")
  if (opts$raw_plots && opts$pre_normalized_plots) {
    stop("--raw-plots and --pre-normalized-plots are mutually exclusive.")
  }
  if (opts$pre_normalized_plots && (opts$normalize != "none" || opts$ground_classify)) {
    stop("--pre-normalized-plots requires --normalize none and no --ground-classify. The input Z is already normalized.")
  }
  if ((opts$raw_plots || opts$pre_normalized_plots) &&
      opts$method == "collection" && opts$collection_action != "standardize") {
    stop("--raw-plots/--pre-normalized-plots requires --collection-action standardize for collection mode.")
  }
  if ((opts$raw_plots || opts$pre_normalized_plots) &&
      length(opts$removeable_attributes)) {
    stop("Plot modes do not run upstream Extra Bytes attribute repair. ",
         "--removeable-attributes is not supported in plot modes.")
  }
  if (xor(is.na(opts$ply_origin_x), is.na(opts$ply_origin_y))) {
    stop("Internal PLY origin coordinates must be supplied together.")
  }
  opts
}
