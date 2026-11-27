# Cross-platform collection parallelism. Each Rscript subprocess runs the exact
# same single-file pipeline. A PSOCK scheduler limits concurrent processes and
# avoids forking loaded lidR/sf/GDAL libraries.

run_collection_worker <- function(filepath, config) {
  stem <- sub("\\.la[sz]$", "", basename(filepath), ignore.case = TRUE)
  worker_log <- file.path(config$root_output, "worker_logs", paste0(stem, ".txt"))
  dir.create(dirname(worker_log), recursive = TRUE, showWarnings = FALSE)
  args <- c(
    shQuote(config$script_path),
    "--method", "single_file",
    "--dataset-path", shQuote(filepath),
    "--output-dir", shQuote(config$standardized_dir),
    "--min-density", as.character(config$min_density),
    "--min-points", as.character(config$min_points),
    "--sor-k", as.character(config$sor_k),
    "--sor-m", sprintf("%.17g", config$sor_m),
    "--max-sor-removed", sprintf("%.17g", config$max_sor_removed),
    "--normalize", config$normalize
  )
  if (isTRUE(config$pre_normalized_plots)) args <- c(args, "--pre-normalized-plots")
  if (isTRUE(config$raw_plots)) args <- c(args, "--raw-plots")
  if (config$sor) args <- c(args, "--sor")
  if (config$ground_classify) args <- c(args, "--ground-classify")
  if (config$overwrite) args <- c(args, "--overwrite")
  if (length(config$removeable_attributes)) {
    args <- c(args, "--removeable-attributes", shQuote(config$removeable_attributes))
  }
  if (config$export_ply) {
    args <- c(args, "--export-ply", "--ply-xy-origin", config$ply_xy_origin)
    if (config$ply_xy_origin == "collection") {
      args <- c(args, "--ply-origin-x", sprintf("%.17g", config$origin_x),
                "--ply-origin-y", sprintf("%.17g", config$origin_y))
    }
  }
  status <- tryCatch(
    suppressWarnings(system2(config$rscript_path, args = args,
                             stdout = worker_log, stderr = worker_log)),
    error = function(e) e
  )
  if (inherits(status, "error")) {
    return(list(file = basename(filepath), success = FALSE,
                error = conditionMessage(status), log = worker_log))
  }
  if (length(status) == 0L) status <- 0L
  if (!identical(as.integer(status), 0L)) {
    recent <- if (file.exists(worker_log)) tail(readLines(worker_log, warn = FALSE), 8L) else character(0)
    return(list(file = basename(filepath), success = FALSE,
                error = paste0("Rscript exited with status ", status, ". ",
                               paste(recent, collapse = " | ")),
                log = worker_log))
  }
  # A skipped plot intentionally has no LAZ/PLY output. Recognize its
  # machine-readable skip record instead of incorrectly reporting a failure.
  skip_path <- file.path(config$standardized_dir, paste0(stem, ".skip.json"))
  if (file.exists(skip_path)) {
    skip_info <- tryCatch(jsonlite::fromJSON(skip_path), error = function(e) NULL)
    if (is.null(skip_info) || !identical(skip_info$status, "skipped") ||
        !identical(skip_info$reason, "too_few_input_points")) {
      return(list(file = basename(filepath), success = FALSE,
                  error = "Invalid or unreadable skip report.", log = worker_log))
    }
    return(list(file = basename(filepath), success = TRUE, skipped = TRUE,
                status = "skipped", input_points = skip_info$input_points,
                min_points = skip_info$min_points, skip_reason = skip_info$reason,
                skip_report = skip_path, log = worker_log))
  }
  output <- file.path(config$standardized_dir, paste0(stem, ".laz"))
  ply <- if (config$export_ply) file.path(config$standardized_dir, paste0(stem, ".ply")) else NULL
  metadata <- file.path(config$standardized_dir, paste0(stem, ".json"))
  if (!all(file.exists(c(output, metadata, ply)))) {
    return(list(file = basename(filepath), success = FALSE,
                error = "Worker reported success but required output files are missing.",
                log = worker_log))
  }
  list(file = basename(filepath), success = TRUE,
       output = output, ply = ply, metadata = metadata, log = worker_log)
}

process_collection_parallel <- function(files, config, workers, continue_on_error) {
  cluster <- parallel::makePSOCKcluster(workers)
  on.exit(parallel::stopCluster(cluster), add = TRUE)
  if (continue_on_error) {
    return(parallel::parLapplyLB(cluster, files, run_collection_worker, config = config))
  }
  # Stop scheduling NEW jobs after a failed wave. In-flight jobs are allowed
  # to complete, and their results remain recorded. Load balance per wave.
  results <- list()
  for (start in seq.int(1L, length(files), by = workers)) {
    wave <- files[start:min(length(files), start + workers - 1L)]
    completed <- parallel::parLapplyLB(cluster, wave, run_collection_worker, config = config)
    results <- c(results, completed)
    if (any(!vapply(completed, function(x) isTRUE(x$success), logical(1)))) break
  }
  results
}
