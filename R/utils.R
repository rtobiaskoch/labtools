#' Log run metadata to output/logs/
#'
#' Records the configuration used, timestamp, R version,
#' and output path for traceability.
#'
#' @param config Named list of configuration parameters.
#' @param output_path Character. Path where results were saved.
#' @param log_dir Character. Directory for log files.
#'   Default: "output/logs"
#' @param extra Optional named list of additional metadata (e.g. input md5s).
#'   Stored under `extra` in the log; omitted from the log when `NULL`.
#' @return The path to the written log file (invisibly).
#' @export
log_run_metadata <- function(config, output_path, log_dir = "output/logs", extra = NULL) {
  timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
  log_entry <- list(
    timestamp = timestamp,
    r_version = paste(R.version$major, R.version$minor, sep = "."),
    config = config,
    output_path = output_path
  )

  # Only add the `extra` entry when supplied, so existing logs keep their shape.
  if (!is.null(extra)) log_entry$extra <- extra

  if (!dir.exists(log_dir)) dir.create(log_dir, recursive = TRUE)

  log_file <- file.path(log_dir, paste0("run_", timestamp, ".yaml"))
  yaml::write_yaml(log_entry, log_file)

  invisible(log_file)
}
