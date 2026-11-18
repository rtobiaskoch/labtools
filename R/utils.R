#' Log run metadata to output/logs/
#'
#' Records the configuration used, timestamp, R version,
#' and output path for traceability.
#'
#' @param config Named list of configuration parameters.
#' @param output_path Character. Path where results were saved.
#' @param log_dir Character. Directory for log files.
#'   Default: "output/logs"
#' @return The path to the written log file (invisibly).
#' @export
log_run_metadata <- function(config, output_path, log_dir = "output/logs") {
  timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
  log_entry <- list(
    timestamp = timestamp,
    r_version = paste(R.version$major, R.version$minor, sep = "."),
    config = config,
    output_path = output_path
  )

  if (!dir.exists(log_dir)) dir.create(log_dir, recursive = TRUE)

  log_file <- file.path(log_dir, paste0("run_", timestamp, ".yaml"))
  yaml::write_yaml(log_entry, log_file)

  invisible(log_file)
}
