# qpcr_export.R -- make every qPCR run traceable and exportable.
#
# A run (from the Shiny app or the targets pipeline) leaves behind:
#   * a run log   (inputs + md5, versions, QuantStudio metadata, curve status, config),
#   * the run config as YAML (so tar_make() can reproduce an app session),
#   * figures (png + pdf) and tables (csv),
#   * a zip bundle holding all of the above.
# Only the writer functions (`write_run_config()`, `save_qpcr_outputs()`,
# `export_run_bundle()`) touch disk, and each returns the path(s) it wrote.

#' Build the run log for a qPCR analysis
#'
#' Collects everything needed to trace a result back to its inputs: timestamp, R and
#' package versions, the input files (name and md5 checksum), the QuantStudio run
#' metadata, the standard-curve assessment and the config used. Pure: nothing is written.
#'
#' @param config Named list, the run config (see the qPCR config shape).
#' @param input_paths Named character vector of input file paths, e.g.
#'   `c(results = "run.xls", platemap = "plate.csv")`. Names become the `inputs` keys.
#' @param qs_metadata Named list of QuantStudio run metadata
#'   (from [read_quantstudio_metadata()]).
#' @param curve_status Tibble from [assess_standard_curve()].
#' @param timestamp Time of the run (default `Sys.time()`); stored as ISO-8601 in UTC.
#' @return Named list: `timestamp`, `r_version`, `labtools_version`, `packages`,
#'   `inputs`, `quantstudio`, `curve_status` (one list per row), `config`.
#' @export
build_qpcr_run_log <- function(config, input_paths, qs_metadata, curve_status,
                               timestamp = Sys.time()) {
  # One entry per input file: base name plus md5 checksum (from the file's contents).
  inputs <- purrr::map(input_paths, function(path) {
    list(file = basename(path), md5 = unname(digest::digest(file = path, algo = "md5")))
  })
  inputs <- purrr::set_names(inputs, names(input_paths))

  # Versions of the packages whose behaviour shapes the results.
  package_names <- c("readxl", "dplyr", "ggplot2", "shiny")
  packages <- purrr::map(
    purrr::set_names(package_names),
    function(package) as.character(utils::packageVersion(package))
  )

  # Curve status as a list of row-lists so it serialises to YAML cleanly.
  curve_rows <- purrr::map(
    seq_len(nrow(curve_status)),
    function(i) as.list(curve_status[i, ])
  )

  list(
    timestamp = format(as.POSIXct(timestamp, tz = "UTC"), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    r_version = paste(R.version$major, R.version$minor, sep = "."),
    labtools_version = as.character(utils::packageVersion("labtools")),
    packages = packages,
    inputs = inputs,
    quantstudio = qs_metadata,
    curve_status = curve_rows,
    config = config
  )
}

#' Write the run config as YAML
#'
#' The file can be fed back to the pipeline (`tar_make()`) to reproduce an app session.
#' If `config$qpcr$rules` is a tibble it is written as a list of maps (the same shape as
#' a rules preset), so `rules_from_config(yaml::read_yaml(path)$qpcr$rules)` gives back
#' the same tibble. Everything else is written unchanged.
#'
#' @param config Named list, the run config.
#' @param path File path to write.
#' @return `path`.
#' @export
write_run_config <- function(config, path) {
  # Turn a rules tibble into one named list per row; leave a list of maps as it is.
  # `config` itself is not modified: `purrr::modify_in()` returns a copy.
  if (is.data.frame(config$qpcr$rules)) {
    rule_rows <- purrr::pmap(
      config$qpcr$rules[qpcr_rule_columns],
      function(match_type, pattern, sample_type, role) {
        list(match_type = match_type, pattern = pattern, sample_type = sample_type, role = role)
      }
    )
    config <- purrr::modify_in(config, list("qpcr", "rules"), function(rules) rule_rows)
  }
  yaml::write_yaml(config, path)
  path
}

#' Save plots and tables to a directory
#'
#' Writes `<name>.png` and `<name>.pdf` for each plot and `<name>.csv` for each table.
#'
#' @param plots Named list of ggplot objects.
#' @param tables Named list of data frames.
#' @param out_dir Directory to write into (created if missing).
#' @param figures List with `width`, `height` (inches) and `dpi`, e.g. `config$qpcr$figures`.
#' @return Character vector of the paths written.
#' @export
save_qpcr_outputs <- function(plots, tables, out_dir, figures) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  # Save one plot as png and pdf. The default pdf device is used (it does not warn on the
  # "R^2" label, verified in the tests) because Cairo is not available on every machine.
  save_one_plot <- function(plot, name) {
    png_path <- file.path(out_dir, paste0(name, ".png"))
    pdf_path <- file.path(out_dir, paste0(name, ".pdf"))
    ggplot2::ggsave(png_path, plot, width = figures$width, height = figures$height,
                    dpi = figures$dpi)
    ggplot2::ggsave(pdf_path, plot, width = figures$width, height = figures$height)
    c(png_path, pdf_path)
  }

  save_one_table <- function(table, name) {
    csv_path <- file.path(out_dir, paste0(name, ".csv"))
    readr::write_csv(table, csv_path)
    csv_path
  }

  plot_paths <- purrr::imap(plots, save_one_plot)
  table_paths <- purrr::imap_chr(tables, save_one_table)
  c(unlist(plot_paths, use.names = FALSE), unname(table_paths))
}

#' Export a run as a zip bundle
#'
#' The zip holds the figures (png + pdf), `wells.csv`, `replicate_summary.csv`,
#' `qc.csv`, `run.yaml` (the config), `run_log.yaml` and `sessionInfo.txt`. Files are
#' staged in a fresh temporary directory, never in the project tree.
#'
#' @param analysis List with `wells`, `qc`, `curve_status` and `summary` tibbles.
#' @param plots Named list of ggplot objects (`timecourse`, `overview`, `standard_curve`).
#' @param config Named list, the run config (`config$qpcr$figures` sets the figure size).
#' @param input_paths Named character vector of input files (see [build_qpcr_run_log()]).
#' @param qs_metadata QuantStudio run metadata list.
#' @param zip_path Where to write the zip (a relative path is relative to the working
#'   directory at the time of the call).
#' @return The absolute path of the zip written (equal to `zip_path` when that was absolute).
#' @export
export_run_bundle <- function(analysis, plots, config, input_paths, qs_metadata, zip_path) {
  staging_dir <- tempfile("qpcr_bundle_")
  dir.create(staging_dir)
  on.exit(unlink(staging_dir, recursive = TRUE), add = TRUE)

  tables <- list(
    wells = analysis$wells,
    replicate_summary = analysis$summary,
    qc = analysis$qc
  )
  output_paths <- save_qpcr_outputs(plots, tables, staging_dir, config$qpcr$figures)

  config_path <- write_run_config(config, file.path(staging_dir, "run.yaml"))

  run_log <- build_qpcr_run_log(config, input_paths, qs_metadata, analysis$curve_status)
  log_path <- file.path(staging_dir, "run_log.yaml")
  yaml::write_yaml(run_log, log_path)

  session_path <- file.path(staging_dir, "sessionInfo.txt")
  writeLines(utils::capture.output(print(utils::sessionInfo())), session_path)

  # zip::zip(root = ) changes the working directory while zipping, so a relative
  # `zip_path` would be resolved inside the (deleted) staging dir. Make it absolute first
  # (relative paths are anchored at the caller's working directory; absolute ones are
  # left exactly as given) and make sure its directory exists.
  is_absolute <- grepl("^(/|~|[A-Za-z]:[/\\\\]|\\\\\\\\)", zip_path)
  zip_path <- if (is_absolute) path.expand(zip_path) else file.path(getwd(), zip_path)
  dir.create(dirname(zip_path), recursive = TRUE, showWarnings = FALSE)

  # cherry-pick + basenames: the zip has a flat layout with no staging-dir prefix.
  zip::zip(zip_path, files = basename(c(output_paths, config_path, log_path, session_path)),
           root = staging_dir, mode = "cherry-pick")
  zip_path
}
