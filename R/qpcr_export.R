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
#' @param input_names `NULL` (default), or a named character vector of the files'
#'   original names with the same names as `input_paths`. The app passes it because Shiny
#'   stores uploads under temporary names such as `0.xls`; the log then records the name
#'   the user knows. Without it (the pipeline) the base name of each path is used.
#' @return Named list: `timestamp`, `r_version`, `labtools_version`, `packages`,
#'   `inputs` (per file: `file` name and `md5`), `quantstudio`, `curve_status` (one list
#'   per row), `config`.
#' @export
build_qpcr_run_log <- function(config, input_paths, qs_metadata, curve_status,
                               timestamp = Sys.time(), input_names = NULL) {
  # One entry per input file: its name plus md5 checksum (from the file's contents). The
  # name is the original upload name when the caller gives one, else the path's base name.
  inputs <- purrr::imap(input_paths, function(path, key) {
    file_name <- if (key %in% names(input_names)) input_names[[key]] else basename(path)
    list(file = unname(file_name), md5 = unname(digest::digest(file = path, algo = "md5")))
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
#' @param header `NULL`, or a character vector written as `# ` comment lines at the top of
#'   the file (e.g. what the user must edit before running it).
#' @return `path`.
#' @export
write_run_config <- function(config, path, header = NULL) {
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
  # The comment lines (if any) go first; yaml::as.yaml() gives the same text write_yaml() would,
  # except that TRUE/FALSE are written as true/false (not yes/no) like the other config files.
  header_lines <- if (is.null(header)) character() else paste0("# ", header)
  config_text <- yaml::as.yaml(config, handlers = list(logical = yaml::verbatim_logical))
  writeLines(c(header_lines, config_text), path)
  path
}

# The comment at the top of the params file inside a bundle (what to edit before tar_make()).
qpcr_params_header <- paste(
  "Edit results_file, platemap_file and output_dir before saving this file in",
  "modules/quantstudio/config/ and running targets::tar_make()"
)

# File name of the run config inside a bundle: params_<run id>.yaml, the name the pipeline
# looks for (see discover_qpcr_runs()). `config$analysis_name` is turned into a run id; a
# missing name, or one with no letters or digits, gives "run".
params_file_name <- function(config) {
  run_id <- make_run_id(config$analysis_name %||% "")
  # An id made only of "_" (e.g. from "---") carries no information, so it is replaced too.
  if (!grepl("[a-z0-9]", run_id)) run_id <- "run"
  paste0("params_", run_id, ".yaml")
}

#' Save plots and tables to a directory
#'
#' Writes `<name>.png` and `<name>.pdf` for each plot and `<name>.csv` for each table.
#' When `analysis` and `qpcr` are both given it also writes the interactive figures
#' `timecourse.html` and `overview.html` (plotly, self-contained: one file each, no side
#' folder, so they can be e-mailed). A run whose sample names carry no timepoint gets no
#' `timecourse.html`.
#'
#' @param plots Named list of ggplot objects.
#' @param tables Named list of data frames.
#' @param out_dir Directory to write into (created if missing).
#' @param figures List with `width`, `height` (inches) and `dpi`, e.g. `config$qpcr$figures`.
#' @param analysis `NULL`, or the list from [analyse_qpcr_run()] (the wells and summary the
#'   interactive figures are drawn from).
#' @param qpcr `NULL`, or the `qpcr` block of the run config (its `figures` choose colour,
#'   facet, line type, y axis and non-detect position, as in [make_qpcr_plots()]).
#' @return Character vector of the paths written.
#' @export
save_qpcr_outputs <- function(plots, tables, out_dir, figures, analysis = NULL, qpcr = NULL) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  # Save one plot as png and pdf. The default pdf device is used (it does not warn on the
  # "R^2" label, verified in the tests) because Cairo is not available on every machine.
  save_one_plot <- function(plot, name) {
    png_path <- file.path(out_dir, paste0(name, ".png"))
    pdf_path <- file.path(out_dir, paste0(name, ".pdf"))
    # The plate heatmap has 12 columns of text and needs more room than the other figures.
    size <- if (identical(name, "platemap_heatmap")) {
      plate_heatmap_size(plot, figures)
    } else {
      c(width = figures$width, height = figures$height)
    }
    ggplot2::ggsave(png_path, plot, width = size[["width"]], height = size[["height"]],
                    dpi = figures$dpi)
    ggplot2::ggsave(pdf_path, plot, width = size[["width"]], height = size[["height"]])
    c(png_path, pdf_path)
  }

  save_one_table <- function(table, name) {
    csv_path <- file.path(out_dir, paste0(name, ".csv"))
    readr::write_csv(table, csv_path)
    csv_path
  }

  plot_paths <- purrr::imap(plots, save_one_plot)
  table_paths <- purrr::imap_chr(tables, save_one_table)
  html_paths <- if (!is.null(analysis) && !is.null(qpcr)) {
    if (pandoc_is_available()) {
      save_interactive_outputs(analysis, qpcr, out_dir)
    } else {
      # Self-contained html needs pandoc; everything else is still written.
      message("Interactive .html plots skipped: pandoc was not found. Install pandoc ",
              "(it ships with RStudio) to get timecourse.html and overview.html.")
      character()
    }
  } else {
    character()
  }
  c(unlist(plot_paths, use.names = FALSE), unname(table_paths), html_paths)
}

# TRUE when pandoc, which htmlwidgets::saveWidget(selfcontained = TRUE) needs, can be found.
# Uses rmarkdown's search (it also knows RStudio's bundled pandoc) when rmarkdown is
# installed, otherwise looks on the PATH. A separate function so tests can mock it.
pandoc_is_available <- function() {
  if (requireNamespace("rmarkdown", quietly = TRUE)) {
    rmarkdown::pandoc_available()
  } else {
    nzchar(Sys.which("pandoc"))
  }
}

# Write timecourse.html and overview.html into `out_dir` and return their paths.
# `analysis` is the list from analyse_qpcr_run(), `qpcr` the run's qpcr block. The timecourse
# is skipped when no well has a timepoint (nothing to draw; the png shows a placeholder).
# The y axis follows make_qpcr_plots() (copies only when every plotted target has them).
save_interactive_outputs <- function(analysis, qpcr, out_dir) {
  figures <- qpcr$figures
  wells <- analysis$wells
  widgets <- list()

  if (!all(is.na(wells$timepoint_label))) {
    # Same y-axis rule as make_qpcr_plots() (one shared helper, so html and png agree).
    y_var <- resolve_y_var(wells, analysis$curve_status, figures$y_var)
    widgets$timecourse <- plot_timecourse_interactive(
      wells, analysis$summary, y_var = y_var, colour = figures$colour, facet = figures$facet,
      linetype = figures$linetype, reverse_cq_axis = figures$reverse_cq_axis,
      nd_cq = figures$nd_cq %||% 40, control_colours = figures_control_colours(figures)
    )
  }
  widgets$overview <- plot_overview_interactive(wells, reverse_cq_axis = figures$reverse_cq_axis,
                                                control_colours = figures_control_colours(figures))

  purrr::imap_chr(widgets, function(widget, name) {
    html_path <- file.path(out_dir, paste0(name, ".html"))
    save_self_contained_widget(widget, html_path)
  })
}

# Save a widget as ONE html file (all javascript inlined) and return its path.
# htmlwidgets::saveWidget() writes the widget's dependencies to a `<name>_files` folder next
# to the file while it builds the page (and may leave it there). To leave nothing beside the
# result, the widget is built in a temporary folder and only the finished html is copied.
save_self_contained_widget <- function(widget, html_path) {
  staging_dir <- tempfile("widget_")
  dir.create(staging_dir)
  on.exit(unlink(staging_dir, recursive = TRUE), add = TRUE)
  staged_path <- file.path(staging_dir, basename(html_path))
  htmlwidgets::saveWidget(widget, staged_path, selfcontained = TRUE)
  # The result is checked below, so file.copy()'s own warning would only repeat it.
  copied <- suppressWarnings(file.copy(staged_path, html_path, overwrite = TRUE))
  if (!isTRUE(copied)) {
    rlang::abort(paste0("Could not write the interactive plot to '", html_path,
                        "'. Check that the folder exists and is writable."),
                 class = "qpcr_export_error")
  }
  html_path
}

#' The tables written to the output files
#'
#' `wells.csv`, `replicate_summary.csv` and `qc.csv` are written from these. Wells with a
#' missing or empty sample name (blank platemap wells, including unnamed wells that
#' QuantStudio ran as standards) are left out of `wells.csv`, and the replicate summary loses
#' the row that groups them (`base_name` is `NA`). Only what is WRITTEN changes: the analysis
#' (standard curve, copy numbers, means), the figures and the QC findings are made from every
#' well. The QC table is kept whole, so a warning such as "blank in the platemap but has a Cq"
#' still reaches the file. The app's download and the pipeline both use this function, so
#' their files agree.
#'
#' @param wells Wells tibble from [analyse_qpcr_run()] (needs `sample_name`).
#' @param summary Replicate summary from [summarise_replicates()] (needs `base_name`).
#' @param qc QC tibble from [check_run_qc()].
#' @return Named list `wells`, `replicate_summary`, `qc`: the tables to write, named like
#'   their csv files. Nothing is modified.
#' @export
output_tables <- function(wells, summary, qc) {
  if (!"sample_name" %in% names(wells)) {
    rlang::abort("`wells` needs a `sample_name` column (the platemap join adds it).")
  }
  if (!"base_name" %in% names(summary)) {
    rlang::abort("`summary` needs a `base_name` column.")
  }
  # NA, "" and whitespace-only all count as "no sample name".
  has_name <- !(is.na(wells$sample_name) | trimws(wells$sample_name) == "")
  list(
    wells = wells[has_name, ],
    replicate_summary = summary[!is.na(summary$base_name), ],
    qc = qc
  )
}

#' Export a run as a zip bundle
#'
#' The zip holds the figures (png + pdf), the interactive `timecourse.html` and
#' `overview.html` (see [save_qpcr_outputs()]), `wells.csv`, `replicate_summary.csv`,
#' `qc.csv`, `params_<analysis name>.yaml` (the config, named like the params files the
#' pipeline reads, with a comment saying which paths to edit; see [discover_qpcr_runs()]),
#' `run_log.yaml` and `sessionInfo.txt`. Files are staged in a fresh temporary directory,
#' never in the project tree.
#'
#' @param analysis List with `wells`, `qc`, `curve_status` and `summary` tibbles.
#' @param plots Named list of ggplot objects (`timecourse`, `overview`, `standard_curve`).
#' @param config Named list, the run config (`config$qpcr$figures` sets the figure size;
#'   `config$analysis_name` names the params file).
#' @param input_paths Named character vector of input files (see [build_qpcr_run_log()]).
#' @param qs_metadata QuantStudio run metadata list.
#' @param zip_path Where to write the zip (a relative path is relative to the working
#'   directory at the time of the call).
#' @param input_names `NULL`, or the files' original names (see [build_qpcr_run_log()]).
#' @return The absolute path of the zip written (equal to `zip_path` when that was absolute).
#' @export
export_run_bundle <- function(analysis, plots, config, input_paths, qs_metadata, zip_path,
                              input_names = NULL) {
  staging_dir <- tempfile("qpcr_bundle_")
  dir.create(staging_dir)
  on.exit(unlink(staging_dir, recursive = TRUE), add = TRUE)

  tables <- output_tables(analysis$wells, analysis$summary, analysis$qc)
  output_paths <- save_qpcr_outputs(plots, tables, staging_dir, config$qpcr$figures,
                                    analysis = analysis, qpcr = config$qpcr)

  config_path <- write_run_config(config, file.path(staging_dir, params_file_name(config)),
                                   header = qpcr_params_header)

  run_log <- build_qpcr_run_log(config, input_paths, qs_metadata, analysis$curve_status,
                                input_names = input_names)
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
