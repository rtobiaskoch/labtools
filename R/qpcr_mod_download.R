# qpcr_mod_download.R -- the "Download" tab of the qPCR app.
#
# One purpose: give a lab member one zip file with everything from the session: figures,
# tables, a log and a params_<analysis name>.yaml that reproduces the analysis in the
# targets pipeline. Writing the zip is export_run_bundle() (R/qpcr_export.R); this file
# chooses the analysis name, builds the config that goes into the zip and wires the
# download button.

# ---- pure helpers (no Shiny, so they can be tested directly) ---------------------------

# The analysis name offered on the tab: the QuantStudio run name when the export has one,
# else the results file name without its extension.
# `metadata` is the list from read_quantstudio_metadata(); `results_name` the uploaded
# file's original name (e.g. "wnv-iso_R2_Standard Curve Result.xls").
default_analysis_name <- function(metadata, results_name) {
  run_name <- metadata$run_name
  has_run_name <- length(run_name) == 1 && !is.na(run_name) && nzchar(trimws(run_name))
  if (has_run_name) trimws(run_name) else tools::file_path_sans_ext(results_name)
}

# The config that is written into the bundle as params_<name>.yaml.
# `analysis_name` is the name chosen on the tab; `qpcr_settings` the `qpcr` block as it is
# in the app (rules, name fields, figures, ...); `input_names` the named character vector of
# ORIGINAL upload names (`results`, `platemap`). The two file paths are set to those names:
# the temporary upload paths are meaningless elsewhere, and the file header tells the user
# to edit them. `output_dir` defaults to output/quantstudio/<analysis_name>/ (path
# separators in the name are replaced so the name stays ONE folder). Nothing is modified:
# a new list is returned.
build_bundle_config <- function(analysis_name, qpcr_settings, input_names) {
  qpcr <- qpcr_settings
  qpcr$results_file <- input_names[["results"]]
  qpcr$platemap_file <- input_names[["platemap"]]
  folder_name <- gsub("[/\\\\]", "_", analysis_name)
  list(
    analysis_name = analysis_name,
    output_dir = paste0("output/quantstudio/", folder_name, "/"),
    qpcr = qpcr
  )
}

# ---- module ---------------------------------------------------------------------------------

#' Download tab: user interface
#'
#' @param id Module id (must match the id given to [mod_download_server()]).
#' @return A bslib card with the analysis name, a plain-language description of the zip and
#'   the download button.
#' @export
mod_download_ui <- function(id) {
  ns <- shiny::NS(id)
  bslib::card(
    bslib::card_header("Download your results"),
    shiny::uiOutput(ns("analysis_name_ui")),
    shiny::p("You get one zip file containing:"),
    shiny::tags$ul(
      shiny::tags$li(shiny::strong("Figures"), " as png and pdf, ready for slides and papers."),
      shiny::tags$li(shiny::strong("Interactive figures"), " (timecourse.html, overview.html): open them in ",
                     "any browser and hover over a point to see its sample name."),
      shiny::tags$li(shiny::strong("Tables"), " (csv): every well, the replicate summary and the QC findings."),
      shiny::tags$li(shiny::strong("params_<analysis name>.yaml"), ": the settings you chose here (sample types, ",
                     "name fields, figure options). To repeat this analysis in the pipeline, edit the file ",
                     "paths and output_dir inside it, save it in modules/quantstudio/config/ and run ",
                     "targets::tar_make()."),
      shiny::tags$li(shiny::strong("run_log.yaml and sessionInfo.txt"), ": which files, versions and settings ",
                     "produced the results.")
    ),
    shiny::uiOutput(ns("download_button"))
  )
}

#' Download tab: server logic
#'
#' Offers the zip from [export_run_bundle()] as `output$bundle`. The params file inside is
#' named `params_<analysis name>.yaml` and holds the app's current settings, so running it
#' through the targets pipeline reproduces the tables. Downloads are blocked (the button is
#' replaced by a message) until `ready()` is `TRUE`.
#'
#' @param id Module id.
#' @param analysis Reactive: `list(wells, qc, curve_status, summary)` (see [analyse_qpcr_run()]).
#' @param plots Reactive: named list of ggplots from the Figures tab.
#' @param qpcr_settings Reactive: the `qpcr` settings as chosen in the app, including the
#'   `figures` block from the Figures tab (rules may be a tibble).
#' @param input_paths Reactive: named character vector of the uploaded files' paths
#'   (`results`, `platemap`), used for the run log's md5 checksums.
#' @param input_names Reactive: named character vector of the uploaded files' original names
#'   (used for the params file paths and the run log's file names).
#' @param metadata Reactive: QuantStudio run metadata list.
#' @param ready Reactive: `TRUE` when every named well has a sample type (see
#'   `classification_ok()` in [qpcr_app_server()]). Default: always ready.
#' @return Called for its outputs; returns `NULL` invisibly.
#' @export
mod_download_server <- function(id, analysis, plots, qpcr_settings, input_paths, input_names,
                                metadata, ready = shiny::reactive(TRUE)) {
  shiny::moduleServer(id, function(input, output, session) {

    default_name <- shiny::reactive(default_analysis_name(metadata(), input_names()[["results"]]))

    # The text box starts with the default name; it is drawn here (not in the UI function)
    # because the default depends on the uploaded files.
    output$analysis_name_ui <- shiny::renderUI({
      shiny::textInput(
        session$ns("analysis_name"), "Analysis name", value = default_name(),
        placeholder = "e.g. wnv-iso_R2"
      ) |>
        shiny::tagAppendChild(shiny::helpText(
          "Names the settings file (params_<name>.yaml) and the output folder of the pipeline run."
        ))
    })

    # What the user typed, or the default when the box is empty / not drawn yet.
    analysis_name <- shiny::reactive({
      typed <- trimws(input$analysis_name %||% "")
      if (nzchar(typed)) typed else default_name()
    })

    bundle_config <- shiny::reactive(build_bundle_config(analysis_name(), qpcr_settings(), input_names()))

    # "wnv_iso_r2_qpcr_bundle.zip": the same sanitised id as the params file inside it.
    bundle_file_name <- shiny::reactive({
      run_id <- sub("^params_(.*)\\.yaml$", "\\1", params_file_name(bundle_config()))
      paste0(run_id, "_qpcr_bundle.zip")
    })

    output$download_button <- shiny::renderUI({
      if (!ready()) {
        return(shiny::tagList(
          shiny::div(
            class = "alert alert-danger", role = "alert",
            "Downloads are blocked until every named well has a sample type. ",
            "Add the missing rules on the Sample types tab."
          ),
          shiny::tags$button(type = "button", class = "btn btn-secondary", disabled = NA,
                             "Download results (.zip)")
        ))
      }
      shiny::tagList(
        shiny::downloadButton(session$ns("bundle"), "Download results (.zip)", class = "btn-primary"),
        # The html figures need pandoc; say so instead of silently leaving them out.
        if (!pandoc_is_available()) {
          shiny::helpText("pandoc is not installed on this computer, so the interactive .html figures ",
                          "are left out of the zip.")
        }
      )
    })

    output$bundle <- shiny::downloadHandler(
      filename = function() bundle_file_name(),
      content = function(file) {
        # A second guard: the button is already replaced when not ready.
        shiny::req(ready())
        # input_names: the run log records the original file names, not Shiny's temp names.
        export_run_bundle(analysis(), plots(), bundle_config(), input_paths(), metadata(), file,
                          input_names = input_names())
      }
    )

    invisible(NULL)
  })
}
