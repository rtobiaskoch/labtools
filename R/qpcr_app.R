# qpcr_app.R -- the qPCR Shiny app: page layout and the server that wires the tabs together.
#
# Tabs (spec order): Upload, QC, Sample types, Name fields, Figures, Download. The last
# four are placeholders until the rules/name-field modules and the figure/download modules
# are added; the server below is laid out so those modules slot in at two marked places.
# The app never builds qpcr settings from scratch: it starts from qpcr_default_settings()
# and changes single keys, because validate_qpcr_config() does not fill in missing keys.

# ---- pure helper ----------------------------------------------------------------------

# Merge the `qpcr` block of an uploaded run.yaml over the default settings.
# utils::modifyList() merges named maps key by key (what we want for `timepoint`,
# `standards`, ...) but cannot merge lists of items, so `rules` and `fields` from the
# upload replace the defaults wholesale: a run's own rules are never mixed with the preset.
# `base` is from qpcr_default_settings(); `uploaded` is a qpcr list or NULL.
merge_uploaded_settings <- function(base, uploaded) {
  if (is.null(uploaded)) {
    return(base)
  }
  array_keys <- c("rules", "fields")
  merged <- utils::modifyList(base, uploaded[setdiff(names(uploaded), array_keys)])
  # Replace (not merge) the two list-of-items keys when the upload has them.
  replacements <- uploaded[intersect(array_keys, names(uploaded))]
  merged[names(replacements)] <- replacements
  merged
}

# ---- user interface ---------------------------------------------------------------------

# A tab that is not built yet: a short message in place of its content.
placeholder_panel <- function(title) {
  bslib::nav_panel(title, bslib::card(shiny::p("Coming in the next step.")))
}

#' The qPCR app page
#'
#' @return A [bslib::page_navbar()] with six tabs: Upload, QC, Sample types, Name fields,
#'   Figures and Download.
#' @export
qpcr_app_ui <- function() {
  bslib::page_navbar(
    title = "qPCR plots",
    id = "main_tabs",
    theme = bslib::bs_theme(version = 5),
    bslib::nav_panel("Upload", mod_upload_ui("upload")),
    bslib::nav_panel("QC", mod_qc_ui("qc")),
    placeholder_panel("Sample types"),
    placeholder_panel("Name fields"),
    placeholder_panel("Figures"),
    placeholder_panel("Download")
  )
}

# ---- server -------------------------------------------------------------------------------

#' The qPCR app server
#'
#' Wires upload -> classify and parse names -> QC. Each step is a reactive, so changing
#' an upstream input re-runs only what depends on it.
#'
#' @param input,output,session Supplied by Shiny.
#' @param defaults_path Path of the defaults YAML (see [qpcr_default_settings()]).
#' @return Invisibly, a list of reactives (`settings`, `wells_parsed`, `curve_status`) so
#'   tests and later modules can reach them.
#' @export
qpcr_app_server <- function(input, output, session,
                            defaults_path = "modules/quantstudio/config/default.yaml") {
  # Defaults are read once per session (not reactive: they do not change while it runs).
  default_settings <- qpcr_default_settings(defaults_path)

  # ---- step 1: upload ----
  upload <- mod_upload_server("upload", default_require_amp = default_settings$detection$require_amp)

  # Defaults, with the keys of an uploaded run.yaml (if any) laid over them.
  settings <- shiny::reactive(merge_uploaded_settings(default_settings, upload$loaded_config()))

  # ---- step 2: rules and name fields ----
  # TASK 11 swaps these two reactives for the outputs of the "Sample types" and
  # "Name fields" modules; everything downstream reads only these two.
  settings_rules <- shiny::reactive(settings()$rules)
  settings_names <- shiny::reactive(list(
    timepoint = settings()$timepoint,
    fields = settings()$fields,
    ignore_case = settings()$ignore_case
  ))

  # Wells after classification and name parsing: the input to QC and (later) the figures.
  # Uses the same helper as analyse_qpcr_run(), fed with the settings above.
  wells_parsed <- shiny::reactive({
    qpcr <- settings()
    qpcr$rules <- settings_rules()
    names_settings <- settings_names()
    qpcr$timepoint <- names_settings$timepoint
    qpcr$fields <- names_settings$fields
    qpcr$ignore_case <- names_settings$ignore_case
    classify_and_parse_wells(upload$wells(), qpcr)
  })

  # ---- step 3: QC ----
  curve_status <- shiny::reactive({
    assess_standard_curve(wells_parsed(), min_detected = settings()$standards$min_detected)
  })
  mod_qc_server("qc", wells_parsed, curve_status)

  invisible(list(settings = settings, wells_parsed = wells_parsed, curve_status = curve_status))
}

#' Build or launch the qPCR app
#'
#' With no extra arguments this returns the app object, so it can be passed to
#' `shiny::runApp()` (or printed in an interactive session to launch it). If you give
#' any extra arguments (e.g. `port = 8765`, `launch.browser = FALSE`) they are passed to
#' [shiny::runApp()] and the app is started straight away.
#'
#' @param ... Arguments for [shiny::runApp()]. Leave empty to just get the app object.
#' @param defaults_path Path of the defaults YAML (see [qpcr_default_settings()]),
#'   relative to the working directory.
#' @return A `shiny.appobj` (no `...`), or the value of [shiny::runApp()] (with `...`).
#' @export
run_qpcr_app <- function(..., defaults_path = "modules/quantstudio/config/default.yaml") {
  app <- shiny::shinyApp(
    ui = qpcr_app_ui(),
    server = function(input, output, session) {
      qpcr_app_server(input, output, session, defaults_path = defaults_path)
    }
  )
  if (...length() == 0) {
    return(app)
  }
  shiny::runApp(app, ...)
}
