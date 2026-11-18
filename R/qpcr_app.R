# qpcr_app.R -- the qPCR Shiny app: page layout and the server that wires the tabs together.
#
# Tabs (spec order): Upload, QC, Sample types, Name fields, Figures, Download. Figures and
# Download are placeholders until the figure/download modules are added; Figures already
# shows whether every named well has a sample type (see classification_status()).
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

# Apply one DT cell edit to a table and return the new table (the input is not modified).
# DT sends 1-based `row` and, with rownames = FALSE, 0-based `col`; `value` is a string.
# Edits outside the table are ignored. `table` is a tibble of character columns.
apply_cell_edit <- function(table, row, col, value) {
  column <- col + 1
  if (row < 1 || row > nrow(table) || column < 1 || column > ncol(table)) {
    return(table)
  }
  table[[column]][[row]] <- as.character(value)
  table
}

# Editor state that remembers which upstream value it was made from. Editing modules keep
# the user's edits next to the `source` (initial settings) they started from; when the
# source changes (e.g. a run.yaml is uploaded) the old edits are dropped, with no observer
# ordering to worry about. Returns the stored value, or NULL when it is out of date.
# `state` is list(source = , value = ) or NULL; `source` is the current initial value.
current_state_value <- function(state, source) {
  if (!is.null(state) && identical(state$source, source)) state$value else NULL
}

# An inline red message for the tabs (NULL when there is nothing to say).
# `problems` is a character vector; `intro` is the sentence shown above the list.
problem_alert <- function(problems, intro) {
  if (length(problems) == 0) {
    return(NULL)
  }
  shiny::tags$div(
    class = "alert alert-danger", role = "alert",
    shiny::p(shiny::strong(intro)),
    shiny::tags$ul(purrr::map(problems, shiny::tags$li))
  )
}

# Are all named wells classified? Returns list(ok, message). `message` is the text of
# assert_all_classified() (listing each unmatched well once) or NA when ok.
# `wells` is a tibble with sample_name, role and (optionally) well_position.
classification_check <- function(wells) {
  # One row per well: a duplex plate has several targets per well, and the list should not repeat it.
  one_row_per_well <- dplyr::distinct(
    wells, dplyr::pick(dplyr::any_of(c("well_position", "sample_name", "role")))
  )
  tryCatch(
    {
      assert_all_classified(one_row_per_well)
      list(ok = TRUE, message = NA_character_)
    },
    qpcr_unclassified_error = function(e) list(ok = FALSE, message = conditionMessage(e))
  )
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
    bslib::nav_panel("Sample types", mod_rules_ui("rules")),
    bslib::nav_panel("Name fields", mod_names_ui("names")),
    # Placeholder until the figures module: for now it only reports whether every well is classified.
    bslib::nav_panel("Figures", bslib::card(shiny::uiOutput("figures_gate"))),
    placeholder_panel("Download")
  )
}

# ---- server -------------------------------------------------------------------------------

#' The qPCR app server
#'
#' Wires upload -> sample-type rules and name fields (both editable) -> classify and parse names -> QC. Each step is a reactive, so changing
#' an upstream input re-runs only what depends on it.
#'
#' @param input,output,session Supplied by Shiny.
#' @param defaults_path Path of the defaults YAML (see [qpcr_default_settings()]).
#' @return Invisibly, a list of reactives (`settings`, `settings_rules`, `settings_names`,
#'   `wells_classified`, `wells_parsed`, `classification_ok`, `curve_status`) so tests and
#'   later modules can reach them.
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
  # Each module is seeded from settings() (the defaults, or an uploaded run.yaml) and
  # returns the user's edited, valid settings. Everything downstream reads only these two.
  ignore_case <- shiny::reactive(settings()$ignore_case %||% TRUE)
  settings_rules <- mod_rules_server(
    "rules", wells = upload$wells,
    initial_rules = shiny::reactive(settings()$rules), ignore_case = ignore_case
  )

  # Wells with sample types, before names are parsed: the "Name fields" preview and the
  # Figures gate need them, and they must not depend on the name settings (which they feed).
  wells_classified <- shiny::reactive(
    classify_samples(upload$wells(), settings_rules(), ignore_case = ignore_case())
  )

  names_edited <- mod_names_server(
    "names", wells_classified = wells_classified,
    initial = shiny::reactive(list(timepoint = settings()$timepoint, fields = settings()$fields)),
    ignore_case = ignore_case
  )
  settings_names <- shiny::reactive(c(names_edited(), list(ignore_case = ignore_case())))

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

  # Can figures be made? Every named well needs a rule. Task 12 (figures) uses
  # classification_ok() to decide whether to draw; the message lists the unmatched wells.
  classification_status <- shiny::reactive(classification_check(wells_classified()))
  classification_ok <- shiny::reactive(classification_status()$ok)

  output$figures_gate <- shiny::renderUI({
    if (!classification_ok()) {
      shiny::div(
        class = "alert alert-danger", role = "alert",
        shiny::strong("Figures are blocked until every named well has a sample type."),
        shiny::p(classification_status()$message),
        shiny::p("Go to the Sample types tab and add a rule that matches these wells.")
      )
    } else {
      shiny::p("All wells are classified: ready for figures (coming in the next step).")
    }
  })

  # ---- step 3: QC ----
  curve_status <- shiny::reactive({
    assess_standard_curve(wells_parsed(), min_detected = settings()$standards$min_detected)
  })
  mod_qc_server("qc", wells_parsed, curve_status)

  invisible(list(
    settings = settings, settings_rules = settings_rules, settings_names = settings_names,
    wells_classified = wells_classified, wells_parsed = wells_parsed,
    classification_ok = classification_ok, curve_status = curve_status
  ))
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
