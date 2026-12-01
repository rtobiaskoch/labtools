# qpcr_app.R -- the qPCR Shiny app: page layout and the server that wires the tabs together.
#
# Tabs (spec order): Upload, QC, Sample types, Name fields, Figures, Download. Figures and
# Download only work once every named well has a sample type (see classification_status()):
# Figures shows why they are blocked, Download replaces its button by the same reason.
# The app never builds qpcr settings from scratch: it starts from qpcr_default_settings()
# and changes single keys, because validate_qpcr_config() does not fill in missing keys.

# ---- pure helper ----------------------------------------------------------------------

# Merge the `qpcr` block of an uploaded run.yaml over the default settings.
# merge_config() (modifyList that keeps explicit nulls such as `facet: ~`) merges named maps
# key by key (what we want for `timepoint`, `standards`, ...) but cannot merge lists of
# items, so `rules` and `fields` from the
# upload replace the defaults wholesale: a run's own rules are never mixed with the preset.
# An upload that names its own `rules_preset` but has no `rules` gets NO rules here, so the
# preset it names is used (see fill_preset_rules()), exactly as the pipeline does with that
# params file (default.yaml has no `rules`, so resolve_qpcr_rules() reads the preset).
# `base` is from qpcr_default_settings(); `uploaded` is a qpcr list or NULL. Pure: no file is read.
merge_uploaded_settings <- function(base, uploaded) {
  if (is.null(uploaded)) {
    return(base)
  }
  array_keys <- c("rules", "fields")
  merged <- merge_config(base, uploaded[setdiff(names(uploaded), array_keys)])
  # Replace (not merge) the two list-of-items keys when the upload has them.
  replacements <- uploaded[intersect(array_keys, names(uploaded))]
  merged[names(replacements)] <- replacements
  if ("rules_preset" %in% names(uploaded) && !"rules" %in% names(uploaded)) {
    merged$rules <- NULL # the default rules came from the DEFAULT preset; drop them
  }
  merged
}

# Settings with `rules` as a list of rule maps: unchanged when they have rules, else the rules
# read from their `rules_preset` (the same lookup as the pipeline: qpcr_rule_list() ->
# resolve_rules_preset_path(), working directory first, then the installed package).
# `qpcr` is a qpcr settings list, e.g. from merge_uploaded_settings(). Errors (class
# qpcr_config_error) when the preset cannot be found; the app only calls it on settings that
# passed check_uploaded_settings(), which reports that problem instead.
fill_preset_rules <- function(qpcr) {
  if (!is.null(qpcr[["rules"]])) {
    return(qpcr)
  }
  qpcr$rules <- qpcr_rule_list(qpcr)
  qpcr
}

# Check the settings an uploaded run config would give, WITHOUT looking for its files (the
# paths in it belong to another computer). Returns NA_character_ when the settings are fine,
# else one plain sentence saying what is wrong (it starts with the offending key, e.g.
# "`qpcr$rules[[2]]$role` 'x' is not allowed ..."). Any error counts as a problem, so a
# file with an unexpected structure is explained instead of crashing the app.
# `merged` is the result of merge_uploaded_settings(): a complete qpcr settings list.
check_uploaded_settings <- function(merged) {
  tryCatch(
    {
      validate_qpcr_config(list(qpcr = merged), check_files = FALSE)
      NA_character_
    },
    error = function(e) conditionMessage(e)
  )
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

# A bslib card that keeps the size its content asks for. bslib cards are "fill" items by
# default: inside a window-sized layout they shrink to share the screen height, which squashed
# the plots to a few pixels and let buttons be drawn over the end of a table. A static card
# (and card body) is as tall as its content, and the page scrolls instead.
# `title` is the header text; `...` is the card content.
static_card <- function(title, ...) {
  bslib::card(
    fill = FALSE,
    bslib::card_header(title),
    bslib::card_body(fillable = FALSE, fill = FALSE, ...)
  )
}

# A box for a DT table: the table is as tall as its rows (scrolling sideways when wide) and
# the elements after it (buttons, help text) come below it in normal flow. Used with
# DT::DTOutput(fill = FALSE).
table_box <- function(...) {
  shiny::div(class = "qpcr-table-box", style = "overflow-x: auto;", ...)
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
    # Pages scroll instead of squeezing their cards into the window height (see static_card()).
    fillable = FALSE,
    # config_problem: why an uploaded settings file was not applied (empty when it was fine).
    bslib::nav_panel("Upload", shiny::uiOutput("config_problem"), mod_upload_ui("upload")),
    bslib::nav_panel("QC", mod_qc_ui("qc")),
    bslib::nav_panel("Sample types", mod_rules_ui("rules")),
    bslib::nav_panel("Name fields", mod_names_ui("names")),
    # figures_gate: why figures are blocked (empty when every well is classified).
    bslib::nav_panel("Figures", shiny::uiOutput("figures_gate"), mod_figures_ui("figures")),
    bslib::nav_panel("Download", mod_download_ui("download"))
  )
}

# ---- server -------------------------------------------------------------------------------

#' The qPCR app server
#'
#' Wires upload -> sample-type rules and name fields (both editable) -> classify and parse
#' names -> QC -> figures -> download. Each step is a reactive, so changing an upstream input
#' re-runs only what depends on it. An uploaded run config is checked first; if it is not
#' valid it is explained on the Upload tab and the defaults stay in force.
#'
#' @param input,output,session Supplied by Shiny.
#' @param defaults_path Path of the defaults YAML (see [qpcr_default_settings()]).
#' @return Invisibly, a list of reactives (`settings`, `settings_rules`, `settings_names`,
#'   `wells_classified`, `wells_parsed`, `classification_ok`, `curve_status`, `config_problem`,
#'   `qpcr_current`, `analysis`, `figures_out`) so tests and later modules can reach them.
#' @export
qpcr_app_server <- function(input, output, session,
                            defaults_path = "modules/quantstudio/config/default.yaml") {
  # Defaults are read once per session (not reactive: they do not change while it runs).
  default_settings <- qpcr_default_settings(defaults_path)

  # ---- step 1: upload ----
  upload <- mod_upload_server(
    "upload",
    default_require_amp = default_settings$detection$require_amp,
    default_count_inconclusive = default_settings$detection$count_inconclusive %||% TRUE
  )

  # The uploaded run config's qpcr block and, when the file cannot be read, why. An
  # unreadable file raises a "silent" error with the reason (see read_or_explain()); it is
  # caught here so it cannot blank the whole app.
  uploaded <- shiny::reactive({
    tryCatch(
      list(qpcr = upload$loaded_config(), problem = NA_character_),
      shiny.silent.error = function(e) list(qpcr = NULL, problem = conditionMessage(e))
    )
  })

  # Why the uploaded config is not applied: it cannot be read, or its settings fail the same
  # checks the pipeline runs (minus the file-existence checks). NA when there is no problem.
  config_problem <- shiny::reactive({
    problem <- uploaded()$problem
    if (!is.na(problem) && nzchar(problem)) {
      return(problem)
    }
    if (is.null(uploaded()$qpcr)) {
      return(NA_character_)
    }
    check_uploaded_settings(merge_uploaded_settings(default_settings, uploaded()$qpcr))
  })

  output$config_problem <- shiny::renderUI({
    if (is.na(config_problem())) {
      return(NULL)
    }
    problem_alert(
      config_problem(),
      "This settings file was not applied, so the default settings are still in use. Fix it and upload it again."
    )
  })

  # Defaults, with the keys of an uploaded run config (if any, and only if it is valid) laid over them.
  settings <- shiny::reactive({
    if (is.na(config_problem())) {
      # fill_preset_rules(): an upload naming its own rules_preset (and no rules) uses that preset.
      fill_preset_rules(merge_uploaded_settings(default_settings, uploaded()$qpcr))
    } else {
      default_settings
    }
  })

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

  # The run's settings as they stand now: the defaults / uploaded config with the edited
  # rules and name fields laid over them. Same shape as the `qpcr` block of a run config.
  qpcr_current <- shiny::reactive({
    qpcr <- settings()
    qpcr$rules <- settings_rules()
    names_settings <- settings_names()
    qpcr$timepoint <- names_settings$timepoint
    qpcr$fields <- names_settings$fields
    qpcr$ignore_case <- names_settings$ignore_case
    qpcr
  })

  # Wells after classification and name parsing: the input to QC and the figures.
  # Uses the same helper as analyse_qpcr_run(), fed with the settings above.
  wells_parsed <- shiny::reactive(classify_and_parse_wells(upload$wells(), qpcr_current()))

  # Can figures be made? Every named well needs a rule. The Figures and Download tabs use
  # classification_ok() to decide whether to draw / offer a download; the message lists the
  # unmatched wells.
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
    }
    # Nothing to say once every well is classified: the figures are shown below.
  })

  # ---- step 3: QC ----
  curve_status <- shiny::reactive({
    assess_standard_curve(wells_parsed(), min_detected = settings()$standards$min_detected)
  })
  mod_qc_server("qc", wells_parsed, curve_status)

  # ---- step 4: figures and download ----
  # The analysis the figures and the bundle are made from (the same four parts as
  # analyse_qpcr_run()), built from the edited settings. req() keeps everything below quiet
  # (and the Figures tab shows the reason) until every named well has a sample type.
  analysis <- shiny::reactive({
    shiny::req(classification_ok())
    wells <- wells_parsed()
    list(
      # gate_copies(): copies only for targets with a valid curve (as in analyse_qpcr_run()).
      wells = gate_copies(wells, curve_status()),
      qc = check_run_qc(wells),
      curve_status = curve_status(),
      # Only fields that split samples group the replicates (see grouping_field_names()).
      summary = summarise_replicates(wells, field_names = grouping_field_names(qpcr_current()$fields)) |>
        gate_copies(curve_status())
    )
  })

  # Figure choices start from the defaults / uploaded config and come back as the user's choices.
  figures_out <- mod_figures_server(
    "figures", analysis = analysis, qpcr_settings = qpcr_current,
    initial = shiny::reactive(settings()$figures)
  )
  # What the params file in the bundle holds: the current settings plus the chosen figures.
  qpcr_for_bundle <- shiny::reactive({
    qpcr <- qpcr_current()
    qpcr$figures <- figures_out()$figures
    qpcr
  })
  mod_download_server(
    "download", analysis = analysis, plots = shiny::reactive(figures_out()$plots),
    qpcr_settings = qpcr_for_bundle, input_paths = upload$input_paths,
    input_names = upload$input_names, metadata = upload$metadata, ready = classification_ok
  )

  invisible(list(
    settings = settings, settings_rules = settings_rules, settings_names = settings_names,
    wells_classified = wells_classified, wells_parsed = wells_parsed,
    classification_ok = classification_ok, curve_status = curve_status,
    config_problem = config_problem, qpcr_current = qpcr_current, analysis = analysis,
    figures_out = figures_out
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
