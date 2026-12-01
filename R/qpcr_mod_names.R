# qpcr_mod_names.R -- the "Name fields" tab of the qPCR app.
#
# One purpose: let a lab member describe what is hidden in the sample names (the timepoint
# such as "_d2", reference labels such as "_S" = stock, and extra fields such as the plate
# "_p1") and check the result in a live preview table. Parsing itself is
# parse_name_fields() (R/qpcr_names.R); this file edits the settings and shows the outcome.
# The module returns the last VALID settings, in the same shape as the run.yaml
# `timepoint` and `fields` keys, so a half-typed pattern never breaks the rest of the app.

# ---- constants and pure helpers (testable without Shiny) --------------------------------

# Text shown in the preview where a name has no base name / no timepoint (highlighted too).
qpcr_empty_base_label <- "(empty)"
qpcr_no_timepoint_label <- "(no timepoint)"

# Settings used when the app gives no initial settings (the module can run on its own).
# They mirror modules/quantstudio/config/default.yaml, which the app passes in normally.
qpcr_names_fallback <- list(
  timepoint = list(mode = "simple", pattern = "_d", reference_labels = list("_S" = "S")),
  fields = list()
)

# Starting values for the new-row buttons: valid, and a pattern no real name should match.
new_reference_row <- function() tibble::tibble(key = "_new", label = "new")
# `group` is kept as text ("TRUE"/"FALSE") like every other cell of the editable table
# (apply_cell_edit() writes text); table_to_fields() turns it back into TRUE/FALSE.
new_field_row <- function() {
  tibble::tibble(name = "new_field", mode = "simple", pattern = "_new", type = "number", group = "TRUE")
}

# Fill any missing part of the initial settings from the fallback.
# `initial` is list(timepoint, fields), or NULL.
complete_name_settings <- function(initial) {
  list(
    timepoint = initial$timepoint %||% qpcr_names_fallback$timepoint,
    fields = initial$fields %||% qpcr_names_fallback$fields
  )
}

# Reference labels (a named list: token -> label) as a two-column table, and back.
references_to_table <- function(reference_labels) {
  tibble::tibble(
    key = as.character(names(reference_labels) %||% character()),
    label = as.character(unlist(reference_labels) %||% character())
  )
}
table_to_references <- function(table) {
  # as.list() on a named character vector keeps the order and duplicate names.
  as.list(rlang::set_names(table$label, table$key))
}

# Fields (a list of maps) as a table with columns name, mode, pattern, type, group, and back.
# `group` is TRUE when a field splits samples (the default) and FALSE for a field such as
# the plate that is only parsed and shown. In the table it is text, so an edit cannot turn
# the column into a different type.
fields_to_table <- function(fields) {
  purrr::map(fields, function(field) {
    tibble::tibble(
      name = as.character(field$name %||% ""), mode = as.character(field$mode %||% "simple"),
      pattern = as.character(field$pattern %||% ""), type = as.character(field$type %||% "number"),
      group = as.character(field$group %||% TRUE)
    )
  }) |>
    purrr::list_rbind() |>
    dplyr::bind_rows(tibble::tibble(name = character(), mode = character(), pattern = character(),
                                    type = character(), group = character()))
}
table_to_fields <- function(table) {
  purrr::pmap(table, function(name, mode, pattern, type, group) {
    # "TRUE"/"true"/"FALSE"/"false" -> logical; anything else -> NA, which
    # describe_name_problems() reports.
    list(name = name, mode = mode, pattern = pattern, type = type, group = as.logical(group))
  })
}

# Everything wrong with the name settings, as plain sentences (character(0) when fine).
# Patterns are checked with build_token_regex(), the builder parse_name_fields() itself
# uses, so "fine here" means "parses". `timepoint` is list(mode, pattern, reference_labels),
# `fields` a list of list(name, mode, pattern, type, group).
describe_name_problems <- function(timepoint, fields, ignore_case = TRUE) {
  # The message of the name error a pattern raises, or NULL when the pattern is fine.
  pattern_problem <- function(mode, pattern, type = "number") {
    tryCatch(
      {
        build_token_regex(mode %||% "simple", pattern, type = type, ignore_case = ignore_case)
        NULL
      },
      qpcr_name_error = function(e) conditionMessage(e)
    )
  }

  timepoint_problem <- pattern_problem(timepoint$mode, timepoint$pattern)
  timepoint_text <- if (is.null(timepoint_problem)) NULL else paste0("Timepoint: ", timepoint_problem)

  # Reference labels: each needs a token, and a token may be used only once.
  reference_keys <- names(timepoint$reference_labels) %||% character()
  reference_text <- c(
    if (any(!nzchar(reference_keys))) "Reference labels: every label needs its text in the name (e.g. _S).",
    if (anyDuplicated(reference_keys[nzchar(reference_keys)]) > 0) {
      paste0("Reference labels: '", paste(unique(reference_keys[duplicated(reference_keys)]), collapse = "', '"),
             "' is used more than once.")
    }
  )

  # Fields: a usable, unused, non-reserved name and a pattern that parses.
  reserved <- c(qpcr_reserved_columns, qpcr_summary_columns)
  field_names <- purrr::map_chr(fields, ~ .x$name %||% "")
  field_text <- purrr::map(seq_along(fields), function(i) {
    field <- fields[[i]]
    field_name <- field_names[[i]]
    problem <- if (!nzchar(field_name)) {
      "the name is empty. Give the field a name (it becomes a column and a plot grouping)."
    } else if (field_name %in% reserved) {
      paste0("'", field_name, "' is already a column of the wells or summary table. Choose another name.")
    } else if (field_name %in% field_names[seq_len(i - 1)]) {
      paste0("the name '", field_name, "' is already used by an earlier field.")
    } else if (!is.null(field$group) &&
               !(is.logical(field$group) && length(field$group) == 1 && !is.na(field$group))) {
      "the Group column must be TRUE (splits samples) or FALSE (shown only, e.g. the plate)."
    } else {
      pattern_problem(field$mode, field$pattern, field$type %||% "number")
    }
    if (is.null(problem)) NULL else paste0("Field ", i, ": ", problem)
  }) |>
    purrr::compact() |>
    unlist()

  c(timepoint_text, reference_text, field_text)
}

# The preview table: one row per distinct named sample, with what the settings extract.
# `wells` needs `sample_name`; the other arguments are the name settings.
# Returns sample_name, base_name, timepoint_label and one column per field.
build_names_preview <- function(wells, timepoint, fields, ignore_case = TRUE) {
  wells |>
    dplyr::filter(!is.na(.data$sample_name)) |>
    dplyr::distinct(.data$sample_name) |>
    parse_name_fields(timepoint, fields, ignore_case) |>
    dplyr::select(dplyr::all_of(c("sample_name", "base_name", "timepoint_label")),
                  dplyr::any_of(purrr::map_chr(fields, "name")))
}

# Turn the preview into display text: every column a character column, with markers where
# the base name is empty or no timepoint was found (the table highlights those markers).
format_names_preview <- function(preview) {
  preview |>
    dplyr::mutate(
      base_name = dplyr::if_else(.data$base_name == "", qpcr_empty_base_label, .data$base_name),
      timepoint_label = dplyr::coalesce(.data$timepoint_label, qpcr_no_timepoint_label),
      dplyr::across(dplyr::everything(), as.character)
    )
}

# ---- module ---------------------------------------------------------------------------

#' Name fields tab: user interface
#'
#' @param id Module id (must match the id given to [mod_names_server()]).
#' @return A bslib layout: the timepoint, reference-label and field editors and the preview.
#' @export
mod_names_ui <- function(id) {
  ns <- shiny::NS(id)

  bslib::layout_columns(
    col_widths = c(5, 7), fill = FALSE,
    static_card(
      "Timepoint",
      # Mode and pattern are drawn by the server so they start from the initial settings.
      shiny::uiOutput(ns("timepoint_controls")),
      shiny::helpText("Simple: the text before the day number, e.g. _d finds _d2 as day 2. ",
                      "Regex: a regular expression with ONE group around the day, e.g. -day(\\d+)$."),
      shiny::h6("Reference labels (plotted before day 0)"),
      table_box(DT::DTOutput(ns("reference_table"), fill = FALSE)),
      shiny::div(
        class = "d-flex gap-2 mt-2",
        shiny::actionButton(ns("add_reference"), "Add label"),
        shiny::actionButton(ns("remove_reference"), "Remove selected")
      ),
      shiny::h6(class = "mt-3", "Extra name fields (e.g. plate from _p1)"),
      table_box(DT::DTOutput(ns("fields_table"), fill = FALSE)),
      shiny::div(
        class = "d-flex gap-2 mt-2",
        shiny::actionButton(ns("add_field"), "Add field"),
        shiny::actionButton(ns("remove_field"), "Remove selected")
      ),
      shiny::helpText("Field mode: simple or regex. Type: number or text. Group: TRUE if samples that ",
                      "differ in this field are different samples (a separate line); FALSE for a field such as ",
                      "the plate, which is only shown on hover."),
      shiny::uiOutput(ns("name_problems"))
    ),
    static_card(
      "Preview: sample name -> parts",
      shiny::helpText("Red: nothing is left of the name. Yellow: no timepoint was found."),
      table_box(DT::DTOutput(ns("names_preview"), fill = FALSE))
    )
  )
}

#' Name fields tab: server logic
#'
#' Edits the `timepoint` and `fields` settings (same shape as in run.yaml) and previews what
#' they extract from the sample names. Problems are shown inline in plain language and the
#' module keeps returning the last valid settings.
#'
#' @param id Module id.
#' @param wells_classified Reactive: wells with a `sample_name` column (for the preview).
#' @param initial Reactive: the starting settings, `list(timepoint = , fields = )`, or
#'   `NULL` for the defaults. When it changes (e.g. a run.yaml is uploaded) edits restart.
#' @param ignore_case Reactive: `TRUE` to ignore upper/lower case in the patterns.
#' @return A reactive `list(timepoint = list(mode, pattern, reference_labels), fields = list(...))`.
#' @export
mod_names_server <- function(id, wells_classified, initial, ignore_case = shiny::reactive(TRUE)) {
  shiny::moduleServer(id, function(input, output, session) {

    initial_settings <- shiny::reactive(complete_name_settings(initial()))

    # ---- state: the two tables (reference labels, fields), as edited by the user ----
    # list(source = <initial settings>, value = <table>); see current_state_value().
    reference_state <- shiny::reactiveVal(NULL)
    fields_state <- shiny::reactiveVal(NULL)
    last_valid_state <- shiny::reactiveVal(NULL)

    reference_table <- shiny::reactive({
      current_state_value(reference_state(), initial_settings()) %||%
        references_to_table(initial_settings()$timepoint$reference_labels)
    })
    fields_table <- shiny::reactive({
      current_state_value(fields_state(), initial_settings()) %||%
        fields_to_table(initial_settings()$fields)
    })

    # ---- timepoint controls (values start from the initial settings) ----
    output$timepoint_controls <- shiny::renderUI({
      timepoint <- initial_settings()$timepoint
      shiny::tagList(
        shiny::selectInput(session$ns("tp_mode"), "Mode", c("simple", "regex"),
                           selected = timepoint$mode %||% "simple"),
        shiny::textInput(session$ns("tp_pattern"), "Pattern", value = timepoint$pattern %||% "")
      )
    })

    # The settings as currently entered (before checking). Until the browser has sent its
    # inputs they fall back to the initial values.
    entered_settings <- shiny::reactive({
      initial_timepoint <- initial_settings()$timepoint
      list(
        timepoint = list(
          mode = input$tp_mode %||% initial_timepoint$mode %||% "simple",
          pattern = input$tp_pattern %||% initial_timepoint$pattern %||% "",
          reference_labels = table_to_references(reference_table())
        ),
        fields = table_to_fields(fields_table())
      )
    })

    problems <- shiny::reactive({
      entered <- entered_settings()
      describe_name_problems(entered$timepoint, entered$fields, ignore_case())
    })

    shiny::observeEvent(entered_settings(), {
      if (length(problems()) == 0) {
        last_valid_state(list(source = initial_settings(), value = entered_settings()))
      }
    })

    # What the rest of the app sees: the entered settings when valid, else the last valid ones.
    valid_settings <- shiny::reactive({
      if (length(problems()) == 0) {
        return(entered_settings())
      }
      current_state_value(last_valid_state(), initial_settings()) %||% entered_settings()
    })

    # ---- the two editable tables ----
    # Drawn again when the initial settings change (the renderDT blocks read
    # initial_settings()); the user's own changes go through the proxy, which keeps the
    # row selection (clearSelection = "none").
    draw_table <- function(table, column_names) {
      DT::datatable(
        shiny::isolate(table()), rownames = FALSE, editable = "cell", selection = "single",
        colnames = column_names, options = list(dom = "t", paging = FALSE, ordering = FALSE)
      )
    }
    output$reference_table <- DT::renderDT({
      initial_settings()
      draw_table(reference_table, c("Text in the name", "Label on the plot"))
    })
    output$fields_table <- DT::renderDT({
      initial_settings()
      draw_table(fields_table, c("Field name", "Mode", "Pattern", "Type", "Group"))
    })
    reference_proxy <- DT::dataTableProxy("reference_table", session = session)
    fields_proxy <- DT::dataTableProxy("fields_table", session = session)

    # Edit / add / remove for one table. `prefix` names its buttons ("add_<prefix>",
    # "remove_<prefix>"); `table_id` is its DT output id; `state`, `table` and `proxy` are its
    # reactiveVal, reactive and DT proxy; `new_row` is a function giving the row "Add" appends.
    wire_table <- function(prefix, table_id, state, table, proxy, new_row) {
      store <- function(new_table) {
        state(list(source = initial_settings(), value = new_table))
        DT::replaceData(proxy, new_table, resetPaging = FALSE, rownames = FALSE,
                        clearSelection = "none")
      }
      shiny::observeEvent(input[[paste0(table_id, "_cell_edit")]], {
        edit <- input[[paste0(table_id, "_cell_edit")]]
        store(apply_cell_edit(table(), edit$row, edit$col, edit$value))
      })
      shiny::observeEvent(input[[paste0("add_", prefix)]], {
        store(dplyr::bind_rows(table(), new_row()))
      })
      shiny::observeEvent(input[[paste0("remove_", prefix)]], {
        row <- input[[paste0(table_id, "_rows_selected")]]
        if (length(row) != 1) {
          shiny::showNotification("Select a row first.", type = "message")
          return()
        }
        store(table()[-row, ])
        # Keep a row selected: the one that moved into the removed row's place (or the last).
        DT::selectRows(proxy, if (nrow(table()) == 0) NULL else min(row, nrow(table())))
      })
    }
    wire_table("reference", "reference_table", reference_state, reference_table,
               reference_proxy, new_reference_row)
    wire_table("field", "fields_table", fields_state, fields_table, fields_proxy, new_field_row)

    # ---- what the user sees ----
    output$name_problems <- shiny::renderUI({
      problem_alert(problems(), "These settings were not applied. The last valid settings are still in use:")
    })

    # The preview parses with the valid settings (so it always shows something sensible).
    names_preview <- shiny::reactive({
      settings <- valid_settings()
      build_names_preview(wells_classified(), settings$timepoint, settings$fields, ignore_case())
    })

    output$names_preview <- DT::renderDT({
      shown <- format_names_preview(names_preview())
      DT::datatable(shown, rownames = FALSE, selection = "none",
                    options = list(pageLength = 15, dom = "tip")) |>
        DT::formatStyle("base_name", backgroundColor = DT::styleEqual(qpcr_empty_base_label, "#f8d7da")) |>
        DT::formatStyle("timepoint_label",
                        backgroundColor = DT::styleEqual(qpcr_no_timepoint_label, "#fff3cd"))
    })

    valid_settings
  })
}
