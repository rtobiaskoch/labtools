# qpcr_mod_rules.R -- the "Sample types" tab of the qPCR app.
#
# One purpose: let a lab member edit the name-matching rules table (starts with / contains /
# ends with / regex -> sample type + role) and see at once, on an 8 x 12 plate, which wells
# each rule catches. The matching itself is classify_samples() (R/qpcr_rules.R) and the
# definition of a valid rule is find_rule_problem() (R/qpcr_config.R); this file only wires
# them to the browser. The module always returns the last VALID rules, so a half-typed
# edit never breaks the rest of the app.

# ---- pure helpers (no Shiny reactivity, so they can be tested directly) -------------

# Plain-language labels for the rule keys, used in problem messages.
qpcr_rule_field_labels <- c(
  match_type = "match_type", pattern = "pattern", sample_type = "sample_type", role = "role"
)

# What a new rule looks like when "Add rule" is pressed: valid, and a pattern that no real
# sample name will match, so adding a row never changes how wells are classified by itself.
new_rule_row <- function() {
  tibble::tibble(
    match_type = "starts_with", pattern = "edit_this_pattern",
    sample_type = "new type", role = "sample"
  )
}

# Make any rules input (a rules tibble, or the list of rule maps from a YAML file) a
# tibble with the four character columns. `rules` comes from the app's settings.
normalise_rules <- function(rules) {
  if (is.data.frame(rules)) {
    return(tibble::as_tibble(dplyr::mutate(rules[qpcr_rule_columns], dplyr::across(dplyr::everything(), as.character))))
  }
  rules_from_config(rules)
}

# Everything wrong with a rules table, as plain sentences (character(0) when it is fine).
# Structural problems (keys, vocab, empty pattern) come from the SAME checker as
# validate_qpcr_config(); then every rule is tried on a probe name so that an invalid
# regular expression is caught too (classify_samples() says which rule).
# `rules` is a rules tibble; `ignore_case` as in classify_samples().
describe_rule_problems <- function(rules, ignore_case = TRUE) {
  if (nrow(rules) == 0) {
    return("There are no rules. Add at least one rule.")
  }
  # One sentence per broken rule (first problem of each rule).
  structural <- purrr::map(seq_len(nrow(rules)), function(i) {
    problem <- find_rule_problem(as.list(rules[i, ]))
    if (is.null(problem)) {
      return(NULL)
    }
    where <- if (is.null(problem$field)) "" else paste0(" (", qpcr_rule_field_labels[[problem$field]], ")")
    paste0("Rule ", i, where, ": ", problem$text)
  })
  structural <- unlist(purrr::compact(structural))
  if (length(structural) > 0) {
    return(structural)
  }
  # Structure is fine: now catch patterns that cannot be compiled (regex rules).
  tryCatch(
    {
      classify_samples(tibble::tibble(sample_name = "probe"), rules, ignore_case = ignore_case)
      character()
    },
    qpcr_rule_error = function(e) conditionMessage(e)
  )
}

# Named wells that match no rule, one entry per well, as "H7 (_p1_d6)".
# `wells` is a classified wells tibble (sample_name, sample_type, well_position).
list_unmatched_wells <- function(wells) {
  unmatched <- wells |>
    dplyr::distinct(dplyr::pick(dplyr::all_of(c("well_position", "sample_name", "sample_type")))) |>
    dplyr::filter(!is.na(.data$sample_name), is.na(.data$sample_type))
  # paste0() on zero-length vectors would give " ()" (one string), not nothing.
  if (nrow(unmatched) == 0) {
    return(character())
  }
  paste0(unmatched$well_position, " (", unmatched$sample_name, ")")
}

# ---- module ---------------------------------------------------------------------------

#' Sample types tab: user interface
#'
#' @param id Module id (must match the id given to [mod_rules_server()]).
#' @return A bslib layout: the editable rules table with its buttons, and the plate grid.
#' @export
mod_rules_ui <- function(id) {
  ns <- shiny::NS(id)

  bslib::layout_columns(
    col_widths = c(7, 5), fill = FALSE,
    static_card(
      "Rules (the first matching rule wins)",
      shiny::helpText(
        "Double-click a cell to edit it. Match type: starts_with, contains, ends_with or regex. ",
        "Role: sample, standard, neg_control or pos_control. ",
        "Select a row, then use the buttons to move or remove it."
      ),
      table_box(DT::DTOutput(ns("rules_table"), fill = FALSE)),
      shiny::div(
        class = "d-flex flex-wrap gap-2 mt-2",
        shiny::actionButton(ns("add_rule"), "Add rule"),
        shiny::actionButton(ns("remove_rule"), "Remove selected"),
        shiny::actionButton(ns("move_up"), "Move up"),
        shiny::actionButton(ns("move_down"), "Move down"),
        shiny::downloadButton(ns("save_rules"), "Save rules preset")
      ),
      shiny::fileInput(ns("preset_file"), "Load a rules preset (.yaml)", accept = c(".yaml", ".yml")),
      shiny::uiOutput(ns("rule_problems"))
    ),
    static_card(
      "Plate",
      shiny::helpText("Hover over a tile to see the full sample name."),
      plotly::plotlyOutput(ns("plate"), height = "380px", fill = FALSE),
      shiny::uiOutput(ns("unmatched_wells"))
    )
  )
}

#' Sample types tab: server logic
#'
#' The rules start from `initial_rules` and can be edited cell by cell, added, removed,
#' reordered, loaded from a preset file and saved to one. After every change the rules
#' are checked (see [validate_qpcr_config()] for the rule checks); problems are shown
#' inline in plain language and the module keeps returning the last valid rules.
#'
#' @param id Module id.
#' @param wells Reactive: wells from the Upload tab (needs `sample_name`, `well_position`).
#' @param initial_rules Reactive: the starting rules, as a rules tibble or a list of rule
#'   maps (as read from YAML). When it changes (e.g. a run.yaml is uploaded) edits restart
#'   from the new rules.
#' @param ignore_case Reactive: `TRUE` to ignore upper/lower case when matching.
#' @return A reactive rules tibble (`match_type`, `pattern`, `sample_type`, `role`).
#' @export
mod_rules_server <- function(id, wells, initial_rules, ignore_case = shiny::reactive(TRUE)) {
  shiny::moduleServer(id, function(input, output, session) {

    # The rules the module started from (a tibble), from the app's settings.
    initial_table <- shiny::reactive(normalise_rules(initial_rules()))

    # ---- state: the user's edited table and the last table that passed the checks ----
    # Each is list(source = <initial table it was made from>, value = <table>) so that
    # a new initial rule set discards old edits (see current_state_value()).
    edited_state <- shiny::reactiveVal(NULL)
    last_valid_state <- shiny::reactiveVal(NULL)

    # The table being edited (may be invalid while the user is mid-edit).
    working_table <- shiny::reactive({
      current_state_value(edited_state(), initial_table()) %||% initial_table()
    })

    # Problems with the table being edited (empty when it is valid).
    problems <- shiny::reactive(describe_rule_problems(working_table(), ignore_case()))

    # Remember the working table whenever it passes the checks.
    shiny::observeEvent(working_table(), {
      if (length(problems()) == 0) {
        last_valid_state(list(source = initial_table(), value = working_table()))
      }
    })

    # What the rest of the app sees: the working table when valid, else the last valid one.
    valid_rules <- shiny::reactive({
      if (length(problems()) == 0) {
        return(working_table())
      }
      current_state_value(last_valid_state(), initial_table()) %||% working_table()
    })

    # Store a new working table (from an edit, button or preset).
    set_table <- function(new_table) {
      edited_state(list(source = initial_table(), value = new_table))
    }

    # A message from the preset loader (read errors), shown with the rule problems.
    load_problem <- shiny::reactiveVal(character())

    # ---- the editable table ----
    # The table is drawn again whenever the initial rules change (reading initial_table()
    # makes that a dependency; e.g. a run.yaml is uploaded). The user's own changes go
    # through the proxy (replaceData with clearSelection = "none") so the browser keeps
    # the row selection and scroll position; working_table() is isolated so each edit does
    # not redraw the whole table.
    output$rules_table <- DT::renderDT({
      initial_table()
      DT::datatable(
        shiny::isolate(working_table()),
        rownames = FALSE, editable = "cell", selection = "single",
        colnames = c("Match type", "Pattern", "Sample type (label on plots)", "Role"),
        options = list(dom = "t", paging = FALSE, ordering = FALSE)
      )
    })
    table_proxy <- DT::dataTableProxy("rules_table", session = session)
    show_table <- function(new_table) {
      # clearSelection = "none": by default replaceData() deselects every row, and the user
      # would have to re-select before pressing Move up / Remove again.
      DT::replaceData(table_proxy, new_table, resetPaging = FALSE, rownames = FALSE,
                      clearSelection = "none")
    }

    # Select the single selected row (NULL when none).
    selected_row <- function() {
      selected <- input$rules_table_rows_selected
      if (length(selected) == 1) selected else NULL
    }

    shiny::observeEvent(input$rules_table_cell_edit, {
      edit <- input$rules_table_cell_edit
      load_problem(character())
      set_table(apply_cell_edit(working_table(), edit$row, edit$col, edit$value))
      show_table(working_table())
    })

    shiny::observeEvent(input$add_rule, {
      load_problem(character())
      set_table(dplyr::bind_rows(working_table(), new_rule_row()))
      show_table(working_table())
      DT::selectRows(table_proxy, nrow(working_table()))
    })

    shiny::observeEvent(input$remove_rule, {
      row <- selected_row()
      if (is.null(row)) {
        shiny::showNotification("Select a rule row first.", type = "message")
        return()
      }
      set_table(working_table()[-row, ])
      show_table(working_table())
      # Keep a row selected: the one that moved into the removed row's place (or the last).
      DT::selectRows(table_proxy, if (nrow(working_table()) == 0) NULL else min(row, nrow(working_table())))
    })

    # Swap the selected row with its neighbour (offset -1 = up, +1 = down).
    move_selected <- function(offset) {
      row <- selected_row()
      table <- working_table()
      target <- if (is.null(row)) NA_integer_ else row + offset
      if (is.null(row) || target < 1 || target > nrow(table)) {
        return()
      }
      new_order <- replace(seq_len(nrow(table)), c(row, target), c(target, row))
      set_table(table[new_order, ])
      show_table(working_table())
      DT::selectRows(table_proxy, target)
    }
    shiny::observeEvent(input$move_up, move_selected(-1))
    shiny::observeEvent(input$move_down, move_selected(1))

    # ---- presets ----
    shiny::observeEvent(input$preset_file, {
      loaded <- tryCatch(
        read_rules_preset(input$preset_file$datapath),
        error = function(e) e
      )
      if (inherits(loaded, "error")) {
        load_problem(paste0(
          "Could not read '", input$preset_file$name, "' as a rules preset (a YAML list of rules): ",
          conditionMessage(loaded)
        ))
        return()
      }
      preset_problems <- describe_rule_problems(loaded, ignore_case())
      if (length(preset_problems) > 0) {
        load_problem(paste0("'", input$preset_file$name, "' was not loaded. ", preset_problems))
        return()
      }
      load_problem(character())
      set_table(loaded)
      show_table(working_table())
    })

    # The file is written by write_rules_preset() into the temp file Shiny hands us.
    output$save_rules <- shiny::downloadHandler(
      filename = function() "qpcr_rules.yaml",
      content = function(file) write_rules_preset(valid_rules(), file)
    )

    # ---- what the user sees ----
    output$rule_problems <- shiny::renderUI({
      shown <- c(load_problem(), problems())
      problem_alert(shown, "Your rules were not applied. The last valid rules are still in use:")
    })

    # Wells with sample types from the valid rules.
    classified <- shiny::reactive(classify_samples(wells(), valid_rules(), ignore_case()))

    # Tiles carry no text (long names overlap); the full name is in the hover tooltip.
    output$plate <- plotly::renderPlotly({
      plate <- classified() |>
        dplyr::distinct(dplyr::pick(dplyr::all_of(c("well_position", "sample_name", "sample_type"))))
      plotly::ggplotly(plot_platemap_preview(plate, show_names = FALSE, hover = TRUE), tooltip = "text")
    })

    output$unmatched_wells <- shiny::renderUI({
      unmatched <- list_unmatched_wells(classified())
      if (length(unmatched) == 0) {
        return(shiny::p(class = "text-success", "Every named well matches a rule."))
      }
      shiny::div(
        class = "text-danger",
        shiny::strong("Unmatched wells (add a rule for them):"),
        shiny::p(paste(unmatched, collapse = ", "))
      )
    })

    valid_rules
  })
}
