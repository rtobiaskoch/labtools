# qpcr_mod_qc.R -- the "QC" tab of the qPCR app.
#
# Shows (1) one card per target saying whether copy numbers can be trusted and (2) a table
# of every well that failed a quality check. The checks themselves live in qpcr_qc.R
# (check_run_qc() and assess_standard_curve()); this file only displays their results.
# Wording is deliberately plain: the readers are bench scientists, not coders.

# ---- pure helpers ---------------------------------------------------------------------

# Short "what to do" hints added after a finding's own sentence (check_run_qc()'s `detail`),
# for the checks where the fix lives on another tab. Checks not listed need no hint, so a
# new check in check_run_qc() never breaks the tab.
qc_check_hints <- c(
  unclassified = "Add a rule for it on the Sample types tab.",
  empty_base_name = "Check the timepoint and field patterns on the Name fields tab."
)

# Prepare the QC rows for display: friendly column names and ONE explanation column
# ("What it means"): the finding's own sentence (with the Cq), then the hint when there is one.
# `qc` is the tibble from check_run_qc().
format_qc_table <- function(qc) {
  qc |>
    dplyr::mutate(
      hint = unname(qc_check_hints[.data$check]),
      meaning = dplyr::if_else(is.na(.data$hint), .data$detail, paste(.data$detail, .data$hint))
    ) |>
    dplyr::select(
      Well = "well_position", Target = "target", `Sample name` = "sample_name",
      Check = "check", `What it means` = "meaning"
    )
}

# One bslib value box for a target; `status` is one row of assess_standard_curve().
# Green when copies are available, amber (with the reason) when they are not. Slope and R²
# to 4 decimals (as on the standard-curve figure), so an R² of 0.9998 is not shown as 1.000.
make_curve_card <- function(status) {
  if (isTRUE(status$copies_available)) {
    bslib::value_box(
      title = status$target, value = "Copies available", theme = "success",
      shiny::p(sprintf("Standard curve: slope %.4f, R² %.4f, efficiency %.0f%%.",
                       status$slope, status$r2, status$efficiency)),
      shiny::p(paste(status$n_standards_detected, "standard wells amplified."))
    )
  } else {
    bslib::value_box(
      title = status$target, value = "Copies not available", theme = "warning",
      shiny::p(status$reason),
      shiny::p("Figures can still show Cq (the cycle number), which does not need a standard curve.")
    )
  }
}

# ---- module ---------------------------------------------------------------------------

#' QC tab: user interface
#'
#' @param id Module id (must match the id given to [mod_qc_server()]).
#' @return A bslib layout: one card per target, then the QC table.
#' @export
mod_qc_ui <- function(id) {
  ns <- shiny::NS(id)

  bslib::layout_columns(
    col_widths = 12, fill = FALSE,
    static_card("Can I show copy numbers?", shiny::uiOutput(ns("curve_cards"))),
    static_card(
      "Wells that need a second look",
      shiny::helpText("Upload your files on the Upload tab first. An empty table means no problems were found."),
      table_box(DT::DTOutput(ns("qc_table"), fill = FALSE))
    )
  )
}

#' QC tab: server logic
#'
#' Renders the QC table and a standard-curve card per target. Returns nothing.
#'
#' @param id Module id.
#' @param wells_parsed Reactive returning the classified and name-parsed wells tibble
#'   (what [check_run_qc()] expects).
#' @param curve_status Reactive returning the tibble from [assess_standard_curve()].
#' @return Called for its outputs; returns `NULL` invisibly.
#' @export
mod_qc_server <- function(id, wells_parsed, curve_status) {
  shiny::moduleServer(id, function(input, output, session) {

    output$curve_cards <- shiny::renderUI({
      status <- curve_status()
      # One card per target (a surveillance duplex plate has two).
      cards <- purrr::map(seq_len(nrow(status)), function(i) make_curve_card(status[i, ]))
      do.call(bslib::layout_columns, c(list(fill = FALSE), cards))
    })

    output$qc_table <- DT::renderDT({
      DT::datatable(
        format_qc_table(check_run_qc(wells_parsed())),
        rownames = FALSE, selection = "none",
        options = list(pageLength = 15, scrollX = TRUE)
      )
    })

    invisible(NULL)
  })
}
