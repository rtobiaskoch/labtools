# qpcr_mod_qc.R -- the "QC" tab of the qPCR app.
#
# Shows (1) one card per target saying whether copy numbers can be trusted and (2) a table
# of every well that failed a quality check. The checks themselves live in qpcr_qc.R
# (check_run_qc() and assess_standard_curve()); this file only displays their results.
# Wording is deliberately plain: the readers are bench scientists, not coders.

# ---- pure helpers ---------------------------------------------------------------------

# Plain-language explanation of each QC check name, for the "What it means" column.
# Names not listed here are shown as-is, so a new check in check_run_qc() never breaks the tab.
qc_check_explanations <- c(
  ntc_conflict = "A no-template control amplified, or a well was both a control and a standard.",
  cq_without_amp = "QuantStudio gave a Cq but did not call the well as amplified (NO_AMP).",
  unclassified = "No sample-type rule matches this name (set rules on the Sample types tab).",
  empty_base_name = "Nothing is left of the name after removing the timepoint and fields."
)

# Prepare the QC rows for display: friendly column names, plus the explanation column.
# `qc` is the tibble from check_run_qc().
format_qc_table <- function(qc) {
  qc |>
    dplyr::mutate(
      meaning = unname(dplyr::coalesce(qc_check_explanations[.data$check], .data$detail))
    ) |>
    dplyr::select(
      Well = "well_position", Target = "target", `Sample name` = "sample_name",
      Check = "check", `What it means` = "meaning", Detail = "detail"
    )
}

# One bslib value box for a target; `status` is one row of assess_standard_curve().
# Green when copies are available, amber (with the reason) when they are not.
make_curve_card <- function(status) {
  if (isTRUE(status$copies_available)) {
    bslib::value_box(
      title = status$target, value = "Copies available", theme = "success",
      shiny::p(sprintf("Standard curve: slope %.2f, R² %.3f, efficiency %.0f%%.",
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
    col_widths = 12,
    bslib::card(
      bslib::card_header("Can I show copy numbers?"),
      shiny::uiOutput(ns("curve_cards"))
    ),
    bslib::card(
      bslib::card_header("Wells that need a second look"),
      shiny::helpText("Upload your files on the Upload tab first. An empty table means no problems were found."),
      DT::DTOutput(ns("qc_table"))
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
