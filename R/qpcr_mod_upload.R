# qpcr_mod_upload.R -- the "Upload" tab of the qPCR app.
#
# One purpose: turn the files a lab member picks (QuantStudio export, 8 x 12 platemap and,
# optionally, a run.yaml from an earlier session) into tidy reactives for the rest of the
# app. Reading is done by the exported readers in qpcr_read.R / qpcr_platemap.R; this file
# only wires them to the browser and shows what was read. Shiny stores uploaded files under
# tempdir(), so nothing is written anywhere else.

# ---- pure helpers (no Shiny reactivity, so they can be tested directly) -------------

# Run `read_fn()` and, if it fails, stop the calling output with the reader's own message.
# shiny::validate(need(FALSE, msg)) is what makes Shiny show `msg` in place of the output
# (instead of a red "An error has occurred"). `read_fn` is a function of no arguments.
read_or_explain <- function(read_fn) {
  result <- tryCatch(read_fn(), error = function(e) e)
  if (inherits(result, "error")) {
    shiny::validate(shiny::need(FALSE, conditionMessage(result)))
  }
  result
}

# Plain-language label for the export format found by detect_quantstudio_format().
describe_export_format <- function(format) {
  labels <- c(
    classic = "Classic QuantStudio results workbook",
    da_standard_curve = "Design & Analysis 'Standard Curve Result' export (copies available)",
    da_results = "Design & Analysis 'Results' export (no copy numbers)"
  )
  unname(labels[format] %||% format)
}

# Colour of a named well that matches no rule (the "Sample types" tab shows these in red).
qpcr_unmatched_colour <- "#E41A1C"

# Fill colours for the plate preview, as a named vector (name = status shown in `status`).
# Sample types get a qualitative ColorBrewer palette (Set3, interpolated beyond 12 types),
# unmatched named wells red, blank wells light grey, and (before any classification)
# named wells light blue. `sample_types` is the character vector of distinct types.
plate_fill_colours <- function(sample_types) {
  n_types <- length(sample_types)
  type_colours <- if (n_types == 0) {
    character()
  } else if (n_types <= 12) {
    RColorBrewer::brewer.pal(max(3, n_types), "Set3")[seq_len(n_types)]
  } else {
    grDevices::colorRampPalette(RColorBrewer::brewer.pal(12, "Set3"))(n_types)
  }
  c(
    rlang::set_names(type_colours, sample_types),
    unmatched = qpcr_unmatched_colour,
    named = RColorBrewer::brewer.pal(3, "Blues")[[1]],
    blank = RColorBrewer::brewer.pal(3, "Greys")[[1]]
  )
}

#' Plot the platemap as an 8 x 12 plate
#'
#' One tile per well, labelled with the sample name, so a lab member can check at a glance
#' that the platemap they uploaded is the one they meant. Blank wells are light grey.
#' If `platemap` also has a `sample_type` column (wells after [classify_samples()],
#' reduced to one row per well), tiles are coloured by sample type and named wells with
#' no sample type ("unmatched") are red.
#'
#' @param platemap Tibble with `well_position` and `sample_name` (e.g. from
#'   [read_platemap()]), optionally with `sample_type`.
#' @param show_names `TRUE` (default) writes the sample name on each tile. Long names overlap
#'   on a plate this small, so the Sample types tab turns it off and uses `hover` instead.
#' @param hover `TRUE` adds a `text` column to the plot data (`"H7: <sample name> - <type>"`)
#'   and maps it, so [plotly::ggplotly()] with `tooltip = "text"` shows it on hover.
#' @return A ggplot object.
#' @export
plot_platemap_preview <- function(platemap, show_names = TRUE, hover = FALSE) {
  is_classified <- "sample_type" %in% names(platemap)
  plate <- platemap |>
    dplyr::mutate(
      # "A1" -> row letter "A" and column number 1 (well_position is letter + number).
      row_letter = stringr::str_sub(.data$well_position, 1, 1),
      column_number = as.integer(stringr::str_sub(.data$well_position, 2)),
      has_name = !is.na(.data$sample_name),
      # What decides the tile colour: the sample type once classified, else named/blank.
      status = if (is_classified) {
        dplyr::case_when(
          !is.na(.data$sample_type) ~ .data$sample_type,
          .data$has_name ~ "unmatched",
          TRUE ~ "blank"
        )
      } else {
        dplyr::if_else(.data$has_name, "named", "blank")
      }
    )
  if (hover) {
    plate <- dplyr::mutate(plate, text = dplyr::if_else(
      .data$has_name, paste0(.data$well_position, ": ", .data$sample_name, " - ", .data$status),
      paste0(.data$well_position, ": blank")
    ))
  }
  sample_types <- if (is_classified) sort(unique(stats::na.omit(plate$sample_type))) else character()
  # Legend only for the sample types (and "unmatched" when there is any), not for "blank".
  legend_breaks <- if (is_classified) c(sample_types, intersect("unmatched", plate$status)) else NULL

  # `text` is mapped for the whole plot (not a layer) so ggplot2 does not warn about an unknown
  # aesthetic; only plotly uses it.
  base_mapping <- if (hover) {
    ggplot2::aes(x = .data$column_number, y = .data$row_letter, text = .data$text)
  } else {
    ggplot2::aes(x = .data$column_number, y = .data$row_letter)
  }
  name_layer <- if (show_names) {
    # na.rm: blank wells have no label, which is expected, not a warning.
    ggplot2::geom_text(ggplot2::aes(label = .data$sample_name), size = 2.4, na.rm = TRUE)
  }

  ggplot2::ggplot(plate, base_mapping) +
    ggplot2::geom_tile(ggplot2::aes(fill = .data$status), colour = "white") +
    name_layer +
    # Row A at the top and columns 1-12 along the top, like the physical plate.
    ggplot2::scale_y_discrete(limits = rev, name = "Row") +
    ggplot2::scale_x_continuous(breaks = 1:12, position = "top", name = "Column", expand = c(0, 0)) +
    ggplot2::scale_fill_manual(
      values = plate_fill_colours(sample_types),
      breaks = legend_breaks,
      name = "Sample type",
      guide = if (is_classified) "legend" else "none"
    ) +
    ggplot2::theme_classic() +
    ggplot2::theme(axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank())
}

# ---- module ---------------------------------------------------------------------------

#' Upload tab: user interface
#'
#' @param id Module id (must match the id given to [mod_upload_server()]).
#' @return A bslib layout (sidebar with the file inputs, run info and plate preview).
#' @export
mod_upload_ui <- function(id) {
  ns <- shiny::NS(id)

  bslib::layout_sidebar(
    fillable = FALSE, fill = FALSE,
    sidebar = bslib::sidebar(
      width = 340,
      # "always": the file inputs live here, so it must never start (or be left) collapsed.
      # The default is decided once at page load from the window width and can start closed
      # in a narrow or not-yet-laid-out frame (e.g. a hosted page).
      open = "always",
      # Fills the whole app from a small made-up plate (see qpcr_example_path()); the file
      # inputs below cannot be filled from code, so the server treats this as another source.
      shiny::actionButton(ns("use_example"), "Use example data", class = "btn-outline-primary w-100"),
      shiny::helpText("A small made-up plate to try the app: standards, two samples over time, ",
                      "a negative and a positive control. Or upload your own files below."),
      shiny::hr(),
      shiny::fileInput(ns("results"), "1. QuantStudio results (.xls / .xlsx)",
                       accept = c(".xls", ".xlsx")),
      shiny::fileInput(ns("platemap"), "2. Platemap (.csv, 8 rows x 12 columns)",
                       accept = ".csv"),
      shiny::fileInput(ns("run_config"),
                       "Optional: settings from an earlier session (params_<name>.yaml or run.yaml)",
                       accept = c(".yaml", ".yml")),
      shiny::helpText("Upload the 'Standard Curve Result' export from QuantStudio if you want ",
                      "copy numbers. Nothing leaves this computer or server session.")
    ),
    static_card("Run information", shiny::uiOutput(ns("run_info"))),
    static_card("Plate preview", shiny::plotOutput(ns("plate_preview"), height = "380px", fill = FALSE))
  )
}

#' Upload tab: server logic
#'
#' Reads the uploaded files and returns them as reactives. A reader error (wrong file,
#' malformed platemap, ...) is shown to the user with the reader's own message; until both
#' files are uploaded the outputs simply stay empty.
#'
#' @param id Module id.
#' @param default_require_amp Used for the reader's `require_amp` when an uploaded run.yaml
#'   does not set `detection$require_amp` (the app passes the value from the defaults file).
#' @param default_count_inconclusive The same for `detection$count_inconclusive`: whether a
#'   well with Amp Status INCONCLUSIVE and a Cq counts as detected.
#' @return A named list of reactives: `results` (tibble), `platemap` (tibble), `wells`
#'   (results joined to the platemap), `metadata` (list from [read_quantstudio_metadata()]),
#'   `input_paths` (named character, temp paths), `input_names` (named character, the
#'   original file names) and `loaded_config` (the `qpcr` list of an uploaded run.yaml, or
#'   `NULL`).
#' @export
mod_upload_server <- function(id, default_require_amp = TRUE, default_count_inconclusive = TRUE) {
  shiny::moduleServer(id, function(input, output, session) {

    # ---- optional run.yaml: its `qpcr` block (NULL when none was uploaded) ----
    loaded_config <- shiny::reactive({
      if (is.null(input$run_config)) {
        return(NULL)
      }
      parsed <- read_or_explain(function() yaml::read_yaml(input$run_config$datapath))
      # `$qpcr` of a non-list (e.g. a plain-text file that parsed as a string) would fail.
      qpcr <- if (is.list(parsed)) parsed$qpcr else NULL
      shiny::validate(shiny::need(
        !is.null(qpcr),
        "This settings file has no 'qpcr:' section. Upload a run.yaml saved by this app."
      ))
      qpcr
    })

    # ---- which files are in use: the example, or the user's uploads ----
    # A file input cannot be filled from code, so the example is a second source with the same
    # shape as a file input (`datapath` and `name`). Everything below reads these two reactives,
    # never `input$results` / `input$platemap`, so the example takes exactly the upload path.
    use_example <- shiny::reactiveVal(FALSE)
    shiny::observeEvent(input$use_example, {
      use_example(TRUE)
      shiny::showNotification("Example data loaded.", type = "message", duration = 5)
    })
    # Uploading a file hands control back to the user's own files.
    shiny::observeEvent(list(input$results, input$platemap), use_example(FALSE), ignoreInit = TRUE)

    example_file <- function(name) list(datapath = qpcr_example_path(name), name = name)
    results_file <- shiny::reactive(
      if (use_example()) example_file("example_results.xlsx") else input$results
    )
    platemap_file <- shiny::reactive(
      if (use_example()) example_file("example_platemap.csv") else input$platemap
    )

    # ---- the QuantStudio export ----
    results <- shiny::reactive({
      shiny::req(results_file())
      # Settings from run.yaml win over the app default. An unreadable file (explained by the
      # app on the Upload tab) must not stop the results from loading, so its error is ignored here.
      uploaded_config <- tryCatch(loaded_config(), shiny.silent.error = function(e) NULL)
      require_amp <- uploaded_config$detection$require_amp %||% default_require_amp
      count_inconclusive <- uploaded_config$detection$count_inconclusive %||% default_count_inconclusive
      # The reader emits a message (not an error) for a D&A "Results" export; show it to
      # the user as a notification rather than losing it in the R console.
      withCallingHandlers(
        read_or_explain(function() {
          read_quantstudio_results(results_file()$datapath, require_amp, count_inconclusive)
        }),
        message = function(m) {
          shiny::showNotification(trimws(conditionMessage(m)), type = "warning", duration = 15)
          invokeRestart("muffleMessage")
        }
      )
    })

    metadata <- shiny::reactive({
      shiny::req(results_file())
      read_or_explain(function() read_quantstudio_metadata(results_file()$datapath))
    })

    # ---- the platemap and the join ----
    platemap <- shiny::reactive({
      shiny::req(platemap_file())
      read_or_explain(function() read_platemap(platemap_file()$datapath))
    })

    wells <- shiny::reactive({
      # Both files are needed; the results error (if any) is raised first, so the user
      # sees the more fundamental problem.
      results_tbl <- results()
      platemap_tbl <- platemap()
      read_or_explain(function() join_platemap(results_tbl, platemap_tbl))
    })

    input_paths <- shiny::reactive({
      shiny::req(results_file(), platemap_file())
      c(results = results_file()$datapath, platemap = platemap_file()$datapath)
    })

    input_names <- shiny::reactive({
      shiny::req(results_file(), platemap_file())
      c(results = results_file()$name, platemap = platemap_file()$name)
    })

    # ---- what the user sees ----
    output$run_info <- shiny::renderUI({
      shiny::validate(shiny::need(
        !is.null(results_file()) && !is.null(platemap_file()),
        "Upload the QuantStudio results and the platemap to continue, or use the example data."
      ))
      info <- metadata()
      format <- results()$format[[1]]
      # Show only the fields the export actually has.
      rows <- list(
        "Run name" = info$run_name, "Run finished" = info$run_end,
        "Instrument" = info$instrument, "Serial number" = info$serial,
        "Software" = info$software, "Export type" = describe_export_format(format),
        "Wells read" = as.character(dplyr::n_distinct(wells()$well_position))
      )
      rows <- rows[!purrr::map_lgl(rows, is.na)]
      shiny::tags$dl(
        class = "row mb-0",
        purrr::imap(rows, function(value, label) {
          shiny::tagList(shiny::tags$dt(class = "col-sm-4", label),
                         shiny::tags$dd(class = "col-sm-8", value))
        })
      )
    })

    output$plate_preview <- shiny::renderPlot({
      # Only draw once BOTH files read cleanly (wells() needs both).
      wells()
      plot_platemap_preview(platemap())
    })

    list(
      results = results, platemap = platemap, wells = wells, metadata = metadata,
      input_paths = input_paths, input_names = input_names, loaded_config = loaded_config
    )
  })
}
