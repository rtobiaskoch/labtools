# qpcr_mod_figures.R -- the "Figures" tab of the qPCR app.
#
# One purpose: let a lab member choose how the figures look (y axis, colour, panels, line
# type, which targets and samples to show) and look at them. The figures themselves are
# drawn by the exported builders: plot_timecourse_interactive() / plot_overview_interactive()
# for the hoverable (plotly) versions on screen, make_qpcr_plots() for the static ggplots
# that go into the download. The module returns those static plots and the chosen figure
# settings (in the same shape as the run config's `figures` block), so the Download tab
# can write exactly what was chosen into the params file.

# ---- pure helpers (no Shiny, so they can be tested directly) ---------------------------

# The values each drop-down offers, given the name fields of the run.
# Only fields that split samples (`group` not FALSE, see grouping_field_names()) are
# offered: a `group: false` field such as the plate must never drive an aesthetic, and
# validate_qpcr_config() rejects a config that tries. `fields` is a list of field maps or NULL.
# Returns list(colour, facet, linetype) of character vectors; the first element of each is
# the default shown. "none" (no colour / panels / line types) is offered by all three: it is
# written to the config as `~` and a loaded `~` must be representable.
figure_choices <- function(fields) {
  grouping <- grouping_field_names(fields)
  list(
    colour = c("base_name", "target", grouping, "none"),
    facet = c("target", "none", grouping),
    linetype = c("none", "base_name", "target", grouping)
  )
}

# One figure setting as the drop-down value, e.g. "target" or "none".
# `figures` is a `figures` block (list) or NULL; `key` is "colour", "facet" or "linetype";
# `choices` the allowed values; `fallback` what to use when the setting is missing or not
# allowed (e.g. colour = "plate" for a field that has since been marked group: false).
# A key that is present but NULL (YAML `linetype: ~`) means "none".
figure_choice <- function(figures, key, choices, fallback) {
  value <- if (key %in% names(figures)) figures[[key]] %||% "none" else fallback
  if (length(value) == 1 && !is.na(value) && value %in% choices) value else fallback
}

# The drop-down value as the plot functions want it: "none" is NULL (no colour/panels/lines).
choice_to_setting <- function(choice) {
  if (identical(choice, "none")) NULL else choice
}

# Why log10 copies cannot be shown on the timecourse, or NA when they can.
# Uses the same rule as the plots (copies_available_for_plot()) and the reasons of
# assess_standard_curve(). `wells` is the analysed wells tibble, `curve_status` from
# assess_standard_curve().
copies_unavailable_reason <- function(wells, curve_status) {
  if (all(is.na(wells$timepoint_label))) {
    return("This run has no timepoints, so there is no timecourse to show copies on.")
  }
  if (copies_available_for_plot(wells, curve_status)) {
    return(NA_character_)
  }
  # The targets drawn on the timecourse that have no usable curve, and the reason for each.
  plotted_targets <- unique(wells$target[!is.na(wells$timepoint_label)])
  is_blocked <- curve_status$target %in% plotted_targets & !(curve_status$copies_available %in% TRUE)
  reasons <- unique(stats::na.omit(curve_status$reason[is_blocked]))
  if (length(reasons) == 0) {
    "Copy numbers are not available for every target on the timecourse."
  } else {
    paste(reasons, collapse = " ")
  }
}

# The analysis with only the chosen targets and samples ("sample" = base_name), for what
# the tab shows. Wells without a name (base_name NA) are kept: the plots skip them anyway.
# `analysis` is list(wells, summary, ...); `targets` and `samples` are character vectors
# (NULL = nothing chosen). Other elements of `analysis` are returned unchanged.
filter_analysis <- function(analysis, targets, samples) {
  keep_rows <- function(data) {
    data[data$target %in% targets & (is.na(data$base_name) | data$base_name %in% samples), ]
  }
  analysis$wells <- keep_rows(analysis$wells)
  analysis$summary <- keep_rows(analysis$summary)
  analysis
}

# A named vector for the sample check boxes: shown label -> value. Empty base names (a name
# that was all timepoint / fields) get the same "(empty)" label as the Name fields preview.
sample_choice_vector <- function(base_names) {
  rlang::set_names(base_names, dplyr::if_else(base_names == "", qpcr_empty_base_label, base_names))
}

# The help sentence under the on-screen timecourse. The plotly figure has no caption (the
# static ggplot does), so this is where "Not detected: plotted at Cq 40" is shown on screen.
# `y_var` is "cq" or "log10_quantity", `nd_cq` the Cq at which non-detects are drawn.
# Returns one string (the same wording as the ggplot caption, see nd_note()).
timecourse_help_text <- function(y_var, nd_cq) {
  paste0(
    "Hover over a point to see the sample name (CSU id), well and Cq. ",
    "Not detected: plotted at ", nd_note(y_var, nd_cq),
    " for display only; non-detects never enter an average. ",
    "Open triangles: no replicate detected."
  )
}

# ---- module ---------------------------------------------------------------------------------

#' Figures tab: user interface
#'
#' @param id Module id (must match the id given to [mod_figures_server()]).
#' @return A bslib layout: a sidebar with the figure options and cards with the plots.
#' @export
mod_figures_ui <- function(id) {
  ns <- shiny::NS(id)
  choices <- figure_choices(NULL)

  bslib::layout_sidebar(
    fillable = FALSE, fill = FALSE,
    sidebar = bslib::sidebar(
      width = 320,
      # Starts open at every window size (the default can start closed in a narrow or
      # not-yet-laid-out frame) but keeps its toggle, so the plots can be given the full width.
      open = "open",
      # Drawn by the server: the copies option is disabled when the run has no usable curve.
      shiny::uiOutput(ns("y_var_ui")),
      shiny::selectInput(ns("colour"), "Colour by", choices = choices$colour),
      shiny::selectInput(ns("facet"), "One panel per", choices = choices$facet),
      shiny::selectInput(ns("linetype"), "Line type by", choices = choices$linetype),
      shiny::hr(),
      # Tall lists scroll instead of pushing the plots down the page.
      shiny::div(style = "max-height: 14rem; overflow-y: auto;",
                 shiny::checkboxGroupInput(ns("targets"), "Targets to show", choices = character())),
      shiny::div(style = "max-height: 20rem; overflow-y: auto;",
                 shiny::checkboxGroupInput(ns("samples"), "Samples to show", choices = character())),
      shiny::helpText("These tick boxes only change what is shown here. The download always ",
                      "contains every target and sample, so it can be reproduced from its settings file.")
    ),
    # Static cards with explicit plot heights: the plots keep their size at any window height.
    static_card(
      "Samples over time",
      # Drawn by the server: it names the Cq at which non-detects are plotted.
      shiny::uiOutput(ns("timecourse_help")),
      plotly::plotlyOutput(ns("timecourse"), height = "520px", fill = FALSE)
    ),
    static_card(
      "Every well by sample type",
      plotly::plotlyOutput(ns("overview"), height = "420px", fill = FALSE)
    ),
    static_card(
      "Standard curve",
      shiny::plotOutput(ns("standard_curve"), height = "450px", fill = FALSE)
    ),
    static_card(
      "Plate heatmap",
      shiny::helpText("Every well of the plate, coloured by Cq (low Cq warm, high Cq cool). ",
                      "It follows the ticked targets; the sample tick boxes do not apply, so the ",
                      "plate stays complete."),
      # height "auto": the server sets it from the number of targets (one panel each).
      shiny::plotOutput(ns("platemap_heatmap"), height = "auto", fill = FALSE)
    )
  )
}

#' Figures tab: server logic
#'
#' Draws the interactive timecourse and overview and the static standard curve and plate heatmap, from the
#' options chosen on the tab. Returns the static plots and the chosen figure settings for
#' the Download tab. If copies (`log10_quantity`) are asked for but a plotted target has no
#' usable standard curve, the plots use Cq and a notification says why.
#'
#' @param id Module id.
#' @param analysis Reactive: `list(wells, qc, curve_status, summary)` as returned by
#'   [analyse_qpcr_run()] (the app builds it from the edited rules and name fields).
#' @param qpcr_settings Reactive: the `qpcr` settings of the run (fields, and the `figures`
#'   options that are not on the tab: axis direction, non-detect Cq, figure size).
#' @param initial Reactive: the starting `figures` choices (`y_var`, `colour`, `facet`,
#'   `linetype`), e.g. from an uploaded run config. `NULL` (default) uses
#'   `qpcr_settings()$figures`. When it changes, the tab is set to the new choices.
#' @return A reactive `list(plots = , figures = )`: `plots` is the named list from
#'   [make_qpcr_plots()] for ALL targets and samples, `figures` the `figures` block as chosen
#'   (with `y_var` as actually used).
#' @export
mod_figures_server <- function(id, analysis, qpcr_settings, initial = NULL) {
  shiny::moduleServer(id, function(input, output, session) {

    # The starting choices: the caller's `initial`, else the figures block of the settings.
    initial_figures <- shiny::reactive({
      if (is.null(initial)) qpcr_settings()$figures else initial()
    })
    choices <- shiny::reactive(figure_choices(qpcr_settings()$fields))
    # What to use for each drop-down when nothing (valid) is asked for.
    fallbacks <- c(colour = "base_name", facet = "target", linetype = "none")

    # ---- the y axis: Cq or log10 copies ----
    curve_reason <- shiny::reactive(copies_unavailable_reason(analysis()$wells, analysis()$curve_status))

    # What the user asked for: the radio, else the starting choices.
    requested_y_var <- shiny::reactive({
      value <- input$y_var %||% initial_figures()$y_var %||% "cq"
      if (value %in% qpcr_y_vars) value else "cq"
    })
    # What is actually plotted: the same fallback rule as the png/pdf/html outputs.
    resolved_y_var <- shiny::reactive({
      resolve_y_var(analysis()$wells, analysis()$curve_status, requested_y_var())
    })

    output$y_var_ui <- shiny::renderUI({
      reason <- curve_reason()
      copies_ok <- is.na(reason)
      radio <- shiny::radioButtons(
        session$ns("y_var"), "Y axis",
        choiceNames = list(
          "Cq (cycle threshold)",
          if (copies_ok) "log10 copies" else shiny::tagList("log10 copies ", shiny::tags$small(
            class = "text-muted", "(not available: ", reason, ")"
          ))
        ),
        choiceValues = qpcr_y_vars,
        selected = shiny::isolate(requested_y_var())
      )
      if (copies_ok) {
        return(radio)
      }
      # shiny::radioButtons() has no per-choice "disabled": add the attribute to that input.
      htmltools::tagQuery(radio)$find("input")$each(function(input_tag, i) {
        if (identical(input_tag$attribs$value, "log10_quantity")) input_tag$attribs$disabled <- NA
        input_tag
      })$allTags()
    })

    # Tell the user when the plot differs from what they asked for.
    shiny::observe({
      if (!identical(requested_y_var(), resolved_y_var())) {
        shiny::showNotification(
          paste0("Copy numbers cannot be shown, so the plots use Cq. ", curve_reason()),
          type = "warning", duration = 10
        )
      }
    })
    # A new starting choice (e.g. an uploaded run config) sets the radio.
    shiny::observeEvent(initial_figures(), {
      shiny::updateRadioButtons(session, "y_var", selected = shiny::isolate(requested_y_var()))
    }, ignoreInit = TRUE)

    # ---- colour, panels and line type ----
    # The choice for one drop-down: its input, else the starting choices.
    chosen_choice <- function(key) {
      from_tab <- input[[key]]
      figures <- if (is.null(from_tab)) initial_figures() else rlang::set_names(list(from_tab), key)
      figure_choice(figures, key, choices()[[key]], fallbacks[[key]])
    }

    # Keep the drop-downs in step with the fields (choices) and the starting choices.
    # `applied_initial` remembers which starting choices were last pushed to the browser, so
    # a changed list of fields keeps the user's own selection while a NEW starting choice
    # (an uploaded config) replaces it.
    applied_initial <- shiny::reactiveVal(NULL)
    shiny::observe({
      offered <- choices()
      starting <- initial_figures()
      initial_is_new <- !identical(shiny::isolate(applied_initial()), starting)
      applied_initial(starting)
      purrr::walk(names(fallbacks), function(key) {
        selected <- if (initial_is_new) {
          figure_choice(starting, key, offered[[key]], fallbacks[[key]])
        } else {
          shiny::isolate(chosen_choice(key))
        }
        shiny::updateSelectInput(session, key, choices = offered[[key]], selected = selected)
      })
    })

    # ---- which targets and samples to show ----
    target_choices <- shiny::reactive(sort(unique(stats::na.omit(analysis()$wells$target))))
    sample_choices <- shiny::reactive(sort(unique(stats::na.omit(analysis()$wells$base_name))))
    # New choices (new data or edited names) start with everything ticked.
    shiny::observeEvent(target_choices(), {
      shiny::updateCheckboxGroupInput(session, "targets", choices = target_choices(), selected = target_choices())
    })
    shiny::observeEvent(sample_choices(), {
      shiny::updateCheckboxGroupInput(session, "samples", choices = sample_choice_vector(sample_choices()),
                                      selected = sample_choices())
    })
    shown_analysis <- shiny::reactive(filter_analysis(analysis(), input$targets, input$samples))

    # ---- the figure settings the tab stands for ----
    figures <- shiny::reactive({
      chosen <- qpcr_settings()$figures %||% list()
      # `[<-` with list(NULL) keeps a NULL entry (YAML `colour: ~`) instead of dropping the key.
      chosen["y_var"] <- list(resolved_y_var())
      chosen["colour"] <- list(choice_to_setting(chosen_choice("colour")))
      chosen["facet"] <- list(choice_to_setting(chosen_choice("facet")))
      chosen["linetype"] <- list(choice_to_setting(chosen_choice("linetype")))
      chosen
    })

    # The static plots for everything (what the Download tab writes), same builder as the pipeline.
    plots <- shiny::reactive({
      qpcr <- qpcr_settings()
      qpcr$figures <- figures()
      make_qpcr_plots(analysis(), qpcr)
    })

    # ---- what the user sees ----
    # Stops the calling output with a plain message when nothing is selected.
    need_selection <- function() {
      shiny::validate(shiny::need(
        length(input$targets) > 0 && length(input$samples) > 0,
        "Tick at least one target and at least one sample."
      ))
    }

    output$timecourse_help <- shiny::renderUI({
      # The Cq the plot really uses (moved above the latest detected Cq when needed).
      used_nd_cq <- timecourse_nd_cq(shown_analysis()$wells, figures()$nd_cq %||% 40)
      shiny::helpText(timecourse_help_text(figures()$y_var, used_nd_cq))
    })

    output$timecourse <- plotly::renderPlotly({
      need_selection()
      # The placeholder text replaces an empty plot for a run with no timepoints.
      shiny::validate(shiny::need(!all(is.na(analysis()$wells$timepoint_label)), qpcr_no_timepoint_message))
      shown <- shown_analysis()
      shiny::validate(shiny::need(
        !all(is.na(shown$wells$timepoint_label)), "None of the ticked samples has a timepoint."
      ))
      settings <- figures()
      plot_timecourse_interactive(
        shown$wells, shown$summary, y_var = settings$y_var, colour = settings$colour,
        facet = settings$facet, linetype = settings$linetype,
        reverse_cq_axis = settings$reverse_cq_axis, nd_cq = settings$nd_cq %||% 40,
        control_colours = figures_control_colours(settings)
      )
    })

    output$overview <- plotly::renderPlotly({
      need_selection()
      plot_overview_interactive(shown_analysis()$wells, reverse_cq_axis = figures()$reverse_cq_axis,
                                control_colours = figures_control_colours(figures()))
    })

    output$standard_curve <- shiny::renderPlot(plots()$standard_curve)

    # The plate heatmap: every well of the ticked targets (it is a map of the plate, so the
    # sample tick boxes are not applied: unticking a sample would punch holes in the plate).
    heatmap_wells <- shiny::reactive({
      shiny::validate(shiny::need(length(input$targets) > 0, "Tick at least one target."))
      dplyr::filter(analysis()$wells, .data$target %in% input$targets)
    })
    output$platemap_heatmap <- shiny::renderPlot(
      plot_plate_heatmap(heatmap_wells()),
      # One panel per ticked target, each about 340 px tall.
      height = function() 340 * max(1, length(input$targets))
    )

    shiny::reactive(list(plots = plots(), figures = figures()))
  })
}
