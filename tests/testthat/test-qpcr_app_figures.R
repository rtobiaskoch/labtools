# Tests for the Figures tab (R/qpcr_mod_figures.R): pure helpers first, then the module
# driven with shiny::testServer(). Fixture runs come from helper-qpcr.R.

# The analysis list the app hands to the module, for one fixture run ("r1", "r2", "surv").
analysis_for <- function(run) {
  settings <- test_qpcr_settings(run)
  analyse_qpcr_run(settings$results_file, settings$platemap_file, settings)
}

test_that("figure_choices offers base_name, target and grouping fields only", {
  fields <- list(
    list(name = "plate", mode = "simple", pattern = "_p", type = "number", group = FALSE),
    list(name = "dose", mode = "simple", pattern = "_u", type = "number")
  )
  choices <- figure_choices(fields)
  expect_equal(choices$colour, c("base_name", "target", "dose", "none"))
  expect_equal(choices$facet, c("target", "none", "dose"))
  expect_equal(choices$linetype, c("none", "base_name", "target", "dose"))
  # `plate` (group: false) is in none of them.
  expect_false(any(purrr::map_lgl(choices, ~ "plate" %in% .x)))
  expect_equal(figure_choices(NULL)$colour, c("base_name", "target", "none"))
})

test_that("figure_choice reads a setting, maps NULL to none and ignores choices that no longer exist", {
  expect_equal(figure_choice(list(colour = "target"), "colour", c("base_name", "target"), "base_name"), "target")
  expect_equal(figure_choice(list(), "colour", c("base_name", "target"), "base_name"), "base_name")
  # A key that is present but NULL (`linetype: ~`) means "none".
  expect_equal(figure_choice(list(linetype = NULL), "linetype", c("none", "target"), "none"), "none")
  # Colour can be "none" too (a loaded `colour: ~`).
  expect_equal(figure_choice(list(colour = NULL), "colour", figure_choices(NULL)$colour, "base_name"), "none")
  # Not among the choices (e.g. a group: false field): the fallback.
  expect_equal(figure_choice(list(colour = "plate"), "colour", c("base_name", "target"), "base_name"), "base_name")
})

test_that("copies_unavailable_reason is NA when every plotted target has copies, else says why", {
  r1 <- analysis_for("r1")
  expect_true(is.na(copies_unavailable_reason(r1$wells, r1$curve_status)))
  r2 <- analysis_for("r2")
  expect_match(copies_unavailable_reason(r2$wells, r2$curve_status), "no standard curve for WNV")
  # No timepoints -> no timecourse -> a plain explanation rather than a curve reason.
  surv <- analysis_for("surv")
  expect_match(copies_unavailable_reason(surv$wells, surv$curve_status), "timepoint")
})

test_that("filter_analysis keeps the chosen targets and samples (and rows without a name)", {
  analysis <- analysis_for("surv")
  one_target <- filter_analysis(analysis, targets = "WNV", samples = unique(analysis$wells$base_name))
  expect_setequal(one_target$wells$target, "WNV")
  expect_setequal(one_target$summary$target, "WNV")
  chosen_sample <- analysis$wells$base_name[!is.na(analysis$wells$base_name)][[1]]
  one_sample <- filter_analysis(analysis, targets = unique(analysis$wells$target), samples = chosen_sample)
  expect_true(all(one_sample$wells$base_name %in% c(chosen_sample, NA)))
  expect_true(all(one_sample$summary$base_name %in% c(chosen_sample, NA)))
  none <- filter_analysis(analysis, targets = NULL, samples = NULL)
  expect_equal(nrow(none$wells), 0)
})

test_that("figures module returns the three static plots and the chosen figure settings (R2)", {
  shiny::testServer(mod_figures_server, args = list(
    analysis = shiny::reactive(analysis_for("r2")),
    qpcr_settings = shiny::reactive(test_qpcr_settings("r2"))
  ), {
    result <- session$returned()
    expect_named(result$plots, c("timecourse", "overview", "standard_curve", "platemap_heatmap"))
    expect_true(all(purrr::map_lgl(result$plots, ggplot2::is_ggplot)))
    # Defaults come from the settings: colour by sample, one panel per target, Cq.
    expect_equal(result$figures[c("y_var", "colour", "facet")],
                 list(y_var = "cq", colour = "base_name", facet = "target"))
    # Figure size and axis options pass through unchanged (they are not on the tab).
    expect_equal(result$figures$width, 8)
    expect_true(result$figures$reverse_cq_axis)
  })
})

test_that("asking for copies where there is no curve falls back to Cq with a notification", {
  shown <- character()
  testthat::local_mocked_bindings(
    showNotification = function(ui, ...) shown <<- c(shown, as.character(ui)),
    .package = "shiny"
  )
  shiny::testServer(mod_figures_server, args = list(
    analysis = shiny::reactive(analysis_for("r2")),
    qpcr_settings = shiny::reactive(test_qpcr_settings("r2"))
  ), {
    session$setInputs(y_var = "log10_quantity")
    expect_equal(session$returned()$figures$y_var, "cq")
    expect_match(paste(shown, collapse = " "), "no standard curve for WNV")
    # The copies option is drawn disabled, with the reason beside it.
    html <- as.character(output$y_var_ui$html)
    expect_match(html, "disabled")
    expect_match(html, "no standard curve for WNV")
  })
})

test_that("copies are used (and the option enabled) when the run has a valid curve (R1)", {
  shiny::testServer(mod_figures_server, args = list(
    analysis = shiny::reactive(analysis_for("r1")),
    qpcr_settings = shiny::reactive(test_qpcr_settings("r1"))
  ), {
    session$setInputs(y_var = "log10_quantity")
    expect_equal(session$returned()$figures$y_var, "log10_quantity")
    expect_no_match(as.character(output$y_var_ui$html), "disabled")
  })
})

test_that("figure choices are seeded from `initial`, and a stale colour falls back to base_name", {
  initial <- shiny::reactiveVal(list(y_var = "cq", colour = "target", facet = "none", linetype = "base_name"))
  shiny::testServer(mod_figures_server, args = list(
    analysis = shiny::reactive(analysis_for("r2")),
    qpcr_settings = shiny::reactive(test_qpcr_settings("r2")),
    initial = initial
  ), {
    expect_equal(session$returned()$figures[c("colour", "facet", "linetype")],
                 list(colour = "target", facet = NULL, linetype = "base_name"))
    # `plate` has group: false, so it cannot be a colour; the module falls back instead of failing.
    initial(list(y_var = "cq", colour = "plate", facet = "target"))
    expect_equal(session$returned()$figures$colour, "base_name")
    # A choice made on the tab wins over `initial`.
    session$setInputs(colour = "target", facet = "none", linetype = "none")
    expect_equal(session$returned()$figures[c("colour", "facet", "linetype")],
                 list(colour = "target", facet = NULL, linetype = NULL))
    expect_true(ggplot2::is_ggplot(session$returned()$plots$timecourse))
  })
})

test_that("a starting colour / facet of NULL (YAML `~`) means none, not the default", {
  initial <- shiny::reactive(list(y_var = "cq", colour = NULL, facet = NULL, linetype = NULL))
  shiny::testServer(mod_figures_server, args = list(
    analysis = shiny::reactive(analysis_for("r2")),
    qpcr_settings = shiny::reactive(test_qpcr_settings("r2")),
    initial = initial
  ), {
    expect_equal(session$returned()$figures[c("colour", "facet", "linetype")],
                 list(colour = NULL, facet = NULL, linetype = NULL))
    expect_s3_class(session$returned()$plots$timecourse$facet, "FacetNull")
  })
})

test_that("the interactive plots are plotly widgets that show the CSU id, and the filters apply", {
  r2 <- analysis_for("r2")
  all_samples <- unique(r2$wells$base_name)
  shiny::testServer(mod_figures_server, args = list(
    analysis = shiny::reactive(r2),
    qpcr_settings = shiny::reactive(test_qpcr_settings("r2"))
  ), {
    session$setInputs(targets = "WNV", samples = all_samples)
    timecourse_json <- output$timecourse
    expect_match(timecourse_json, "CSU4964_p1_d2")       # the hover text carries the sample name
    expect_match(output$overview, "CSU4964_p1_d2")
    # Keep one sample only: the others disappear from the widget (and the overview).
    session$setInputs(samples = "CSU4964")
    expect_match(output$timecourse, "CSU4964_p1_d2")
    expect_no_match(output$timecourse, "CSU4991")
    expect_no_match(output$overview, "CSU4991")
    # Unchecking everything explains itself instead of drawing an empty plot.
    session$setInputs(targets = NULL)
    expect_error(output$timecourse, "at least one target", class = "shiny.silent.error")
  })
})

test_that("a run without timepoints shows the placeholder text instead of an empty plotly", {
  surv <- analysis_for("surv")
  shiny::testServer(mod_figures_server, args = list(
    analysis = shiny::reactive(surv),
    qpcr_settings = shiny::reactive(test_qpcr_settings("surv"))
  ), {
    session$setInputs(targets = unique(surv$wells$target), samples = unique(surv$wells$base_name))
    expect_error(output$timecourse, "No timepoints found", class = "shiny.silent.error")
    expect_match(output$overview, "plotly|htmlwidget")   # the overview still draws
  })
})

test_that("the module UI has the controls and plot outputs the tab needs", {
  html <- as.character(mod_figures_ui("figures"))
  for (id in c("figures-y_var_ui", "figures-colour", "figures-facet", "figures-linetype",
               "figures-targets", "figures-samples", "figures-timecourse", "figures-overview",
               "figures-standard_curve", "figures-platemap_heatmap")) {
    expect_match(html, id, fixed = TRUE)
  }
  expect_match(html, "plotly", ignore.case = TRUE)
})

test_that("each plot has an explicit height and its card does not squeeze it", {
  html <- as.character(mod_figures_ui("figures"))
  expect_match(html, "height:520px")          # timecourse
  expect_match(html, "height:420px")          # overview
  expect_match(html, "height:450px")          # standard curve
  # No card may be a flexible (fill) item: that is what squashed the plots in a short window.
  expect_no_match(html, "html-fill-item")
})

test_that("timecourse_help_text says where non-detects are drawn, using the real nd_cq", {
  expect_match(timecourse_help_text("cq", 40), "Not detected: plotted at Cq 40", fixed = TRUE)
  expect_match(timecourse_help_text("cq", 38), "Cq 38", fixed = TRUE)
  expect_match(timecourse_help_text("log10_quantity", 40), "plotted at the axis floor", fixed = TRUE)
  expect_match(timecourse_help_text("cq", 40), "Open triangles: no replicate detected", fixed = TRUE)
})

test_that("the figures module shows the non-detect note under the timecourse", {
  r2 <- analysis_for("r2")
  settings <- test_qpcr_settings("r2")
  settings$figures$nd_cq <- 45
  shiny::testServer(mod_figures_server, args = list(
    analysis = shiny::reactive(r2), qpcr_settings = shiny::reactive(settings)
  ), {
    session$setInputs(targets = "WNV", samples = unique(r2$wells$base_name))
    expect_match(as.character(output$timecourse_help$html), "plotted at Cq 45", fixed = TRUE)
  })
  # nd_cq = 37 is below R2's latest detected Cq (37.86): the note states the Cq actually used.
  # (make_qpcr_plots() reports the move with a message; that is tested in test-qpcr_config.R.)
  settings$figures$nd_cq <- 37
  suppressMessages(shiny::testServer(mod_figures_server, args = list(
    analysis = shiny::reactive(r2), qpcr_settings = shiny::reactive(settings)
  ), {
    session$setInputs(targets = "WNV", samples = unique(r2$wells$base_name))
    expect_match(as.character(output$timecourse_help$html), "plotted at Cq 39", fixed = TRUE)
  }))
})

# ---- the Figures sidebar must not start hidden ----
# The default (open on desktop, closed on mobile) is decided once at page load from the
# window width; in a narrow or not-yet-laid-out frame the figure options start hidden.
# `open = "open"` starts it open at every size but keeps the toggle, so it can still be
# collapsed to give the plots the full width.

test_that("the Figures sidebar starts open on desktop and mobile and can still be collapsed", {
  html <- as.character(mod_figures_ui("figures"))
  expect_match(html, 'data-open-desktop="open"', fixed = TRUE)
  expect_match(html, 'data-open-mobile="open"', fixed = TRUE)
  expect_match(html, "collapse-toggle", fixed = TRUE)
})
