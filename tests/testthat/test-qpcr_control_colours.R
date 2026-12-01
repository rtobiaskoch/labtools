# Tests for the control colours: wells that are positive controls are drawn in a warm red and
# negative controls in a light gray, in the overview (colour = sample type) and in the
# timecourse (colour = the chosen column). Both colours are settings (`figures:
# pos_control_colour` / `neg_control_colour`). Other levels keep the Dark2 palette, which
# controls no longer use up.

dark2 <- RColorBrewer::brewer.pal(8, "Dark2")
red <- "#D7301F"
grey <- "#BDBDBD"

# The colour the built plot gives each of `levels` on its colour scale.
colour_of <- function(p, levels) {
  ggplot2::ggplot_build(p)$plot$scales$get_scales("colour")$map(levels)
}

# ---- the setting and its default -------------------------------------------------------------

test_that("figures_control_colours gives the warm red / light gray defaults and honours settings", {
  expect_equal(figures_control_colours(list()), c(pos_control = red, neg_control = grey))
  expect_equal(figures_control_colours(NULL), c(pos_control = red, neg_control = grey))
  expect_equal(figures_control_colours(list(pos_control_colour = "#112233")),
               c(pos_control = "#112233", neg_control = grey))
  expect_equal(figures_control_colours(list(neg_control_colour = "gray80", pos_control_colour = "red")),
               c(pos_control = "red", neg_control = "gray80"))
})

test_that("the module defaults file sets both control colours to the code defaults", {
  figures <- yaml::read_yaml(test_path("../../modules/quantstudio/config/default.yaml"))$qpcr$figures
  expect_equal(figures_control_colours(figures), qpcr_default_control_colours)
})

test_that("validate_qpcr_config accepts real colours (or none) and rejects anything else", {
  cfg <- list(qpcr = test_qpcr_settings("r1"))
  expect_invisible(validate_qpcr_config(cfg)) # absent: the defaults apply
  cfg$qpcr$figures$pos_control_colour <- "#aa0000"
  cfg$qpcr$figures$neg_control_colour <- "lightgray" # an R colour name is fine
  expect_invisible(validate_qpcr_config(cfg))
  cfg$qpcr$figures$neg_control_colour <- "notacolour"
  expect_error(validate_qpcr_config(cfg), "neg_control_colour", class = "qpcr_config_error")
  cfg$qpcr$figures$neg_control_colour <- NULL
  cfg$qpcr$figures$pos_control_colour <- c("#aa0000", "#bb0000")
  expect_error(validate_qpcr_config(cfg), "pos_control_colour", class = "qpcr_config_error")
  cfg$qpcr$figures$pos_control_colour <- 3
  expect_error(validate_qpcr_config(cfg), "pos_control_colour", class = "qpcr_config_error")
})

# ---- the colour assignment (pure) ------------------------------------------------------------

test_that("control_colour_values gives controls their colour and spends the palette on the rest", {
  levels <- c("neg ctrl", "pos ctrl", "sample", "standard")
  roles <- c("neg_control", "pos_control", NA, NA)
  values <- control_colour_values(levels, roles, c(pos_control = red, neg_control = grey))
  expect_equal(values, c("neg ctrl" = grey, "pos ctrl" = red, "sample" = dark2[[1]], "standard" = dark2[[2]]))
})

test_that("control_colour_values interpolates when more than 8 levels need palette colours", {
  levels <- paste0("s", 1:12)
  values <- control_colour_values(levels, rep(NA_character_, 12), c(pos_control = red, neg_control = grey))
  expect_length(unique(values), 12)
  expect_named(values, levels)
})

test_that("control_colour_values with no controls matches the old Dark2 look", {
  values <- control_colour_values(c("a", "b", "c"), rep(NA_character_, 3), c(pos_control = red, neg_control = grey))
  expect_equal(unname(values), dark2[1:3])
})

test_that("level_roles names a role only for levels made up entirely of that control", {
  values <- c("A", "A", "B", "B", "C")
  roles <- c("neg_control", "neg_control", "pos_control", "sample", "pos_control")
  expect_equal(level_roles(c("A", "B", "C", "D"), values, roles),
               c(A = "neg_control", B = NA, C = "pos_control", D = NA))
  # No role column at all (hand-built table): nothing is a control.
  expect_equal(level_roles(c("A", "B"), c("A", "B"), NULL), c(A = NA_character_, B = NA_character_))
})

# ---- the overview ----------------------------------------------------------------------------

test_that("the overview draws pos ctrl in warm red, neg ctrl in light gray, the rest from Dark2", {
  w <- prepared_wells("r2")
  p <- plot_sample_overview(w)
  types <- levels(p$data$sample_type_plot)
  expect_true(all(c("neg ctrl", "pos ctrl", "sample") %in% types))
  cols <- colour_of(p, types)
  expect_equal(unname(cols[types == "pos ctrl"]), red)
  expect_equal(unname(cols[types == "neg ctrl"]), grey)
  # Controls no longer use up palette colours: the other types start at the first Dark2 colour.
  others <- cols[!types %in% c("pos ctrl", "neg ctrl")]
  expect_equal(unname(others), dark2[seq_along(others)])
})

test_that("the overview takes the control colours as an argument", {
  p <- plot_sample_overview(prepared_wells("r2"), control_colours = c(pos_control = "#112233", neg_control = "#445566"))
  types <- levels(p$data$sample_type_plot)
  cols <- colour_of(p, types)
  expect_equal(unname(cols[types == "pos ctrl"]), "#112233")
  expect_equal(unname(cols[types == "neg ctrl"]), "#445566")
})

# ---- the timecourse --------------------------------------------------------------------------

test_that("timecourse lines of controls are red / gray; every other sample takes the palette in level order", {
  w <- prepared_wells("r2"); s <- summarise_replicates(w)
  p <- plot_timecourse(w, s, "cq", colour = "base_name")
  timed <- w[!is.na(w$timepoint_label), ]
  neg_names <- unique(timed$base_name[timed$role %in% "neg_control"])
  pos_names <- unique(timed$base_name[timed$role %in% "pos_control"])
  skip_if(length(neg_names) + length(pos_names) == 0, "the R2 fixture has no timed control samples")
  # The colour levels, in the order the plot uses them (the line layer carries `colour_value`).
  line_layer <- p$layers[[which(vapply(p$layers, function(l) inherits(l$geom, "GeomLine"), logical(1)))[[1]]]]
  levels_used <- levels(line_layer$data$colour_value)
  cols <- colour_of(p, levels_used)
  names(cols) <- levels_used
  expect_true(all(cols[neg_names] == grey))
  expect_true(all(cols[pos_names] == red))
  # Controls no longer use up palette colours: the others get the palette from its first colour.
  # (Index by position: R2 has a level with an empty name, which a name lookup cannot find.)
  is_other <- !levels_used %in% c(neg_names, pos_names)
  expect_equal(unname(cols[is_other]), dark2_palette(sum(is_other)))
})

test_that("a colour level that mixes controls and samples keeps the palette (e.g. colour = target)", {
  w <- prepared_wells("r2"); s <- summarise_replicates(w)
  p <- plot_timecourse(w, s, "cq", colour = "target")
  targets <- sort(unique(w$target[!is.na(w$timepoint_label)]))
  expect_equal(unname(colour_of(p, targets)), dark2[seq_along(targets)])
})

test_that("no colour column: one level, first Dark2 colour, as before", {
  w <- prepared_wells("r2"); s <- summarise_replicates(w)
  p <- plot_timecourse(w, s, "cq", colour = NULL)
  expect_equal(unname(colour_of(p, "samples")), dark2[[1]])
})

test_that("plots without a `role` column still draw, with palette colours only", {
  w <- dplyr::select(prepared_wells("r2"), -role)
  s <- summarise_replicates(prepared_wells("r2"))
  expect_no_error(ggplot2::ggplot_build(plot_timecourse(w, s, "cq", colour = "base_name")))
})

test_that("the timecourse takes the control colours as an argument", {
  w <- prepared_wells("r2"); s <- summarise_replicates(w)
  p <- plot_timecourse(w, s, "cq", colour = "base_name",
                       control_colours = c(pos_control = "#112233", neg_control = "#445566"))
  timed <- w[!is.na(w$timepoint_label), ]
  neg_names <- unique(timed$base_name[timed$role %in% "neg_control"])
  skip_if(length(neg_names) == 0, "the R2 fixture has no timed negative control")
  expect_true(all(colour_of(p, neg_names) == "#445566"))
})

# ---- every path that draws these figures uses the setting ------------------------------------

test_that("make_qpcr_plots passes the control colours from the figures settings to both figures", {
  qp <- test_qpcr_settings("r2")
  qp$figures$pos_control_colour <- "#112233"
  qp$figures$neg_control_colour <- "#445566"
  a <- analyse_qpcr_run(qp$results_file, qp$platemap_file, qp)
  plots <- make_qpcr_plots(a, qp)
  types <- levels(plots$overview$data$sample_type_plot)
  cols <- colour_of(plots$overview, types)
  expect_equal(unname(cols[types == "pos ctrl"]), "#112233")
  expect_equal(unname(cols[types == "neg ctrl"]), "#445566")
  timed <- a$wells[!is.na(a$wells$timepoint_label), ]
  neg_names <- unique(timed$base_name[timed$role %in% "neg_control"])
  skip_if(length(neg_names) == 0, "the R2 fixture has no timed negative control")
  expect_true(all(colour_of(plots$timecourse, neg_names) == "#445566"))
})

test_that("the interactive figures carry the control colours (plotly markers)", {
  w <- prepared_wells("r2")
  marker_colours <- function(widget) {
    unlist(lapply(plotly::plotly_build(widget)$x$data, function(t) t$marker$color))
  }
  ov <- marker_colours(plot_overview_interactive(w, control_colours = c(pos_control = "#112233", neg_control = "#445566")))
  expect_true(any(grepl("17,34,51", ov, fixed = TRUE)))   # #112233
  expect_true(any(grepl("68,85,102", ov, fixed = TRUE)))  # #445566
  default_ov <- marker_colours(plot_overview_interactive(w))
  expect_true(any(grepl("215,48,31", default_ov, fixed = TRUE)))   # #D7301F warm red
  expect_true(any(grepl("189,189,189", default_ov, fixed = TRUE))) # #BDBDBD light gray
})

test_that("save_interactive_outputs and the app's Figures tab read the setting too", {
  seen <- new.env()
  real_overview <- plot_overview_interactive
  testthat::local_mocked_bindings(
    plot_overview_interactive = function(wells, reverse_cq_axis = TRUE, control_colours = NULL) {
      seen$colours <- control_colours
      real_overview(wells, reverse_cq_axis = reverse_cq_axis, control_colours = control_colours)
    },
    # Building the widgets is what matters here; writing the html needs pandoc.
    save_self_contained_widget = function(widget, html_path) html_path
  )
  qp <- test_qpcr_settings("r2")
  qp$figures$pos_control_colour <- "#112233"
  a <- analyse_qpcr_run(qp$results_file, qp$platemap_file, qp)

  # Pipeline / download path (the html files).
  save_interactive_outputs(a, qp, withr::local_tempdir())
  expect_equal(seen$colours[["pos_control"]], "#112233")
  expect_equal(seen$colours[["neg_control"]], qpcr_default_control_colours[["neg_control"]])

  # The app's Figures tab.
  seen$colours <- NULL
  shiny::testServer(mod_figures_server, args = list(
    analysis = shiny::reactive(a), qpcr_settings = shiny::reactive(qp)
  ), {
    # Tick every target and sample, as the tab does at start, so the overview is drawn.
    session$setInputs(targets = sort(unique(stats::na.omit(a$wells$target))),
                      samples = sort(unique(stats::na.omit(a$wells$base_name))))
    session$flushReact()
    invisible(output$overview)
  })
  expect_equal(seen$colours[["pos_control"]], "#112233")
})
