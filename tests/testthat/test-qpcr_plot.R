# Tests for R/qpcr_plot.R. Plots are checked through ggplot_build() so they are
# fully built (scales trained, layers computed) without drawing anything.

# Labels on the y / x axis of the first panel, as the reader would see them.
# ggplot2 4.x: panel_params[[1]]$y$get_labels() still works; kept in one place in case it changes.
y_labels <- function(p) ggplot2::ggplot_build(p)$layout$panel_params[[1]]$y$get_labels()
x_labels <- function(p) ggplot2::ggplot_build(p)$layout$panel_params[[1]]$x$get_labels()

# All text labels used by every layer of a plot (used to find geom_text content).
layer_labels <- function(p) unlist(lapply(seq_along(p$layers), function(i) ggplot2::layer_data(p, i)$label))

test_that("timecourse puts S before d0 and ND in its own band", {
  w <- prepared_wells("r2"); s <- summarise_replicates(w, "passage")
  p <- plot_timecourse(w, s, "cq", colour = "passage")
  expect_s3_class(p, "ggplot")
  expect_true("ND" %in% y_labels(p))
  expect_equal(x_labels(p)[1], "S")
  expect_error(plot_timecourse(w, s, "log10_quantity"), "no quantities")
})

test_that("timecourse shows the reference/day divider, ND band and hollow-point caption", {
  w <- prepared_wells("r1"); s <- summarise_replicates(w)
  p <- plot_timecourse(w, s, "cq")
  geoms <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
  expect_true("GeomVline" %in% geoms)
  expect_true("GeomRect" %in% geoms)
  expect_match(p$labels$caption, "Hollow points: replicates disagree on detection")
  # Divider sits halfway between S (-1.5) and d0 (0).
  vline_layer <- which(geoms == "GeomVline")[[1]]
  expect_equal(ggplot2::layer_data(p, vline_layer)$xintercept, -0.75)
})

test_that("timecourse log10_quantity works when quantities exist and puts ND below the data", {
  w <- prepared_wells("r1"); s <- summarise_replicates(w)
  p <- plot_timecourse(w, s, "log10_quantity", reverse_cq_axis = TRUE)
  expect_true("ND" %in% y_labels(p))
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("nd_position sits above the largest value, or at 45 when nothing is measured", {
  expect_equal(nd_position(c(20.2, 31.7, NA)), 35)
  expect_equal(nd_position(c(NA_real_, NA_real_)), 45)
  expect_equal(nd_position(numeric(0)), 45)
  # reverse = FALSE puts ND below the smallest value (used for log10 quantities).
  expect_equal(nd_position(c(2.5, 4, NA), reverse = FALSE), 1)
  expect_equal(nd_position(c(NA_real_), reverse = FALSE), 0)
})

test_that("overview labels off-target standards", {
  p <- plot_sample_overview(prepared_wells("surv"))
  expect_true("std (off-target)" %in% p$data$sample_type_plot)
  expect_true("ND" %in% y_labels(p))
})

test_that("standard curve explains a missing curve", {
  w <- prepared_wells("r2")
  p <- plot_standard_curve(w, assess_standard_curve(w))
  expect_true(any(grepl("no standard curve", layer_labels(p))))
})

test_that("standard curve draws points and a subtitle with the fit for a good curve", {
  w <- prepared_wells("r1")
  status <- assess_standard_curve(w)
  p <- plot_standard_curve(w, status)
  expect_s3_class(p, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p))
  expect_true(any(status$copies_available))
  expect_true(any(grepl("slope .*R² .*efficiency .*%", unique(as.character(p$data$facet_label)))))
})

test_that("plots render when every well is ND", {
  w <- dplyr::mutate(prepared_wells("r1"), cq = NA_real_, detected = FALSE)
  expect_silent(ggplot2::ggplot_build(plot_sample_overview(w)))
  expect_silent(ggplot2::ggplot_build(plot_timecourse(w, summarise_replicates(w), "cq")))
  expect_equal(nd_position(c(NA, NA)), 45)
})

test_that("plotting does not modify its inputs", {
  w <- prepared_wells("r2"); s <- summarise_replicates(w, "passage")
  w_before <- w; s_before <- s
  invisible(ggplot2::ggplot_build(plot_timecourse(w, s, "cq", colour = "passage")))
  invisible(ggplot2::ggplot_build(plot_sample_overview(w)))
  expect_identical(w, w_before)
  expect_identical(s, s_before)
})
