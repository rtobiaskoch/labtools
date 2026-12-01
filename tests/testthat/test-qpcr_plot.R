# Tests for R/qpcr_plot.R. Plots are checked through ggplot_build() so they are
# fully built (scales trained, layers computed) without drawing anything.

# Labels on the y / x axis of the first panel, as the reader would see them.
# ggplot2 4.x: panel_params[[1]]$y$get_labels() still works; kept in one place in case it changes.
y_labels <- function(p) ggplot2::ggplot_build(p)$layout$panel_params[[1]]$y$get_labels()
x_labels <- function(p) ggplot2::ggplot_build(p)$layout$panel_params[[1]]$x$get_labels()

# All text labels used by every layer of a plot (used to find geom_text content).
layer_labels <- function(p) unlist(lapply(seq_along(p$layers), function(i) ggplot2::layer_data(p, i)$label))

# The line layer's data (one row per sample x timepoint mean, with `mean_y` and `line_group`).
line_layer_data <- function(p) {
  is_line <- vapply(p$layers, function(l) inherits(l$geom, "GeomLine"), logical(1))
  p$layers[[which(is_line)[[1]]]]$data
}

test_that("timecourse puts S before d0 and has no ND band or ND tick", {
  w <- prepared_wells("r2"); s <- summarise_replicates(w)
  p <- plot_timecourse(w, s, "cq", colour = "base_name")
  expect_s3_class(p, "ggplot")
  expect_false("ND" %in% y_labels(p))
  expect_false("GeomRect" %in% vapply(p$layers, function(l) class(l$geom)[1], character(1)))
  expect_equal(x_labels(p)[1], "S")
  expect_error(plot_timecourse(w, s, "log10_quantity"), "no quantities")
})

test_that("non-detect wells are plotted at nd_cq (default 40) and the means pass through", {
  w <- prepared_wells("r2"); s <- summarise_replicates(w)
  p <- plot_timecourse(w, s, "cq", colour = "base_name", reverse_cq_axis = FALSE)
  # Layer 1 holds the individual wells; ND wells sit at 40 and detected wells at their Cq.
  wells_drawn <- p$layers[[1]]$data
  expect_true(any(!wells_drawn$detected))
  expect_true(all(wells_drawn$y_plot[!wells_drawn$detected] == 40))
  expect_equal(wells_drawn$y_plot[wells_drawn$detected], wells_drawn$cq[wells_drawn$detected])
  # nd_cq is a parameter.
  p_45 <- plot_timecourse(w, s, "cq", nd_cq = 45)
  expect_true(all(p_45$layers[[1]]$data$y_plot[!p_45$layers[[1]]$data$detected] == 45))

  # CSU5073 d0 is all non-detect (B7, B8): its mean is NA in the summary (data unchanged) but the
  # line has a point at 40 there, in the SAME line group as the rest of that sample.
  d0 <- dplyr::filter(s, base_name == "CSU5073", timepoint_label == "d0")
  expect_true(all(is.na(d0$mean_cq)))
  line_rows <- dplyr::filter(line_layer_data(p), base_name == "CSU5073")
  expect_equal(line_rows$mean_y[line_rows$timepoint_label == "d0"], 40)
  expect_length(unique(line_rows$line_group), dplyr::n_distinct(line_rows$target))
  # Display only: the wells and summary are never touched (non-detects keep their NA / flag).
  expect_identical(w, prepared_wells("r2"))
  expect_identical(s, summarise_replicates(prepared_wells("r2")))
})

test_that("S is on the same line as the sample's days", {
  w <- prepared_wells("r2"); s <- summarise_replicates(w)
  p <- plot_timecourse(w, s, "cq", colour = "base_name")
  line <- ggplot2::layer_data(p, which(vapply(p$layers, function(l) inherits(l$geom, "GeomLine"), logical(1))))
  # one group spans S (x < 0) and day points (x >= 0) for CSU4964
  groups_with_s_and_days <- line |> dplyr::group_by(group) |> dplyr::summarise(s = any(x < 0), d = any(x >= 0))
  expect_true(any(groups_with_s_and_days$s & groups_with_s_and_days$d))
  # Colour by sample: one colour per base_name, not one per plate.
  expect_equal(nlevels(line_layer_data(p)$colour_value), dplyr::n_distinct(w$base_name[!is.na(w$timepoint_label)]))
})

test_that("timecourse shows the reference/day divider, ND caption and hollow-point caption", {
  w <- prepared_wells("r1"); s <- summarise_replicates(w)
  p <- plot_timecourse(w, s, "cq")
  geoms <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
  expect_true("GeomVline" %in% geoms)
  expect_match(p$labels$caption, "Hollow points: replicates disagree on detection")
  expect_match(p$labels$caption, "Not detected: plotted at Cq 40")
  expect_match(plot_timecourse(w, s, "cq", nd_cq = 45)$labels$caption, "plotted at Cq 45")
  # Divider sits halfway between S (-1.5) and d0 (0).
  vline_layer <- which(geoms == "GeomVline")[[1]]
  expect_equal(ggplot2::layer_data(p, vline_layer)$xintercept, -0.75)
})

test_that("timecourse log10_quantity plots non-detects at the axis floor, with no ND band", {
  w <- prepared_wells("r1"); s <- summarise_replicates(w)
  p <- plot_timecourse(w, s, "log10_quantity", reverse_cq_axis = TRUE)
  expect_false("ND" %in% y_labels(p))
  expect_match(p$labels$caption, "Not detected: plotted at the axis floor")
  wells_drawn <- p$layers[[1]]$data
  detected_values <- wells_drawn$y_plot[wells_drawn$detected]
  floor_value <- floor(min(c(detected_values, s$mean_log10_quantity), na.rm = TRUE)) - 1
  expect_true(any(!wells_drawn$detected))
  expect_true(all(wells_drawn$y_plot[!wells_drawn$detected] == floor_value))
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

test_that("standard curve draws points and a panel title with the fit for a good curve", {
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
  # Every mean is ND too: the lines are drawn at nd_cq.
  expect_true(all(line_layer_data(plot_timecourse(w, summarise_replicates(w), "cq"))$mean_y == 40))
  expect_equal(nd_position(c(NA, NA)), 45)
})

test_that("plotting does not modify its inputs", {
  w <- prepared_wells("r2"); s <- summarise_replicates(w)
  w_before <- w; s_before <- s
  invisible(ggplot2::ggplot_build(plot_timecourse(w, s, "cq", colour = "base_name")))
  invisible(ggplot2::ggplot_build(plot_sample_overview(w)))
  expect_identical(w, w_before)
  expect_identical(s, s_before)
})

test_that("standard curve panel titles give slope and R² to 4 decimals (R² 0.9998 is not '1.000')", {
  surv <- prepared_wells("surv")
  surv_labels <- unique(as.character(plot_standard_curve(surv, assess_standard_curve(surv))$data$facet_label))
  wnv_label <- surv_labels[startsWith(surv_labels, "WNV")]
  expect_match(wnv_label, "slope -3.0675", fixed = TRUE)
  expect_match(wnv_label, "R² 0.9998", fixed = TRUE)
  r1 <- prepared_wells("r1")
  r1_labels <- unique(as.character(plot_standard_curve(r1, assess_standard_curve(r1))$data$facet_label))
  expect_match(r1_labels, "slope -3.2275", fixed = TRUE)
})

test_that("non-detects are drawn above every detected Cq when nd_cq is not (nd_cq = 37 -> 39)", {
  w <- prepared_wells("r2"); s <- summarise_replicates(w)
  p <- plot_timecourse(w, s, "cq", nd_cq = 37)
  wells_drawn <- p$layers[[1]]$data
  expect_true(all(wells_drawn$y_plot[!wells_drawn$detected] == 39))
  expect_true(max(wells_drawn$cq[wells_drawn$detected], na.rm = TRUE) < 39)
  expect_match(p$labels$caption, "plotted at Cq 39")
  expect_equal(timecourse_nd_cq(w, 37), 39)
  expect_equal(timecourse_nd_cq(w, 40), 40)                    # no collision: unchanged
  expect_equal(timecourse_nd_cq(w[0, ], 37), 37)               # nothing measured
})

test_that("a mean with no detected replicate is an open triangle, not a filled mean point", {
  w <- prepared_wells("r2"); s <- summarise_replicates(w)
  p <- plot_timecourse(w, s, "cq", colour = "base_name")
  # Point layers keyed by their fixed shape (16 filled mean / well, 21 hollow split mean, 2 triangle).
  point_layers <- purrr::keep(p$layers, function(l) inherits(l$geom, "GeomPoint"))
  shape_of <- function(l) l$aes_params$shape
  triangle <- purrr::keep(point_layers, function(l) identical(shape_of(l), 2))
  expect_length(triangle, 1)
  triangle_data <- triangle[[1]]$data
  expect_gt(nrow(triangle_data), 0)
  expect_true(all(triangle_data$n_detected == 0))
  expect_true(any(triangle_data$base_name == "CSU5073" & triangle_data$timepoint_label == "d0"))
  # Filled mean points (size 3, shape 16) never hold an all-non-detect mean.
  filled_means <- purrr::keep(point_layers, function(l) identical(shape_of(l), 16) && identical(l$aes_params$size, 3))
  expect_true(all(filled_means[[1]]$data$n_detected > 0))
  expect_match(p$labels$caption, "Open triangles: no replicate detected")
})

test_that("the hover text of an all-non-detect mean says no replicate was detected", {
  s <- summarise_replicates(prepared_wells("r2"))
  text <- build_mean_hover_text(s, "cq")
  expect_true(all(grepl("no replicate detected", text[s$n_detected == 0])))
  expect_false(any(grepl("no replicate detected", text[s$n_detected > 0])))
})
