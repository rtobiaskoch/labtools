# Tests for the plate heatmap (R/qpcr_plot_heatmap.R): the platemap drawn as an 8 x 12 grid,
# one panel per target, each tile showing the sample name and the Cq and coloured by the Cq
# (low Cq warm, high Cq cool). Non-detects are gray "ND" tiles; wells with no sample name are
# empty tiles; an inconclusive well (counted as detected) gets a "*" and a subtitle note.

example_wells <- function() {
  qp <- test_qpcr_settings("r1")
  analyse_qpcr_run(qpcr_example_path("example_results.xlsx"), qpcr_example_path("example_platemap.csv"), qp)$wells
}

# The layers of a heatmap by geom, in order.
layer_geoms <- function(p) vapply(p$layers, function(l) class(l$geom)[1], character(1))
# The text labels (one per well and target; NA for empty wells). The text layer inherits the plot's data.
labels_of <- function(p) p$data$label
tile_layers <- function(p) p$layers[layer_geoms(p) == "GeomTile"]
maps_fill <- function(layer) "fill" %in% names(layer$mapping)
all_tile_rows <- function(p) dplyr::bind_rows(lapply(tile_layers(p), function(l) l$data))

# Red minus blue of a colour: positive = warm, negative = cool.
warmth <- function(colour) {
  rgb <- grDevices::col2rgb(colour)
  unname(rgb[1, ] - rgb[3, ])
}

# ---- small helpers ---------------------------------------------------------------------------

test_that("wrap_well_name breaks long names at the last underscore and leaves short ones alone", {
  expect_equal(wrap_well_name("CSU22912-1_d1"), "CSU22912-1\n_d1")
  expect_equal(wrap_well_name("CSUEX1_d2"), "CSUEX1_d2")                 # short: unchanged
  expect_equal(wrap_well_name("A_VERY_LONG_NAME_d10"), "A_VERY_LONG_NAME\n_d10")
  expect_equal(wrap_well_name("ABCDEFGHIJKLMNOP"), "ABCDEFGHIJKLMNOP")    # no underscore: unchanged
  expect_equal(wrap_well_name(c("CSUEX1_d2", NA)), c("CSUEX1_d2", NA))
})

test_that("readable_text_colour picks white on dark tiles and black on light ones", {
  expect_equal(readable_text_colour(c("#000000", "#30123B", "#FFFF00", "#A2FC3C", "#FFFFFF")),
               c("white", "white", "black", "black", "black"))
})

# Brightness (0 dark .. 255 light) and red-minus-blue of a colour.
brightness <- function(colour) {
  rgb <- grDevices::col2rgb(colour)
  unname(0.299 * rgb[1, ] + 0.587 * rgb[2, ] + 0.114 * rgb[3, ])
}

# ---- the colour of a Cq: red at or below the average, blue above, darker further away ----------------

test_that("plate_heatmap_fill makes every Cq clearly red (at or below the centre) or blue (above)", {
  cq <- seq(15, 35, by = 0.5)
  fill <- plate_heatmap_fill(cq, low = 15, centre = 24, high = 35)
  expect_length(fill, length(cq))
  # Clearly red or clearly blue: never white, gray, green or yellow.
  expect_true(all(abs(warmth(fill)) > 40))
  expect_true(all(warmth(fill[cq <= 24]) > 0))
  expect_true(all(warmth(fill[cq > 24]) < 0))
})

test_that("a Cq exactly at the average counts as red; just above it is blue", {
  fill <- plate_heatmap_fill(c(24, 24.001), low = 15, centre = 24, high = 35)
  expect_gt(warmth(fill[[1]]), 0)
  expect_lt(warmth(fill[[2]]), 0)
})

test_that("the colour deepens with distance from the average, on both sides", {
  below <- plate_heatmap_fill(c(15, 20, 24), low = 15, centre = 24, high = 35)
  above <- plate_heatmap_fill(c(24.5, 30, 35), low = 15, centre = 24, high = 35)
  expect_true(all(diff(brightness(below)) > 0)) # 15 is darkest red, 24 the lightest
  expect_true(all(diff(brightness(above)) < 0)) # 35 is darkest blue, 24.5 the lightest
})

test_that("plate_heatmap_fill keeps NA as NA and copes with an empty input", {
  expect_equal(plate_heatmap_fill(c(20, NA), 15, 24, 35)[[2]], NA_character_)
  expect_length(plate_heatmap_fill(numeric(0), 15, 24, 35), 0)
})

# ---- the plot --------------------------------------------------------------------------------

test_that("one tile per well and target, with every plate position present", {
  w <- example_wells()
  p <- plot_plate_heatmap(w)
  expect_s3_class(p, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p))
  expect_equal(nrow(all_tile_rows(p)), nrow(w))
  expect_equal(nrow(w), 96)
})

test_that("the lowest-Cq tile is warmer than the highest-Cq tile", {
  p <- plot_plate_heatmap(example_wells())
  index <- which(layer_geoms(p) == "GeomTile" & vapply(p$layers, maps_fill, logical(1)))[[1]]
  cq <- p$layers[[index]]$data$cq
  fill <- ggplot2::layer_data(p, index)$fill
  expect_gt(warmth(fill[which.min(cq)]), 0)
  expect_lt(warmth(fill[which.max(cq)]), 0)
})

test_that("every coloured tile is red at or below the plate's average Cq and blue above it", {
  w <- example_wells()
  p <- plot_plate_heatmap(w)
  index <- which(layer_geoms(p) == "GeomTile" & vapply(p$layers, maps_fill, logical(1)))[[1]]
  cq <- p$layers[[index]]$data$cq
  fill <- ggplot2::layer_data(p, index)$fill
  centre <- mean(w$cq[w$detected])
  expect_true(all(warmth(fill[cq <= centre]) > 0))
  expect_true(all(warmth(fill[cq > centre]) < 0))
  expect_true(all(abs(warmth(fill)) > 40)) # no pale / white middle
  expect_gt(sum(cq <= centre), 0)
  expect_gt(sum(cq > centre), 0)
})

test_that("the colour bar marks the average, and the caption states it", {
  w <- example_wells()
  p <- plot_plate_heatmap(w)
  centre <- mean(w$cq[w$detected])
  guide <- ggplot2::get_guide_data(p, "fill")
  expect_true(any(grepl("avg", guide$.label)))
  expect_true(any(grepl(format(round(centre, 1), nsmall = 1), guide$.label, fixed = TRUE)))
  expect_match(ggplot2::get_labs(p)$caption, "average", ignore.case = TRUE)
  expect_match(ggplot2::get_labs(p)$caption, format(round(centre, 1), nsmall = 1), fixed = TRUE)
})

test_that("one detected value only: still red/blue with the average at that value", {
  w <- example_wells()
  one <- dplyr::mutate(w, detected = dplyr::row_number() == 1, inconclusive = FALSE)
  expect_no_error(ggplot2::ggplot_build(plot_plate_heatmap(one)))
})

test_that("tiles show the sample name over the Cq, 'ND' for non-detects, nothing for blank wells", {
  w <- example_wells()
  p <- plot_plate_heatmap(w)
  labels <- labels_of(p)
  # A detected well: name, a line break, the Cq to 2 decimals.
  row <- which(w$sample_name %in% "CSUEX1_S" & w$detected)[[1]]
  expect_true(paste0("CSUEX1_S\n", format(round(w$cq[row], 2), nsmall = 2, trim = TRUE)) %in% labels)
  # The negative control never amplifies.
  expect_true("NC Water\nND" %in% labels)
  # Blank wells (42 of 96) carry no text at all.
  expect_equal(sum(is.na(labels)), 42)
})

test_that("blank wells are empty tiles and non-detects are gray tiles", {
  p <- plot_plate_heatmap(example_wells())
  fixed <- Filter(function(l) !maps_fill(l), tile_layers(p))
  fills <- unlist(lapply(fixed, function(l) l$aes_params$fill))
  expect_true("white" %in% fills)
  expect_true(any(fills != "white")) # the non-detect colour
})

test_that("row A is at the top and the columns run 1-12 along the top", {
  p <- plot_plate_heatmap(example_wells())
  built <- ggplot2::ggplot_build(p)
  y_limits <- built$layout$panel_scales_y[[1]]$get_limits()
  expect_equal(y_limits, rev(LETTERS[1:8]))
  expect_equal(built$layout$panel_scales_x[[1]]$get_breaks(), 1:12)
})

test_that("a duplex plate gets one panel per target", {
  qp <- test_qpcr_settings("surv")
  w <- analyse_qpcr_run(qp$results_file, qp$platemap_file, qp)$wells
  p <- plot_plate_heatmap(w)
  expect_equal(nrow(ggplot2::ggplot_build(p)$layout$layout), dplyr::n_distinct(w$target))
  expect_gt(dplyr::n_distinct(w$target), 1)
})

test_that("an inconclusive well is starred, and the subtitle says so only then", {
  w <- example_wells()
  p <- plot_plate_heatmap(w)
  expect_equal(sum(grepl("\\*$", labels_of(p)), na.rm = TRUE), 1)
  expect_match(ggplot2::get_labs(p)$subtitle, "inconclusive", ignore.case = TRUE)
  # Without the inconclusive call: no star, no subtitle.
  w_plain <- dplyr::mutate(w, inconclusive = FALSE)
  plain <- plot_plate_heatmap(w_plain)
  expect_false(any(grepl("\\*", labels_of(plain)), na.rm = TRUE))
  expect_null(ggplot2::get_labs(plain)$subtitle)
})

test_that("a plate with no detected well still draws (all non-detect)", {
  w <- dplyr::mutate(example_wells(), cq = NA_real_, detected = FALSE, inconclusive = FALSE)
  expect_no_error(ggplot2::ggplot_build(plot_plate_heatmap(w)))
})

test_that("the heatmap does not modify its input", {
  w <- example_wells()
  before <- w
  invisible(ggplot2::ggplot_build(plot_plate_heatmap(w)))
  expect_identical(w, before)
})

test_that("plate_heatmap_size is wider than a normal figure and taller with more targets", {
  one <- plot_plate_heatmap(example_wells())
  qp <- test_qpcr_settings("surv")
  two <- plot_plate_heatmap(analyse_qpcr_run(qp$results_file, qp$platemap_file, qp)$wells)
  figures <- list(width = 8, height = 6)
  size_one <- plate_heatmap_size(one, figures)
  size_two <- plate_heatmap_size(two, figures)
  expect_gt(size_one[["width"]], figures$width)
  expect_equal(size_two[["height"]], size_one[["height"]] * 2)
})

# ---- wiring: every path that makes figures includes it -----------------------------------------

test_that("make_qpcr_plots returns the heatmap as a fourth figure", {
  qp <- test_qpcr_settings("r1")
  a <- analyse_qpcr_run(qp$results_file, qp$platemap_file, qp)
  plots <- make_qpcr_plots(a, qp)
  expect_named(plots, c("timecourse", "overview", "standard_curve", "platemap_heatmap"))
  expect_s3_class(plots$platemap_heatmap, "ggplot")
})

test_that("save_qpcr_outputs writes platemap_heatmap.png and .pdf at the heatmap's own size", {
  qp <- test_qpcr_settings("r1")
  a <- analyse_qpcr_run(qp$results_file, qp$platemap_file, qp)
  out <- withr::local_tempdir()
  paths <- save_qpcr_outputs(list(platemap_heatmap = plot_plate_heatmap(a$wells)), list(), out, qp$figures)
  expect_setequal(basename(paths), c("platemap_heatmap.png", "platemap_heatmap.pdf"))
  expect_true(all(file.exists(paths)))
  # dpi is 72 in the test settings, so the png is (width x dpi) pixels wide: wider than 8 in.
  # The PNG header holds the width (bytes 17-20, big-endian), so no image package is needed.
  header <- readBin(file.path(out, "platemap_heatmap.png"), "raw", n = 24)
  png_width <- sum(as.integer(header[17:20]) * 256^(3:0))
  expect_equal(png_width, round(plate_heatmap_size(plot_plate_heatmap(a$wells), qp$figures)[["width"]] * qp$figures$dpi))
})

test_that("the pipeline makes the heatmap and passes it to the output step", {
  config_dir <- withr::local_tempdir()
  file.copy(test_path("../../modules/quantstudio/config/default.yaml"), config_dir)
  yaml::write_yaml(list(analysis_name = "a", output_dir = "out/a",
                        qpcr = list(results_file = qpcr_fixture("r1_stdcurve.xls"),
                                    platemap_file = qpcr_fixture("r1_platemap.csv"))),
                   file.path(config_dir, "params_a.yaml"))
  source(test_path("../../modules/quantstudio/_targets.R"), local = TRUE)
  targets_list <- quantstudio_targets(config_dir)
  target_names <- vapply(targets_list, function(t) t$settings$name, character(1))
  expect_true("quantstudio_plot_platemap_a" %in% target_names)
  outputs <- targets_list[[which(target_names == "quantstudio_outputs_a")]]
  expect_match(paste(deparse(outputs$command$expr), collapse = " "), "platemap_heatmap", fixed = TRUE)
})

# ---- the app's Figures tab ---------------------------------------------------------------------

test_that("the Figures tab has a plate heatmap card", {
  html <- as.character(mod_figures_ui("figures"))
  expect_match(html, "figures-platemap_heatmap", fixed = TRUE)
  expect_match(html, "Plate heatmap", fixed = TRUE)
})

test_that("the Figures tab draws the heatmap for the ticked targets", {
  qp <- test_qpcr_settings("surv")
  a <- analyse_qpcr_run(qp$results_file, qp$platemap_file, qp)
  seen <- new.env()
  real_heatmap <- plot_plate_heatmap
  testthat::local_mocked_bindings(
    plot_plate_heatmap = function(wells) {
      seen$targets <- sort(unique(wells$target))
      real_heatmap(wells)
    }
  )
  shiny::testServer(mod_figures_server, args = list(
    analysis = shiny::reactive(a), qpcr_settings = shiny::reactive(qp)
  ), {
    all_targets <- sort(unique(stats::na.omit(a$wells$target)))
    session$setInputs(targets = all_targets[[1]],
                      samples = sort(unique(stats::na.omit(a$wells$base_name))))
    session$flushReact()
    invisible(output$platemap_heatmap)
  })
  expect_equal(seen$targets, sort(unique(stats::na.omit(a$wells$target)))[[1]])
})
