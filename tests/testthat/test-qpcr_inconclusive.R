# Tests for INCONCLUSIVE wells: a well with a Cq and Amp Status INCONCLUSIVE counts as
# detected (setting `detection$count_inconclusive`, default TRUE), is marked in the new
# `inconclusive` column, and is drawn as a star with a subtitle note on all three figures.
# None of the fixture exports contains an INCONCLUSIVE well, so the tests make one.

# ---- reader --------------------------------------------------------------------------------

# A classic-format results table (all text, as the reader sees it) with one well per case.
inconclusive_table <- function() {
  tibble::tibble(
    `Well Position` = c("A1", "A2", "A3", "A4", "A5"),
    `Target Name` = "WNV", Task = "UNKNOWN", Reporter = "FAM",
    CT = c("30", "31", "32", "33", "Undetermined"),
    # A1 amplified, A2 and A4 are inconclusive with a Cq (A4 spelt with a space and lower case,
    # as some exports do), A3 did not amplify, A5 is inconclusive but has no Cq to plot.
    `Amp Status` = c("AMP", "INCONCLUSIVE", "NO_AMP", "Inconclusive", "INCONCLUSIVE"),
    Omit = "false"
  )
}

test_that("an INCONCLUSIVE well with a Cq is detected and marked; NO_AMP and no-Cq wells are not", {
  x <- standardise_quantstudio_table(inconclusive_table(), "classic", require_amp = TRUE)
  expect_equal(x$detected, c(TRUE, TRUE, FALSE, TRUE, FALSE))
  # `inconclusive` = has a Cq and Amp Status INCONCLUSIVE (a well with nothing to draw is not one).
  expect_equal(x$inconclusive, c(FALSE, TRUE, FALSE, TRUE, FALSE))
  expect_type(x$inconclusive, "logical")
})

test_that("count_inconclusive = FALSE keeps INCONCLUSIVE wells out of `detected` but still marks them", {
  x <- standardise_quantstudio_table(inconclusive_table(), "classic", require_amp = TRUE,
                                     count_inconclusive = FALSE)
  expect_equal(x$detected, c(TRUE, FALSE, FALSE, FALSE, FALSE))
  expect_equal(x$inconclusive, c(FALSE, TRUE, FALSE, TRUE, FALSE))
})

test_that("require_amp = FALSE still counts any numeric Cq, inconclusive or not", {
  x <- standardise_quantstudio_table(inconclusive_table(), "classic", require_amp = FALSE,
                                     count_inconclusive = FALSE)
  expect_equal(x$detected, c(TRUE, TRUE, TRUE, TRUE, FALSE))
})

test_that("the public reader passes count_inconclusive through", {
  expect_true("count_inconclusive" %in% names(formals(read_quantstudio_results)))
  x <- read_quantstudio_results(qpcr_fixture("r1_stdcurve.xls"), count_inconclusive = FALSE)
  expect_true("inconclusive" %in% names(x))
  expect_false(any(x$inconclusive)) # none of the fixtures has an inconclusive well
})

# ---- config --------------------------------------------------------------------------------

test_that("validate_qpcr_config accepts count_inconclusive true, false or absent, and rejects anything else", {
  cfg <- list(qpcr = test_qpcr_settings("r1"))
  expect_invisible(validate_qpcr_config(cfg)) # absent: the default (TRUE) applies
  cfg$qpcr$detection$count_inconclusive <- FALSE
  expect_invisible(validate_qpcr_config(cfg))
  cfg$qpcr$detection$count_inconclusive <- "yes"
  expect_error(validate_qpcr_config(cfg), "count_inconclusive", class = "qpcr_config_error")
})

test_that("the module defaults file sets count_inconclusive", {
  defaults <- yaml::read_yaml(test_path("../../modules/quantstudio/config/default.yaml"))
  expect_true(defaults$qpcr$detection$count_inconclusive)
})

test_that("the pipeline reads count_inconclusive from the run config (default TRUE)", {
  seen <- new.env()
  real_reader <- read_quantstudio_results
  testthat::local_mocked_bindings(
    read_quantstudio_results = function(path, require_amp = TRUE, count_inconclusive = TRUE) {
      seen$value <- count_inconclusive
      real_reader(path, require_amp = require_amp, count_inconclusive = count_inconclusive)
    }
  )
  qp <- test_qpcr_settings("r1")
  invisible(analyse_qpcr_run(qp$results_file, qp$platemap_file, qp))
  expect_true(seen$value)
  qp$detection$count_inconclusive <- FALSE
  invisible(analyse_qpcr_run(qp$results_file, qp$platemap_file, qp))
  expect_false(seen$value)
})

test_that("the app's upload module passes count_inconclusive on, from its default", {
  seen <- new.env()
  real_reader <- read_quantstudio_results
  testthat::local_mocked_bindings(
    read_quantstudio_results = function(path, require_amp = TRUE, count_inconclusive = TRUE) {
      seen$value <- count_inconclusive
      real_reader(path, require_amp = require_amp, count_inconclusive = count_inconclusive)
    }
  )
  shiny::testServer(mod_upload_server, args = list(default_count_inconclusive = FALSE), {
    session$setInputs(
      results = list(datapath = normalizePath(qpcr_fixture("r1_stdcurve.xls")), name = "r1.xls"),
      platemap = list(datapath = normalizePath(qpcr_fixture("r1_platemap.csv")), name = "p.csv")
    )
    invisible(session$returned$wells())
  })
  expect_false(seen$value)
})

# ---- QC ------------------------------------------------------------------------------------

# Wells from the R2 fixture with the given row made an inconclusive, detected well.
with_inconclusive_well <- function(wells, row) {
  wells$inconclusive <- FALSE
  wells$amp_status[row] <- "INCONCLUSIVE"
  wells$inconclusive[row] <- TRUE
  wells$detected[row] <- TRUE
  wells
}

test_that("QC still flags an inconclusive Cq and says it was counted as detected", {
  w <- prepared_wells("r2")
  row <- which(w$detected & !is.na(w$cq) & !is.na(w$timepoint_label))[[1]]
  qc <- check_run_qc(with_inconclusive_well(w, row))
  flagged <- dplyr::filter(qc, check == "cq_without_amp", well_position == w$well_position[row],
                           target == w$target[row])
  expect_equal(nrow(flagged), 1)
  expect_match(flagged$detail, "INCONCLUSIVE")
  expect_match(flagged$detail, "counted as detected")
  # A NO_AMP well with a Cq is not counted, and its message does not say so.
  other <- dplyr::filter(qc, check == "cq_without_amp", detail != flagged$detail)
  expect_false(any(grepl("counted as detected", other$detail)))
})

# ---- figures -------------------------------------------------------------------------------

# The layers drawn with the star marker (shape 8).
star_layers <- function(p) Filter(function(l) identical(l$aes_params$shape, 8), p$layers)
subtitle_of <- function(p) ggplot2::get_labs(p)$subtitle

test_that("the timecourse draws an inconclusive well as a star and says so in the subtitle", {
  w <- prepared_wells("r2")
  row <- which(w$detected & !is.na(w$cq) & !is.na(w$timepoint_label))[[1]]
  w_star <- with_inconclusive_well(w, row)
  p <- plot_timecourse(w_star, summarise_replicates(w_star), "cq", colour = "base_name")
  layers <- star_layers(p)
  expect_length(layers, 1)
  expect_equal(nrow(layers[[1]]$data), 1)
  expect_match(subtitle_of(p), "inconclusive", ignore.case = TRUE)
  # The star is not also drawn as an ordinary dot: layer 1 (the dots) has one row fewer
  # than the same plot without the inconclusive well.
  plain <- plot_timecourse(w, summarise_replicates(w), "cq", colour = "base_name")
  expect_equal(nrow(p$layers[[1]]$data), nrow(plain$layers[[1]]$data) - 1)
  # It counts as detected, so it stays in the replicate summary (this is the chosen rule).
  expect_equal(sum(summarise_replicates(w_star)$n_detected), sum(summarise_replicates(w)$n_detected))
})

test_that("with no inconclusive well the timecourse has no star layer and no subtitle", {
  w <- prepared_wells("r2")
  p <- plot_timecourse(w, summarise_replicates(w), "cq", colour = "base_name")
  expect_length(star_layers(p), 0)
  expect_null(subtitle_of(p))
})

test_that("the timecourse still plots when the wells table has no `inconclusive` column", {
  w <- dplyr::select(prepared_wells("r2"), -inconclusive)
  p <- plot_timecourse(w, summarise_replicates(w), "cq", colour = "base_name")
  expect_length(star_layers(p), 0)
  expect_silent(ggplot2::ggplot_build(p))
})

test_that("a star well in the log10 copies view is drawn at its copies, with the note", {
  qp <- test_qpcr_settings("r1"); a <- analyse_qpcr_run(qp$results_file, qp$platemap_file, qp)
  w <- a$wells
  # Standards are left out of the copies view, so pick a sample well.
  row <- which(w$detected & !is.na(w$quantity) & w$quantity > 0 & !is.na(w$timepoint_label) &
                 !(w$task %in% "STANDARD"))[[1]]
  w_star <- with_inconclusive_well(w, row)
  p <- plot_timecourse(w_star, summarise_replicates(w_star) |> gate_copies(a$curve_status), "log10_quantity")
  expect_length(star_layers(p), 1)
  expect_equal(nrow(star_layers(p)[[1]]$data), 1)
  expect_match(subtitle_of(p), "inconclusive", ignore.case = TRUE)
})

test_that("the overview draws inconclusive wells as stars with the subtitle", {
  w <- prepared_wells("r2")
  row <- which(w$detected & !is.na(w$cq) & !is.na(w$sample_name))[[1]]
  p <- plot_sample_overview(with_inconclusive_well(w, row))
  expect_length(star_layers(p), 1)
  expect_equal(nrow(star_layers(p)[[1]]$data), 1)
  expect_match(subtitle_of(p), "inconclusive", ignore.case = TRUE)
  plain <- plot_sample_overview(w)
  expect_length(star_layers(plain), 0)
  expect_null(subtitle_of(plain))
})

test_that("the standard curve draws an inconclusive standard as a star with the subtitle", {
  w <- prepared_wells("r1")
  status <- assess_standard_curve(w)
  usable <- status$target[status$copies_available]
  row <- which(w$task %in% "STANDARD" & w$detected & !is.na(w$quantity) & w$quantity > 0 &
                 w$target %in% usable)[[1]]
  p <- plot_standard_curve(with_inconclusive_well(w, row), status)
  expect_length(star_layers(p), 1)
  expect_equal(nrow(star_layers(p)[[1]]$data), 1)
  expect_match(subtitle_of(p), "inconclusive", ignore.case = TRUE)
  expect_length(star_layers(plot_standard_curve(w, status)), 0)
})

# ---- interactive figures -------------------------------------------------------------------

# Every tooltip of a plotly widget (own helper: test files must not rely on each other's).
widget_texts <- function(widget) unlist(lapply(plotly::plotly_build(widget)$x$data, `[[`, "text"))

test_that("interactive figures show the star, its tooltip and the subtitle (plotly drops subtitles by itself)", {
  w <- prepared_wells("r2")
  row <- which(w$detected & !is.na(w$cq) & !is.na(w$timepoint_label) & !is.na(w$sample_name))[[1]]
  w_star <- with_inconclusive_well(w, row)

  tc <- plotly::plotly_build(plot_timecourse_interactive(w_star, summarise_replicates(w_star), "cq",
                                                         colour = "base_name"))
  expect_match(tc$x$layout$title$text, "inconclusive", ignore.case = TRUE)
  symbols <- unique(unlist(lapply(tc$x$data, function(trace) trace$marker$symbol)))
  expect_true("asterisk-open" %in% symbols)
  expect_true(any(grepl("Inconclusive result", widget_texts(tc))))

  ov <- plotly::plotly_build(plot_overview_interactive(w_star))
  expect_match(ov$x$layout$title$text, "inconclusive", ignore.case = TRUE)
  expect_true(any(grepl("Inconclusive result", widget_texts(ov))))

  # No inconclusive well: no title is added.
  plain <- plotly::plotly_build(plot_timecourse_interactive(w, summarise_replicates(w), "cq"))
  expect_false(isTRUE(nzchar(plain$x$layout$title$text)))
})
