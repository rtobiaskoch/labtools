# Tests for R/qpcr_plot_interactive.R -- plotly versions of the timecourse and overview.

# All hover texts of a built plotly widget, as one character vector.
hover_texts <- function(widget) {
  unlist(lapply(plotly::plotly_build(widget)$x$data, `[[`, "text"))
}

test_that("interactive plots carry the CSU id in hover text", {
  w <- prepared_wells("r2")
  pl <- plot_timecourse_interactive(w, summarise_replicates(w), "cq", colour = "base_name")
  expect_s3_class(pl, "plotly")
  txt <- hover_texts(pl)
  expect_true(any(grepl("CSU4964_p1_d2", txt))); expect_true(any(grepl("Plate 1", txt)))
  expect_s3_class(plot_overview_interactive(prepared_wells("surv")), "plotly")
})

test_that("well hover text has sample, well, timepoint, Cq, plate and copies", {
  # Copies are only shown once gate_copies() has checked the curve (analyse_qpcr_run() does it).
  qp <- test_qpcr_settings("r1"); a <- analyse_qpcr_run(qp$results_file, qp$platemap_file, qp)
  txt <- hover_texts(plot_timecourse_interactive(a$wells, a$summary, "cq"))
  # R1 has copies: every detected well shows its log10 copies.
  expect_true(any(grepl("Well [A-H][0-9]+.*Cq [0-9.]+.*log10 copies", txt)))
  w2 <- prepared_wells("r2")
  txt2 <- hover_texts(plot_timecourse_interactive(w2, summarise_replicates(w2), "cq"))
  # Non-detects say so, including where they are drawn.
  expect_true(any(grepl("Cq ND \\(plotted at 40\\)", txt2)))
  # Means are labelled as means.
  expect_true(any(grepl("mean Cq", txt2)))
})

test_that("interactive builders raise no warnings and do not modify their inputs", {
  w <- prepared_wells("r2"); s <- summarise_replicates(w)
  w_before <- w; s_before <- s
  expect_no_warning(plotly::plotly_build(plot_timecourse_interactive(w, s, "cq", colour = "base_name")))
  expect_no_warning(plotly::plotly_build(plot_overview_interactive(w)))
  expect_identical(w, w_before); expect_identical(s, s_before)
})

test_that("the plain timecourse and overview have no text aesthetic (no unknown-aesthetic warnings)", {
  w <- prepared_wells("r2")
  p <- plot_timecourse(w, summarise_replicates(w), "cq")
  expect_false(any(vapply(p$layers, function(l) "text" %in% names(l$mapping), logical(1))))
  expect_false("text" %in% names(p$mapping))
})

test_that("hover shows log10 copies only for wells whose target has a valid curve", {
  w <- prepared_wells("surv")
  # Surveillance plates have no timepoint; give every sample one so the timecourse draws them.
  timed <- dplyr::mutate(w, timepoint_label = dplyr::if_else(role %in% "sample", "d0", NA_character_),
                         timepoint_x = dplyr::if_else(role %in% "sample", 0, NA_real_), timepoint_day = 0)
  rejected <- gate_copies(timed, assess_standard_curve(timed, min_detected = 99))
  txt <- hover_texts(plot_timecourse_interactive(rejected, gate_copies(summarise_replicates(rejected),
                                                                       assess_standard_curve(timed, min_detected = 99)), "cq"))
  expect_false(any(grepl("log10 copies", txt)))
  accepted <- gate_copies(timed, assess_standard_curve(timed))
  txt_ok <- hover_texts(plot_timecourse_interactive(accepted, gate_copies(summarise_replicates(accepted),
                                                                          assess_standard_curve(timed)), "cq"))
  expect_true(any(grepl("log10 copies", txt_ok)))
})
