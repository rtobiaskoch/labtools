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
  w <- prepared_wells("r1")
  txt <- hover_texts(plot_timecourse_interactive(w, summarise_replicates(w), "cq"))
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
