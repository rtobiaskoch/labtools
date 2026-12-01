# Tests for the app's example dataset (inst/extdata/example_results.xlsx and
# example_platemap.csv, made by data-raw/make_example_data.R) and the "Use example data"
# button on the Upload tab. The data are made up; these tests pin what the example is for:
# a small plate that shows standards with a good curve, two samples over time, a negative
# and a positive control, one inconclusive well and one replicate that was not detected.

example_results <- function() qpcr_example_path("example_results.xlsx")
example_platemap <- function() qpcr_example_path("example_platemap.csv")

# The example run through the same analysis the app and the pipeline use.
example_analysis <- function() {
  qp <- test_qpcr_settings("r1") # default rules, timepoint "_d", "_S" reference label
  analyse_qpcr_run(example_results(), example_platemap(), qp)
}

# ---- locating the files --------------------------------------------------------------------

test_that("qpcr_example_path finds both bundled files", {
  expect_true(file.exists(example_results()))
  expect_true(file.exists(example_platemap()))
  expect_match(basename(example_results()), "^example_results\\.xlsx$")
})

test_that("qpcr_example_path explains a package without the example files", {
  # `stats` has no extdata/example_results.xlsx, like a broken or partial install of labtools.
  expect_error(qpcr_example_path("example_results.xlsx", package = "stats"),
               "example_results.xlsx", class = "qpcr_example_error")
})

test_that("qpcr_example_path only accepts the two example file names", {
  expect_error(qpcr_example_path("something_else.csv"))
})

# ---- the files are read by the real readers ------------------------------------------------

test_that("the example results file is read as a Standard Curve Result with 96 wells", {
  x <- read_quantstudio_results(example_results())
  expect_equal(nrow(x), 96)
  expect_setequal(unique(x$format), "da_standard_curve")
  meta <- read_quantstudio_metadata(example_results())
  expect_equal(meta$run_name, "example_run")
})

test_that("the example platemap joins onto the results", {
  wells <- join_platemap(read_quantstudio_results(example_results()), read_platemap(example_platemap()))
  expect_equal(nrow(wells), 96)
  expect_true("sample_name" %in% names(wells))
  expect_equal(sum(!is.na(wells$sample_name)), 54) # 18 triplicates; the other 42 wells are blank
})

# ---- what the example shows ----------------------------------------------------------------

test_that("every named well gets a sample type with the default rules (nothing unclassified)", {
  a <- example_analysis()
  expect_false(any(a$qc$check == "unclassified"))
  roles <- unique(a$wells$role[!is.na(a$wells$sample_name)])
  expect_setequal(roles, c("sample", "standard", "neg_control", "pos_control"))
})

test_that("the example has a valid standard curve, so copy numbers are available", {
  a <- example_analysis()
  expect_true(all(a$curve_status$copies_available))
  expect_gt(a$curve_status$slope[[1]], -3.6)
  expect_lt(a$curve_status$slope[[1]], -3.1)
  expect_gt(a$curve_status$r2[[1]], 0.99)
})

test_that("the controls behave: negative control not detected, positive control detected", {
  a <- example_analysis()
  neg <- a$wells[a$wells$role %in% "neg_control", ]
  pos <- a$wells[a$wells$role %in% "pos_control", ]
  expect_equal(nrow(neg), 3)
  expect_false(any(neg$detected))
  expect_equal(nrow(pos), 3)
  expect_true(all(pos$detected))
  expect_false(any(a$qc$check %in% c("neg_control_with_cq", "pos_control_not_detected")))
})

test_that("the example has exactly one inconclusive well (counted as detected) and one missed replicate", {
  a <- example_analysis()
  expect_equal(sum(a$wells$inconclusive), 1)
  expect_true(all(a$wells$detected[a$wells$inconclusive]))
  # One replicate of a timepoint is not detected, so that mean is a "split" (hollow point).
  expect_equal(sum(a$summary$split_detection), 1)
  # QC flags the inconclusive well and says it was counted.
  flagged <- a$qc[a$qc$check == "cq_without_amp", ]
  expect_equal(nrow(flagged), 1)
  expect_match(flagged$detail, "INCONCLUSIVE")
})

test_that("the example has two samples over time with a stock before day 0", {
  a <- example_analysis()
  timed <- a$wells[!is.na(a$wells$timepoint_label) & a$wells$role %in% "sample", ]
  expect_setequal(unique(timed$base_name), c("CSUEX1", "CSUEX2"))
  expect_setequal(unique(timed$timepoint_label), c("S", "d0", "d2", "d4", "d6"))
})

test_that("the figures draw from the example: star, control colours and subtitle", {
  a <- example_analysis()
  p <- plot_timecourse(a$wells, a$summary, "cq", colour = "base_name")
  expect_match(ggplot2::get_labs(p)$subtitle, "inconclusive", ignore.case = TRUE)
  expect_no_error(ggplot2::ggplot_build(plot_sample_overview(a$wells)))
  expect_no_error(ggplot2::ggplot_build(plot_standard_curve(a$wells, a$curve_status)))
})

# ---- the button on the Upload tab ----------------------------------------------------------

test_that("the Upload sidebar has a 'Use example data' button", {
  html <- as.character(mod_upload_ui("upload"))
  expect_match(html, 'id="upload-use_example"', fixed = TRUE)
  expect_match(html, "Use example data", fixed = TRUE)
})

test_that("clicking 'Use example data' loads the example into the upload module's outputs", {
  shiny::testServer(mod_upload_server, {
    session$setInputs(use_example = 1)
    expect_equal(nrow(session$returned$wells()), 96)
    expect_equal(unname(session$returned$input_names()), c("example_results.xlsx", "example_platemap.csv"))
    expect_equal(unname(session$returned$input_paths()), c(example_results(), example_platemap()))
    expect_equal(session$returned$metadata()$run_name, "example_run")
    expect_match(output$run_info$html, "example_run")
  })
})

test_that("uploading your own files after the example switches back to them", {
  shiny::testServer(mod_upload_server, {
    session$setInputs(use_example = 1)
    expect_equal(session$returned$metadata()$run_name, "example_run")
    session$setInputs(
      results = list(datapath = normalizePath(qpcr_fixture("r1_stdcurve.xls")), name = "mine.xls"),
      platemap = list(datapath = normalizePath(qpcr_fixture("r1_platemap.csv")), name = "mine.csv")
    )
    expect_equal(unname(session$returned$input_names()), c("mine.xls", "mine.csv"))
    expect_false(session$returned$metadata()$run_name == "example_run")
  })
})

test_that("nothing is loaded until the button is clicked or files are uploaded", {
  shiny::testServer(mod_upload_server, {
    session$setInputs(use_example = NULL)
    expect_error(session$returned$wells())
  })
})

# ---- the data-raw script is the source of truth --------------------------------------------

test_that("the generator script exists and names the files it writes", {
  script <- test_path("../../data-raw/make_example_data.R")
  skip_if_not(file.exists(script), "data-raw/ is not part of an installed package")
  text <- paste(readLines(script), collapse = "\n")
  expect_match(text, "example_results.xlsx", fixed = TRUE)
  expect_match(text, "example_platemap.csv", fixed = TRUE)
})
