# Tests for the qPCR Shiny app shell, the Upload module and the QC module
# (R/qpcr_app.R, R/qpcr_mod_upload.R, R/qpcr_mod_qc.R). Fixtures come from helper-qpcr.R.
# shiny::testServer() runs the server code without a browser: `session$setInputs()` plays
# the part of the user, and `session$returned` is whatever the module/server returns.

# Path of the shipped defaults file, relative to tests/testthat (the app normally finds it
# relative to the project root).
defaults_file <- function() test_path("../../modules/quantstudio/config/default.yaml")

# What a fileInput gives the server: a one-row list with the temp path and the file name.
# The path is made absolute so it still works after a test changes the working directory.
file_input <- function(fixture, name) {
  list(datapath = normalizePath(qpcr_fixture(fixture)), name = name)
}

test_that("upload module joins the platemap onto the results (96 wells)", {
  shiny::testServer(mod_upload_server, {
    session$setInputs(results = file_input("r1_stdcurve.xls", "r1.xls"),
                      platemap = file_input("r1_platemap.csv", "p.csv"))
    expect_equal(nrow(session$returned$wells()), 96)
    expect_true("sample_name" %in% names(session$returned$wells()))
    expect_equal(unname(session$returned$input_names()), c("r1.xls", "p.csv"))
    expect_named(session$returned$input_paths(), c("results", "platemap"))
    expect_true(nzchar(session$returned$metadata()$run_name))
    expect_null(session$returned$loaded_config())
  })
})

test_that("run info names the run and the detected export type", {
  shiny::testServer(mod_upload_server, {
    # A D&A 'Results' export reads fine and the run info says copies are not available.
    session$setInputs(results = file_input("r1_results.xls", "r1_results.xls"),
                      platemap = file_input("r1_platemap.csv", "p.csv"))
    expect_equal(nrow(session$returned$wells()), 96)
    expect_match(output$run_info$html, "Run name")
    expect_match(output$run_info$html, "no copy numbers")
  })
})

test_that("the reader's 'no quantities' message becomes a notification, not console noise", {
  # Replace shiny::showNotification so the test can see what the user would be shown.
  shown <- character()
  testthat::local_mocked_bindings(
    showNotification = function(ui, ...) shown <<- c(shown, as.character(ui)),
    .package = "shiny"
  )
  shiny::testServer(mod_upload_server, {
    session$setInputs(results = file_input("r1_results.xls", "r1_results.xls"),
                      platemap = file_input("r1_platemap.csv", "p.csv"))
    # The message must be muffled (nothing leaks to the console) ...
    expect_no_message(session$returned$results())
  })
  # ... and shown to the user instead, pointing them to the right export.
  expect_length(shown, 1)
  expect_match(shown, "Standard Curve Result")
})

test_that("upload module shows the reader's own message for the wrong export", {
  shiny::testServer(mod_upload_server, {
    session$setInputs(results = file_input("r1_amplification.xls", "amp.xls"),
                      platemap = file_input("r1_platemap.csv", "p.csv"))
    # validate(need(FALSE, msg)) raises a `shiny.silent.error` carrying the message.
    expect_error(session$returned$wells(), "Standard Curve Result", class = "shiny.silent.error")
  })
})

test_that("upload module waits silently until both files are uploaded", {
  shiny::testServer(mod_upload_server, {
    session$setInputs(results = file_input("r1_stdcurve.xls", "r1.xls"))
    # req() raises a silent error without a message: the page just stays blank.
    expect_error(session$returned$wells(), class = "shiny.silent.error")
  })
})

test_that("upload module returns the qpcr block of an uploaded run.yaml", {
  yaml_path <- file.path(withr::local_tempdir(), "run.yaml")
  yaml::write_yaml(list(qpcr = list(standards = list(min_detected = 5))), yaml_path)
  shiny::testServer(mod_upload_server, {
    session$setInputs(run_config = list(datapath = yaml_path, name = "run.yaml"))
    expect_equal(session$returned$loaded_config()$standards$min_detected, 5)
  })
})

test_that("a run.yaml without a qpcr block is explained, not crashed on", {
  yaml_path <- file.path(withr::local_tempdir(), "run.yaml")
  yaml::write_yaml(list(analysis_name = "x"), yaml_path)
  shiny::testServer(mod_upload_server, {
    session$setInputs(run_config = list(datapath = yaml_path, name = "run.yaml"))
    expect_error(session$returned$loaded_config(), "qpcr", class = "shiny.silent.error")
  })
})

test_that("plate preview is a ggplot with one tile per well", {
  plot <- plot_platemap_preview(read_platemap(qpcr_fixture("r1_platemap.csv")))
  expect_s3_class(plot, "ggplot")
  expect_equal(nrow(plot$data), 96)
})

test_that("plate preview axes are titled Row and Column, not the column names", {
  plot <- plot_platemap_preview(read_platemap(qpcr_fixture("r1_platemap.csv")))
  expect_equal(plot$scales$get_scales("y")$name, "Row")
  expect_equal(plot$scales$get_scales("x")$name, "Column")
})

test_that("merge_uploaded_settings replaces rules and fields wholesale", {
  base <- qpcr_default_settings(defaults_file())
  one_rule <- list(list(match_type = "contains", pattern = "x", sample_type = "X", role = "sample"))
  merged <- merge_uploaded_settings(base, list(rules = one_rule, standards = list(min_detected = 4)))
  expect_length(merged$rules, 1)               # NOT merged with the preset's rules
  expect_equal(merged$standards$min_detected, 4)
  expect_equal(merged$timepoint$pattern, "_d") # untouched keys keep the defaults
  # No upload: the defaults come back unchanged.
  expect_equal(merge_uploaded_settings(base, NULL), base)
})

test_that("app server runs upload -> classify -> QC and fills the QC tab", {
  # testServer() cannot pass extra arguments to a plain server function, so the test runs
  # from the project root, where the app finds modules/quantstudio/config/default.yaml.
  results_input <- file_input("r1_stdcurve.xls", "r1.xls")
  platemap_input <- file_input("r1_platemap.csv", "p.csv")
  withr::local_dir(test_path("../.."))
  shiny::testServer(qpcr_app_server, {
    session$setInputs(`upload-results` = results_input, `upload-platemap` = platemap_input)
    # testServer() evaluates this block inside the server function, so its reactives
    # (wells_parsed, curve_status) can be called directly.
    qc <- check_run_qc(wells_parsed())

    # R1 (brief step 4): H4 conflicts with the NTC and three wells have a Cq but no amplification.
    expect_true(any(qc$check == "ntc_conflict" & qc$well_position == "H4"))
    expect_equal(sum(qc$check == "cq_without_amp"), 3)
    # The WNV curve is valid, so copies are available.
    expect_true(all(curve_status()$copies_available))
    # The QC outputs render without error. (DT fetches its rows in a second request, so the
    # table rows are checked through format_qc_table() below, not through `output`.)
    expect_match(output[["qc-qc_table"]], "What it means")
    expect_match(output[["qc-curve_cards"]]$html, "Copies available")
  })
})

test_that("format_qc_table keeps one row per QC finding with plain-language columns", {
  qc <- check_run_qc(prepared_wells("r1"))
  shown <- format_qc_table(qc)
  expect_equal(nrow(shown), nrow(qc))
  expect_named(shown, c("Well", "Target", "Sample name", "Check", "What it means"))
  expect_true(all(nzchar(shown$`What it means`)))
})

test_that("curve cards are green with copies and amber with the reason without", {
  ok <- as.character(make_curve_card(tibble::tibble(
    target = "WNV", copies_available = TRUE, reason = NA_character_,
    slope = -3.4, r2 = 0.998, efficiency = 96, n_standards_detected = 5L)))
  expect_match(ok, "Copies available"); expect_match(ok, "success")
  bad <- as.character(make_curve_card(tibble::tibble(
    target = "USUV", copies_available = FALSE, reason = "Only 1 standard well amplified.",
    slope = NA_real_, r2 = NA_real_, efficiency = NA_real_, n_standards_detected = 1L)))
  expect_match(bad, "Copies not available"); expect_match(bad, "warning")
  expect_match(bad, "Only 1 standard well amplified.")
})

test_that("the app's parsed wells equal analyse_qpcr_run()'s wells for the same settings", {
  results_input <- file_input("r1_stdcurve.xls", "r1.xls")
  platemap_input <- file_input("r1_platemap.csv", "p.csv")
  withr::local_dir(test_path("../.."))
  settings <- qpcr_default_settings()
  expected <- analyse_qpcr_run(results_input$datapath, platemap_input$datapath, settings)
  shiny::testServer(qpcr_app_server, {
    session$setInputs(`upload-results` = results_input, `upload-platemap` = platemap_input)
    # The whole analysis (copy-gated wells and summary, QC, curve status), not just the wells.
    expect_equal(analysis(), expected)
  })
})

test_that("qpcr_app_ui has the six tabs in order", {
  ui <- qpcr_app_ui()
  html <- as.character(ui)
  tabs <- c("Upload", "QC", "Sample types", "Name fields", "Figures", "Download")
  positions <- purrr::map_int(tabs, function(tab) regexpr(paste0(">", tab, "<"), html, fixed = TRUE)[[1]])
  expect_true(all(positions > 0))
  expect_equal(order(positions), seq_along(tabs))
})

test_that("run_qpcr_app returns a shiny app object when no run arguments are given", {
  expect_s3_class(run_qpcr_app(), "shiny.appobj")
})

test_that("the optional settings input names both file kinds and accepts any yaml", {
  html <- as.character(mod_upload_ui("upload"))
  expect_match(html, "params_&lt;name&gt;.yaml or run.yaml", fixed = TRUE)
  expect_match(html, ".yaml,.yml", fixed = TRUE)
})

test_that("the QC table has one explanation column: no repeated text, Cq to 2 decimals", {
  qc <- check_run_qc(prepared_wells("r1"))
  shown <- format_qc_table(qc)
  expect_false("Detail" %in% names(shown))
  expect_true(all(nzchar(shown$`What it means`)))
  # No finding says the same sentence twice.
  expect_false(any(purrr::map_lgl(shown$`What it means`, function(text) {
    sentences <- trimws(strsplit(text, "(?<=\\.)\\s+", perl = TRUE)[[1]])
    anyDuplicated(sentences) > 0
  })))
  # Cq values in the explanations carry at most 2 decimals.
  expect_false(any(grepl("Cq [0-9]+\\.[0-9]{3,}", shown$`What it means`)))
  expect_false(any(grepl("Cq [0-9]+\\.[0-9]{3,}", qc$detail)))
  expect_true(any(grepl("Cq [0-9]+\\.[0-9]{2}\\b", qc$detail)))
})

test_that("the curve card gives slope and R² to 4 decimals", {
  surv <- prepared_wells("surv")
  status <- assess_standard_curve(surv)
  wnv_card <- as.character(make_curve_card(status[status$target == "WNV", ]))
  expect_match(wnv_card, "slope -3.0675", fixed = TRUE)
  expect_match(wnv_card, "R² 0.9998", fixed = TRUE)
  r1_card <- as.character(make_curve_card(assess_standard_curve(prepared_wells("r1"))))
  expect_match(r1_card, "slope -3.2275", fixed = TRUE)
})

# ---- the Upload sidebar must never start hidden ----
# bslib decides a sidebar's starting state once, at page load, from the window width. In a
# narrow or not-yet-laid-out frame (as on a hosted page) the default hides it, and the file
# inputs are inside it. `open = "always"` removes that decision: the sidebar cannot collapse.

test_that("the Upload sidebar is always open, on desktop and mobile, and cannot be collapsed", {
  html <- as.character(mod_upload_ui("upload"))
  expect_match(html, 'data-open-desktop="always"', fixed = TRUE)
  expect_match(html, 'data-open-mobile="always"', fixed = TRUE)
  # The toggle button stays in the markup but bslib hides it when the sidebar is not collapsible.
  expect_match(html, 'data-collapsible-desktop="false"', fixed = TRUE)
  expect_match(html, 'data-collapsible-mobile="false"', fixed = TRUE)
  # The inputs the user needs are in that sidebar.
  expect_match(html, 'id="upload-results"', fixed = TRUE)
  expect_match(html, 'id="upload-platemap"', fixed = TRUE)
})
