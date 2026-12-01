# Tests for the Download tab (R/qpcr_mod_download.R) and the config round trip: the params
# file in the bundle must give back the settings the module was started with.

# Everything the download module is given, for fixture run "r2" (plate field group: false).
download_args <- function(run = "r2", ready = shiny::reactive(TRUE), run_name = "wnv-iso_R2") {
  settings <- test_qpcr_settings(run)
  settings$rules <- rules_from_config(settings$rules)       # the app keeps rules as a tibble
  analysis <- analyse_qpcr_run(settings$results_file, settings$platemap_file, test_qpcr_settings(run))
  list(
    analysis = shiny::reactive(analysis),
    plots = shiny::reactive(make_qpcr_plots(analysis, settings)),
    qpcr_settings = shiny::reactive(settings),
    input_paths = shiny::reactive(c(results = normalizePath(settings$results_file),
                                    platemap = normalizePath(settings$platemap_file))),
    input_names = shiny::reactive(c(results = "wnv-iso_R2_Standard Curve Result.xls",
                                    platemap = "iso_r2_platemap.csv")),
    metadata = shiny::reactive(list(run_name = run_name)),
    ready = ready
  )
}

test_that("default_analysis_name prefers the run name, else the results file name", {
  expect_equal(default_analysis_name(list(run_name = "wnv-iso_R2"), "x.xls"), "wnv-iso_R2")
  expect_equal(default_analysis_name(list(run_name = NA_character_), "My run.2.xls"), "My run.2")
  expect_equal(default_analysis_name(list(), "plate.xlsx"), "plate")
  expect_equal(default_analysis_name(list(run_name = "  "), "plate.xlsx"), "plate")
})

test_that("build_bundle_config points the file paths at the original names and sets output_dir", {
  settings <- test_qpcr_settings("r2")
  config <- build_bundle_config("Surv W26", settings, c(results = "res.xls", platemap = "map.csv"))
  expect_equal(config$analysis_name, "Surv W26")
  expect_equal(config$output_dir, "output/quantstudio/Surv W26/")
  expect_equal(config$qpcr$results_file, "res.xls")
  expect_equal(config$qpcr$platemap_file, "map.csv")
  expect_equal(config$qpcr$rules, settings$rules)          # everything else is untouched
  # Slashes in the name must not create sub-folders.
  expect_equal(build_bundle_config("a/b", settings, c(results = "r", platemap = "p"))$output_dir,
               "output/quantstudio/a_b/")
})

test_that("the bundle's params file reads back as the module's rules and name fields (R2)", {
  # The html is not the point here: run without pandoc so the test never skips.
  testthat::local_mocked_bindings(pandoc_is_available = function() FALSE)
  args <- download_args()
  shiny::testServer(mod_download_server, args = args, {
    expect_message(bundle_path <- output$bundle, "pandoc was not found")   # html left out (mocked)
    expect_true(file.exists(bundle_path))
    unzipped <- withr::local_tempdir()
    zip::unzip(bundle_path, exdir = unzipped)
    # Named after the QuantStudio run name, sanitised like a run id.
    params_path <- file.path(unzipped, "params_wnv_iso_r2.yaml")
    expect_true(file.exists(params_path))
    read_back <- yaml::read_yaml(params_path)
    expect_equal(rules_from_config(read_back$qpcr$rules), qpcr_settings()$rules)
    expect_equal(read_back$qpcr$fields, qpcr_settings()$fields)           # plate, group: false
    expect_false(read_back$qpcr$fields[[1]]$group)
    expect_equal(read_back$qpcr$results_file, "wnv-iso_R2_Standard Curve Result.xls")
    expect_equal(read_back$output_dir, "output/quantstudio/wnv-iso_R2/")
    expect_true(all(c("replicate_summary.csv", "timecourse.png", "run_log.yaml") %in% list.files(unzipped)))
  })
})

test_that("the bundle's run log names the uploaded files by their original names", {
  testthat::local_mocked_bindings(pandoc_is_available = function() FALSE)
  shiny::testServer(mod_download_server, args = download_args(), {
    unzipped <- withr::local_tempdir()
    expect_message(bundle_path <- output$bundle, "pandoc was not found")
    zip::unzip(bundle_path, exdir = unzipped)
    run_log <- yaml::read_yaml(file.path(unzipped, "run_log.yaml"))
    expect_equal(run_log$inputs$results$file, "wnv-iso_R2_Standard Curve Result.xls")
    expect_equal(run_log$inputs$platemap$file, "iso_r2_platemap.csv")
    expect_equal(run_log$inputs$results$md5, unname(digest::digest(file = input_paths()[["results"]], algo = "md5")))
  })
})

test_that("a name typed on the tab names the params file and the output folder", {
  testthat::local_mocked_bindings(pandoc_is_available = function() FALSE)
  shiny::testServer(mod_download_server, args = download_args(), {
    session$setInputs(analysis_name = "Spring screen")
    expect_equal(analysis_name(), "Spring screen")
    expect_equal(bundle_config()$output_dir, "output/quantstudio/Spring screen/")
    # Blank falls back to the default.
    session$setInputs(analysis_name = "  ")
    expect_equal(analysis_name(), "wnv-iso_R2")
    expect_equal(bundle_file_name(), "wnv_iso_r2_qpcr_bundle.zip")
  })
})

test_that("the default name falls back to the results file name when there is no run name", {
  shiny::testServer(mod_download_server, args = download_args(run_name = NA_character_), {
    expect_equal(analysis_name(), "wnv-iso_R2_Standard Curve Result")
  })
})

test_that("downloads are blocked until every well is classified", {
  ready <- shiny::reactiveVal(FALSE)
  shiny::testServer(mod_download_server, args = download_args(ready = ready), {
    expect_match(output$download_button$html, "disabled")
    expect_match(output$download_button$html, "sample type", ignore.case = TRUE)
    expect_error(output$bundle, class = "shiny.silent.error")
    ready(TRUE)
    session$flushReact()
    # (shiny's own download link carries a "disabled" class until its JavaScript enables it.)
    expect_no_match(output$download_button$html, "blocked")
    expect_match(output$download_button$html, "bundle")   # the real download button
  })
})

test_that("the tab explains what the zip holds", {
  html <- as.character(mod_download_ui("download"))
  expect_match(html, "download-analysis_name_ui", fixed = TRUE)
  expect_match(html, "download-download_button", fixed = TRUE)
  expect_match(html, "params_", fixed = TRUE)
  expect_match(html, "tar_make", fixed = TRUE)
})

# ---- the whole app: loading a config, figures and download wired together ------------------

# Re-run an unzipped bundle the way the pipeline would and compare every table.
# The bundle's params file is edited as the user is told to (results_file / platemap_file
# pointed at the real files), merged over default.yaml with load_config(), validated, and
# analysed with analyse_qpcr_run() (which gates copies with gate_copies()). Each table is
# written to csv and read back exactly like the bundle's csv, so the comparison covers every
# column and value, not only the row count. `unzipped` is the bundle folder; `results` and
# `platemap` the fixture paths. Run from the project root.
expect_bundle_reproduced <- function(unzipped, results, platemap) {
  params_file <- list.files(unzipped, pattern = "^params_.*\\.yaml$", full.names = TRUE)
  expect_length(params_file, 1)
  params <- yaml::read_yaml(params_file)
  params$qpcr$results_file <- results
  params$qpcr$platemap_file <- platemap
  edited_path <- file.path(withr::local_tempdir(), basename(params_file))
  yaml::write_yaml(params, edited_path)
  cfg <- validate_qpcr_config(load_config(edited_path, "modules/quantstudio/config/default.yaml"))
  rerun <- analyse_qpcr_run(cfg$qpcr$results_file, cfg$qpcr$platemap_file, cfg$qpcr)

  read_table <- function(path) readr::read_csv(path, show_col_types = FALSE, guess_max = 1e5)
  as_csv <- function(table) {
    path <- withr::local_tempfile(fileext = ".csv", .local_envir = parent.frame())
    readr::write_csv(table, path)
    read_table(path)
  }
  # The files hold output_tables() of the analysis (blank wells are left out), named like the csvs.
  rerun_tables <- output_tables(rerun$wells, rerun$summary, rerun$qc)
  tables <- c(wells = "wells", summary = "replicate_summary", qc = "qc")
  purrr::iwalk(tables, function(file_stem, element) {
    expect_equal(read_table(file.path(unzipped, paste0(file_stem, ".csv"))), as_csv(rerun_tables[[file_stem]]),
                 label = paste0("bundle ", file_stem, ".csv"), expected.label = "the pipeline re-run")
  })
}

# Absolute, resolved when this file is loaded (the tests below change the working directory
# to the project root, where the app finds modules/quantstudio/config/default.yaml).
fixture_directory <- normalizePath(test_path("fixtures", "qpcr"))
app_file_input <- function(fixture, name) {
  list(datapath = file.path(fixture_directory, fixture), name = name)
}

# A run config as the app would have written it (R2 fixtures, plate field with group: false).
write_test_run_config <- function(path, ...) {
  settings <- test_qpcr_settings("r2")
  settings$figures$colour <- "target"
  settings$figures$facet <- NULL
  settings$figures["linetype"] <- list(NULL)
  overrides <- list(...)
  settings[names(overrides)] <- overrides
  yaml::write_yaml(list(analysis_name = "x", qpcr = settings), path)
  path
}

test_that("merge_uploaded_settings keeps an explicit null (facet: ~) instead of restoring the default", {
  base <- qpcr_default_settings(test_path("../../modules/quantstudio/config/default.yaml"))
  uploaded <- yaml::yaml.load("figures: {facet: ~, colour: ~, linetype: target}")
  merged <- merge_uploaded_settings(base, uploaded)
  expect_true(all(c("facet", "colour") %in% names(merged$figures)))
  expect_null(merged$figures$facet)
  expect_null(merged$figures$colour)
  expect_equal(merged$figures$linetype, "target")
  expect_equal(merged$figures$y_var, "cq")                    # untouched keys keep the defaults
})

test_that("an upload with its own rules_preset and no rules drops the default rules (preset is used)", {
  base <- qpcr_default_settings(test_path("../../modules/quantstudio/config/default.yaml"))
  merged <- merge_uploaded_settings(base, list(rules_preset = "my_preset.yaml"))
  # `[[` (not `$`): `merged$rules` would partially match `rules_preset`.
  expect_null(merged[["rules"]])
  expect_equal(merged$rules_preset, "my_preset.yaml")
  # With rules of its own, the upload's rules win and the preset is not read.
  own_rules <- list(list(match_type = "contains", pattern = "x", sample_type = "s", role = "sample"))
  expect_equal(merge_uploaded_settings(base, list(rules_preset = "p.yaml", rules = own_rules))$rules, own_rules)
  # No preset in the upload: the default rules stay.
  expect_equal(merge_uploaded_settings(base, list(ignore_case = FALSE))$rules, base$rules)
  # fill_preset_rules() reads the preset only when there are no rules.
  expect_equal(fill_preset_rules(base), base)
  filled <- fill_preset_rules(merge_uploaded_settings(base, list(rules_preset = base$rules_preset)))
  expect_equal(filled$rules, base$rules)
})

test_that("an uploaded params file with its own rules_preset (no rules) uses that preset, like the pipeline", {
  work_dir <- withr::local_tempdir()
  # A preset = the default rules plus a rule for R2's "_p1_d6" wells.
  default_rules <- yaml::read_yaml(test_path("../../inst/presets/qpcr_rules_default.yaml"))
  preset_path <- file.path(work_dir, "my_rules.yaml")
  yaml::write_yaml(c(default_rules, list(list(match_type = "starts_with", pattern = "_",
                                               sample_type = "unlabelled", role = "sample"))), preset_path)
  params_path <- file.path(work_dir, "params_preset.yaml")
  yaml::write_yaml(list(analysis_name = "preset", qpcr = list(rules_preset = preset_path)), params_path)
  missing_path <- file.path(work_dir, "params_missing.yaml")
  yaml::write_yaml(list(analysis_name = "m", qpcr = list(rules_preset = file.path(work_dir, "nope.yaml"))),
                   missing_path)
  # The pipeline's rules for this params file.
  pipeline_rules <- resolve_qpcr_rules(
    load_config(params_path, test_path("../../modules/quantstudio/config/default.yaml"))$qpcr
  )
  withr::local_dir(test_path("../.."))
  shiny::testServer(qpcr_app_server, {
    session$setInputs(
      `upload-results` = app_file_input("r2_stdcurve.xls", "r2.xls"),
      `upload-platemap` = app_file_input("r2_platemap.csv", "p.csv"),
      `upload-run_config` = list(datapath = params_path, name = "params_preset.yaml")
    )
    expect_true(is.na(config_problem()))
    expect_equal(settings_rules(), pipeline_rules)
    expect_equal(nrow(settings_rules()), length(default_rules) + 1)
    expect_true(classification_ok())                 # the preset's "_" rule matches "_p1_d6"
    # A preset that does not exist is explained, and the defaults stay in force.
    session$setInputs(`upload-run_config` = list(datapath = missing_path, name = "params_missing.yaml"))
    expect_match(config_problem(), "rules_preset")
    expect_equal(nrow(settings_rules()), length(default_rules))
  })
})

test_that("check_uploaded_settings accepts a good config and explains a bad one (no file checks)", {
  base <- qpcr_default_settings(test_path("../../modules/quantstudio/config/default.yaml"))
  expect_true(is.na(check_uploaded_settings(base)))                    # no results_file: not checked
  bad_role <- base; bad_role$rules[[1]]$role <- "bogus"
  expect_match(check_uploaded_settings(bad_role), "role")
  bad_pattern <- base; bad_pattern$timepoint$mode <- "regex"; bad_pattern$timepoint$pattern <- "(("
  expect_false(is.na(check_uploaded_settings(bad_pattern)))
  # A structure the checks cannot read is reported too, not raised.
  broken <- base; broken$rules <- "not a list"
  expect_type(check_uploaded_settings(broken), "character")
})

test_that("a valid uploaded config prefills rules, names and figure choices", {
  config_path <- write_test_run_config(file.path(withr::local_tempdir(), "params_x.yaml"))
  withr::local_dir(test_path("../.."))
  shiny::testServer(qpcr_app_server, {
    session$setInputs(
      `upload-results` = app_file_input("r2_stdcurve.xls", "r2.xls"),
      `upload-platemap` = app_file_input("r2_platemap.csv", "p.csv"),
      `upload-run_config` = list(datapath = config_path, name = "params_x.yaml")
    )
    expect_true(is.na(config_problem()))
    expect_equal(nrow(settings_rules()), length(test_qpcr_settings("r2")$rules))   # the run's own rules
    expect_equal(settings_names()$fields[[1]]$name, "plate")
    expect_false(settings_names()$fields[[1]]$group)
    expect_true(classification_ok())
    expect_equal(figures_out()$figures[c("colour", "facet", "linetype")],
                 list(colour = "target", facet = "target", linetype = NULL))
    expect_length(output$config_problem$html, 0)
  })
})

test_that("an invalid uploaded config is explained and NOT applied", {
  bad_path <- write_test_run_config(file.path(withr::local_tempdir(), "params_bad.yaml"),
                                    standards = list(min_detected = 9))
  # Break one rule's role in the written file.
  lines <- sub("role: sample", "role: bogus", readLines(bad_path), fixed = TRUE)
  writeLines(lines, bad_path)
  withr::local_dir(test_path("../.."))
  shiny::testServer(qpcr_app_server, {
    session$setInputs(
      `upload-results` = app_file_input("r2_stdcurve.xls", "r2.xls"),
      `upload-platemap` = app_file_input("r2_platemap.csv", "p.csv"),
      `upload-run_config` = list(datapath = bad_path, name = "params_bad.yaml")
    )
    expect_match(config_problem(), "role")
    expect_match(output$config_problem$html, "not applied")
    expect_match(output$config_problem$html, "bogus")
    # The defaults stay in force: the settings file's own values are not used.
    expect_equal(settings()$standards$min_detected, 3)
    expect_length(settings()$fields, 0)
  })
})

test_that("a settings file with no qpcr section is explained, and the results still load", {
  config_path <- file.path(withr::local_tempdir(), "x.yaml")
  yaml::write_yaml(list(analysis_name = "x"), config_path)
  withr::local_dir(test_path("../.."))
  shiny::testServer(qpcr_app_server, {
    session$setInputs(
      `upload-results` = app_file_input("r1_stdcurve.xls", "r1.xls"),
      `upload-platemap` = app_file_input("r1_platemap.csv", "p.csv"),
      `upload-run_config` = list(datapath = config_path, name = "x.yaml")
    )
    expect_match(config_problem(), "qpcr")
    expect_gt(nrow(wells_parsed()), 0)
  })
})

test_that("the app's download holds a params file that reproduces the rules, name fields and every table", {
  testthat::local_mocked_bindings(pandoc_is_available = function() FALSE)
  withr::local_dir(test_path("../.."))
  shiny::testServer(qpcr_app_server, {
    session$setInputs(
      `upload-results` = app_file_input("r2_stdcurve.xls", "r2.xls"),
      `upload-platemap` = app_file_input("r2_platemap.csv", "p.csv")
    )
    # Unmatched "_p1_d6" wells block the download (button replaced by the message).
    expect_false(classification_ok())
    expect_match(output[["download-download_button"]]$html, "blocked")
    expect_error(output[["download-bundle"]], class = "shiny.silent.error")
    # Add the `starts_with "_"` rule and the plate field (group: false), as a user would.
    session$setInputs(`rules-add_rule` = 1)
    n_rules <- nrow(settings_rules())
    session$setInputs(`rules-rules_table_cell_edit` = data.frame(row = n_rules, col = 1, value = "_"))
    session$setInputs(`rules-rules_table_cell_edit` = data.frame(row = n_rules, col = 2, value = "unlabelled"))
    session$setInputs(`names-add_field` = 1)
    session$setInputs(`names-fields_table_cell_edit` = data.frame(row = 1, col = 0, value = "plate"))
    session$setInputs(`names-fields_table_cell_edit` = data.frame(row = 1, col = 2, value = "_p"))
    session$setInputs(`names-fields_table_cell_edit` = data.frame(row = 1, col = 4, value = "FALSE"))
    session$setInputs(`figures-colour` = "target")
    expect_true(classification_ok())

    unzipped <- withr::local_tempdir()
    expect_message(bundle_path <- output[["download-bundle"]], "pandoc was not found")
    zip::unzip(bundle_path, exdir = unzipped)
    params_file <- list.files(unzipped, pattern = "^params_.*\\.yaml$")
    expect_length(params_file, 1)
    read_back <- yaml::read_yaml(file.path(unzipped, params_file))
    expect_equal(rules_from_config(read_back$qpcr$rules), settings_rules())
    expect_equal(read_back$qpcr$fields[[1]][c("name", "group")], list(name = "plate", group = FALSE))
    expect_equal(read_back$qpcr$figures$colour, "target")               # the Figures tab's choice
    expect_equal(read_back$qpcr$results_file, "r2.xls")                  # the original upload name
    # Every table in the bundle (wells, replicate summary, QC) is what the pipeline gives
    # for the bundle's params file: app and pipeline agree cell for cell.
    expect_bundle_reproduced(unzipped, file.path(fixture_directory, "r2_stdcurve.xls"),
                             file.path(fixture_directory, "r2_platemap.csv"))
    expect_true("copies_available" %in% names(readr::read_csv(file.path(unzipped, "wells.csv"),
                                                              show_col_types = FALSE)))
  })
})

test_that("the page has Figures and Download tabs wired to their modules", {
  html <- as.character(qpcr_app_ui())
  expect_match(html, "figures-timecourse", fixed = TRUE)
  expect_match(html, "download-download_button", fixed = TRUE)
  expect_match(html, "config_problem", fixed = TRUE)
  expect_no_match(html, "Coming in the next step")
})

test_that("facet / colour / line type 'none' survive download -> re-upload -> pipeline", {
  testthat::local_mocked_bindings(pandoc_is_available = function() FALSE)
  withr::local_dir(test_path("../.."))
  work_dir <- withr::local_tempdir()
  params_path <- file.path(work_dir, "params_none.yaml")

  # 1. In the app: choose "none" for all three drop-downs and download.
  shiny::testServer(qpcr_app_server, {
    session$setInputs(
      `upload-results` = app_file_input("r2_stdcurve.xls", "r2.xls"),
      `upload-platemap` = app_file_input("r2_platemap.csv", "p.csv")
    )
    session$setInputs(`rules-add_rule` = 1)
    n_rules <- nrow(settings_rules())
    session$setInputs(`rules-rules_table_cell_edit` = data.frame(row = n_rules, col = 1, value = "_"))
    session$setInputs(`rules-rules_table_cell_edit` = data.frame(row = n_rules, col = 2, value = "unlabelled"))
    session$setInputs(`figures-facet` = "none", `figures-colour` = "none", `figures-linetype` = "none")
    unzipped <- file.path(work_dir, "bundle")
    expect_message(bundle_path <- output[["download-bundle"]], "pandoc was not found")
    zip::unzip(bundle_path, exdir = unzipped)
    file.copy(list.files(unzipped, pattern = "^params_.*\\.yaml$", full.names = TRUE), params_path)
  })
  written <- yaml::read_yaml(params_path)$qpcr$figures
  expect_true(all(c("facet", "colour", "linetype") %in% names(written)))
  expect_true(all(purrr::map_lgl(written[c("facet", "colour", "linetype")], is.null)))

  # 2. Upload that params file again: the tab shows "none", not the defaults.
  shiny::testServer(qpcr_app_server, {
    session$setInputs(
      `upload-results` = app_file_input("r2_stdcurve.xls", "r2.xls"),
      `upload-platemap` = app_file_input("r2_platemap.csv", "p.csv"),
      `upload-run_config` = list(datapath = params_path, name = "params_none.yaml")
    )
    expect_true(is.na(config_problem()))
    expect_equal(figures_out()$figures[c("facet", "colour", "linetype")],
                 list(facet = NULL, colour = NULL, linetype = NULL))
    expect_s3_class(figures_out()$plots$timecourse$facet, "FacetNull")
  })

  # 3. The pipeline's config loader gives the same figures, so the targets run has no panels either.
  cfg <- load_config(params_path, "modules/quantstudio/config/default.yaml")
  expect_null(cfg$qpcr$figures$facet)
  expect_null(cfg$qpcr$figures$colour)
})
