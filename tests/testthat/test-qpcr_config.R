# Tests for R/qpcr_config.R: config merge, validate_qpcr_config(), analyse_qpcr_run()
# and make_qpcr_plots(). Fixture runs and settings come from helper-qpcr.R.
# (The "bundle contains every promised file" check lives in test-qpcr_export.R, where the
# export_run_bundle() test now runs on analyse_qpcr_run() + make_qpcr_plots() output.)

# A minimal valid config for validate_qpcr_config(), built on the r1 fixture settings.
valid_test_config <- function() list(qpcr = test_qpcr_settings("r1"))

test_that("load_config keeps the run's own rules list", {
  d <- withr::local_tempdir()
  yaml::write_yaml(list(analysis_name = "x", input_path = ".", output_dir = ".",
                        qpcr = list(ignore_case = TRUE, rules_preset = "p.yaml")), file.path(d, "default.yaml"))
  yaml::write_yaml(list(qpcr = list(rules = list(
    list(match_type = "contains", pattern = "a", sample_type = "A", role = "sample"),
    list(match_type = "contains", pattern = "b", sample_type = "B", role = "sample")))), file.path(d, "run.yaml"))
  cfg <- load_config(file.path(d, "run.yaml"), defaults_path = file.path(d, "default.yaml"))
  expect_length(cfg$qpcr$rules, 2); expect_true(cfg$qpcr$ignore_case)
})

test_that("shipped default.yaml has no array keys", {
  d <- yaml::read_yaml(test_path("../../modules/quantstudio/config/default.yaml"))
  # `[[` not `$`: `d$qpcr$rules` would partially match the `rules_preset` key.
  expect_null(d$qpcr[["rules"]]); expect_null(d$qpcr[["fields"]])
})

test_that("validate_qpcr_config catches bad rules and regex groups", {
  base <- list(qpcr = list(results_file = qpcr_fixture("r1_stdcurve.xls"), platemap_file = qpcr_fixture("r1_platemap.csv"),
               rules = list(list(match_type = "begins", pattern = "x", sample_type = "s", role = "sample")),
               timepoint = list(mode = "simple", pattern = "_d"), figures = list(y_var = "cq")))
  expect_error(validate_qpcr_config(base), "match_type")
  base$qpcr$rules[[1]]$match_type <- "starts_with"
  base$qpcr$timepoint <- list(mode = "regex", pattern = "_d\\d+")
  expect_error(validate_qpcr_config(base), "capture group")
})

test_that("validate_qpcr_config returns a valid config invisibly", {
  config <- valid_test_config()
  expect_invisible(validate_qpcr_config(config))
  expect_identical(validate_qpcr_config(config), config)
})

test_that("validate_qpcr_config rejects an unknown rule role", {
  config <- valid_test_config()
  config$qpcr$rules[[2]]$role <- "control"
  expect_error(validate_qpcr_config(config), "rules\\[\\[2\\]\\]\\$role", class = "qpcr_config_error")
  # The class is on the error itself (not wrapped), so the app can catch it.
  caught <- tryCatch(validate_qpcr_config(config), qpcr_config_error = function(e) "caught")
  expect_equal(caught, "caught")
})

test_that("validate_qpcr_config rejects a rule missing a key", {
  config <- valid_test_config()
  config$qpcr$rules[[2]]$sample_type <- NULL
  expect_error(validate_qpcr_config(config), "sample_type", class = "qpcr_config_error")
})

test_that("validate_qpcr_config rejects field names that clash with existing columns", {
  config <- valid_test_config()
  config$qpcr$fields <- list(list(name = "target", mode = "simple", pattern = "_t", type = "text"))
  expect_error(validate_qpcr_config(config), "target", class = "qpcr_config_error")
  config$qpcr$fields <- list(list(name = "timepoint_day", mode = "simple", pattern = "_x"))
  expect_error(validate_qpcr_config(config), "timepoint_day", class = "qpcr_config_error")
})

test_that("validate_qpcr_config rejects field names that clash with replicate-summary columns", {
  # summarise_replicates() adds these columns; a field with the same name would be overwritten.
  config <- valid_test_config()
  config$qpcr$fields <- list(list(name = "n_wells", mode = "simple", pattern = "_n"))
  expect_error(validate_qpcr_config(config), "n_wells", class = "qpcr_config_error")
  config$qpcr$fields <- list(list(name = "mean_cq", mode = "simple", pattern = "_m"))
  expect_error(validate_qpcr_config(config), "mean_cq", class = "qpcr_config_error")
})

test_that("validate_qpcr_config checks input files and y_var", {
  config <- valid_test_config()
  config$qpcr$results_file <- "no/such/file.xls"
  expect_error(validate_qpcr_config(config), "results_file", class = "qpcr_config_error")
  config <- valid_test_config()
  config$qpcr$figures$y_var <- "copies"
  expect_error(validate_qpcr_config(config), "y_var", class = "qpcr_config_error")
})

test_that("rules come from rules_preset when the config has none", {
  qp <- test_qpcr_settings("r1")
  qp$rules <- NULL
  qp$rules_preset <- "inst/presets/qpcr_rules_default.yaml"
  expected <- read_rules_preset(system.file("presets/qpcr_rules_default.yaml", package = "labtools"))
  expect_equal(resolve_qpcr_rules(qp), expected)
  # The preset rules are validated too.
  expect_invisible(validate_qpcr_config(list(qpcr = qp)))
})

test_that("analyse + plot end-to-end on all three runs", {
  for (run in c("surv", "r1", "r2")) {
    qp <- test_qpcr_settings(run)           # helper: fixture paths + preset/rules + timepoint/fields
    a <- analyse_qpcr_run(qp$results_file, qp$platemap_file, qp)
    expect_named(a, c("wells", "qc", "curve_status", "summary"))
    expect_named(make_qpcr_plots(a, qp), c("timecourse", "overview", "standard_curve"))
  }
})

test_that("a run with no timepoints gets a placeholder timecourse", {
  qp <- test_qpcr_settings("surv")
  a <- analyse_qpcr_run(qp$results_file, qp$platemap_file, qp)
  plots <- make_qpcr_plots(a, qp)
  expect_s3_class(plots$timecourse, "ggplot")
  expect_match(ggplot2::layer_data(plots$timecourse, 1)$label, "No timepoints found")
  # The placeholder saves to png and pdf without device warnings (e.g. text encoding).
  out <- withr::local_tempdir()
  expect_no_warning(save_qpcr_outputs(plots, list(), out, qp$figures))
})

test_that("log10 copies are plotted only when every plotted target has copies", {
  # R1: valid standard curve -> copies available -> log10 axis.
  qp <- test_qpcr_settings("r1")
  qp$figures$y_var <- "log10_quantity"
  a <- analyse_qpcr_run(qp$results_file, qp$platemap_file, qp)
  expect_equal(make_qpcr_plots(a, qp)$timecourse$scales$get_scales("y")$name, "log10 copies")

  # R2: standards conflict with the platemap -> copies unavailable -> falls back to Cq.
  qp <- test_qpcr_settings("r2")
  qp$figures$y_var <- "log10_quantity"
  a <- analyse_qpcr_run(qp$results_file, qp$platemap_file, qp)
  expect_message(plots <- make_qpcr_plots(a, qp), "Cq")
  expect_equal(plots$timecourse$scales$get_scales("y")$name, "Cq")
})

test_that("unclassified wells block plotting but not analysis", {
  qp <- test_qpcr_settings("r2"); qp$rules <- head(qp$rules, -1)   # drop the "_" rule
  a <- analyse_qpcr_run(qp$results_file, qp$platemap_file, qp)
  expect_true(any(a$qc$check == "unclassified"))
  expect_error(make_qpcr_plots(a, qp), class = "qpcr_unclassified_error")
})

test_that("qpcr_default_settings gives the qpcr block with the preset rules filled in", {
  settings <- qpcr_default_settings(test_path("../../modules/quantstudio/config/default.yaml"))
  expect_equal(settings$timepoint$pattern, "_d")
  expect_true(settings$ignore_case)
  # Rules: a list of maps equal to the preset file, never a tibble.
  preset <- yaml::read_yaml(system.file("presets/qpcr_rules_default.yaml", package = "labtools"))
  expect_equal(settings$rules, preset)
  expect_equal(settings$fields, list())
  # The result is usable as it stands: rules_from_config() accepts it.
  expect_gt(nrow(rules_from_config(settings$rules)), 0)
})

test_that("qpcr_default_settings explains a missing defaults file", {
  expect_error(qpcr_default_settings(file.path(withr::local_tempdir(), "nope.yaml")),
               "not found")
})

test_that("classify_and_parse_wells classifies, parses and treats missing fields as none", {
  qp <- test_qpcr_settings("r1"); qp$fields <- NULL
  joined <- qp$results_file |>
    read_quantstudio_results() |>
    join_platemap(read_platemap(qp$platemap_file))
  out <- classify_and_parse_wells(joined, qp)
  expect_true(all(c("role", "sample_type", "base_name", "timepoint_label") %in% names(out)))
  expect_equal(out, prepared_wells("r1"))
})
