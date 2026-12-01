# Tests for R/qpcr_runs.R (discover_qpcr_runs(), check_unique_output_dirs()) and for the
# per-run targets built by quantstudio_targets() in modules/quantstudio/_targets.R.

test_that("params files become run ids", {
  d <- withr::local_tempdir()
  file.create(file.path(d, c("params_iso-r1.yaml", "params_Surv W26.yaml", "run.yaml", "default.yaml")))
  runs <- discover_qpcr_runs(d)
  expect_equal(runs$run_id, c("iso_r1", "surv_w26"))
  expect_equal(basename(runs$config_path), c("params_iso-r1.yaml", "params_Surv W26.yaml"))
})

test_that("make_run_id turns an analysis name into a run id", {
  expect_equal(make_run_id(c("wnv-iso_R2", "Surv W26", "a--b")), c("wnv_iso_r2", "surv_w26", "a_b"))
})

test_that("colliding run ids and empty folders are errors", {
  d <- withr::local_tempdir(); file.create(file.path(d, c("params_a-1.yaml", "params_a_1.yaml")))
  expect_error(discover_qpcr_runs(d), "a_1", class = "qpcr_config_error")
  expect_error(discover_qpcr_runs(withr::local_tempdir()), class = "qpcr_config_error")
})

test_that("two runs writing to one output_dir is an error", {
  cfgs <- list(iso_r1 = list(output_dir = "out/x/"), iso_r2 = list(output_dir = "out/x"))
  expect_error(check_unique_output_dirs(cfgs), "iso_r1.*iso_r2", class = "qpcr_config_error")
})

# A temporary config folder for the quantstudio_targets() tests, so they do not depend on
# the live modules/quantstudio/config/ folder: a copy of the shipped default.yaml plus one
# minimal params_<id>.yaml per element of `output_dirs` (names = file ids, e.g. "a-1"),
# pointing at the r1 test fixtures. The folder is deleted when the calling test ends.
local_run_config_dir <- function(output_dirs, env = parent.frame()) {
  d <- withr::local_tempdir(.local_envir = env)
  file.copy(test_path("../../modules/quantstudio/config/default.yaml"), d)
  purrr::iwalk(output_dirs, function(out_dir, id) {
    yaml::write_yaml(list(analysis_name = id, output_dir = out_dir,
                          qpcr = list(results_file = qpcr_fixture("r1_stdcurve.xls"),
                                      platemap_file = qpcr_fixture("r1_platemap.csv"))),
                     file.path(d, paste0("params_", id, ".yaml")))
  })
  d
}

# Target names of a list of targets.
target_names <- function(tl) vapply(tl, function(t) t$settings$name, character(1))

test_that("each run gets its own suffixed targets", {
  source(test_path("../../modules/quantstudio/_targets.R"), local = TRUE)
  d <- local_run_config_dir(c("a-1" = "out/a", "b" = "out/b"))
  tl <- quantstudio_targets(d)
  nm <- target_names(tl)
  expect_true(all(c("quantstudio_defaults_file", "quantstudio_summary_a_1", "quantstudio_summary_b") %in% nm))
  a1 <- tl[[which(nm == "quantstudio_summary_a_1")]]
  expect_true("quantstudio_parsed_a_1" %in% a1$deps)
  expect_false(any(grepl("_b$", a1$deps)))   # no cross-run dependencies
})

test_that("two params files sharing an output_dir stop the pipeline definition", {
  source(test_path("../../modules/quantstudio/_targets.R"), local = TRUE)
  # Trailing "/" differs but it is the same folder.
  d <- local_run_config_dir(c("iso-r1" = "out/x/", "iso-r2" = "out/x"))
  expect_error(quantstudio_targets(d), "iso_r1.*iso_r2", class = "qpcr_config_error")
})

test_that("classification and name parsing are ONE target using the app's classify_and_parse_wells()", {
  source(test_path("../../modules/quantstudio/_targets.R"), local = TRUE)
  tl <- quantstudio_targets(local_run_config_dir(c("a" = "out/a")))
  nm <- target_names(tl)
  expect_false(any(c("quantstudio_classified_a", "quantstudio_rules_a") %in% nm))
  parsed <- tl[[which(nm == "quantstudio_parsed_a")]]
  expect_match(paste(deparse(parsed$command$expr), collapse = " "), "classify_and_parse_wells", fixed = TRUE)
  # The tracked preset file still feeds it, so editing the preset re-runs the plate.
  expect_true(all(c("quantstudio_wells_a", "quantstudio_rules_preset_file_a") %in% parsed$deps))
})

test_that("a failing plate does not stop the other plates", {
  source(test_path("../../modules/quantstudio/_targets.R"), local = TRUE)
  tl <- quantstudio_targets(local_run_config_dir(c("a" = "out/a", "b" = "out/b")))
  nm <- target_names(tl)
  per_run <- tl[grepl("_(a|b)$", nm)]
  # 24 targets per plate (22 + `count_inconclusive`, the reader's detection setting, + the
  # plate heatmap's own plot target).
  expect_length(per_run, 2 * 24)
  expect_true(all(vapply(per_run, function(t) t$settings$error, character(1)) == "continue"))
})

test_that("the shipped config folder builds three suffixed copies of each step", {
  source(test_path("../../modules/quantstudio/_targets.R"), local = TRUE)
  tl <- quantstudio_targets(test_path("../../modules/quantstudio/config"))
  nm <- target_names(tl)
  expect_true(all(c("quantstudio_summary_iso_r1", "quantstudio_summary_iso_r2",
                    "quantstudio_summary_surv_w26") %in% nm))
  r1 <- tl[[which(nm == "quantstudio_summary_iso_r1")]]
  expect_false(any(grepl("_iso_r2$|_surv_w26$", r1$deps)))   # no cross-run dependencies
})

test_that("the pipeline's tables equal analyse_qpcr_run() for the same params file", {
  skip_if_not_installed("targets")
  # The interactive html is not the point here (and needs pandoc).
  testthat::local_mocked_bindings(pandoc_is_available = function() FALSE)
  targets_file <- normalizePath(test_path("../../modules/quantstudio/_targets.R"))
  defaults_file <- normalizePath(test_path("../../modules/quantstudio/config/default.yaml"))
  work_dir <- withr::local_tempdir()
  config_dir <- file.path(work_dir, "config"); dir.create(config_dir)
  file.copy(defaults_file, config_dir)
  yaml::write_yaml(list(analysis_name = "r1", output_dir = file.path(work_dir, "out"),
                        qpcr = list(results_file = normalizePath(qpcr_fixture("r1_stdcurve.xls")),
                                    platemap_file = normalizePath(qpcr_fixture("r1_platemap.csv")))),
                   file.path(config_dir, "params_r1.yaml"))
  # What a script (or the app's analysis) gives for the same merged config.
  cfg <- validate_qpcr_config(load_config(file.path(config_dir, "params_r1.yaml"), file.path(config_dir, "default.yaml")))
  expected <- suppressMessages(analyse_qpcr_run(cfg$qpcr$results_file, cfg$qpcr$platemap_file, cfg$qpcr))

  withr::local_dir(work_dir)
  writeLines(c(paste0("source(", deparse(targets_file), ")"),
               paste0("quantstudio_targets(", deparse(config_dir), ")")), "_targets.R")
  # In this R session (callr_function = NULL), so the loaded labtools and the mock are used.
  suppressMessages(targets::tar_make(callr_function = NULL, reporter = "silent"))
  expect_length(targets::tar_errored(), 0)
  expect_equal(targets::tar_read(quantstudio_summary_r1), expected$summary)
  expect_equal(targets::tar_read(quantstudio_wells_gated_r1), expected$wells)
  expect_equal(targets::tar_read(quantstudio_qc_r1), expected$qc)
  expect_equal(targets::tar_read(quantstudio_curve_status_r1), expected$curve_status)
})
