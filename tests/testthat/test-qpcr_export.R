test_that("run log records inputs and md5", {
  log <- build_qpcr_run_log(list(qpcr = list()), c(results = qpcr_fixture("r1_stdcurve.xls")),
                            list(run_name = "wnv-s_iso_R1"), tibble::tibble(target = "WNV"),
                            timestamp = as.POSIXct("2026-11-18 12:00:00", tz = "UTC"))
  expect_equal(log$inputs$results$file, "r1_stdcurve.xls")
  expect_equal(log$inputs$results$md5, unname(digest::digest(file = qpcr_fixture("r1_stdcurve.xls"), algo = "md5")))
})

test_that("run log has timestamp, versions, metadata and row-wise curve status", {
  curve_status <- tibble::tibble(target = c("WNV", "SLEV"), copies_available = c(TRUE, FALSE))
  log <- build_qpcr_run_log(list(qpcr = list()), c(results = qpcr_fixture("r1_stdcurve.xls")),
                            list(run_name = "x"), curve_status,
                            timestamp = as.POSIXct("2026-11-18 12:00:00", tz = "UTC"))
  expect_equal(log$timestamp, "2026-11-18T12:00:00Z")
  expect_equal(log$labtools_version, as.character(utils::packageVersion("labtools")))
  expect_setequal(names(log$packages), c("readxl", "dplyr", "ggplot2", "shiny"))
  expect_equal(log$quantstudio$run_name, "x")
  expect_length(log$curve_status, 2)
  expect_equal(log$curve_status[[2]]$target, "SLEV")
  # Must serialise to YAML and read back.
  f <- withr::local_tempfile(fileext = ".yaml")
  yaml::write_yaml(log, f)
  expect_equal(yaml::read_yaml(f)$curve_status[[1]]$target, "WNV")
})

test_that("log_run_metadata keeps extra", {
  d <- withr::local_tempdir()
  f <- log_run_metadata(list(a = 1), "out", log_dir = d, extra = list(b = 2))
  expect_equal(yaml::read_yaml(f)$extra$b, 2)
})

test_that("log_run_metadata without extra is unchanged", {
  d <- withr::local_tempdir()
  f <- log_run_metadata(list(a = 1), "out", log_dir = d)
  expect_null(yaml::read_yaml(f)$extra)
})

test_that("write_run_config round-trips a rules tibble", {
  settings <- test_qpcr_settings("r2")
  rules <- rules_from_config(settings$rules)
  config <- list(analysis_name = "t", output_dir = "out", qpcr = replace(settings, "rules", list(rules)))
  f <- withr::local_tempfile(fileext = ".yaml")
  expect_equal(write_run_config(config, f), f)
  back <- yaml::read_yaml(f)
  expect_equal(rules_from_config(back$qpcr$rules), rules)
  expect_equal(back$qpcr$timepoint$pattern, "_d")
  expect_equal(back$qpcr$figures$dpi, 72)
  # The input config still holds a tibble (not modified in place).
  expect_s3_class(config$qpcr$rules, "tbl_df")
})

test_that("write_run_config accepts rules already given as a list of maps", {
  settings <- test_qpcr_settings("r1")
  f <- withr::local_tempfile(fileext = ".yaml")
  write_run_config(list(qpcr = settings), f)
  expect_equal(rules_from_config(yaml::read_yaml(f)$qpcr$rules), rules_from_config(settings$rules))
})

# Hand-built analysis for r1 (Task 9's analyse_qpcr_run() will supersede this).
build_test_analysis <- function(run = "r1") {
  wells <- prepared_wells(run)
  list(
    wells = wells,
    qc = check_run_qc(wells),
    curve_status = assess_standard_curve(wells),
    summary = summarise_replicates(wells)
  )
}

test_that("save_qpcr_outputs writes png, pdf and csv per name without warnings", {
  analysis <- build_test_analysis()
  plots <- list(overview = plot_sample_overview(analysis$wells),
                standard_curve = plot_standard_curve(analysis$wells, analysis$curve_status))
  out <- withr::local_tempdir()
  figures <- test_qpcr_settings("r1")$figures
  expect_no_warning(
    paths <- save_qpcr_outputs(plots, list(wells = analysis$wells), out, figures)
  )
  expect_setequal(basename(paths),
                  c("overview.png", "overview.pdf", "standard_curve.png", "standard_curve.pdf", "wells.csv"))
  expect_true(all(file.exists(paths)))
})

test_that("export_run_bundle zips figures, tables, config, log and session info", {
  analysis <- build_test_analysis()
  settings <- test_qpcr_settings("r1")
  plots <- list(
    timecourse = plot_timecourse(analysis$wells, analysis$summary),
    overview = plot_sample_overview(analysis$wells),
    standard_curve = plot_standard_curve(analysis$wells, analysis$curve_status)
  )
  config <- list(analysis_name = "t", qpcr = settings)
  zip_path <- withr::local_tempfile(fileext = ".zip")
  expect_equal(export_run_bundle(analysis, plots, config,
                                 c(results = settings$results_file, platemap = settings$platemap_file),
                                 list(run_name = "r1"), zip_path), zip_path)
  expect_setequal(
    zip::zip_list(zip_path)$filename,
    c(paste0(rep(c("timecourse", "overview", "standard_curve"), each = 2), c(".png", ".pdf")),
      "wells.csv", "replicate_summary.csv", "qc.csv", "run.yaml", "run_log.yaml", "sessionInfo.txt")
  )
})

test_that("export_run_bundle writes a relative zip_path at that location", {
  analysis <- build_test_analysis()
  settings <- test_qpcr_settings("r1")
  plots <- list(overview = plot_sample_overview(analysis$wells))
  # Resolve fixture paths before changing directory (they are relative to the tests dir).
  inputs <- c(results = normalizePath(settings$results_file))
  work_dir <- withr::local_tempdir()
  withr::local_dir(work_dir)
  returned <- export_run_bundle(analysis, plots, list(qpcr = settings), inputs,
                                list(run_name = "r1"), "sub/rel.zip")
  expect_true(file.exists("sub/rel.zip"))
  expect_true(file.exists(returned))
  expect_equal(basename(returned), "rel.zip")
})
