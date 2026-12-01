test_that("run log records inputs and md5", {
  log <- build_qpcr_run_log(list(qpcr = list()), c(results = qpcr_fixture("r1_stdcurve.xls")),
                            list(run_name = "wnv-s_iso_R1"), tibble::tibble(target = "WNV"),
                            timestamp = as.POSIXct("2026-11-18 12:00:00", tz = "UTC"))
  expect_equal(log$inputs$results$file, "r1_stdcurve.xls")
  expect_equal(log$inputs$results$md5, unname(digest::digest(file = qpcr_fixture("r1_stdcurve.xls"), algo = "md5")))
})

test_that("run log stores the original upload names (not Shiny's temp names) alongside md5", {
  # Shiny saves uploads as "0.xls", "1.csv", ... in a temp folder.
  upload_dir <- withr::local_tempdir()
  temp_path <- file.path(upload_dir, "0.xls")
  file.copy(qpcr_fixture("r1_stdcurve.xls"), temp_path)
  log <- build_qpcr_run_log(list(qpcr = list()), c(results = temp_path),
                            list(run_name = "x"), tibble::tibble(target = "WNV"),
                            input_names = c(results = "wnv-s_iso_R1_Standard Curve Result.xls"))
  expect_equal(log$inputs$results$file, "wnv-s_iso_R1_Standard Curve Result.xls")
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

# Analysis bundle for a fixture run, built the way the app and pipeline build it.
build_test_analysis <- function(run = "r1") {
  settings <- test_qpcr_settings(run)
  analyse_qpcr_run(settings$results_file, settings$platemap_file, settings)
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

test_that("outputs include self-contained interactive html", {
  skip_if_not(pandoc_is_available(), "pandoc not available")
  qp <- test_qpcr_settings("r2"); a <- analyse_qpcr_run(qp$results_file, qp$platemap_file, qp)
  out <- withr::local_tempdir()
  paths <- save_qpcr_outputs(make_qpcr_plots(a, qp), list(wells = a$wells), out, qp$figures,
                             analysis = a, qpcr = qp)
  html <- paths[grepl("\\.html$", paths)]
  expect_setequal(basename(html), c("timecourse.html", "overview.html")); expect_true(all(file.exists(html)))
  expect_false(any(dir.exists(sub("\\.html$", "_files", html))))   # self-contained: no side folder
  expect_setequal(list.files(out, pattern = "_files$"), character())
  # The CSU id is in the page (hover text is embedded in the widget data).
  expect_true(any(grepl("CSU4964_p1_d2", readLines(file.path(out, "timecourse.html"), warn = FALSE))))
})

test_that("a run with no timepoints gets overview.html but no timecourse.html", {
  skip_if_not(pandoc_is_available(), "pandoc not available")
  qp <- test_qpcr_settings("surv"); a <- analyse_qpcr_run(qp$results_file, qp$platemap_file, qp)
  paths <- save_qpcr_outputs(make_qpcr_plots(a, qp), list(), withr::local_tempdir(), qp$figures,
                             analysis = a, qpcr = qp)
  expect_equal(basename(paths[grepl("\\.html$", paths)]), "overview.html")
})

test_that("without pandoc the html is skipped with one message and the bundle still builds", {
  testthat::local_mocked_bindings(pandoc_is_available = function() FALSE)
  analysis <- build_test_analysis()
  settings <- test_qpcr_settings("r1")
  plots <- make_qpcr_plots(analysis, settings)
  zip_path <- withr::local_tempfile(fileext = ".zip")
  expect_message(
    export_run_bundle(analysis, plots, list(qpcr = settings),
                      c(results = settings$results_file, platemap = settings$platemap_file),
                      list(run_name = "r1"), zip_path),
    "pandoc was not found"
  )
  files <- zip::zip_list(zip_path)$filename
  expect_false(any(grepl("\\.html$", files)))
  expect_true(all(c("timecourse.png", "overview.pdf", "wells.csv", "params_run.yaml") %in% files))
})

test_that("a failed copy of the html raises a classed error", {
  skip_if_not(pandoc_is_available(), "pandoc not available")
  widget <- plot_overview_interactive(prepared_wells("r1"))
  missing_dir <- file.path(withr::local_tempdir(), "no", "such", "dir", "w.html")
  expect_error(save_self_contained_widget(widget, missing_dir), class = "qpcr_export_error")
})

test_that("without analysis and qpcr no html is written", {
  analysis <- build_test_analysis()
  paths <- save_qpcr_outputs(list(overview = plot_sample_overview(analysis$wells)), list(),
                             withr::local_tempdir(), test_qpcr_settings("r1")$figures)
  expect_false(any(grepl("\\.html$", paths)))
})

test_that("export_run_bundle zips figures, tables, config, log and session info", {
  skip_if_not(pandoc_is_available(), "pandoc not available")
  analysis <- build_test_analysis()
  settings <- test_qpcr_settings("r1")
  plots <- make_qpcr_plots(analysis, settings)
  config <- list(analysis_name = "wnv-iso_R1", qpcr = settings)
  zip_path <- withr::local_tempfile(fileext = ".zip")
  expect_equal(export_run_bundle(analysis, plots, config,
                                 c(results = settings$results_file, platemap = settings$platemap_file),
                                 list(run_name = "r1"), zip_path), zip_path)
  expect_setequal(
    zip::zip_list(zip_path)$filename,
    c(paste0(rep(c("timecourse", "overview", "standard_curve", "platemap_heatmap"), each = 2), c(".png", ".pdf")),
      "timecourse.html", "overview.html", "wells.csv", "replicate_summary.csv", "qc.csv", "params_wnv_iso_r1.yaml",
      "run_log.yaml", "sessionInfo.txt")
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

test_that("the bundle's params file has the edit-me header and reads back as the same config", {
  analysis <- build_test_analysis("r2")
  settings <- test_qpcr_settings("r2")
  settings$rules <- rules_from_config(settings$rules)          # the app's rules are a tibble
  settings$results_file <- "my results.xls"; settings$platemap_file <- "my_platemap.csv"
  config <- list(analysis_name = "Surv W26", output_dir = "output/quantstudio/Surv W26/", qpcr = settings)
  plots <- list(overview = plot_sample_overview(analysis$wells))
  zip_path <- withr::local_tempfile(fileext = ".zip")
  testthat::local_mocked_bindings(pandoc_is_available = function() FALSE)
  suppressMessages(export_run_bundle(analysis, plots, config, c(results = qpcr_fixture("r2_stdcurve.xls")),
                                     list(run_name = "x"), zip_path))
  unzipped <- withr::local_tempdir()
  zip::unzip(zip_path, exdir = unzipped)
  params_path <- file.path(unzipped, "params_surv_w26.yaml")        # name sanitised like a run id
  expect_true(file.exists(params_path))
  expect_false(file.exists(file.path(unzipped, "run.yaml")))
  expect_equal(readLines(params_path)[[1]], paste(
    "# Edit results_file, platemap_file and output_dir before saving this file in",
    "modules/quantstudio/config/ and running targets::tar_make()"
  ))
  read_back <- yaml::read_yaml(params_path)
  expect_equal(read_back$qpcr$results_file, "my results.xls")
  expect_equal(read_back$output_dir, "output/quantstudio/Surv W26/")
  expect_equal(rules_from_config(read_back$qpcr$rules), settings$rules)
  # Booleans are written the way a person would type them, and read back as logicals.
  expect_true(any(grepl("^    group: false$", readLines(params_path))))
  expect_false(read_back$qpcr$fields[[1]]$group)
})

test_that("an analysis name with no letters or digits falls back to params_run.yaml", {
  expect_equal(params_file_name(list(analysis_name = "---")), "params_run.yaml")
  expect_equal(params_file_name(list()), "params_run.yaml")
  expect_equal(params_file_name(list(analysis_name = "WNV iso")), "params_wnv_iso.yaml")
})
