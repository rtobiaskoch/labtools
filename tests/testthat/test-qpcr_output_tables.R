# Tests for output_tables(): the tables written to wells.csv, replicate_summary.csv and qc.csv
# leave out wells with a missing or empty sample name (blank platemap wells). The analysis,
# the standard curve, the figures and the QC findings are NOT changed by this: only what is
# written to the output files. The app's download and the pipeline both build their tables
# with this one function.

# R1 has 10 blank wells, 3 of them run as STANDARDS by QuantStudio (they build the curve).
r1_analysis <- function() {
  qp <- test_qpcr_settings("r1")
  analyse_qpcr_run(qp$results_file, qp$platemap_file, qp)
}

is_blank_name <- function(x) is.na(x) | trimws(x) == ""

# ---- the function -----------------------------------------------------------------------------

test_that("output_tables returns wells, replicate_summary and qc, named like their csv files", {
  a <- r1_analysis()
  out <- output_tables(a$wells, a$summary, a$qc)
  expect_named(out, c("wells", "replicate_summary", "qc"))
  expect_true(all(purrr::map_lgl(out, is.data.frame)))
})

test_that("wells with a missing sample name are removed, named wells stay in order", {
  a <- r1_analysis()
  out <- output_tables(a$wells, a$summary, a$qc)
  expect_equal(sum(is.na(a$wells$sample_name)), 10)
  expect_equal(nrow(out$wells), nrow(a$wells) - 10)
  expect_false(any(is_blank_name(out$wells$sample_name)))
  # Same columns, same row order, the kept rows are untouched.
  expect_identical(names(out$wells), names(a$wells))
  expect_identical(out$wells, a$wells[!is_blank_name(a$wells$sample_name), ])
})

test_that("empty and whitespace-only sample names count as blank too", {
  a <- r1_analysis()
  w <- a$wells
  named <- which(!is.na(w$sample_name))
  w$sample_name[named[1]] <- ""
  w$sample_name[named[2]] <- "   "
  out <- output_tables(w, a$summary, a$qc)
  expect_equal(nrow(out$wells), nrow(a$wells) - 10 - 2)
  expect_false(any(is_blank_name(out$wells$sample_name)))
})

test_that("unnamed wells that QuantStudio ran as standards are removed as well", {
  a <- r1_analysis()
  unnamed_standards <- is.na(a$wells$sample_name) & a$wells$task %in% "STANDARD"
  expect_equal(sum(unnamed_standards), 3)
  out <- output_tables(a$wells, a$summary, a$qc)
  expect_false(any(out$wells$task %in% "STANDARD" & is.na(out$wells$sample_name)))
  # ... but the standard curve (which the analysis already computed from them) is untouched.
  expect_true(all(a$curve_status$copies_available))
})

test_that("the replicate summary loses the blank group but keeps every named sample", {
  a <- r1_analysis()
  out <- output_tables(a$wells, a$summary, a$qc)
  expect_equal(sum(is.na(a$summary$base_name)), 2)
  expect_false(anyNA(out$replicate_summary$base_name))
  expect_equal(nrow(out$replicate_summary), nrow(a$summary) - 2)
  expect_identical(names(out$replicate_summary), names(a$summary))
})

test_that("a named well whose base name is empty (nothing left after removing tokens) is kept", {
  # R2 has wells named like "_p1_d6": a real sample name, but an empty base name.
  qp <- test_qpcr_settings("r2")
  a <- analyse_qpcr_run(qp$results_file, qp$platemap_file, qp)
  expect_true(any(a$summary$base_name %in% ""))
  out <- output_tables(a$wells, a$summary, a$qc)
  expect_true(any(out$replicate_summary$base_name %in% ""))
  expect_equal(nrow(out$wells), nrow(a$wells))
})

test_that("the QC table is written unchanged, so 'blank well has data' warnings are not hidden", {
  a <- r1_analysis()
  expect_identical(output_tables(a$wells, a$summary, a$qc)$qc, a$qc)
})

test_that("a plate with no blank wells comes out unchanged", {
  qp <- test_qpcr_settings("surv")
  a <- analyse_qpcr_run(qp$results_file, qp$platemap_file, qp)
  out <- output_tables(a$wells, a$summary, a$qc)
  expect_identical(out$wells, a$wells)
  expect_identical(out$replicate_summary, a$summary)
})

test_that("output_tables does not modify its inputs", {
  a <- r1_analysis()
  before <- list(wells = a$wells, summary = a$summary, qc = a$qc)
  invisible(output_tables(a$wells, a$summary, a$qc))
  expect_identical(a$wells, before$wells)
  expect_identical(a$summary, before$summary)
  expect_identical(a$qc, before$qc)
})

# ---- the files that are really written -----------------------------------------------------------

test_that("the download bundle's wells.csv and replicate_summary.csv have no blank wells", {
  qp <- test_qpcr_settings("r1")
  a <- analyse_qpcr_run(qp$results_file, qp$platemap_file, qp)
  config <- list(analysis_name = "r1", qpcr = qp)
  zip_path <- withr::local_tempfile(fileext = ".zip")
  export_run_bundle(a, make_qpcr_plots(a, qp), config,
                    input_paths = c(results = qp$results_file, platemap = qp$platemap_file),
                    qs_metadata = read_quantstudio_metadata(qp$results_file), zip_path = zip_path)
  unzipped <- withr::local_tempdir()
  zip::unzip(zip_path, exdir = unzipped)
  wells <- readr::read_csv(file.path(unzipped, "wells.csv"), show_col_types = FALSE)
  summary <- readr::read_csv(file.path(unzipped, "replicate_summary.csv"), show_col_types = FALSE)
  expect_equal(nrow(wells), nrow(a$wells) - 10)
  expect_false(any(is_blank_name(wells$sample_name)))
  expect_false(anyNA(summary$base_name))
  expect_equal(nrow(readr::read_csv(file.path(unzipped, "qc.csv"), show_col_types = FALSE)), nrow(a$qc))
})

test_that("the pipeline's output step builds its tables with output_tables()", {
  # A temporary config folder with one minimal plate (own copy of what test-qpcr_runs.R does:
  # test files must not rely on each other's helpers).
  config_dir <- withr::local_tempdir()
  file.copy(test_path("../../modules/quantstudio/config/default.yaml"), config_dir)
  yaml::write_yaml(list(analysis_name = "a", output_dir = "out/a",
                        qpcr = list(results_file = qpcr_fixture("r1_stdcurve.xls"),
                                    platemap_file = qpcr_fixture("r1_platemap.csv"))),
                   file.path(config_dir, "params_a.yaml"))
  source(test_path("../../modules/quantstudio/_targets.R"), local = TRUE)
  targets_list <- quantstudio_targets(config_dir)
  target_names <- vapply(targets_list, function(t) t$settings$name, character(1))
  outputs <- targets_list[[which(target_names == "quantstudio_outputs_a")]]
  expect_match(paste(deparse(outputs$command$expr), collapse = " "), "output_tables", fixed = TRUE)
})
