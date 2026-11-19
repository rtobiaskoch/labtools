# Tests for R/qpcr_runs.R (discover_qpcr_runs(), check_unique_output_dirs()) and for the
# per-run targets built by quantstudio_targets() in modules/quantstudio/_targets.R.

test_that("params files become run ids", {
  d <- withr::local_tempdir()
  file.create(file.path(d, c("params_iso-r1.yaml", "params_Surv W26.yaml", "run.yaml", "default.yaml")))
  runs <- discover_qpcr_runs(d)
  expect_equal(runs$run_id, c("iso_r1", "surv_w26"))
  expect_equal(basename(runs$config_path), c("params_iso-r1.yaml", "params_Surv W26.yaml"))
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

test_that("each run gets its own suffixed targets", {
  source(test_path("../../modules/quantstudio/_targets.R"), local = TRUE)
  tl <- quantstudio_targets(test_path("../../modules/quantstudio/config"))
  nm <- vapply(tl, function(t) t$settings$name, character(1))
  expect_true(all(c("quantstudio_summary_iso_r1", "quantstudio_summary_iso_r2",
                    "quantstudio_summary_surv_w26") %in% nm))
  r1 <- tl[[which(nm == "quantstudio_summary_iso_r1")]]
  expect_false(any(grepl("_iso_r2$|_surv_w26$", r1$deps)))   # no cross-run dependencies
})
