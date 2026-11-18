# Tests for R/qpcr_read.R: reading QuantStudio exports into the common schema.

test_that("classic workbook is read into the common schema", {
  x <- read_quantstudio_results(qpcr_fixture("surv_classic.xls"))
  expect_equal(nrow(x), 192)
  expect_true(all(x$format == "classic"))
  expect_false(any(c("Ct Mean", "ct_mean", "quantity_mean") %in% names(x)))
  a12 <- dplyr::filter(x, well_position == "A12", target == "WNV")
  expect_equal(a12$cq, 19.6999, tolerance = 1e-4)
  expect_equal(a12$task, "STANDARD"); expect_equal(a12$quantity, 1e6)
  expect_equal(unique(x$slope[x$target == "WNV"]), -3.0675, tolerance = 1e-4)
  expect_equal(unique(x$slope[x$target == "SLEV"]), -3.0480, tolerance = 1e-4)
  expect_equal(sum(x$task == "STANDARD"), 6)
  # 18 classic rows say "Amp" but have no Cq: these must not count as detected
  expect_equal(sum(x$detected), 11)
  expect_true(all(is.na(x$cq[x$cq_raw == "Undetermined"])))
})

test_that("Design & Analysis Standard Curve Result is read", {
  x <- read_quantstudio_results(qpcr_fixture("r1_stdcurve.xls"))
  expect_equal(nrow(x), 96); expect_true(all(x$format == "da_standard_curve"))
  h1 <- dplyr::filter(x, well_position == "H1")
  expect_equal(h1$cq, 19.3071, tolerance = 1e-4); expect_equal(h1$quantity, 1e6)
  expect_equal(unique(x$slope), -3.2275, tolerance = 1e-4)
  expect_equal(unique(x$r2), 0.99978, tolerance = 1e-4)
  expect_equal(sum(x$detected), 46)
  expect_equal(sum(!is.na(x$cq) & x$amp_status == "NO_AMP"), 3)
})

test_that("require_amp = FALSE counts any numeric Cq", {
  x <- read_quantstudio_results(qpcr_fixture("r1_stdcurve.xls"), require_amp = FALSE)
  expect_equal(sum(x$detected), 49)
})

test_that("D&A Results file gives Cq without quantity and says why", {
  expect_message(x <- read_quantstudio_results(qpcr_fixture("r1_results.xls")), "Standard Curve Result")
  expect_true(all(x$format == "da_results")); expect_true(all(is.na(x$quantity)))
})

test_that("read_quantstudio_results rejects other exports with guidance", {
  expect_error(read_quantstudio_results(qpcr_fixture("r1_amplification.xls")), "Standard Curve Result")
  expect_error(read_quantstudio_results(qpcr_fixture("r1_platemap.csv")), "QuantStudio .xls")
})

test_that("metadata is read from both formats", {
  expect_equal(read_quantstudio_metadata(qpcr_fixture("surv_classic.xls"))$run_name, "ss-y2026-w26-p1_results")
  expect_match(read_quantstudio_metadata(qpcr_fixture("r1_stdcurve.xls"))$software, "Design & Analysis")
})
