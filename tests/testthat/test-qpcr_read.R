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

# ---- schema contract consumed by every downstream qPCR task ----------------------------

# Exact ordered columns and classes of the common schema (Task 2 part).
common_schema_classes <- c(
  well_position = "character", target = "character", task = "character", reporter = "character",
  cq_raw = "character", cq = "numeric", quantity = "numeric", slope = "numeric",
  intercept = "numeric", r2 = "numeric", efficiency = "numeric", amp_status = "character",
  format = "character", omit = "logical", detected = "logical", inconclusive = "logical"
)

test_that("every format returns exactly the common schema (names, order, classes)", {
  fixtures <- c("surv_classic.xls", "r1_stdcurve.xls", "r1_results.xls")
  for (fixture in fixtures) {
    x <- suppressMessages(read_quantstudio_results(qpcr_fixture(fixture)))
    expect_identical(names(x), names(common_schema_classes), info = fixture)
    expect_identical(purrr::map_chr(x, class), common_schema_classes, info = fixture)
  }
})

test_that("D&A Results leaves fit columns NA but still populates Cq and detection", {
  x <- suppressMessages(read_quantstudio_results(qpcr_fixture("r1_results.xls")))
  for (fit_column in c("quantity", "slope", "intercept", "r2", "efficiency")) {
    expect_true(all(is.na(x[[fit_column]])), info = fit_column)
  }
  expect_true(any(!is.na(x$cq)))
  expect_equal(sum(x$detected), 46)
})

# ---- wrong-file handling ----------------------------------------------------------------

test_that("metadata reader rejects a non-Excel file with guidance", {
  expect_error(read_quantstudio_metadata(qpcr_fixture("r1_platemap.csv")), "Expected a QuantStudio .xls")
})

test_that("a sheet with no 'Well' header row gets the Standard Curve Result guidance", {
  skip_if_not_installed("writexl")
  skip_if_not_installed("withr")
  no_header_path <- withr::local_tempfile(fileext = ".xlsx")
  writexl::write_xlsx(data.frame(note = c("not", "a", "results", "table")), no_header_path)
  expect_error(read_quantstudio_results(no_header_path), "Standard Curve Result")
})

test_that("a Multicomponent-style export (Well header, no Cq column) is rejected with guidance", {
  skip_if_not_installed("writexl")
  skip_if_not_installed("withr")
  multicomponent_path <- withr::local_tempfile(fileext = ".xlsx")
  # Mimics the Multicomponent Data layout: a "Well" header but per-cycle dye signals, no Cq.
  writexl::write_xlsx(
    data.frame(Well = "1", `Well Position` = "A1", `Cycle Number` = "1", FAM = "70194.27",
               check.names = FALSE),
    multicomponent_path
  )
  expect_error(read_quantstudio_results(multicomponent_path), "Standard Curve Result")
})
