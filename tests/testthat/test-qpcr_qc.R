# Tests for R/qpcr_qc.R -- QC flags and the standard-curve check.

test_that("R1 QC flags the H4 conflict and Cq without AMP, not the unnamed standards", {
  qc <- check_run_qc(prepared_wells("r1"))
  expect_false(any(qc$check == "blank_well_has_data"))        # H1-H3 are QS standards, so not flagged
  expect_equal(qc$well_position[qc$check == "ntc_conflict"], "H4")
  expect_equal(sum(qc$check == "cq_without_amp"), 3)
})

test_that("a blank platemap well that amplified is flagged", {
  w <- dplyr::mutate(prepared_wells("r1"), cq = dplyr::if_else(well_position == "H7", 30, cq),
                     detected = detected | well_position == "H7")
  expect_true("H7" %in% check_run_qc(w)$well_position[check_run_qc(w)$check == "blank_well_has_data"])
})

test_that("R2 QC flags the standard conflict, NEC with Cq and empty base names", {
  qc <- check_run_qc(prepared_wells("r2"))
  expect_setequal(qc$well_position[qc$check == "standard_conflict"], c("A12", "B12", "C12"))
  expect_true("G12" %in% qc$well_position[qc$check == "neg_control_with_cq"])
  expect_setequal(qc$well_position[qc$check == "empty_base_name"], paste0("H", 7:12))
})

test_that("QC returns the documented columns, also when nothing is flagged", {
  qc <- check_run_qc(prepared_wells("surv"))
  expect_named(qc, c("well_position", "target", "sample_name", "check", "detail"))
  clean <- check_run_qc(prepared_wells("surv")[0, ])
  expect_equal(nrow(clean), 0)
  expect_named(clean, c("well_position", "target", "sample_name", "check", "detail"))
})

test_that("standard curve availability matches each run", {
  expect_true(all(assess_standard_curve(prepared_wells("surv"))$copies_available))
  r1 <- assess_standard_curve(prepared_wells("r1"))
  expect_true(r1$copies_available); expect_equal(r1$n_standards_detected, 3)
  r2 <- assess_standard_curve(prepared_wells("r2"))
  expect_false(r2$copies_available); expect_match(r2$reason, "no standard curve")
  expect_false(assess_standard_curve(prepared_wells("r1"), min_detected = 4)$copies_available)
})

test_that("standard curve reasons follow the documented order and wording", {
  # (1) Results-only export: no quantities at all.
  res_only <- dplyr::mutate(prepared_wells("r1"), format = "da_results")
  expect_match(assess_standard_curve(res_only)$reason, "no quantities")
  # (3) platemap names the instrument's standards as samples.
  conflict <- assess_standard_curve(dplyr::mutate(
    prepared_wells("r1"),
    sample_name = dplyr::if_else(task == "STANDARD", "CSU1_d0", sample_name),  # name the unnamed standards
    role = dplyr::if_else(task == "STANDARD", "sample", role)))
  expect_false(conflict$copies_available)
  expect_match(conflict$reason, "platemap names them as samples/controls")
  # (4) too few detected standards.
  few <- assess_standard_curve(prepared_wells("r1"), min_detected = 4)
  expect_match(few$reason, "Only 3 standard wells amplified for .*at least 4 are needed")
  # Available -> reason is NA.
  expect_true(is.na(assess_standard_curve(prepared_wells("r1"))$reason))
})
