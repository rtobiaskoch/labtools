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

# ---- gate_copies(): copies only where the target has a valid standard curve ----------------

test_that("gate_copies blanks every copy number when the curve is rejected (surv, min_detected = 99)", {
  w <- prepared_wells("surv")
  status <- assess_standard_curve(w, min_detected = 99)
  raw_summary <- summarise_replicates(w)
  expect_true(any(!is.na(raw_summary$mean_log10_quantity)))      # the instrument did report quantities
  gated_summary <- gate_copies(raw_summary, status)
  expect_true(all(is.na(gated_summary$mean_log10_quantity)))
  expect_false(any(gated_summary$copies_available))
  gated_wells <- gate_copies(w, status)
  expect_false(any(gated_wells$copies_available))
  expect_equal(gated_wells$quantity, w$quantity)                  # the instrument value is kept
})

test_that("gate_copies blanks copies when QuantStudio standards are named as samples (standard_conflict)", {
  w <- dplyr::mutate(
    prepared_wells("r1"),
    sample_name = dplyr::if_else(task == "STANDARD", "CSU1_d0", sample_name),
    role = dplyr::if_else(task == "STANDARD", "sample", role)
  )
  status <- assess_standard_curve(w)
  expect_false(status$copies_available)
  gated <- gate_copies(summarise_replicates(w), status)
  expect_true(all(is.na(gated$mean_log10_quantity)))
  expect_false(any(gated$copies_available))
})

test_that("gate_copies keeps sample copies for a valid curve and blanks the standards' nominal amounts", {
  w <- prepared_wells("r1")
  raw_summary <- summarise_replicates(w)
  gated <- gate_copies(raw_summary, assess_standard_curve(w))
  expect_true(all(gated$copies_available))
  is_sample <- gated$role %in% "sample"
  expect_true(any(!is.na(gated$mean_log10_quantity[is_sample])))
  expect_equal(gated$mean_log10_quantity[is_sample], raw_summary$mean_log10_quantity[is_sample])
  expect_true(all(is.na(gated$mean_log10_quantity[gated$role %in% "standard"])))
  # Surveillance: the curve is valid, but standards' rows are loaded amounts, not results.
  surv <- prepared_wells("surv")
  surv_gated <- gate_copies(summarise_replicates(surv), assess_standard_curve(surv))
  expect_true(any(surv_gated$role %in% "standard"))
  expect_true(all(is.na(surv_gated$mean_log10_quantity[surv_gated$role %in% "standard"])))
  expect_true(any(!is.na(surv_gated$mean_log10_quantity[surv_gated$role %in% "sample"])))
})

test_that("gate_copies gives FALSE for a target the curve check does not know, and keeps the input", {
  w <- prepared_wells("r1")
  status <- assess_standard_curve(w)
  odd <- dplyr::mutate(summarise_replicates(w), target = "USUV")
  odd_before <- odd
  expect_false(any(gate_copies(odd, status)$copies_available))
  expect_identical(odd, odd_before)
})

test_that("analyse_qpcr_run gates copies in wells and summary (R2 has no curve)", {
  qp <- test_qpcr_settings("r2")
  a <- analyse_qpcr_run(qp$results_file, qp$platemap_file, qp)
  expect_true("copies_available" %in% names(a$wells))
  expect_true("copies_available" %in% names(a$summary))
  expect_false(any(a$summary$copies_available))
  expect_true(all(is.na(a$summary$mean_log10_quantity)))
})

test_that("cq_without_amp is flagged on Amp Status, also when require_amp = FALSE (R2)", {
  default_qc <- check_run_qc(prepared_wells("r2"))
  n_flagged <- sum(default_qc$check == "cq_without_amp")
  expect_equal(n_flagged, 5)
  qp <- test_qpcr_settings("r2")
  # With require_amp = FALSE these wells count as detected, but the instrument still said NO_AMP.
  lenient <- qp$results_file |>
    read_quantstudio_results(require_amp = FALSE) |>
    join_platemap(read_platemap(qp$platemap_file)) |>
    classify_and_parse_wells(qp)
  lenient_qc <- check_run_qc(lenient)
  expect_equal(sum(lenient_qc$check == "cq_without_amp"), n_flagged)
  expect_setequal(lenient_qc$well_position[lenient_qc$check == "cq_without_amp"],
                  default_qc$well_position[default_qc$check == "cq_without_amp"])
})

test_that("a well QuantStudio marked Omit is flagged (and still counted)", {
  w <- prepared_wells("r1")
  expect_false(any(check_run_qc(w)$check == "omitted_in_quantstudio"))
  omitted <- dplyr::mutate(w, omit = well_position == "A1")
  qc <- check_run_qc(omitted)
  expect_equal(qc$well_position[qc$check == "omitted_in_quantstudio"], "A1")
  expect_match(qc$detail[qc$check == "omitted_in_quantstudio"], "Omit.*still included in averages")
  # Flag only: the well still enters the replicate summary.
  expect_equal(summarise_replicates(omitted), summarise_replicates(w))
})
