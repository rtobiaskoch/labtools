# Tests for R/qpcr_summarise.R -- technical replicates averaged on the log scale.

test_that("replicates are summarised on the log scale and splits flagged", {
  s <- summarise_replicates(prepared_wells("r2"))
  a <- dplyr::filter(s, base_name == "CSU4991", timepoint_label == "S")
  expect_equal(a$n_wells, 2); expect_equal(a$n_detected, 1); expect_true(a$split_detection)
  b <- dplyr::filter(s, base_name == "CSU5073", timepoint_label == "d0")
  expect_equal(b$n_detected, 0); expect_true(is.na(b$mean_cq)); expect_false(b$split_detection)
  q <- tibble::tibble(target = "T", sample_type = "s", role = "sample", base_name = "x", timepoint_label = "d1",
                      timepoint_x = 1, cq = c(20, 30), quantity = c(10, 1000), detected = TRUE)
  expect_equal(summarise_replicates(q)$mean_log10_quantity, 2)
})

test_that("only detected wells enter the means and nothing is printed", {
  q <- tibble::tibble(target = "T", sample_type = "s", role = "sample", base_name = "x", timepoint_label = "d1",
                      timepoint_x = 1, cq = c(20, 30, NA), quantity = c(10, 1000, NA),
                      detected = c(TRUE, TRUE, FALSE))
  expect_silent(out <- summarise_replicates(q))
  expect_equal(out$n_wells, 3); expect_equal(out$n_detected, 2)
  expect_equal(out$mean_cq, 25); expect_true(out$split_detection)
})

test_that("summary adds exactly the columns in qpcr_summary_columns", {
  # validate_qpcr_config() reserves these names, so the constant must match the output.
  out <- summarise_replicates(prepared_wells("r1"))
  group_columns <- c("target", "sample_type", "role", "base_name", "timepoint_label", "timepoint_x")
  expect_equal(setdiff(names(out), group_columns), qpcr_summary_columns)
})

test_that("non-grouping fields are stripped but do not split samples", {
  w <- prepared_wells("r2")
  expect_equal(unique(w$base_name[w$sample_name %in% c("CSU8660_p2_d0", "CSU8660_p1_d4")]), "CSU8660")
  s <- summarise_replicates(w, grouping_field_names(test_qpcr_settings("r2")$fields))
  expect_false("plate" %in% names(s))
  expect_equal(nrow(dplyr::filter(s, base_name == "CSU8660", timepoint_label == "d0")), 1)
})
