# Tests for R/qpcr_names.R -- parsing timepoints and extra fields out of sample names.

tp <- list(mode = "simple", pattern = "_d", reference_labels = list("_S" = "S"))
passage <- list(list(name = "passage", mode = "simple", pattern = "_p", type = "number"))
nm <- function(x) tibble::tibble(sample_name = x)

test_that("days, passage and S are parsed and removed from the base name", {
  out <- parse_name_fields(nm(c("CSU4964_p1_d2", "CSU4964_S", "NC Moz Pool_p2_d0", "PC_p2_d0")), tp, passage)
  expect_equal(out$base_name, c("CSU4964", "CSU4964", "NC Moz Pool", "PC"))
  expect_equal(out$timepoint_day, c(2, NA, 0, 0))
  expect_equal(out$timepoint_label, c("d2", "S", "d0", "d0"))
  expect_equal(out$passage, c(1, NA, 2, 2))
  expect_equal(out$timepoint_x[2], -1.5)
})

test_that("tokens only match at a boundary", {
  out <- parse_name_fields(nm(c("CSU-1_dil_d3", "CSU22912-1_d3", "Bird_dove_d12")), tp)
  expect_equal(out$base_name, c("CSU-1_dil", "CSU22912-1", "Bird_dove"))
  expect_equal(out$timepoint_day, c(3, 3, 12))
})

test_that("empty base names and missing timepoints are left for QC", {
  out <- parse_name_fields(nm(c("_p1_d6", "wnv_std_1e6", NA)), tp, passage)
  expect_equal(out$base_name, c("", "wnv_std_1e6", NA))
  expect_true(is.na(out$timepoint_label[2]))
})

test_that("regex mode uses the capture group", {
  out <- parse_name_fields(nm("iso7-day04"), list(mode = "regex", pattern = "-day(\\d+)$"))
  expect_equal(out$timepoint_day, 4); expect_equal(out$base_name, "iso7")
})

test_that("input columns are kept and the new columns are appended after them", {
  wells <- tibble::tibble(well = c("A1", "A2"), sample_name = c("X_d1", NA))
  out <- parse_name_fields(wells, tp, passage)
  expect_equal(names(out), c("well", "sample_name", "base_name", "timepoint_label",
                             "timepoint_day", "timepoint_x", "passage"))
  expect_equal(out$well, wells$well)
  expect_equal(out$timepoint_x, c(1, NA))
})

test_that("reference labels sit below the earliest day, in config order", {
  tp2 <- list(mode = "simple", pattern = "_d",
              reference_labels = list("_S" = "S", "_I" = "Input"))
  out <- parse_name_fields(nm(c("A_d3", "A_d5", "A_S", "A_I")), tp2)
  expect_equal(out$timepoint_label, c("d3", "d5", "S", "Input"))
  expect_equal(out$timepoint_x, c(3, 5, 3 - 1.5, 3 - 3))
})

test_that("reference labels sit at -1.5 when no day exists on the plate", {
  out <- parse_name_fields(nm(c("A_S", "B")), tp)
  expect_equal(out$timepoint_x, c(-1.5, NA))
})

test_that("a reference label wins over a day token in the same name", {
  out <- parse_name_fields(nm("A_S_d2"), tp)
  expect_equal(out$timepoint_label, "S")
  expect_true(is.na(out$timepoint_day))
  expect_equal(out$base_name, "A")
})

test_that("every matched reference token is removed, the first in config order wins", {
  tp2 <- list(mode = "simple", pattern = "_d",
              reference_labels = list("_S" = "S", "_I" = "I"))
  out <- parse_name_fields(nm(c("A_S_I", "A_I_S", "A_I_d2")), tp2)
  expect_equal(out$base_name, c("A", "A", "A"))
  expect_equal(out$timepoint_label, c("S", "S", "I"))
})

test_that("text fields capture up to the next underscore and stay character", {
  fields <- list(list(name = "rep", mode = "simple", pattern = "_rep", type = "text"))
  out <- parse_name_fields(nm(c("A_repB_d1", "A_d1")), tp, fields)
  expect_equal(out$rep, c("B", NA))
  expect_type(out$rep, "character")
  expect_equal(out$base_name, c("A", "A"))
})

test_that("a field without a type defaults to number", {
  fields <- list(list(name = "passage", mode = "simple", pattern = "_p"))
  out <- parse_name_fields(nm("A_p3"), tp, fields)
  expect_equal(out$passage, 3)
})

test_that("regex-mode fields use their capture group", {
  fields <- list(list(name = "dose", mode = "regex", pattern = "_(\\d+)uM", type = "number"))
  out <- parse_name_fields(nm("A_50uM_d1"), tp, fields)
  expect_equal(out$dose, 50)
  expect_equal(out$base_name, "A")
})

test_that("ignore_case controls case sensitivity of all tokens", {
  expect_equal(parse_name_fields(nm("A_D2"), tp)$timepoint_day, 2)
  expect_true(is.na(parse_name_fields(nm("A_D2"), tp, ignore_case = FALSE)$timepoint_day))
  expect_equal(parse_name_fields(nm("A_s"), tp)$timepoint_label, "S")
})

test_that("pattern metacharacters in simple mode are matched literally", {
  tp_dot <- list(mode = "simple", pattern = ".d")
  out <- parse_name_fields(nm(c("A.d2", "A_d2")), tp_dot)
  expect_equal(out$timepoint_day, c(2, NA))
})

test_that("malformed patterns raise a qpcr_name_error", {
  expect_error(parse_name_fields(nm("A"), list(mode = "regex", pattern = "(")),
               class = "qpcr_name_error")
  expect_error(parse_name_fields(nm("A"), list(mode = "regex", pattern = "d\\d+")),
               class = "qpcr_name_error")
  expect_error(parse_name_fields(nm("A"), list(mode = "simple", pattern = "")),
               class = "qpcr_name_error")
  expect_error(parse_name_fields(nm("A"), list(mode = "bogus", pattern = "_d")),
               class = "qpcr_name_error")
})

test_that("a missing sample_name column is reported", {
  expect_error(parse_name_fields(tibble::tibble(x = 1), tp), "sample_name")
})
