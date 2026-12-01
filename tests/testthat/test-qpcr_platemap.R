# Tests for R/qpcr_platemap.R. Fixtures come from qpcr_fixture() (helper-qpcr.R).

test_that("platemaps become 96 named wells", {
  pm <- read_platemap(qpcr_fixture("surv_platemap.csv"))
  expect_equal(nrow(pm), 96)
  expect_equal(pm$sample_name[pm$well_position == "A1"], "CSU-25094")
  expect_equal(pm$sample_name[pm$well_position == "H12"], "pos extract ctl")
  r1 <- read_platemap(qpcr_fixture("r1_platemap.csv"))   # has a UTF-8 BOM
  expect_true(is.na(r1$sample_name[r1$well_position == "H1"]))
  expect_equal(r1$sample_name[r1$well_position == "H4"], "PEC")
})

test_that("read_platemap tolerates BOM, padding and trailing blanks", {
  f <- withr::local_tempfile(fileext = ".csv")
  rows <- c("\ufeff,1,2,3,4,5,6,7,8,9,10,11,12,",
            paste0(LETTERS[1:8], ", CSU-1 ,", strrep(",", 11)), "", ",,,,,,,,,,,,,")
  writeLines(rows, f, useBytes = TRUE)
  pm <- read_platemap(f)
  expect_equal(nrow(pm), 96); expect_equal(pm$sample_name[pm$well_position == "A1"], "CSU-1")
})

test_that("read_platemap rejects a non 8x12 layout", {
  f <- withr::local_tempfile(fileext = ".csv")
  writeLines(c(",1,2", "A,x,y"), f)
  expect_error(read_platemap(f), "8 rows \\(A-H\\) and 12 columns")
})

test_that("join keeps every result row and blank wells as NA", {
  w <- join_platemap(read_quantstudio_results(qpcr_fixture("r1_stdcurve.xls")),
                     read_platemap(qpcr_fixture("r1_platemap.csv")))
  expect_equal(nrow(w), 96); expect_true(is.na(w$sample_name[w$well_position == "H1"]))
})

test_that("read_platemap tolerates ragged rows without warnings", {
  # Header has 13 fields, data rows have 14 (an extra stray trailing comma), and one
  # row is short -- plausible from Excel or hand edits.
  f <- withr::local_tempfile(fileext = ".csv")
  rows <- c(",1,2,3,4,5,6,7,8,9,10,11,12",
            paste0(LETTERS[1:7], ",s_", LETTERS[1:7], strrep(",", 12), ","),
            "H,s_H")
  writeLines(rows, f)
  expect_no_warning(pm <- read_platemap(f))
  expect_equal(nrow(pm), 96)
  expect_equal(names(pm), c("well_position", "sample_name"))
  expect_equal(pm$sample_name[pm$well_position == "G1"], "s_G")
  expect_equal(pm$sample_name[pm$well_position == "H1"], "s_H")
  expect_true(is.na(pm$sample_name[pm$well_position == "H12"]))
})
