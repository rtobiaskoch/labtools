test_that("check_required_columns catches missing columns", {
  df <- data.frame(a = 1, b = 2)
  expect_true(check_required_columns(df, c("a", "b")))
  expect_error(check_required_columns(df, c("a", "c")), "Missing required columns")
})

test_that("check_value_ranges catches out-of-range values", {
  df <- data.frame(x = c(1, 5, 10))
  expect_true(check_value_ranges(df, "x", 0, 10))
  expect_error(check_value_ranges(df, "x", 0, 4), "outside range")
})
