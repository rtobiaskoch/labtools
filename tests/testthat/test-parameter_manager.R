test_that("validate_config catches missing keys", {
  bad_config <- list(input_path = "data/raw/")
  expect_error(validate_config(bad_config), "Missing required config keys")
})

test_that("validate_config passes with all required keys", {
  good_config <- list(
    input_path = "data/raw/",
    output_dir = "output/",
    analysis_name = "test"
  )
  expect_true(validate_config(good_config))
})
