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

test_that("merge_config merges maps key by key and keeps an explicit NULL", {
  defaults <- list(a = 1, figures = list(facet = "target", colour = "base_name"))
  merged <- merge_config(defaults, list(figures = list(facet = NULL)))
  expect_true("facet" %in% names(merged$figures))
  expect_null(merged$figures$facet)
  expect_equal(merged$figures$colour, "base_name")
  expect_equal(merged$a, 1)
  expect_equal(defaults$figures$facet, "target")        # the input is not modified
})
