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

test_that("a required key set to null, NA or an empty string counts as missing", {
  ok <- list(input_path = "data/raw/", output_dir = "out/", analysis_name = "x")
  for (bad in list(NULL, NA_character_, "", "  ", character(0))) {
    config <- ok
    config["analysis_name"] <- list(bad)
    expect_error(validate_config(config), "Missing required config keys: analysis_name")
  }
  config <- ok; config["output_dir"] <- list("")
  expect_error(validate_config(config), "Missing required config keys: output_dir")
  config <- ok; config[c("input_path", "output_dir")] <- list(NULL, NULL)
  expect_error(validate_config(config), "input_path, output_dir")
})

test_that("load_config rejects a params file that blanks a required key with `~` or \"\"", {
  d <- withr::local_tempdir()
  yaml::write_yaml(list(analysis_name = "x", input_path = "in/", output_dir = "out/"), file.path(d, "default.yaml"))
  for (text in c("analysis_name: ~", "output_dir: \"\"")) {
    writeLines(text, file.path(d, "params_bad.yaml"))
    key <- sub(":.*", "", text)
    expect_error(load_config(file.path(d, "params_bad.yaml"), file.path(d, "default.yaml")),
                 paste0("Missing required config keys: ", key))
  }
})
