# Helper for qPCR tests (auto-sourced by testthat before the tests run).
# `name` is a fixture file name (e.g. "r1_results.xls") supplied by the calling test;
# the fixtures live in tests/testthat/fixtures/qpcr/ (copied from data/raw/, which is gitignored).
qpcr_fixture <- function(name) testthat::test_path("fixtures", "qpcr", name)

# A `qpcr` settings list in the config shape, for one of the fixture runs.
# `run` is "surv" (surveillance duplex), "r1" or "r2" (standard-curve runs).
# Tasks 7 and 9 reuse this helper, so keep the names and the shape stable.
test_qpcr_settings <- function(run) {
  results_file <- c(surv = "surv_classic.xls", r1 = "r1_stdcurve.xls", r2 = "r2_stdcurve.xls")[[run]]
  platemap_file <- c(surv = "surv_platemap.csv", r1 = "r1_platemap.csv", r2 = "r2_platemap.csv")[[run]]

  # Default preset as a list of maps (the shape yaml::read_yaml() gives the app).
  rules <- yaml::read_yaml(system.file("presets/qpcr_rules_default.yaml", package = "labtools"))
  if (run == "r2") {
    # R2 has wells named like "_p1_d6" (no base name); give them a rule so they classify.
    rules <- c(rules, list(list(match_type = "starts_with", pattern = "_",
                                sample_type = "unlabelled", role = "sample")))
  }

  list(
    results_file = qpcr_fixture(results_file),
    platemap_file = qpcr_fixture(platemap_file),
    rules = rules,
    ignore_case = TRUE,
    timepoint = list(mode = "simple", pattern = "_d", reference_labels = list("_S" = "S")),
    fields = if (run == "r2") {
      # "_p1" in these names is the PLATE: parsed and removed from base_name, but never used to
      # split samples (group = FALSE).
      list(list(name = "plate", mode = "simple", pattern = "_p", type = "number", group = FALSE))
    } else {
      list()
    },
    detection = list(require_amp = TRUE),
    standards = list(min_detected = 3),
    figures = list(y_var = "cq", reverse_cq_axis = TRUE, colour = "base_name", facet = "target",
                   width = 8, height = 6, dpi = 72)
  )
}

# Wells after reading, platemap join, classification and name parsing (Tasks 2-5),
# built from test_qpcr_settings(run).
prepared_wells <- function(run) {
  settings <- test_qpcr_settings(run)
  settings$results_file |>
    read_quantstudio_results(require_amp = settings$detection$require_amp) |>
    join_platemap(read_platemap(settings$platemap_file)) |>
    classify_samples(rules_from_config(settings$rules), settings$ignore_case) |>
    parse_name_fields(settings$timepoint, settings$fields, settings$ignore_case)
}

# Record the data every DT::datatable() call is given (DT sends the rows in a second,
# server-side request, so the rendered JSON in `output` does not contain them).
record_datatable_data <- function(env = parent.frame()) {
  seen <- new.env()
  seen$data <- list()
  real_datatable <- DT::datatable
  testthat::local_mocked_bindings(
    datatable = function(data, ...) {
      seen$data[[length(seen$data) + 1]] <- data
      real_datatable(data, ...)
    },
    .package = "DT", .env = env
  )
  seen
}

# The most recent table recorded by record_datatable_data() that has a `column` (a module
# can draw several DT tables, e.g. rules, reference labels, fields and a preview).
last_datatable_with <- function(seen, column) {
  with_column <- purrr::keep(seen$data, ~ column %in% names(.x))
  with_column[[length(with_column)]]
}
