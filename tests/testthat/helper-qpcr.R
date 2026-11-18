# Helper for qPCR tests (auto-sourced by testthat before the tests run).
# `name` is a fixture file name (e.g. "r1_results.xls") supplied by the calling test;
# the fixtures live in tests/testthat/fixtures/qpcr/ (copied from data/raw/, which is gitignored).
qpcr_fixture <- function(name) testthat::test_path("fixtures", "qpcr", name)
