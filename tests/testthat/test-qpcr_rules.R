test_that("fixed match types are literal", {
  expect_equal(match_rule(c("CSU-1", "CSUx1"), "contains", "U-"), c(TRUE, FALSE))
  expect_equal(match_rule(c("a.b", "axb"), "contains", "."), c(TRUE, FALSE))
  expect_equal(match_rule(c("abc", NA), "ends_with", "BC"), c(TRUE, FALSE))
  expect_equal(match_rule("abc", "ends_with", "BC", ignore_case = FALSE), FALSE)
})

test_that("match_rule reports invalid regex by rule", {
  expect_error(match_rule("x", "regex", "CSU("), class = "qpcr_rule_error")
  rules <- tibble::tibble(match_type = c("contains", "regex"), pattern = c("a", "CSU("),
                          sample_type = c("s", "t"), role = c("sample", "sample"))
  err <- expect_error(classify_samples(tibble::tibble(sample_name = "x"), rules),
                      "rule 2", class = "qpcr_rule_error")
  expect_false(grepl("In index", conditionMessage(err)))   # no purrr internals leak out
  # an unknown match_type is also a classed rule error naming the rule
  bad_type <- tibble::tibble(match_type = "equals", pattern = "a", sample_type = "s", role = "sample")
  expect_error(classify_samples(tibble::tibble(sample_name = "x"), bad_type),
               "Invalid rule 1", class = "qpcr_rule_error")
})

test_that("empty or NA patterns are rule errors, not silent non-matches", {
  expect_no_warning(
    expect_error(match_rule("x", "contains", ""), class = "qpcr_rule_error")
  )
  expect_error(match_rule("x", "regex", NA_character_), class = "qpcr_rule_error")
  rules <- tibble::tibble(match_type = c("contains", "starts_with", "regex"),
                          pattern = c("a", "b", ""),
                          sample_type = "s", role = "sample")
  expect_no_warning(
    expect_error(classify_samples(tibble::tibble(sample_name = "x"), rules),
                 "rule 3.*empty", class = "qpcr_rule_error")
  )
})

test_that("first matching rule wins and unmatched are NA", {
  rules <- tibble::tibble(match_type = c("contains", "contains"), pattern = c("std", "wnv"),
                          sample_type = c("standard", "virus"), role = c("standard", "sample"))
  out <- classify_samples(tibble::tibble(sample_name = c("wnv_std_1e6", "wnv_x", "zzz", NA)), rules)
  expect_equal(out$sample_type, c("standard", "virus", NA, NA))
})

test_that("default preset classifies every named surveillance well", {
  w <- join_platemap(read_quantstudio_results(qpcr_fixture("surv_classic.xls")),
                     read_platemap(qpcr_fixture("surv_platemap.csv")))
  out <- classify_samples(w, read_rules_preset(system.file("presets/qpcr_rules_default.yaml", package = "labtools")))
  expect_false(anyNA(out$role))
  expect_equal(unique(out$role[out$sample_name == "neg pcr ctrl"]), "neg_control")
  expect_equal(sum(out$role == "standard") / 2, 6)
})

test_that("blank wells QuantStudio marks STANDARD become standards", {
  w <- join_platemap(read_quantstudio_results(qpcr_fixture("r1_stdcurve.xls")),
                     read_platemap(qpcr_fixture("r1_platemap.csv")))
  out <- classify_samples(w, read_rules_preset(system.file("presets/qpcr_rules_default.yaml", package = "labtools")))
  expect_equal(out$role[out$well_position %in% c("H1", "H2", "H3")], rep("standard", 3))
  expect_true(is.na(out$role[out$well_position == "H12"]))      # blank, not a standard
})

test_that("assert_all_classified names the offending wells", {
  w <- tibble::tibble(well_position = c("H7", "A1"), sample_name = c("_p1_d6", "CSU1"), role = c(NA, "sample"))
  expect_error(assert_all_classified(w), "H7.*_p1_d6", class = "qpcr_unclassified_error")
})

test_that("presets round-trip through YAML", {
  f <- withr::local_tempfile(fileext = ".yaml")
  r <- read_rules_preset(system.file("presets/qpcr_rules_default.yaml", package = "labtools"))
  expect_equal(read_rules_preset(write_rules_preset(r, f)), r)
})

test_that("classify_samples re-classifies wells that already have sample_type and role", {
  wells <- tibble::tibble(sample_name = c("CSU1", "XYZ"), sample_type = c("old", "old"), role = c("sample", "sample"))
  rules <- tibble::tibble(match_type = "starts_with", pattern = "CSU", sample_type = "isolate", role = "sample")
  result <- classify_samples(wells, rules)
  expect_equal(result$sample_type, c("isolate", NA))   # stale "old" is replaced, not kept
  expect_equal(result$role, c("sample", NA))
})
