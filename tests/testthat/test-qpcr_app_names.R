# Tests for the "Name fields" tab (R/qpcr_mod_names.R) and for the Task 11 wiring in
# qpcr_app_server() (rules + names modules, Figures gating).

file_input <- function(fixture, name) {
  list(datapath = normalizePath(qpcr_fixture(fixture)), name = name)
}

test_that("names module returns config-shaped settings", {
  shiny::testServer(mod_names_server, args = list(
    wells_classified = shiny::reactive(prepared_wells("r2")),
    initial = shiny::reactive(NULL)
  ), {
    session$setInputs(tp_mode = "simple", tp_pattern = "_d")
    expect_equal(session$returned()$timepoint$pattern, "_d")
    expect_equal(session$returned()$timepoint$reference_labels[["_S"]], "S")
    expect_equal(session$returned()$fields, list())
  })
})

test_that("names module is seeded from initial settings", {
  initial <- shiny::reactive(list(
    timepoint = list(mode = "simple", pattern = "-day", reference_labels = list("_stock" = "Stock")),
    fields = list(list(name = "plate", mode = "simple", pattern = "_p", type = "number", group = FALSE))
  ))
  shiny::testServer(mod_names_server, args = list(
    wells_classified = shiny::reactive(prepared_wells("r2")), initial = initial
  ), {
    expect_equal(session$returned()$timepoint$pattern, "-day")
    expect_equal(session$returned()$timepoint$reference_labels, list("_stock" = "Stock"))
    expect_equal(session$returned()$fields[[1]]$name, "plate")
    expect_false(session$returned()$fields[[1]]$group)
  })
})

test_that("fields and reference labels can be added, edited and removed", {
  shiny::testServer(mod_names_server, args = list(
    wells_classified = shiny::reactive(prepared_wells("r2")),
    initial = shiny::reactive(NULL)
  ), {
    # Add a field, then name it "plate" with pattern "_p" (0-based cols: 0 name, 2 pattern,
    # 4 group). New fields group by default (group = TRUE).
    session$setInputs(add_field = 1)
    expect_length(session$returned()$fields, 1)
    expect_true(session$returned()$fields[[1]]$group)
    session$setInputs(fields_table_cell_edit = data.frame(row = 1, col = 0, value = "plate"))
    session$setInputs(fields_table_cell_edit = data.frame(row = 1, col = 2, value = "_p"))
    session$setInputs(fields_table_cell_edit = data.frame(row = 1, col = 4, value = "FALSE"))
    expect_equal(session$returned()$fields[[1]][c("name", "pattern", "mode", "type", "group")],
                 list(name = "plate", pattern = "_p", mode = "simple", type = "number", group = FALSE))
    # The preview now has the plate column with values 1 and 2.
    expect_setequal(unique(na.omit(names_preview()$plate)), c(1, 2))
    # Typing something that is not TRUE/FALSE keeps the last valid settings and says why.
    session$setInputs(fields_table_cell_edit = data.frame(row = 1, col = 4, value = "maybe"))
    expect_false(session$returned()$fields[[1]]$group)
    expect_match(output$name_problems$html, "Group column")

    session$setInputs(fields_table_rows_selected = 1, remove_field = 1)
    expect_length(session$returned()$fields, 0)

    # Reference labels: add one, relabel it, remove the default.
    session$setInputs(add_reference = 1)
    expect_length(session$returned()$timepoint$reference_labels, 2)
    session$setInputs(reference_table_cell_edit = data.frame(row = 2, col = 0, value = "_stock"))
    session$setInputs(reference_table_cell_edit = data.frame(row = 2, col = 1, value = "Stock"))
    expect_equal(session$returned()$timepoint$reference_labels[["_stock"]], "Stock")
    session$setInputs(reference_table_rows_selected = 1, remove_reference = 1)
    expect_named(session$returned()$timepoint$reference_labels, "_stock")
  })
})

test_that("an invalid pattern is explained inline and the last valid settings are kept", {
  shiny::testServer(mod_names_server, args = list(
    wells_classified = shiny::reactive(prepared_wells("r2")),
    initial = shiny::reactive(NULL)
  ), {
    session$setInputs(tp_mode = "simple", tp_pattern = "_t")
    expect_equal(session$returned()$timepoint$pattern, "_t")
    session$setInputs(tp_pattern = "")
    expect_equal(session$returned()$timepoint$pattern, "_t")      # last valid
    expect_match(output$name_problems$html, "Timepoint")
    # Regex mode needs exactly one capture group.
    session$setInputs(tp_mode = "regex", tp_pattern = "d\\d+")
    expect_match(output$name_problems$html, "capture group")
    session$setInputs(tp_mode = "regex", tp_pattern = "_d(\\d+)")
    expect_equal(session$returned()$timepoint$pattern, "_d(\\d+)")
  })
})

test_that("field names that clash with analysis columns or repeat are flagged", {
  problems <- describe_name_problems(
    timepoint = list(mode = "simple", pattern = "_d", reference_labels = list()),
    fields = list(
      list(name = "cq", mode = "simple", pattern = "_a", type = "number"),
      list(name = "passage", mode = "simple", pattern = "_p", type = "number"),
      list(name = "passage", mode = "simple", pattern = "_q", type = "number"),
      list(name = "", mode = "simple", pattern = "_z", type = "number"),
      list(name = "kind", mode = "simple", pattern = "_k", type = "blob"),
      list(name = "plate", mode = "simple", pattern = "_q", type = "number", group = NA)
    ),
    ignore_case = TRUE
  )
  expect_match(problems, "Field 6.*Group", all = FALSE)
  expect_match(problems, "Field 1.*'cq'", all = FALSE)
  expect_match(problems, "Field 3.*already used", all = FALSE)
  expect_match(problems, "Field 4.*name", all = FALSE)
  expect_match(problems, "Field 5.*blob", all = FALSE)
  expect_length(describe_name_problems(list(mode = "simple", pattern = "_d", reference_labels = list("_S" = "S")),
                                       list(), TRUE), 0)
  # Duplicate and empty reference keys.
  ref_problems <- describe_name_problems(
    list(mode = "simple", pattern = "_d", reference_labels = list("_S" = "S", "_S" = "T")), list(), TRUE)
  expect_match(ref_problems, "_S.*more than once")
})

test_that("the preview shows base name, timepoint and fields, flagging empty/unparsed ones", {
  wells <- tibble::tibble(sample_name = c("CSU1_p1_d2", "_p2_d6", "CSU2_S", "CSU3", NA, "CSU1_p1_d2"))
  settings <- list(
    timepoint = list(mode = "simple", pattern = "_d", reference_labels = list("_S" = "S")),
    fields = list(list(name = "plate", mode = "simple", pattern = "_p", type = "number", group = FALSE))
  )
  preview <- build_names_preview(wells, settings$timepoint, settings$fields, TRUE)
  expect_equal(preview$sample_name, c("CSU1_p1_d2", "_p2_d6", "CSU2_S", "CSU3"))   # distinct, no blanks
  expect_equal(preview$base_name, c("CSU1", "", "CSU2", "CSU3"))
  expect_equal(preview$timepoint_label, c("d2", "d6", "S", NA))
  expect_equal(preview$plate, c(1, 2, NA, NA))

  shown <- format_names_preview(preview)
  expect_equal(shown$base_name[2], qpcr_empty_base_label)
  expect_equal(shown$timepoint_label[4], qpcr_no_timepoint_label)
  expect_true(all(purrr::map_lgl(shown, is.character)))
})

# ---- the app wiring (Task 11) ----------------------------------------------------------

test_that("R2 scenario: unmatched wells block the Figures tab until a rule covers them", {
  # Inputs are built BEFORE changing directory: the fixture paths are relative to tests/testthat.
  results_input <- file_input("r2_stdcurve.xls", "r2.xls")
  platemap_input <- file_input("r2_platemap.csv", "p.csv")
  withr::local_dir(test_path("../.."))
  shiny::testServer(qpcr_app_server, {
    session$setInputs(`upload-results` = results_input, `upload-platemap` = platemap_input)

    # Default rules do not know "_p1_d6": H7-H12 are unmatched and the message says so.
    expect_false(classification_ok())
    expect_match(classification_status()$message, "H7 \\(_p1_d6\\)")
    expect_match(output$figures_gate$html, "H7")

    # Add the rule  starts_with "_"  -> classified. (New rule goes last; first match wins.)
    session$setInputs(`rules-add_rule` = 1)
    n_rules <- nrow(settings_rules())
    session$setInputs(`rules-rules_table_cell_edit` = data.frame(row = n_rules, col = 1, value = "_"))
    session$setInputs(`rules-rules_table_cell_edit` = data.frame(row = n_rules, col = 2, value = "unlabelled"))
    expect_true(classification_ok())
    # Once every well is classified the gate says nothing (the figures are shown instead).
    expect_length(output$figures_gate$html, 0)

    # Add the plate field -> the parsed wells (and the preview) have plate 1 and 2.
    session$setInputs(`names-add_field` = 1)
    session$setInputs(`names-fields_table_cell_edit` = data.frame(row = 1, col = 0, value = "plate"))
    session$setInputs(`names-fields_table_cell_edit` = data.frame(row = 1, col = 2, value = "_p"))
    session$setInputs(`names-fields_table_cell_edit` = data.frame(row = 1, col = 4, value = "FALSE"))
    expect_setequal(unique(na.omit(wells_parsed()$plate)), c(1, 2))
    expect_setequal(unique(na.omit(build_names_preview(
      wells_classified(), settings_names()$timepoint, settings_names()$fields, TRUE)$plate)), c(1, 2))
  })
})

test_that("app settings now come from the rules and names modules", {
  results_input <- file_input("r1_stdcurve.xls", "r1.xls")
  platemap_input <- file_input("r1_platemap.csv", "p.csv")
  withr::local_dir(test_path("../.."))
  shiny::testServer(qpcr_app_server, {
    session$setInputs(`upload-results` = results_input, `upload-platemap` = platemap_input)
    expect_equal(settings_rules(), rules_from_config(settings()$rules))
    expect_equal(settings_names()$timepoint$pattern, "_d")
    expect_true(classification_ok())
    # Editing a rule flows through to the parsed wells (same single analysis path).
    session$setInputs(`rules-rules_table_cell_edit` = data.frame(row = 1, col = 3, value = "pos_control"))
    expect_true(all(wells_parsed()$role[startsWith(wells_parsed()$sample_name, "CSU") &
                                          !is.na(wells_parsed()$sample_name)] == "pos_control"))
  })
})

test_that("the Sample types and Name fields tabs hold the new modules", {
  html <- as.character(qpcr_app_ui())
  expect_match(html, "rules-rules_table")
  expect_match(html, "names-timepoint_controls")  # mode/pattern inputs are drawn by the module server
  expect_match(html, "figures_gate")
})

test_that("the name tables are redrawn when the initial settings change, and keep selection", {
  source_settings <- shiny::reactiveVal(NULL)
  seen <- record_datatable_data()
  shiny::testServer(mod_names_server, args = list(
    wells_classified = shiny::reactive(prepared_wells("r2")), initial = source_settings
  ), {
    invisible(output$reference_table)
    expect_equal(last_datatable_with(seen, "key")$key, "_S")
    source_settings(list(
      timepoint = list(mode = "simple", pattern = "_d", reference_labels = list("_QQQ" = "Q")),
      fields = list(list(name = "zzfield", mode = "simple", pattern = "_p", type = "number"))
    ))
    session$flushReact()
    invisible(output$reference_table)
    expect_equal(last_datatable_with(seen, "key")$key, "_QQQ")
    invisible(output$fields_table)
    expect_equal(last_datatable_with(seen, "name")$name, "zzfield")
  })

  pushed <- list()
  testthat::local_mocked_bindings(
    replaceData = function(proxy, data, ..., clearSelection = "all") {
      pushed[[length(pushed) + 1]] <<- clearSelection
    },
    .package = "DT"
  )
  shiny::testServer(mod_names_server, args = list(
    wells_classified = shiny::reactive(prepared_wells("r2")), initial = shiny::reactive(NULL)
  ), {
    session$setInputs(add_field = 1)
    session$setInputs(fields_table_cell_edit = data.frame(row = 1, col = 0, value = "passage"))
    session$setInputs(fields_table_rows_selected = 1, remove_field = 1)
  })
  expect_length(pushed, 3)
  expect_true(all(unlist(pushed) == "none"))
})
