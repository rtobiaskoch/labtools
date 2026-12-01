# Tests for the "Sample types" tab (R/qpcr_mod_rules.R) and the helpers it shares with the
# "Name fields" tab (R/qpcr_app.R). testServer() plays the browser: session$setInputs()
# is the user, session$returned() is the rules tibble the module hands to the rest of the app.

# The shipped default rules as a tibble.
default_rules <- function() {
  read_rules_preset(system.file("presets/qpcr_rules_default.yaml", package = "labtools"))
}

# Defaults file, relative to tests/testthat.
defaults_file <- function() test_path("../../modules/quantstudio/config/default.yaml")

test_that("rules module edits and reorders rules", {
  shiny::testServer(mod_rules_server, args = list(
    wells = shiny::reactive(prepared_wells("surv")),
    initial_rules = shiny::reactive(default_rules())
  ), {
    n0 <- nrow(session$returned())
    session$setInputs(add_rule = 1)
    expect_equal(nrow(session$returned()), n0 + 1)
    # cell_edit uses 1-based rows and 0-based columns (rownames = FALSE): col 1 = pattern.
    session$setInputs(rules_table_cell_edit = data.frame(row = 1, col = 1, value = "BOU"))
    expect_equal(session$returned()$pattern[1], "BOU")
    session$setInputs(rules_table_rows_selected = 2, move_up = 1)
    expect_equal(session$returned()$pattern[1], "BOU")   # row 2 ("BOU" preset) now first
  })
})

test_that("move_up really swaps two different rules, move_down swaps back", {
  shiny::testServer(mod_rules_server, args = list(
    wells = shiny::reactive(prepared_wells("surv")),
    initial_rules = shiny::reactive(default_rules())
  ), {
    # Preset order: CSU, BOU, ...
    session$setInputs(rules_table_rows_selected = 2, move_up = 1)
    expect_equal(session$returned()$pattern[1:2], c("BOU", "CSU"))
    session$setInputs(rules_table_rows_selected = 1, move_down = 1)
    expect_equal(session$returned()$pattern[1:2], c("CSU", "BOU"))
  })
})

test_that("remove_rule deletes the selected row and does nothing without a selection", {
  shiny::testServer(mod_rules_server, args = list(
    wells = shiny::reactive(prepared_wells("surv")),
    initial_rules = shiny::reactive(default_rules())
  ), {
    n0 <- nrow(session$returned())
    session$setInputs(remove_rule = 1)                       # nothing selected
    expect_equal(nrow(session$returned()), n0)
    session$setInputs(rules_table_rows_selected = 1, remove_rule = 2)
    expect_equal(nrow(session$returned()), n0 - 1)
    expect_equal(session$returned()$pattern[1], "BOU")
  })
})

test_that("an invalid edit is explained inline and the last valid rules are kept", {
  shiny::testServer(mod_rules_server, args = list(
    wells = shiny::reactive(prepared_wells("surv")),
    initial_rules = shiny::reactive(default_rules())
  ), {
    session$setInputs(rules_table_cell_edit = data.frame(row = 2, col = 1, value = "ZZZ"))
    expect_equal(session$returned()$pattern[2], "ZZZ")

    # Role column is col 3: "banana" is not a role.
    session$setInputs(rules_table_cell_edit = data.frame(row = 2, col = 3, value = "banana"))
    expect_equal(session$returned()$pattern[2], "ZZZ")       # unchanged: last VALID rules
    expect_equal(session$returned()$role[2], "sample")
    expect_match(output$rule_problems$html, "Rule 2")
    expect_match(output$rule_problems$html, "banana")

    # Fixing it clears the message and the edit goes through.
    session$setInputs(rules_table_cell_edit = data.frame(row = 2, col = 3, value = "neg_control"))
    expect_equal(session$returned()$role[2], "neg_control")
    expect_false(grepl("Rule 2", output$rule_problems$html %||% ""))
  })
})

test_that("an invalid regular expression is reported as a rule problem", {
  shiny::testServer(mod_rules_server, args = list(
    wells = shiny::reactive(prepared_wells("surv")),
    initial_rules = shiny::reactive(default_rules())
  ), {
    n0 <- nrow(session$returned())
    session$setInputs(add_rule = 1)
    session$setInputs(rules_table_cell_edit = data.frame(row = n0 + 1, col = 0, value = "regex"))
    session$setInputs(rules_table_cell_edit = data.frame(row = n0 + 1, col = 1, value = "(abc"))
    expect_match(output$rule_problems$html, "Invalid pattern in rule 11")
    expect_false("(abc" %in% session$returned()$pattern)
  })
})

test_that("describe_rule_problems says what is wrong in plain language", {
  rules <- tibble::tibble(
    match_type = c("starts_with", "begins", "contains", "regex"),
    pattern    = c("A", "B", "", "(x"),
    sample_type = "t",
    role       = c("sample", "sample", "sample", "sample")
  )
  problems <- describe_rule_problems(rules)
  expect_match(problems[[1]], "^Rule 2 \\(match_type\\).*'begins' is not allowed")
  expect_match(problems[[2]], "^Rule 3 \\(pattern\\).*cannot be empty")
  expect_length(problems, 2)             # the regex is only tried once the structure is fine
  # An invalid regular expression is reported with the rule number.
  regex_rules <- tibble::tibble(match_type = "regex", pattern = "(x", sample_type = "t", role = "sample")
  expect_match(describe_rule_problems(regex_rules), "Invalid pattern in rule 1")
  # Nothing wrong -> character(0); no rules at all is also a problem.
  expect_length(describe_rule_problems(default_rules()), 0)
  expect_match(describe_rule_problems(default_rules()[0, ]), "at least one rule")
})

test_that("validate_qpcr_config and the rules editor share one rule checker", {
  # The editor's problem for an empty pattern is also what validate_qpcr_config() rejects.
  base <- list(qpcr = test_qpcr_settings("surv"))
  base$qpcr$rules[[1]]$pattern <- ""
  expect_error(validate_qpcr_config(base), "rules\\[\\[1\\]\\]\\$pattern", class = "qpcr_config_error")
  expect_equal(find_rule_problem(list(match_type = "contains", pattern = "", sample_type = "x", role = "sample"))$field,
               "pattern")
  expect_null(find_rule_problem(list(match_type = "contains", pattern = "x", sample_type = "x", role = "sample")))
})

test_that("apply_cell_edit changes one cell using 0-based columns and 1-based rows", {
  tbl <- tibble::tibble(a = c("x", "y"), b = c("p", "q"))
  edited <- apply_cell_edit(tbl, row = 2, col = 1, value = "NEW")
  expect_equal(edited$b, c("p", "NEW"))
  expect_equal(tbl$b, c("p", "q"))                       # input is not modified
  # Out-of-range edits are ignored rather than crashing.
  expect_equal(apply_cell_edit(tbl, row = 9, col = 0, value = "z"), tbl)
  expect_equal(apply_cell_edit(tbl, row = 1, col = 9, value = "z"), tbl)
})

test_that("plate preview colours by sample type, unmatched red, blank grey", {
  wells <- prepared_wells("r2") |>
    classify_samples(default_rules()) |>
    dplyr::distinct(well_position, sample_name, sample_type)
  plot <- plot_platemap_preview(wells)
  expect_s3_class(plot, "ggplot")
  expect_equal(nrow(plot$data), 96)
  built_fill <- ggplot2::ggplot_build(plot)$data[[1]]
  unmatched_wells <- wells$well_position[!is.na(wells$sample_name) & is.na(wells$sample_type)]
  expect_true(length(unmatched_wells) > 0)
  expect_equal(unique(plot$data$status[plot$data$well_position %in% unmatched_wells]), "unmatched")
  # The red used for unmatched wells is in the fill scale.
  expect_true(qpcr_unmatched_colour %in% built_fill$fill)
})

test_that("rules can be saved to a preset file and loaded back", {
  shiny::testServer(mod_rules_server, args = list(
    wells = shiny::reactive(prepared_wells("surv")),
    initial_rules = shiny::reactive(default_rules())
  ), {
    # Save: the download handler writes the current rules with write_rules_preset().
    saved_path <- output$save_rules
    expect_equal(read_rules_preset(saved_path), session$returned())

    # Load: a preset with a single rule replaces the table.
    preset_path <- file.path(withr::local_tempdir(), "mine.yaml")
    write_rules_preset(tibble::tibble(match_type = "contains", pattern = "WNV",
                                      sample_type = "virus", role = "sample"), preset_path)
    session$setInputs(preset_file = list(datapath = preset_path, name = "mine.yaml"))
    expect_equal(nrow(session$returned()), 1)
    expect_equal(session$returned()$pattern, "WNV")
  })
})

test_that("a preset that cannot be read is explained inline and nothing changes", {
  shiny::testServer(mod_rules_server, args = list(
    wells = shiny::reactive(prepared_wells("surv")),
    initial_rules = shiny::reactive(default_rules())
  ), {
    bad_path <- file.path(withr::local_tempdir(), "bad.yaml")
    writeLines("just some text", bad_path)
    session$setInputs(preset_file = list(datapath = bad_path, name = "bad.yaml"))
    expect_equal(session$returned(), default_rules())
    expect_match(output$rule_problems$html, "bad.yaml")

    # A readable file whose rules are invalid is also refused, with the rule problem.
    invalid_path <- file.path(withr::local_tempdir(), "invalid.yaml")
    write_rules_preset(tibble::tibble(match_type = "contains", pattern = "x",
                                      sample_type = "t", role = "boss"), invalid_path)
    session$setInputs(preset_file = list(datapath = invalid_path, name = "invalid.yaml"))
    expect_equal(session$returned(), default_rules())
    expect_match(output$rule_problems$html, "boss")
  })
})

test_that("the unmatched list names each unmatched well once", {
  shiny::testServer(mod_rules_server, args = list(
    wells = shiny::reactive(prepared_wells("r2")),
    initial_rules = shiny::reactive(default_rules())
  ), {
    html <- output$unmatched_wells$html
    expect_match(html, "H7 \\(_p1_d6\\)")
  })
})

test_that("a changed initial rule set (e.g. an uploaded run.yaml) replaces the edits", {
  source_rules <- shiny::reactiveVal(default_rules())
  shiny::testServer(mod_rules_server, args = list(
    wells = shiny::reactive(prepared_wells("surv")), initial_rules = source_rules
  ), {
    session$setInputs(add_rule = 1)
    expect_equal(nrow(session$returned()), nrow(default_rules()) + 1)
    source_rules(default_rules()[1:2, ])
    session$flushReact()
    expect_equal(nrow(session$returned()), 2)
  })
})

test_that("list-of-maps rules (as in run.yaml) seed the editor too", {
  shiny::testServer(mod_rules_server, args = list(
    wells = shiny::reactive(prepared_wells("surv")),
    initial_rules = shiny::reactive(qpcr_default_settings(defaults_file())$rules)
  ), {
    expect_equal(session$returned(), default_rules())
  })
})

test_that("the visible rules table is redrawn when the initial rules change", {
  source_rules <- shiny::reactiveVal(default_rules())
  seen <- record_datatable_data()
  shiny::testServer(mod_rules_server, args = list(
    wells = shiny::reactive(prepared_wells("surv")), initial_rules = source_rules
  ), {
    invisible(output$rules_table)
    expect_equal(last_datatable_with(seen, "pattern")$pattern[1], "CSU")
    new_rules <- tibble::tibble(match_type = "contains", pattern = "QQQ_NEW",
                                sample_type = "fresh", role = "sample")
    source_rules(new_rules)
    session$flushReact()
    invisible(output$rules_table)
    # The table the browser is given now holds the new rule, not the old ones.
    expect_equal(last_datatable_with(seen, "pattern")$pattern, "QQQ_NEW")
    session$setInputs(rules_table_cell_edit = data.frame(row = 1, col = 1, value = "EDITED"))
    expect_equal(session$returned()$pattern, "EDITED")   # edits target the visible (new) rows
  })
})

test_that("pushing table changes to the browser keeps the row selection", {
  pushed <- list()
  testthat::local_mocked_bindings(
    replaceData = function(proxy, data, ..., clearSelection = "all") {
      pushed[[length(pushed) + 1]] <<- clearSelection
    },
    .package = "DT"
  )
  shiny::testServer(mod_rules_server, args = list(
    wells = shiny::reactive(prepared_wells("surv")),
    initial_rules = shiny::reactive(default_rules())
  ), {
    session$setInputs(rules_table_cell_edit = data.frame(row = 1, col = 1, value = "BOU2"))
    session$setInputs(rules_table_rows_selected = 2, move_up = 1)
    session$setInputs(remove_rule = 1)
  })
  expect_length(pushed, 3)
  expect_true(all(unlist(pushed) == "none"))
})

test_that("an empty sample type is reported as a rule problem", {
  rules <- default_rules()
  rules$sample_type[3] <- ""
  expect_match(describe_rule_problems(rules), "^Rule 3 \\(sample_type\\).*cannot be empty")
})

test_that("list_unmatched_wells is empty (not ' ()') when every named well matches", {
  matched <- prepared_wells("surv")                      # classified with the default rules
  expect_identical(list_unmatched_wells(matched), character())
  unmatched <- prepared_wells("r2") |> classify_samples(default_rules())
  expect_true(all(grepl("^[A-H][0-9]+ \\(.+\\)$", list_unmatched_wells(unmatched))))
})

test_that("the nothing-unmatched message is neutral, red only for unmatched wells", {
  shiny::testServer(mod_rules_server, args = list(
    wells = shiny::reactive(prepared_wells("surv")), initial_rules = shiny::reactive(default_rules())
  ), {
    expect_match(output$unmatched_wells$html, "Every named well matches a rule.")
    expect_no_match(output$unmatched_wells$html, "text-danger")
  })
})

test_that("the plate preview can drop the tile labels and carry the sample name as hover text", {
  wells <- prepared_wells("r2") |> classify_samples(default_rules()) |>
    dplyr::distinct(well_position, sample_name, sample_type)
  plot <- plot_platemap_preview(wells, show_names = FALSE, hover = TRUE)
  layer_geoms <- purrr::map_chr(plot$layers, ~ class(.x$geom)[[1]])
  expect_false("GeomText" %in% layer_geoms)                # no (overlapping) text on the tiles
  expect_true(any(grepl("^H7: _p1_d6", plot$data$text)))   # full name, well and type for the tooltip
  expect_true("GeomText" %in% purrr::map_chr(plot_platemap_preview(wells)$layers, ~ class(.x$geom)[[1]]))
  expect_s3_class(plotly::ggplotly(plot, tooltip = "text"), "plotly")
})

test_that("the table tabs keep their buttons below the tables (non-filling layout)", {
  rules_html <- as.character(mod_rules_ui("rules"))
  names_html <- as.character(mod_names_ui("names"))
  # Each DT sits in a box that does not fill/stretch with its card.
  expect_equal(lengths(regmatches(rules_html, gregexpr("qpcr-table-box", rules_html))), 1)
  expect_equal(lengths(regmatches(names_html, gregexpr("qpcr-table-box", names_html))), 3)  # 2 editors + preview
  expect_no_match(as.character(qpcr_app_ui()), "bslib-page-main.*html-fill-container.*rules-add_rule")
})
