# Tests for R/qpcr_config.R: config merge, validate_qpcr_config(), analyse_qpcr_run()
# and make_qpcr_plots(). Fixture runs and settings come from helper-qpcr.R.
# (The "bundle contains every promised file" check lives in test-qpcr_export.R, where the
# export_run_bundle() test now runs on analyse_qpcr_run() + make_qpcr_plots() output.)

# A minimal valid config for validate_qpcr_config(), built on the r1 fixture settings.
valid_test_config <- function() list(qpcr = test_qpcr_settings("r1"))

test_that("load_config keeps the run's own rules list", {
  d <- withr::local_tempdir()
  yaml::write_yaml(list(analysis_name = "x", input_path = ".", output_dir = ".",
                        qpcr = list(ignore_case = TRUE, rules_preset = "p.yaml")), file.path(d, "default.yaml"))
  yaml::write_yaml(list(qpcr = list(rules = list(
    list(match_type = "contains", pattern = "a", sample_type = "A", role = "sample"),
    list(match_type = "contains", pattern = "b", sample_type = "B", role = "sample")))), file.path(d, "run.yaml"))
  cfg <- load_config(file.path(d, "run.yaml"), defaults_path = file.path(d, "default.yaml"))
  expect_length(cfg$qpcr$rules, 2); expect_true(cfg$qpcr$ignore_case)
})

test_that("shipped default.yaml has no array keys", {
  d <- yaml::read_yaml(test_path("../../modules/quantstudio/config/default.yaml"))
  # `[[` not `$`: `d$qpcr$rules` would partially match the `rules_preset` key.
  expect_null(d$qpcr[["rules"]]); expect_null(d$qpcr[["fields"]])
})

test_that("validate_qpcr_config catches bad rules and regex groups", {
  base <- list(qpcr = list(
    results_file = qpcr_fixture("r1_stdcurve.xls"), platemap_file = qpcr_fixture("r1_platemap.csv"),
    rules = list(list(match_type = "begins", pattern = "x", sample_type = "s", role = "sample")),
    timepoint = list(mode = "simple", pattern = "_d"), figures = list(y_var = "cq")
  ))
  expect_error(validate_qpcr_config(base), "match_type")
  base$qpcr$rules[[1]]$match_type <- "starts_with"
  base$qpcr$timepoint <- list(mode = "regex", pattern = "_d\\d+")
  expect_error(validate_qpcr_config(base), "capture group")
})

test_that("validate_qpcr_config returns a valid config invisibly", {
  config <- valid_test_config()
  expect_invisible(validate_qpcr_config(config))
  expect_identical(validate_qpcr_config(config), config)
})

test_that("validate_qpcr_config rejects an unknown rule role", {
  config <- valid_test_config()
  config$qpcr$rules[[2]]$role <- "control"
  expect_error(validate_qpcr_config(config), "rules\\[\\[2\\]\\]\\$role", class = "qpcr_config_error")
  # The class is on the error itself (not wrapped), so the app can catch it.
  caught <- tryCatch(validate_qpcr_config(config), qpcr_config_error = function(e) "caught")
  expect_equal(caught, "caught")
})

test_that("validate_qpcr_config rejects a rule missing a key", {
  config <- valid_test_config()
  config$qpcr$rules[[2]]$sample_type <- NULL
  expect_error(validate_qpcr_config(config), "sample_type", class = "qpcr_config_error")
})

test_that("validate_qpcr_config rejects field names that clash with existing columns", {
  config <- valid_test_config()
  config$qpcr$fields <- list(list(name = "target", mode = "simple", pattern = "_t", type = "text"))
  expect_error(validate_qpcr_config(config), "target", class = "qpcr_config_error")
  config$qpcr$fields <- list(list(name = "timepoint_day", mode = "simple", pattern = "_x"))
  expect_error(validate_qpcr_config(config), "timepoint_day", class = "qpcr_config_error")
})

test_that("validate_qpcr_config rejects field names that clash with replicate-summary columns", {
  # summarise_replicates() adds these columns; a field with the same name would be overwritten.
  config <- valid_test_config()
  config$qpcr$fields <- list(list(name = "n_wells", mode = "simple", pattern = "_n"))
  expect_error(validate_qpcr_config(config), "n_wells", class = "qpcr_config_error")
  config$qpcr$fields <- list(list(name = "mean_cq", mode = "simple", pattern = "_m"))
  expect_error(validate_qpcr_config(config), "mean_cq", class = "qpcr_config_error")
})

test_that("validate_qpcr_config checks input files and y_var", {
  config <- valid_test_config()
  config$qpcr$results_file <- "no/such/file.xls"
  expect_error(validate_qpcr_config(config), "results_file", class = "qpcr_config_error")
  config <- valid_test_config()
  config$qpcr$figures$y_var <- "copies"
  expect_error(validate_qpcr_config(config), "y_var", class = "qpcr_config_error")
})

test_that("check_files = FALSE skips only the file-existence checks", {
  config <- valid_test_config()
  config$qpcr$results_file <- "no/such/file.xls"
  config$qpcr$platemap_file <- NULL
  expect_invisible(validate_qpcr_config(config, check_files = FALSE))
  # Every other check still runs.
  config$qpcr$figures$y_var <- "copies"
  expect_error(validate_qpcr_config(config, check_files = FALSE), "y_var", class = "qpcr_config_error")
})

test_that("grouping_field_names keeps fields unless group is FALSE", {
  fields <- list(
    list(name = "plate", mode = "simple", pattern = "_p", group = FALSE),
    list(name = "dose", mode = "simple", pattern = "_u"),
    list(name = "rep", mode = "simple", pattern = "_r", group = TRUE)
  )
  expect_equal(grouping_field_names(fields), c("dose", "rep"))
  expect_equal(grouping_field_names(list()), character())
  expect_equal(grouping_field_names(NULL), character())
})

test_that("validate_qpcr_config checks `group` and refuses to colour by a non-grouping field", {
  qp <- test_qpcr_settings("r2")
  expect_invisible(validate_qpcr_config(list(qpcr = qp)))
  bad_group <- qp; bad_group$fields[[1]]$group <- "no"
  expect_error(validate_qpcr_config(list(qpcr = bad_group)), "group", class = "qpcr_config_error")
  for (aesthetic in c("colour", "linetype", "facet")) {
    bad_figures <- qp; bad_figures$figures[[aesthetic]] <- "plate"
    expect_error(validate_qpcr_config(list(qpcr = bad_figures)), "plate", class = "qpcr_config_error")
  }
  # Colouring by a grouping field is fine.
  ok <- qp; ok$fields[[1]]$group <- TRUE; ok$figures$colour <- "plate"
  expect_invisible(validate_qpcr_config(list(qpcr = ok)))
})

test_that("validate_qpcr_config checks figures$nd_cq is a single positive number", {
  qp <- test_qpcr_settings("r1")
  qp$figures$nd_cq <- 40
  expect_invisible(validate_qpcr_config(list(qpcr = qp)))
  for (bad in list(0, -3, "40", c(40, 45), NA_real_, Inf)) {
    qp$figures$nd_cq <- bad
    expect_error(validate_qpcr_config(list(qpcr = qp)), "nd_cq", class = "qpcr_config_error")
  }
})

test_that("analyse_qpcr_run summarises by grouping fields only (plate does not split samples)", {
  qp <- test_qpcr_settings("r2")
  a <- analyse_qpcr_run(qp$results_file, qp$platemap_file, qp)
  expect_true("plate" %in% names(a$wells))
  expect_false("plate" %in% names(a$summary))
  expect_equal(nrow(dplyr::filter(a$summary, base_name == "CSU8660", timepoint_label == "d0")), 1)
})

test_that("resolve_y_var falls back to Cq unless every plotted target has copies", {
  # R1 has a valid curve; R2 does not; a run without timepoints has nothing to fall back for.
  r1 <- prepared_wells("r1"); r2 <- prepared_wells("r2")
  expect_equal(resolve_y_var(r1, assess_standard_curve(r1), "log10_quantity"), "log10_quantity")
  expect_equal(resolve_y_var(r2, assess_standard_curve(r2), "log10_quantity"), "cq")
  expect_equal(resolve_y_var(r2, assess_standard_curve(r2), "cq"), "cq")
  surv <- prepared_wells("surv")
  expect_equal(resolve_y_var(surv, assess_standard_curve(surv), "log10_quantity"), "log10_quantity")
})

test_that("html and png figures use the same y variable when copies are unavailable", {
  skip_if_not(pandoc_is_available(), "pandoc not available")
  qp <- test_qpcr_settings("r2"); qp$figures$y_var <- "log10_quantity"
  a <- analyse_qpcr_run(qp$results_file, qp$platemap_file, qp)
  out <- withr::local_tempdir()
  expect_message(plots <- make_qpcr_plots(a, qp), "Cq")
  expect_no_message(paths <- save_qpcr_outputs(plots, list(), out, qp$figures, analysis = a, qpcr = qp))
  expect_equal(plots$timecourse$scales$get_scales("y")$name, "Cq")
  html <- paste(readLines(file.path(out, "timecourse.html"), warn = FALSE), collapse = "")
  # Tooltips of the means name the plotted scale.
  expect_match(html, "mean Cq")
  expect_no_match(html, "mean log10 copies")
})

test_that("make_qpcr_plots passes nd_cq to the timecourse", {
  qp <- test_qpcr_settings("r2"); qp$figures$nd_cq <- 45
  a <- analyse_qpcr_run(qp$results_file, qp$platemap_file, qp)
  expect_match(make_qpcr_plots(a, qp)$timecourse$labels$caption, "plotted at Cq 45")
  qp$figures$nd_cq <- NULL   # missing -> 40
  expect_match(make_qpcr_plots(a, qp)$timecourse$labels$caption, "plotted at Cq 40")
})

test_that("make_qpcr_plots moves non-detects above the measured Cq when nd_cq would hide them (one message)", {
  # R2's latest detected Cq on the timecourse is 37.86, so nd_cq = 37 would draw non-detects
  # among real measurements; they go to max(37, ceiling(37.86) + 1) = 39 instead.
  qp <- test_qpcr_settings("r2"); qp$figures$nd_cq <- 37
  a <- analyse_qpcr_run(qp$results_file, qp$platemap_file, qp)
  messages <- testthat::capture_messages(plots <- make_qpcr_plots(a, qp))
  expect_length(messages, 1)
  expect_match(messages, "Cq 39")
  expect_match(plots$timecourse$labels$caption, "plotted at Cq 39")
  # No collision at the default 40: no message, caption says 40.
  qp$figures$nd_cq <- 40
  expect_no_message(plots_40 <- make_qpcr_plots(a, qp))
  expect_match(plots_40$timecourse$labels$caption, "plotted at Cq 40")
})

test_that("the shipped default and R2 configs colour by sample and do not group by plate", {
  defaults <- yaml::read_yaml(test_path("../../modules/quantstudio/config/default.yaml"))$qpcr
  expect_equal(defaults$figures$colour, "base_name")
  expect_equal(defaults$figures$nd_cq, 40)
  r2 <- yaml::read_yaml(test_path("../../modules/quantstudio/config/params_iso-r2.yaml"))$qpcr
  expect_equal(r2$figures$colour, "base_name")
  expect_false(r2$fields[[1]]$group)
  expect_equal(r2$fields[[1]]$name, "plate")
})

test_that("rules come from rules_preset when the config has none", {
  qp <- test_qpcr_settings("r1")
  qp$rules <- NULL
  qp$rules_preset <- "inst/presets/qpcr_rules_default.yaml"
  expected <- read_rules_preset(system.file("presets/qpcr_rules_default.yaml", package = "labtools"))
  expect_equal(resolve_qpcr_rules(qp), expected)
  # The preset rules are validated too.
  expect_invisible(validate_qpcr_config(list(qpcr = qp)))
})

test_that("analyse + plot end-to-end on all three runs", {
  for (run in c("surv", "r1", "r2")) {
    qp <- test_qpcr_settings(run)           # helper: fixture paths + preset/rules + timepoint/fields
    a <- analyse_qpcr_run(qp$results_file, qp$platemap_file, qp)
    expect_named(a, c("wells", "qc", "curve_status", "summary"))
    expect_named(make_qpcr_plots(a, qp), c("timecourse", "overview", "standard_curve", "platemap_heatmap"))
  }
})

test_that("a run with no timepoints gets a placeholder timecourse", {
  qp <- test_qpcr_settings("surv")
  a <- analyse_qpcr_run(qp$results_file, qp$platemap_file, qp)
  plots <- make_qpcr_plots(a, qp)
  expect_s3_class(plots$timecourse, "ggplot")
  expect_match(ggplot2::layer_data(plots$timecourse, 1)$label, "No timepoints found")
  # The placeholder saves to png and pdf without device warnings (e.g. text encoding).
  out <- withr::local_tempdir()
  expect_no_warning(save_qpcr_outputs(plots, list(), out, qp$figures))
})

test_that("log10 copies are plotted only when every plotted target has copies", {
  # R1: valid standard curve -> copies available -> log10 axis.
  qp <- test_qpcr_settings("r1")
  qp$figures$y_var <- "log10_quantity"
  a <- analyse_qpcr_run(qp$results_file, qp$platemap_file, qp)
  expect_equal(make_qpcr_plots(a, qp)$timecourse$scales$get_scales("y")$name, "log10 copies")

  # R2: standards conflict with the platemap -> copies unavailable -> falls back to Cq.
  qp <- test_qpcr_settings("r2")
  qp$figures$y_var <- "log10_quantity"
  a <- analyse_qpcr_run(qp$results_file, qp$platemap_file, qp)
  expect_message(plots <- make_qpcr_plots(a, qp), "Cq")
  expect_equal(plots$timecourse$scales$get_scales("y")$name, "Cq")
})

test_that("unclassified wells block plotting but not analysis", {
  qp <- test_qpcr_settings("r2"); qp$rules <- head(qp$rules, -1)   # drop the "_" rule
  a <- analyse_qpcr_run(qp$results_file, qp$platemap_file, qp)
  expect_true(any(a$qc$check == "unclassified"))
  expect_error(make_qpcr_plots(a, qp), class = "qpcr_unclassified_error")
})

test_that("qpcr_default_settings gives the qpcr block with the preset rules filled in", {
  settings <- qpcr_default_settings(test_path("../../modules/quantstudio/config/default.yaml"))
  expect_equal(settings$timepoint$pattern, "_d")
  expect_true(settings$ignore_case)
  # Rules: a list of maps equal to the preset file, never a tibble.
  preset <- yaml::read_yaml(system.file("presets/qpcr_rules_default.yaml", package = "labtools"))
  expect_equal(settings$rules, preset)
  expect_equal(settings$fields, list())
  # The result is usable as it stands: rules_from_config() accepts it.
  expect_gt(nrow(rules_from_config(settings$rules)), 0)
})

test_that("qpcr_default_settings explains a missing defaults file", {
  expect_error(qpcr_default_settings(file.path(withr::local_tempdir(), "nope.yaml")),
               "not found")
})

test_that("classify_and_parse_wells classifies, parses and treats missing fields as none", {
  qp <- test_qpcr_settings("r1"); qp$fields <- NULL
  joined <- qp$results_file |>
    read_quantstudio_results() |>
    join_platemap(read_platemap(qp$platemap_file))
  out <- classify_and_parse_wells(joined, qp)
  expect_true(all(c("role", "sample_type", "base_name", "timepoint_label") %in% names(out)))
  expect_equal(out, prepared_wells("r1"))
})

test_that("an explicit null in a params file (facet: ~) overrides the default instead of being dropped", {
  d <- withr::local_tempdir()
  file.copy(test_path("../../modules/quantstudio/config/default.yaml"), file.path(d, "default.yaml"))
  settings <- test_qpcr_settings("r2")
  settings$figures <- list(y_var = "cq", reverse_cq_axis = TRUE, colour = "base_name", facet = NULL,
                           linetype = "target", width = 8, height = 6, dpi = 72)
  params_path <- file.path(d, "params_x.yaml")
  write_run_config(list(analysis_name = "x", output_dir = "out/", qpcr = settings), params_path)
  expect_match(paste(readLines(params_path), collapse = "\n"), "facet: ~")

  cfg <- load_config(params_path, file.path(d, "default.yaml"))
  expect_true("facet" %in% names(cfg$qpcr$figures))           # the key survives ...
  expect_null(cfg$qpcr$figures$facet)                          # ... as NULL, not "target"
  expect_equal(cfg$qpcr$figures$linetype, "target")
  # ... and the pipeline's figures really have no panels.
  analysis <- analyse_qpcr_run(settings$results_file, settings$platemap_file, cfg$qpcr)
  plots <- make_qpcr_plots(analysis, cfg$qpcr)
  expect_s3_class(plots$timecourse$facet, "FacetNull")
})

test_that("validate_qpcr_config rejects settings that a `~` has blanked (detection, standards, ignore_case)", {
  blank <- function(...) {
    config <- valid_test_config()
    config$qpcr[names(list(...))] <- list(...)
    config
  }
  expect_error(validate_qpcr_config(blank(detection = NULL)), "require_amp", class = "qpcr_config_error")
  expect_error(validate_qpcr_config(blank(detection = list(require_amp = NULL))), "require_amp",
               class = "qpcr_config_error")
  expect_error(validate_qpcr_config(blank(detection = list(require_amp = "yes"))), "require_amp",
               class = "qpcr_config_error")
  expect_error(validate_qpcr_config(blank(standards = NULL)), "min_detected", class = "qpcr_config_error")
  expect_error(validate_qpcr_config(blank(standards = list(min_detected = -1))), "min_detected",
               class = "qpcr_config_error")
  expect_error(validate_qpcr_config(blank(ignore_case = NULL)), "ignore_case", class = "qpcr_config_error")
  expect_invisible(validate_qpcr_config(valid_test_config()))
})

test_that("a params file with `detection: ~` fails the pipeline's checks with a plain message", {
  d <- withr::local_tempdir()
  file.copy(test_path("../../modules/quantstudio/config/default.yaml"), file.path(d, "default.yaml"))
  settings <- test_qpcr_settings("r1")
  writeLines(c("analysis_name: x", "output_dir: out/", "qpcr:",
               paste0("  results_file: ", settings$results_file),
               paste0("  platemap_file: ", settings$platemap_file), "  detection: ~"),
             file.path(d, "params_x.yaml"))
  cfg <- load_config(file.path(d, "params_x.yaml"), file.path(d, "default.yaml"))
  expect_error(validate_qpcr_config(cfg), "require_amp", class = "qpcr_config_error")
})

# ---- the packaged qPCR defaults (inst/config/qpcr_default.yaml) and the run-config layering ----

test_that("the packaged qPCR defaults file is found and holds the documented values", {
  # qpcr_defaults_path() uses system.file(), which pkgload shims under load_all().
  path <- qpcr_defaults_path()
  expect_true(file.exists(path))
  expect_equal(basename(path), "qpcr_default.yaml")
  qpcr <- yaml::read_yaml(path)$qpcr
  # Pin every default: a changed value here changes every plate and the app's starting point.
  expect_true(qpcr$ignore_case)
  expect_equal(qpcr$timepoint, list(mode = "simple", pattern = "_d", reference_labels = list("_S" = "S")))
  expect_true(qpcr$detection$require_amp)
  expect_equal(qpcr$standards$min_detected, 3)
  expect_equal(qpcr$figures$y_var, "cq")
  expect_true(qpcr$figures$reverse_cq_axis)
  expect_equal(qpcr$figures$colour, "base_name")
  expect_true("linetype" %in% names(qpcr$figures)); expect_null(qpcr$figures$linetype)
  expect_equal(qpcr$figures$facet, "target")
  expect_equal(qpcr$figures$nd_cq, 40)
  expect_equal(qpcr$figures[c("width", "height", "dpi")], list(width = 8, height = 6, dpi = 300))
  expect_equal(qpcr$rules_preset, "inst/presets/qpcr_rules_default.yaml")
  # Lists of items are never defaults (modifyList cannot merge them).
  expect_null(qpcr[["rules"]]); expect_null(qpcr[["fields"]])
})

test_that("qpcr_defaults_path explains a package without the defaults file", {
  # `stats` has no config/qpcr_default.yaml, like a broken or partial install of labtools.
  expect_error(qpcr_defaults_path(package = "stats"), "qpcr_default.yaml", class = "qpcr_config_error")
})

test_that("the module default.yaml no longer holds a qpcr block", {
  module_defaults <- yaml::read_yaml(test_path("../../modules/quantstudio/config/default.yaml"))
  expect_null(module_defaults[["qpcr"]])
  expect_named(module_defaults, c("analysis_name", "input_path", "output_dir"))
})

test_that("qpcr_default_settings reads the packaged defaults when no path is given", {
  expect_equal(qpcr_default_settings(), qpcr_default_settings(qpcr_defaults_path()))
  expect_equal(qpcr_default_settings()$figures$nd_cq, 40)
})

test_that("load_qpcr_run_config layers package defaults < module defaults < params", {
  d <- withr::local_tempdir()
  package_path <- file.path(d, "qpcr_default.yaml")
  module_path <- file.path(d, "default.yaml")
  params_path <- file.path(d, "params_x.yaml")
  writeLines(c("qpcr:", "  ignore_case: true",
               "  standards: {min_detected: 3}",
               "  figures: {y_var: cq, colour: base_name, facet: target, dpi: 300}"), package_path)
  # The module file overrides one package key and adds the required top-level keys.
  writeLines(c("analysis_name: mod", "input_path: in/", "output_dir: out/",
               "qpcr:", "  standards: {min_detected: 2}"), module_path)
  # The params file overrides the module, a package key, and blanks `facet` with `~`.
  writeLines(c("analysis_name: run_x", "qpcr:", "  standards: {min_detected: 5}",
               "  figures: {dpi: 72, facet: ~}"), params_path)

  cfg <- load_qpcr_run_config(params_path, module_path, package_path)
  expect_equal(cfg$analysis_name, "run_x")                    # params > module
  expect_equal(cfg$output_dir, "out/")                        # module kept
  expect_equal(cfg$qpcr$standards$min_detected, 5)            # params > module > package
  expect_true(cfg$qpcr$ignore_case)                           # package kept
  expect_equal(cfg$qpcr$figures$dpi, 72)
  expect_equal(cfg$qpcr$figures$colour, "base_name")
  expect_true("facet" %in% names(cfg$qpcr$figures))           # explicit null is KEPT ...
  expect_null(cfg$qpcr$figures$facet)                         # ... not restored to "target"

  # Without a params override the module value wins over the package value.
  writeLines("analysis_name: run_y", params_path)
  expect_equal(load_qpcr_run_config(params_path, module_path, package_path)$qpcr$standards$min_detected, 2)
  # The top-level keys keep the module file's order, with qpcr last (as the run logs show it).
  expect_equal(names(load_qpcr_run_config(params_path, module_path, package_path))[1:4],
               c("analysis_name", "input_path", "output_dir", "qpcr"))
})

test_that("load_qpcr_run_config with the shipped files equals the old single-file merge", {
  # The values the module default.yaml used to hold under `qpcr:` now come from the package
  # file; a params file loaded through both layers gets them unchanged.
  cfg <- load_qpcr_run_config(test_path("../../modules/quantstudio/config/params_iso-r1.yaml"),
                              test_path("../../modules/quantstudio/config/default.yaml"))
  expect_equal(cfg$qpcr$figures$nd_cq, 40)
  expect_equal(cfg$qpcr$timepoint$pattern, "_d")
  expect_invisible(validate_qpcr_config(cfg, check_files = FALSE))
})

test_that("load_qpcr_run_config rejects a run without the required top-level keys", {
  d <- withr::local_tempdir()
  writeLines("analysis_name: m", file.path(d, "default.yaml"))
  writeLines("qpcr: {ignore_case: true}", file.path(d, "params_x.yaml"))
  expect_error(load_qpcr_run_config(file.path(d, "params_x.yaml"), file.path(d, "default.yaml")),
               "output_dir")
})
