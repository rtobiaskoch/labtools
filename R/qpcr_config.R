# qpcr_config.R -- check a qPCR run config and turn it into an analysis and figures.
#
# The Shiny app and the {targets} pipeline share one config shape (see
# modules/quantstudio/config/default.yaml and run.yaml). This file holds:
#   * validate_qpcr_config()  checks the `qpcr:` block before anything is read,
#   * resolve_qpcr_rules()    gives the rules tibble (from the config or the rules preset),
#   * analyse_qpcr_run()      read -> join platemap -> classify -> parse names -> QC,
#                             standard-curve check and replicate summary,
#   * make_qpcr_plots()       the three figures, with the y-axis and "no timepoints"
#                             fallbacks the app and pipeline both need.
# Nothing here writes to disk.

# ---- vocabularies (single source of truth for this file) ----------------------------

# Allowed values of a rule's `match_type` (mirrors match_rule()) and `role` (the roles the
# QC, summary and plot code rely on).
qpcr_match_types <- c("starts_with", "contains", "ends_with", "regex")
qpcr_roles <- c("sample", "standard", "neg_control", "pos_control")

# Allowed `figures$y_var` values (mirrors plot_timecourse()).
qpcr_y_vars <- c("cq", "log10_quantity")

# Columns the reader, platemap join, classifier, name parser and gate_copies() (R/qpcr_qc.R)
# already create. A name
# field with one of these names would be silently renamed by dplyr::bind_cols(), so
# validate_qpcr_config() rejects it. The replicate-summary columns
# (`qpcr_summary_columns`, R/qpcr_summarise.R) are reserved too; they are added at check
# time in check_one_field() because qpcr_summarise.R is loaded after this file.
qpcr_reserved_columns <- c(
  "well_position", "target", "task", "reporter", "cq_raw", "cq", "quantity", "slope",
  "intercept", "r2", "efficiency", "amp_status", "format", "omit", "detected", "inconclusive",
  "sample_name", "sample_type", "role", "base_name", "timepoint_label", "timepoint_day",
  "timepoint_x", "copies_available"
)

# Message shown in place of the timecourse when no sample name has a timepoint.
# ASCII " - " rather than an em dash: the default pdf() device cannot encode U+2014 and
# warns when the figure is saved.
qpcr_no_timepoint_message <- "No timepoints found in sample names - check the timepoint pattern."

# ---- internal helpers ---------------------------------------------------------------

# Stop with a config error. Every message starts with the offending key (e.g.
# "qpcr$rules[[2]]$role") so the user knows exactly which line of run.yaml to fix.
abort_config <- function(key, problem) {
  rlang::abort(paste0("`", key, "` ", problem), class = "qpcr_config_error")
}

# TRUE for a single colour R can draw: a hex code ("#D7301F") or a colour name ("red").
is_colour <- function(x) {
  is.character(x) && length(x) == 1 && !is.na(x) &&
    tryCatch({ grDevices::col2rgb(x); TRUE }, error = function(e) FALSE)
}

#' Find the rules preset file
#'
#' Uses `path` as given when it exists relative to the working directory (the pipeline
#' runs from the project root, where `inst/presets/...` exists). Otherwise looks it up in
#' the installed package, so `"inst/presets/qpcr_rules_default.yaml"` also works from an
#' installed copy of labtools (e.g. the hosted app).
#'
#' @param path Path from `config$qpcr$rules_preset`.
#' @return The path of an existing file.
#' @noRd
resolve_rules_preset_path <- function(path) {
  if (is.null(path) || length(path) != 1 || is.na(path) || !nzchar(path)) {
    abort_config("qpcr$rules_preset", "is missing, and the config has no `rules` either.")
  }
  if (file.exists(path)) {
    return(path)
  }
  installed_path <- system.file(sub("^inst/", "", path), package = "labtools")
  if (!nzchar(installed_path)) {
    abort_config("qpcr$rules_preset", paste0("file not found: '", path, "'."))
  }
  installed_path
}

# The run's rules as a list of rule maps (the YAML shape), whichever form they came in:
# a list of maps (run.yaml), a tibble (the app's rules editor) or, when the config has no
# `rules`, the preset file. `qpcr` is the config's qpcr block; `preset_path` lets the
# targets pipeline pass a tracked file target instead of resolving the path itself.
qpcr_rule_list <- function(qpcr, preset_path = NULL) {
  # `[[` (not `$`): `qpcr$rules` would partially match `rules_preset` when `rules` is absent.
  rules <- qpcr[["rules"]]
  if (is.data.frame(rules)) {
    # One named list per row: the same shape as a rules preset.
    return(purrr::pmap(rules, list))
  }
  if (!is.null(rules)) {
    return(rules)
  }
  yaml::read_yaml(preset_path %||% resolve_rules_preset_path(qpcr$rules_preset))
}

# The first problem with one rule, or NULL when the rule is fine. This is the ONE place
# that knows what a valid rule looks like: validate_qpcr_config() (via check_one_rule())
# and the Shiny rules editor both call it. `rule` is a list/row with the four rule keys.
# Returns list(field, text): `field` is the offending key (NULL when keys are missing) and
# `text` a plain-language sentence that reads after it, e.g. "'x' is not allowed. ...".
find_rule_problem <- function(rule) {
  # A blank or NA cell counts as an empty string.
  is_blank <- function(value) is.null(value) || length(value) != 1 || is.na(value) || !nzchar(value)

  missing_keys <- setdiff(qpcr_rule_columns, names(rule))
  if (length(missing_keys) > 0) {
    return(list(field = NULL, text = paste0("is missing: ", paste(missing_keys, collapse = ", "), ".")))
  }
  if (!rule$match_type %in% qpcr_match_types) {
    return(list(field = "match_type", text = paste0(
      "'", rule$match_type, "' is not allowed. Use one of: ",
      paste(qpcr_match_types, collapse = ", "), "."
    )))
  }
  if (!rule$role %in% qpcr_roles) {
    return(list(field = "role", text = paste0(
      "'", rule$role, "' is not allowed. Use one of: ", paste(qpcr_roles, collapse = ", "), "."
    )))
  }
  if (is_blank(rule$pattern)) {
    return(list(field = "pattern", text = "cannot be empty. Type the text to look for."))
  }
  # The sample type is the label on the plots, so it needs some text.
  if (is_blank(rule$sample_type)) {
    return(list(field = "sample_type", text = "cannot be empty. Type the label to show on plots."))
  }
  NULL
}

# Check one rule map; `i` is its position, used in the error message.
check_one_rule <- function(rule, i) {
  key <- paste0("qpcr$rules[[", i, "]]")
  problem <- find_rule_problem(rule)
  if (!is.null(problem)) {
    abort_config(if (is.null(problem$field)) key else paste0(key, "$", problem$field), problem$text)
  }
  invisible(rule)
}

# Check a timepoint or field pattern by building its regex with the same helper
# parse_name_fields() uses (build_token_regex() in R/qpcr_names.R): an empty pattern, an
# unknown mode/type, an invalid regex or a regex without exactly one capture group all fail.
check_name_pattern <- function(key, mode, pattern, type = "number", ignore_case = TRUE) {
  tryCatch(
    build_token_regex(mode %||% "simple", pattern, type = type, ignore_case = ignore_case),
    qpcr_name_error = function(e) abort_config(key, conditionMessage(e))
  )
  invisible(pattern)
}

# Check one name field; `i` is its position, used in the error message.
check_one_field <- function(field, i, ignore_case) {
  key <- paste0("qpcr$fields[[", i, "]]")
  field_name <- field$name %||% ""
  if (!nzchar(field_name)) {
    abort_config(paste0(key, "$name"), "is missing.")
  }
  if (field_name %in% c(qpcr_reserved_columns, qpcr_summary_columns)) {
    abort_config(paste0(key, "$name"), paste0(
      "'", field_name, "' is already a column of the wells or replicate-summary table. ",
      "Choose another name."
    ))
  }
  # `group` is optional (default TRUE); when given it must be exactly TRUE or FALSE.
  if (!is.null(field$group) &&
      !(is.logical(field$group) && length(field$group) == 1 && !is.na(field$group))) {
    abort_config(paste0(key, "$group"), "must be TRUE or FALSE.")
  }
  check_name_pattern(paste0(key, "$pattern"), field$mode, field$pattern,
                     type = field$type %||% "number", ignore_case = ignore_case)
}

# TRUE when every target plotted on the timecourse has copies available.
# `wells` is the analysed wells tibble; `curve_status` comes from assess_standard_curve().
copies_available_for_plot <- function(wells, curve_status) {
  # The timecourse only draws wells with a timepoint (plot_timecourse()).
  plotted_targets <- unique(wells$target[!is.na(wells$timepoint_label)])
  targets_with_copies <- curve_status$target[curve_status$copies_available %in% TRUE]
  length(plotted_targets) > 0 && all(plotted_targets %in% targets_with_copies)
}

# The y variable the timecourse actually uses. `requested` is `figures$y_var`; copies
# ("log10_quantity") are only used when every plotted target has them (see
# copies_available_for_plot()), otherwise Cq. The ONE place that rule lives: the png/pdf
# figures (make_qpcr_plots()) and the html figures (save_qpcr_outputs()) both call it.
# `wells` is the analysed wells tibble, `curve_status` from assess_standard_curve().
resolve_y_var <- function(wells, curve_status, requested) {
  has_timepoints <- !all(is.na(wells$timepoint_label))
  if (identical(requested, "log10_quantity") && has_timepoints &&
      !copies_available_for_plot(wells, curve_status)) {
    return("cq")
  }
  requested
}

# A blank ggplot that says why there is no timecourse (used for runs whose sample names
# carry no timepoint, e.g. a surveillance plate).
plot_no_timepoints <- function() {
  ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0, y = 0, label = qpcr_no_timepoint_message, size = 5) +
    ggplot2::theme_classic() +
    ggplot2::theme(
      axis.line = ggplot2::element_blank(), axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(), axis.title = ggplot2::element_blank()
    )
}

# ---- exported functions -------------------------------------------------------------

#' Names of the name fields that split samples into groups
#'
#' A name field may carry `group: false` (e.g. the plate in `CSU4964_p1_d2`): it is parsed
#' and removed from `base_name`, and stays a column of the wells, but it must never split
#' replicates, plot lines or plot aesthetics. This is the ONE place that decides which
#' fields do; pass the result to [summarise_replicates()].
#'
#' @param fields List of field maps (`name`, `mode`, `pattern`, `type`, optional `group`),
#'   or `NULL`.
#' @return Character vector of the names of fields whose `group` is not `FALSE`
#'   (`character(0)` when there are none).
#' @export
grouping_field_names <- function(fields) {
  # `group` missing (NULL) counts as TRUE; only an explicit FALSE opts a field out.
  grouping <- purrr::keep(fields %||% list(), function(field) !isFALSE(field$group))
  purrr::map_chr(grouping, "name")
}

#' Validate the qPCR block of a run config
#'
#' Checks, in order: the results and platemap files exist; every rule (from
#' `qpcr$rules`, or from `qpcr$rules_preset` when the config has none) has `match_type`,
#' `pattern`, `sample_type` and `role`, with an allowed `match_type` and `role`; the
#' `ignore_case` and `detection$require_amp` are true/false, `detection$count_inconclusive`
#' (optional) is true/false and `standards$min_detected` is a number; the timepoint and each name field have a usable pattern (in regex mode, exactly one
#' capture group); field names are unique and do not clash with columns the analysis
#' already creates; a field's `group`, when given, is `TRUE` or `FALSE`; `figures$y_var`
#' is `"cq"` or `"log10_quantity"`; `figures$nd_cq`, when given, is a single positive,
#' finite number; and `figures$colour`, `linetype` and `facet` do not name a `group: false` field.
#'
#' @param config Named list, the run config (e.g. from [load_config()]).
#' @param check_files `TRUE` (default) to check that the results and platemap files exist.
#'   The app passes `FALSE` to check an uploaded settings file whose file paths point to
#'   another computer; every other check still runs.
#' @return `config`, invisibly. Otherwise an error of class `qpcr_config_error` whose
#'   message starts with the offending key, e.g. `` `qpcr$rules[[1]]$match_type` ``.
#' @export
validate_qpcr_config <- function(config, check_files = TRUE) {
  qpcr <- config$qpcr
  if (is.null(qpcr)) {
    abort_config("qpcr", "section is missing from the config.")
  }

  # The checks below use plain `for` loops on purpose: purrr::walk()/iwalk() wrap errors
  # in `purrr_error_indexed`, which hides the `qpcr_config_error` class from tryCatch()
  # and adds "In index: 2" noise (same reason as classify_samples() in R/qpcr_rules.R).

  # ---- input files ----
  for (key in if (check_files) c("results_file", "platemap_file") else character()) {
    path <- qpcr[[key]]
    if (is.null(path) || length(path) != 1 || !file.exists(path)) {
      abort_config(paste0("qpcr$", key), paste0("file not found: '", path %||% "", "'."))
    }
  }

  # ---- rules ----
  rule_list <- qpcr_rule_list(qpcr)
  if (length(rule_list) == 0) {
    abort_config("qpcr$rules", "is empty: add at least one rule.")
  }
  # `i` is passed so errors can name the rule number.
  for (i in seq_along(rule_list)) check_one_rule(rule_list[[i]], i)

  # ---- timepoint and name fields ----
  ignore_case <- qpcr$ignore_case %||% TRUE
  check_name_pattern("qpcr$timepoint$pattern", qpcr$timepoint$mode, qpcr$timepoint$pattern,
                     ignore_case = ignore_case)
  fields <- qpcr$fields %||% list()
  for (i in seq_along(fields)) check_one_field(fields[[i]], i, ignore_case = ignore_case)
  field_names <- purrr::map_chr(fields, "name")
  if (anyDuplicated(field_names) > 0) {
    abort_config("qpcr$fields", paste0("has duplicate names: ",
                                       paste(unique(field_names[duplicated(field_names)]), collapse = ", "), "."))
  }

  # ---- settings the analysis reads (a YAML `~` keeps them as NULL, see merge_config()) ----
  is_flag <- function(x) is.logical(x) && length(x) == 1 && !is.na(x)
  if (!is_flag(qpcr$ignore_case)) {
    abort_config("qpcr$ignore_case", "must be true or false.")
  }
  if (!is_flag(qpcr$detection$require_amp)) {
    abort_config("qpcr$detection$require_amp", "must be true or false.")
  }
  # Optional (absent = TRUE, so older run configs keep working); when given it must be a flag.
  count_inconclusive <- qpcr$detection$count_inconclusive
  if (!is.null(count_inconclusive) && !is_flag(count_inconclusive)) {
    abort_config("qpcr$detection$count_inconclusive", "must be true or false.")
  }
  min_detected <- qpcr$standards$min_detected
  if (!(is.numeric(min_detected) && length(min_detected) == 1 && !is.na(min_detected) && min_detected >= 0)) {
    abort_config("qpcr$standards$min_detected", "must be a single number, 0 or more.")
  }

  # ---- figures ----
  y_var <- qpcr$figures$y_var
  if (is.null(y_var) || length(y_var) != 1 || !y_var %in% qpcr_y_vars) {
    abort_config("qpcr$figures$y_var", paste0(
      "'", y_var %||% "", "' is not allowed. Use one of: ", paste(qpcr_y_vars, collapse = ", "), "."
    ))
  }
  # Cq at which non-detects are drawn on the timecourse (optional; default 40).
  nd_cq <- qpcr$figures$nd_cq
  # is.finite() also rejects Inf (a line to infinity cannot be drawn).
  if (!is.null(nd_cq) && !(is.numeric(nd_cq) && length(nd_cq) == 1 && is.finite(nd_cq) && nd_cq > 0)) {
    abort_config("qpcr$figures$nd_cq", "must be a single positive, finite number (the Cq non-detects are drawn at).")
  }
  # Colours of positive / negative controls (optional; defaults in qpcr_default_control_colours).
  for (key in c("pos_control_colour", "neg_control_colour")) {
    control_colour <- qpcr$figures[[key]]
    if (!is.null(control_colour) && !is_colour(control_colour)) {
      abort_config(paste0("qpcr$figures$", key), paste0(
        "must be a single colour: a hex code such as \"#D7301F\" or an R colour name such as \"red\"."
      ))
    }
  }
  # A field with `group: false` is not used for grouping, so it cannot drive an aesthetic.
  ungrouped_fields <- setdiff(field_names, grouping_field_names(fields))
  for (aesthetic in c("colour", "linetype", "facet")) {
    chosen <- qpcr$figures[[aesthetic]]
    if (!is.null(chosen) && chosen %in% ungrouped_fields) {
      abort_config(paste0("qpcr$figures$", aesthetic), paste0(
        "'", chosen, "' is a field with `group: false`, so it cannot be used for ", aesthetic,
        ". Set `group: true` on that field or choose another column."
      ))
    }
  }

  invisible(config)
}

#' Default qPCR settings, ready for the app (or a script) to modify
#'
#' Reads the `qpcr` block of the module defaults file and fills in the two keys the file
#' deliberately leaves out (`modifyList()` cannot merge lists of items): `rules`, the
#' rules preset as a list of maps, and `fields`, an empty list. The result has the shape
#' [analyse_qpcr_run()] and [validate_qpcr_config()] expect, so the app always starts from
#' it and changes single keys instead of building settings from scratch.
#'
#' @param defaults_path Path of the defaults YAML, relative to the working directory
#'   (the project root). The rules preset path inside it is resolved with the same
#'   rules as the pipeline: working directory first, then the installed package.
#' @return Named list: the `qpcr` block with `rules` (list of rule maps) and `fields`
#'   (`list()`) added.
#' @export
qpcr_default_settings <- function(defaults_path = "modules/quantstudio/config/default.yaml") {
  if (!file.exists(defaults_path)) {
    rlang::abort(paste0(
      "Defaults file not found: '", defaults_path, "'. Start the app from the project folder ",
      "(the one that contains modules/quantstudio/config/default.yaml)."
    ), class = "qpcr_config_error")
  }
  qpcr <- yaml::read_yaml(defaults_path)$qpcr
  if (is.null(qpcr)) {
    abort_config("qpcr", paste0("section is missing from '", defaults_path, "'."))
  }

  # Rules as a list of maps, read from the preset the defaults point at.
  qpcr$rules <- yaml::read_yaml(resolve_rules_preset_path(qpcr$rules_preset))
  qpcr$fields <- list()
  qpcr
}

#' Get the rules tibble for a run
#'
#' Uses `qpcr$rules` when the config has them (a list of rule maps or a rules tibble),
#' otherwise reads the preset at `qpcr$rules_preset`. A run's own rules list is used as a
#' whole; it is never merged with the preset.
#'
#' @param qpcr The `qpcr` block of a run config.
#' @param preset_path Path of the rules preset. Defaults to `qpcr$rules_preset`, looked up
#'   in the working directory and then in the installed package.
#' @return Rules tibble (see [rules_from_config()]).
#' @export
resolve_qpcr_rules <- function(qpcr, preset_path = NULL) {
  rules_from_config(qpcr_rule_list(qpcr, preset_path))
}

#' Classify wells with a run's rules, then parse timepoints and name fields
#'
#' The one place where the rules and name settings of a run are applied to wells.
#' [analyse_qpcr_run()], the Shiny app and the targets pipeline all call it, so they cannot
#' drift apart.
#'
#' @param wells Tibble from [join_platemap()] (reader output with a `sample_name` column).
#' @param qpcr The `qpcr` block of a run config (uses `rules`/`rules_preset`, `ignore_case`,
#'   `timepoint` and `fields`; a missing `fields` means no name fields).
#' @param preset_path Path of the rules preset, passed on to [resolve_qpcr_rules()]. The
#'   pipeline passes its tracked preset file; `NULL` (default) uses `qpcr$rules_preset`.
#' @return `wells` with `sample_type`, `role`, `base_name` and the timepoint and field
#'   columns added (see [classify_samples()] and [parse_name_fields()]).
#' @export
classify_and_parse_wells <- function(wells, qpcr, preset_path = NULL) {
  wells |>
    classify_samples(resolve_qpcr_rules(qpcr, preset_path = preset_path), ignore_case = qpcr$ignore_case) |>
    parse_name_fields(qpcr$timepoint, qpcr$fields %||% list(), ignore_case = qpcr$ignore_case)
}

#' Analyse one QuantStudio run
#'
#' Reads the results export, joins the platemap names, classifies the wells with the
#' run's rules, parses timepoints and name fields, then runs the QC checks, the
#' standard-curve check and the replicate summary. Unclassified wells do NOT stop the
#' analysis (they are listed in `qc`); [make_qpcr_plots()] refuses to plot them.
#'
#' @param results_path Path to the QuantStudio results export (`.xls`/`.xlsx`).
#' @param platemap_path Path to the 8 x 12 platemap CSV.
#' @param qpcr The `qpcr` block of a run config (uses `rules`/`rules_preset`,
#'   `ignore_case`, `timepoint`, `fields`, `detection$require_amp`,
#'   `detection$count_inconclusive` (default TRUE), `standards$min_detected`).
#'   Replicates are grouped by the fields that [grouping_field_names()] returns.
#' @return Named list: `wells`, `qc`, `curve_status`, `summary`. `wells` and `summary` went
#'   through [gate_copies()]: they carry `copies_available`, and the summary's
#'   `mean_log10_quantity` is `NA` where the target has no valid standard curve.
#' @export
analyse_qpcr_run <- function(results_path, platemap_path, qpcr) {
  # Name fields are optional: the default config has none.
  fields <- qpcr$fields %||% list()

  # The same chain the targets pipeline runs as separate targets
  # (modules/quantstudio/_targets.R): read -> join -> classify -> parse. The last two
  # steps are shared with the app and the pipeline through classify_and_parse_wells().
  wells_parsed <- results_path |>
    read_quantstudio_results(
      require_amp = qpcr$detection$require_amp,
      count_inconclusive = qpcr$detection$count_inconclusive %||% TRUE
    ) |>
    join_platemap(read_platemap(platemap_path)) |>
    classify_and_parse_wells(qpcr)

  curve_status <- assess_standard_curve(wells_parsed, min_detected = qpcr$standards$min_detected)

  list(
    # gate_copies(): copies only for targets with a valid curve (same step in app and pipeline).
    wells = gate_copies(wells_parsed, curve_status),
    qc = check_run_qc(wells_parsed),
    curve_status = curve_status,
    # Only grouping fields split samples; `group: false` fields (e.g. plate) stay wells columns.
    summary = summarise_replicates(wells_parsed, field_names = grouping_field_names(fields)) |>
      gate_copies(curve_status)
  )
}

#' Make the three qPCR figures for an analysed run
#'
#' Stops first if any named well matches no rule (see [assert_all_classified()]). The
#' timecourse uses log10 copies only when `qpcr$figures$y_var` is `"log10_quantity"` AND
#' every target on the timecourse has copies available in `analysis$curve_status`;
#' otherwise it plots Cq and says why with a message. A run whose sample names carry no
#' timepoint (e.g. a surveillance plate) gets a placeholder timecourse explaining that.
#' When `figures$nd_cq` is not above every detected Cq on the timecourse, non-detects are
#' drawn higher (see [plot_timecourse()]) and a message says at which Cq.
#'
#' @param analysis List from [analyse_qpcr_run()].
#' @param qpcr The `qpcr` block of a run config (uses `figures`: `y_var`, `colour`,
#'   `linetype`, `facet`, `reverse_cq_axis`, `nd_cq`).
#' @return Named list of ggplot objects: `timecourse`, `overview`, `standard_curve`.
#' @export
make_qpcr_plots <- function(analysis, qpcr) {
  # Plotting a well with no role would hide or mislabel it, so this is a hard stop.
  assert_all_classified(analysis$wells)

  figures <- qpcr$figures
  wells <- analysis$wells
  has_timepoints <- !all(is.na(wells$timepoint_label))

  # Fall back to Cq when copies were asked for but are not trustworthy for every target.
  y_var <- resolve_y_var(wells, analysis$curve_status, figures$y_var)
  if (!identical(y_var, figures$y_var)) {
    message("Copies are not available for every plotted target (see the standard-curve ",
            "check), so the timecourse shows Cq instead of log10 copies.")
  }

  # Non-detects must not be drawn among measurements: say so once when nd_cq is moved
  # (plot_timecourse() and the html version apply the same timecourse_nd_cq() silently).
  requested_nd_cq <- figures$nd_cq %||% 40
  used_nd_cq <- timecourse_nd_cq(wells, requested_nd_cq)
  if (has_timepoints && y_var == "cq" && used_nd_cq != requested_nd_cq) {
    message("Some detected wells have a Cq of ", format(requested_nd_cq), " or more, so non-detects ",
            "are drawn at Cq ", format(used_nd_cq), " instead of Cq ", format(requested_nd_cq),
            " (figures: nd_cq), above every measured value.")
  }

  timecourse <- if (has_timepoints) {
    plot_timecourse(wells, analysis$summary, y_var = y_var,
                    colour = figures$colour, facet = figures$facet, linetype = figures$linetype,
                    reverse_cq_axis = figures$reverse_cq_axis, nd_cq = requested_nd_cq,
                    control_colours = figures_control_colours(figures))
  } else {
    plot_no_timepoints()
  }

  list(
    timecourse = timecourse,
    overview = plot_sample_overview(wells, reverse_cq_axis = figures$reverse_cq_axis,
                                    control_colours = figures_control_colours(figures)),
    standard_curve = plot_standard_curve(wells, analysis$curve_status),
    # The whole plate, every well coloured by its Cq (saved wider: see plate_heatmap_size()).
    platemap_heatmap = plot_plate_heatmap(wells)
  )
}
