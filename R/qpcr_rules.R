# qpcr_rules.R -- classify qPCR wells by "name matching rules".
#
# Lab members who do not code describe how to recognise a sample from the name typed
# in the platemap: "starts with CSU", "contains std", ... Each rule maps to a free-text
# `sample_type` (the label shown on plots) and a fixed `role` that the downstream code
# relies on. This file only matches and classifies; it does no plotting or reading.
#
# A rules tibble has character columns, in this order:
#   match_type  one of "starts_with", "contains", "ends_with", "regex"
#   pattern     the text (or regular expression) to look for
#   sample_type free-text label, e.g. "neg ctrl"
#   role        one of "sample", "standard", "neg_control", "pos_control"
# Rules are tried in row order and the FIRST matching rule wins.

# Column names of a rules tibble, in order (single source of truth for this file).
qpcr_rule_columns <- c("match_type", "pattern", "sample_type", "role")

#' Test sample names against one name-matching rule
#'
#' `"starts_with"`, `"contains"` and `"ends_with"` match the pattern literally (so a
#' `"."` is just a dot); only `"regex"` interprets the pattern as a regular expression.
#'
#' @param names Character vector of sample names (typically `wells$sample_name`).
#' @param match_type One of `"starts_with"`, `"contains"`, `"ends_with"`, `"regex"`.
#' @param pattern Single string to look for.
#' @param ignore_case If `TRUE` (default) upper/lower case is ignored.
#' @return Logical vector the same length as `names`. `NA` names give `FALSE`.
#' @export
match_rule <- function(names, match_type, pattern, ignore_case = TRUE) {
  # A blank pattern cell is easy to leave in the rules editor. stringr would only warn
  # and match nothing, so fail loudly instead. (`pattern` comes from the caller/rules.)
  if (length(pattern) != 1 || is.na(pattern) || !nzchar(pattern)) {
    rlang::abort("the pattern is empty.", class = "qpcr_rule_error")
  }

  # Literal (fixed) matcher for the three plain match types; the regex matcher is
  # built below. `pattern` and `ignore_case` come from this function's arguments.
  fixed_pattern <- stringr::fixed(pattern, ignore_case = ignore_case)

  matched <- switch(
    match_type,
    starts_with = stringr::str_starts(names, fixed_pattern),
    contains    = stringr::str_detect(names, fixed_pattern),
    ends_with   = stringr::str_ends(names, fixed_pattern),
    regex       = tryCatch(
      stringr::str_detect(names, stringr::regex(pattern, ignore_case = ignore_case)),
      error = function(e) {
        # Re-signal with a class the app can catch and show to the user.
        rlang::abort(
          paste0("Invalid regular expression '", pattern, "': ", conditionMessage(e)),
          class = "qpcr_rule_error"
        )
      }
    ),
    rlang::abort(
      paste0("unknown match_type '", match_type, "'. Use one of: ",
             "starts_with, contains, ends_with, regex."),
      class = c("qpcr_rule_type_error", "qpcr_rule_error")
    )
  )

  # NA names never match a rule.
  dplyr::coalesce(matched, FALSE)
}

#' Classify wells into a sample type and role using name-matching rules
#'
#' For each named well the first rule (lowest row in `rules`) that matches wins. Wells
#' that match no rule, and blank (`NA`) names, get `NA`. If `wells` has a `task` column,
#' blank-named wells that QuantStudio marked `"STANDARD"` become standards.
#'
#' @param wells Tibble with a `sample_name` column (e.g. from [join_platemap()]).
#' @param rules Tibble with columns `match_type`, `pattern`, `sample_type`, `role`.
#' @param ignore_case If `TRUE` (default) upper/lower case is ignored.
#' @return `wells` with added character columns `sample_type` and `role`.
#' @export
#' @importFrom rlang .env
classify_samples <- function(wells, rules, ignore_case = TRUE) {
  if (!"sample_name" %in% names(wells)) {
    rlang::abort("`wells` must have a `sample_name` column.")
  }

  # One logical vector per rule (TRUE where that rule matches the well's name).
  # A plain lapply is used on purpose: purrr::map/imap wrap errors in
  # `purrr_error_indexed`, which would hide the `qpcr_rule_error` class and add
  # "In index: 2" noise. The tryCatch below re-signals with the rule number `i`.
  hits <- lapply(seq_len(nrow(rules)), function(i) {
    tryCatch(
      match_rule(wells$sample_name, rules$match_type[[i]], rules$pattern[[i]], ignore_case),
      qpcr_rule_error = function(e) {
        # An unknown match_type is a problem with the rule, not its pattern.
        prefix <- if (inherits(e, "qpcr_rule_type_error")) "Invalid rule " else "Invalid pattern in rule "
        rlang::abort(paste0(prefix, i, ": ", conditionMessage(e)), class = "qpcr_rule_error")
      }
    )
  })

  # First matching rule per well: walk the rules from last to first, letting each
  # earlier match overwrite the later ones, so the lowest index survives.
  first_rule <- purrr::reduce(
    rev(seq_along(hits)),
    function(current, i) dplyr::if_else(hits[[i]], i, current),
    .init = rep(NA_integer_, nrow(wells))
  )

  sample_type <- rules$sample_type[first_rule]
  role <- rules$role[first_rule]

  # Blank wells that the instrument itself flagged as standards (only possible when
  # the reader's `task` column is present).
  if ("task" %in% names(wells)) {
    is_blank_standard <- is.na(wells$sample_name) & wells$task %in% "STANDARD"
    sample_type <- dplyr::if_else(is_blank_standard, "standard", sample_type)
    role <- dplyr::if_else(is_blank_standard, "standard", role)
  }

  # .env: the right-hand sides are the local vectors above, NOT same-named columns that
  # `wells` may already have (e.g. when wells are re-classified after a rule edit).
  dplyr::mutate(wells, sample_type = .env$sample_type, role = .env$role)
}

#' Stop if any named well has no role
#'
#' Blank wells are ignored; only wells with a sample name but no `role` are reported.
#'
#' @param wells Tibble from [classify_samples()] (needs `sample_name`, `role`, and
#'   optionally `well_position`).
#' @return `wells`, invisibly, when every named well is classified. Otherwise an error
#'   of class `qpcr_unclassified_error` listing each well and its name.
#' @export
assert_all_classified <- function(wells) {
  unclassified <- wells[!is.na(wells$sample_name) & is.na(wells$role), ]

  if (nrow(unclassified) > 0) {
    # e.g. "H7 (_p1_d6)"; falls back to the name alone if there is no well column.
    labels <- if ("well_position" %in% names(unclassified)) {
      paste0(unclassified$well_position, " (", unclassified$sample_name, ")")
    } else {
      unclassified$sample_name
    }
    rlang::abort(
      paste0("No rule matches these wells: ", paste(labels, collapse = ", "),
             ". Add a rule that matches them."),
      class = "qpcr_unclassified_error"
    )
  }

  invisible(wells)
}

#' Convert a list of rule maps (as read from YAML) to a rules tibble
#'
#' Shared by the Shiny app and the pipeline so both read rules identically.
#'
#' @param rule_list List of named lists, each with `match_type`, `pattern`,
#'   `sample_type`, `role` (the shape of `yaml::read_yaml()` output).
#' @return Tibble with character columns `match_type`, `pattern`, `sample_type`, `role`.
#' @export
rules_from_config <- function(rule_list) {
  # Pull one field out of every rule as a character vector; YAML may have parsed values
  # such as `123` or `yes` as numbers/logicals, so coerce back to text.
  get_field <- function(field) {
    purrr::map_chr(rule_list, function(rule) {
      value <- rule[[field]]
      if (is.null(value)) {
        rlang::abort(paste0("A rule is missing the '", field, "' field."),
                     class = "qpcr_rule_error")
      }
      as.character(value)
    })
  }

  tibble::as_tibble(
    purrr::set_names(purrr::map(qpcr_rule_columns, get_field), qpcr_rule_columns)
  )
}

#' Read a rules preset from a YAML file
#'
#' @param path Path to a YAML file holding a list of rule maps.
#' @return Rules tibble (see [rules_from_config()]).
#' @export
read_rules_preset <- function(path) {
  rules_from_config(yaml::read_yaml(path))
}

#' Write a rules tibble to a YAML preset file
#'
#' @param rules Rules tibble (columns `match_type`, `pattern`, `sample_type`, `role`).
#' @param path Output YAML path.
#' @return `path`, so the call can be piped into
#'   [read_rules_preset()].
#' @export
write_rules_preset <- function(rules, path) {
  # One named list per row: the inverse of rules_from_config().
  rule_list <- purrr::pmap(rules[qpcr_rule_columns], function(match_type, pattern, sample_type, role) {
    list(match_type = match_type, pattern = pattern, sample_type = sample_type, role = role)
  })
  yaml::write_yaml(rule_list, path)
  path
}
