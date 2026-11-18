# qpcr_names.R -- pull a timepoint and other fields out of qPCR sample names.
#
# Sample names in the platemap encode more than the sample itself, e.g.
#   "CSU4964_p1_d2" = isolate CSU4964, passage 1, day 2
#   "CSU4964_S"     = the stock of CSU4964 (a "reference" timepoint plotted BEFORE day 0)
# The lab describes each piece with a pattern (the Name Fields editor in the app). This
# file only parses names; it does no reading, classifying or plotting.
#
# Two pattern modes exist for the timepoint and for every extra field:
#   "simple"  `pattern` is literal text that precedes the value, e.g. "_d" for "_d2".
#             The value is digits ("number") or text up to the next "_" ("text").
#   "regex"   `pattern` is a regular expression with exactly ONE capture group that
#             holds the value, e.g. "-day(\\d+)$".
# Simple-mode tokens (and reference labels) must be followed by "_" or the end of the
# name, so "_d" matches "_d2" but not "_dil" or "_dove".

# Value pattern used by simple-mode fields, keyed by field type (single source of truth).
qpcr_value_patterns <- c(number = "(\\d+)", text = "([^_]+)")

#' Build the regular expression that finds one token in a sample name
#'
#' @param mode `"simple"`, `"regex"` or `"reference"` (a literal reference label key).
#' @param pattern Single non-empty string from the user's configuration.
#' @param type `"number"` or `"text"`; only used by `"simple"` mode.
#' @param ignore_case If `TRUE` upper/lower case is ignored.
#' @return A `stringr` regex object. `"regex"` mode patterns are validated: they must
#'   compile and contain exactly one capture group.
#' @noRd
build_token_regex <- function(mode, pattern, type = "number", ignore_case = TRUE) {
  if (length(pattern) != 1 || is.na(pattern) || !nzchar(pattern)) {
    rlang::abort("a name pattern is empty.", class = "qpcr_name_error")
  }

  # Where a simple/reference token must end: at "_" or at the end of the name.
  boundary <- "(?=_|$)"

  pattern_text <- switch(
    mode,
    simple = {
      if (!type %in% names(qpcr_value_patterns)) {
        rlang::abort(
          paste0("unknown field type '", type, "'. Use number or text."),
          class = "qpcr_name_error"
        )
      }
      paste0(stringr::str_escape(pattern), qpcr_value_patterns[[type]], boundary)
    },
    reference = paste0(stringr::str_escape(pattern), boundary),
    regex     = pattern,
    rlang::abort(
      paste0("unknown pattern mode '", mode, "'. Use simple or regex."),
      class = "qpcr_name_error"
    )
  )

  token_regex <- stringr::regex(pattern_text, ignore_case = ignore_case)

  if (mode == "regex") {
    # Probe with an empty string: this compiles the regex (so a bad one fails here, with
    # a message we control) and tells us how many capture groups it has.
    probe <- tryCatch(
      stringr::str_match("", token_regex),
      error = function(e) {
        rlang::abort(
          paste0("Invalid regular expression '", pattern, "': ", conditionMessage(e)),
          class = "qpcr_name_error"
        )
      }
    )
    if (ncol(probe) != 2) {
      rlang::abort(
        paste0("regular expression '", pattern, "' must have exactly one capture group ",
               "(found ", ncol(probe) - 1, ")."),
        class = "qpcr_name_error"
      )
    }
  }

  token_regex
}

#' Extract the captured value of a token from each name
#'
#' @param sample_names Character vector of names (`NA` allowed).
#' @param token_regex Regex from [build_token_regex()] (one capture group).
#' @return Character vector of captured values, `NA` where the token is absent.
#' @noRd
extract_token_value <- function(sample_names, token_regex) {
  # str_match() gives a matrix: column 1 is the whole match, column 2 the capture group.
  stringr::str_match(sample_names, token_regex)[, 2]
}

#' Parse the timepoint (day or reference label) of each sample name
#'
#' @param sample_names Character vector of names (`NA` allowed).
#' @param timepoint The `timepoint` configuration (see [parse_name_fields()]).
#' @param ignore_case If `TRUE` upper/lower case is ignored.
#' @return Tibble with `timepoint_label`, `timepoint_day`, `timepoint_x` and
#'   `remaining` (the name with the matched timepoint token removed, not yet trimmed).
#' @noRd
parse_timepoint <- function(sample_names, timepoint, ignore_case = TRUE) {
  n_names <- length(sample_names)

  # ---- reference labels (e.g. "_S" -> "S"), matched before days -------------------
  # `reference_labels` is a named list: name = token text in the sample name, value =
  # label shown on the plot. List order is the plotting order.
  reference_labels <- timepoint$reference_labels
  reference_keys   <- names(reference_labels)
  if (length(reference_labels) > 0 && (is.null(reference_keys) || !all(nzchar(reference_keys)))) {
    rlang::abort("every reference label needs a name (its token text).", class = "qpcr_name_error")
  }
  reference_texts <- as.character(unlist(reference_labels))

  reference_regexes <- purrr::map(
    reference_keys,
    ~ build_token_regex("reference", .x, ignore_case = ignore_case)
  )

  # For each name, which reference label (position in config order) matches first?
  # NA when none does. Blank (NA) names never match.
  reference_index <- purrr::reduce(
    purrr::map2(
      reference_regexes, seq_along(reference_regexes),
      ~ dplyr::if_else(dplyr::coalesce(stringr::str_detect(sample_names, .x), FALSE),
                       .y, NA_integer_)
    ),
    dplyr::coalesce,
    .init = rep(NA_integer_, n_names)
  )
  has_reference <- !is.na(reference_index)

  # Remove the winning reference token from the rows it won.
  remaining_after_reference <- purrr::reduce(
    seq_along(reference_regexes),
    function(current, k) {
      dplyr::if_else(reference_index %in% k,
                     stringr::str_remove_all(sample_names, reference_regexes[[k]]),
                     current)
    },
    .init = sample_names
  )

  # ---- day tokens (e.g. "_d2" -> day 2) --------------------------------------------
  day_regex <- build_token_regex(
    timepoint$mode %||% "simple", timepoint$pattern, type = "number", ignore_case = ignore_case
  )
  day_from_name <- as.numeric(extract_token_value(sample_names, day_regex))
  # A reference label wins: the name has no day (label set, day NA).
  timepoint_day <- dplyr::if_else(has_reference, NA_real_, day_from_name)
  # Every matched token is removed from the base name, so the day token also goes when
  # a reference label won (it just does not count as a day).
  remaining <- stringr::str_remove_all(remaining_after_reference, day_regex)

  # ---- labels and x positions ------------------------------------------------------
  # Label prefix: simple mode "_d" -> "d" (leading underscore dropped); regex mode "d".
  day_prefix <- if (identical(timepoint$mode, "regex")) "d" else sub("^_", "", timepoint$pattern)
  day_text   <- format(timepoint_day, scientific = FALSE, trim = TRUE)
  day_label  <- dplyr::if_else(is.na(timepoint_day), NA_character_, paste0(day_prefix, day_text))

  # Reference label k sits 1.5 units further left than label k-1, starting below the
  # earliest day on the plate (day 0 if the plate has no days at all).
  min_day <- if (all(is.na(timepoint_day))) 0 else min(timepoint_day, na.rm = TRUE)
  reference_x <- min_day - 1.5 * seq_along(reference_regexes)

  tibble::tibble(
    timepoint_label = dplyr::if_else(has_reference, reference_texts[reference_index], day_label),
    timepoint_day   = timepoint_day,
    timepoint_x     = dplyr::if_else(has_reference, reference_x[reference_index], timepoint_day),
    remaining       = remaining
  )
}

#' Parse one extra name field (e.g. passage) from each sample name
#'
#' @param sample_names Character vector of names (`NA` allowed).
#' @param field One field configuration: `list(name, mode, pattern, type)`.
#' @param ignore_case If `TRUE` upper/lower case is ignored.
#' @return List with `value` (numeric or character vector) and `regex` (the token regex,
#'   used to remove the token from the base name).
#' @noRd
parse_one_field <- function(sample_names, field, ignore_case = TRUE) {
  # A field without a type is a number.
  field_type  <- field$type %||% "number"
  field_regex <- build_token_regex(
    field$mode %||% "simple", field$pattern, type = field_type, ignore_case = ignore_case
  )
  raw_value <- extract_token_value(sample_names, field_regex)

  list(
    value = if (identical(field_type, "number")) as.numeric(raw_value) else raw_value,
    regex = field_regex
  )
}

#' Parse timepoint and extra fields out of sample names
#'
#' Adds `base_name` (the name with every matched token removed, then trimmed; `NA` for
#' blank wells and `""` when nothing is left), `timepoint_label`, `timepoint_day`,
#' `timepoint_x` and one column per field. Names without a timepoint get `NA` for the
#' timepoint columns. A name that matches both a reference label and a day token counts
#' as the reference label (day `NA`); both tokens are removed from its `base_name`.
#'
#' @param wells Tibble with a `sample_name` column (e.g. from [classify_samples()]).
#' @param timepoint List with `mode` (`"simple"` or `"regex"`), `pattern` and optionally
#'   `reference_labels`, a named list mapping token text to a plot label, in plotting
#'   order, e.g. `list("_S" = "S")`. Simple mode: `pattern = "_d"` finds `_d2` (day 2).
#'   Regex mode: `pattern` has exactly one capture group holding the day.
#'   Reference label *k* is placed at `timepoint_x = min_day - 1.5 * k`, where `min_day`
#'   is the earliest day in `wells` (0 if there is none).
#' @param fields List of fields, each `list(name, mode, pattern, type)` where `type` is
#'   `"number"` (default) or `"text"`.
#' @param ignore_case If `TRUE` (default) upper/lower case is ignored in all patterns.
#' @return `wells` with the new columns appended. Malformed patterns raise an error of
#'   class `qpcr_name_error`.
#' @export
#' @importFrom rlang %||%
parse_name_fields <- function(wells, timepoint, fields = list(), ignore_case = TRUE) {
  if (!"sample_name" %in% names(wells)) {
    rlang::abort("`wells` must have a `sample_name` column.")
  }
  # Names come from the upstream wells tibble (NA for blank wells).
  sample_names <- wells$sample_name

  timepoint_columns <- parse_timepoint(sample_names, timepoint, ignore_case)
  parsed_fields     <- purrr::map(fields, parse_one_field, sample_names = sample_names,
                                  ignore_case = ignore_case)
  field_names       <- purrr::map_chr(fields, ~ .x$name %||% "")
  if (!all(nzchar(field_names))) {
    rlang::abort("every name field needs a `name`.", class = "qpcr_name_error")
  }

  # Remove each field's token from what the timepoint step left over, then trim.
  base_name <- trimws(purrr::reduce(
    purrr::map(parsed_fields, "regex"),
    ~ stringr::str_remove_all(.x, .y),
    .init = timepoint_columns$remaining
  ))

  field_columns <- rlang::set_names(purrr::map(parsed_fields, "value"), field_names)

  dplyr::bind_cols(
    wells,
    tibble::tibble(base_name = base_name),
    timepoint_columns[c("timepoint_label", "timepoint_day", "timepoint_x")],
    # `.rows` keeps the row count right when there are no fields (0 columns).
    tibble::as_tibble(field_columns, .rows = nrow(wells))
  )
}
