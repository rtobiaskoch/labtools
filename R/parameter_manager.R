#' Merge a config over its defaults, key by key
#'
#' Like [utils::modifyList()], but an explicit `NULL` in `overrides` (YAML `key: ~`) is KEPT
#' as `NULL` instead of deleting the key. Without this a run config that says `facet: ~`
#' ("no panels") would silently get the default `facet: target` back. Used by
#' [load_config()] and by the Shiny app when it applies an uploaded settings file, so both
#' read a config the same way.
#'
#' @param defaults Named list of default values.
#' @param overrides Named list whose values replace the defaults (maps are merged key by key).
#' @return A new list; `defaults` is not modified.
#' @export
merge_config <- function(defaults, overrides) {
  utils::modifyList(defaults, overrides, keep.null = TRUE)
}

#' Load configuration from YAML
#'
#' Reads a YAML configuration file and optionally merges it with
#' default parameters. Validates that all required keys are present.
#'
#' @param config_path Character. Path to the YAML config file.
#' @param defaults_path Character. Path to default config.
#'   Default: "config/default.yaml"
#' @return A named list of configuration parameters.
#' @export
load_config <- function(config_path, defaults_path = "config/default.yaml") {
  defaults <- yaml::read_yaml(defaults_path)

  if (config_path != defaults_path) {
    overrides <- yaml::read_yaml(config_path)
    config <- merge_config(defaults, overrides)
  } else {
    config <- defaults
  }

  validate_config(config)
  config
}

#' Validate configuration against expected schema
#'
#' Checks that required keys exist and have a value (not `NULL`, `NA` or an empty string).
#' Stops with an informative error if validation fails.
#'
#' @param config Named list. The configuration to validate.
#' @return TRUE invisibly if valid; stops with error otherwise.
#' @export
validate_config <- function(config) {
  required_keys <- c("input_path", "output_dir", "analysis_name")

  # A key that is absent, or present but empty (YAML `key: ~` or `key: ""`, which
  # merge_config() keeps), has no usable value: count it as missing.
  has_no_value <- function(value) {
    is.null(value) || length(value) == 0 || (length(value) == 1 && (is.na(value) || !nzchar(trimws(value))))
  }
  missing <- required_keys[purrr::map_lgl(required_keys, function(key) has_no_value(config[[key]]))]
  if (length(missing) > 0) {
    stop("Missing required config keys: ", paste(missing, collapse = ", "))
  }

  invisible(TRUE)
}
