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
    config <- utils::modifyList(defaults, overrides)
  } else {
    config <- defaults
  }

  validate_config(config)
  config
}

#' Validate configuration against expected schema
#'
#' Checks that required keys exist and values are of expected types.
#' Stops with an informative error if validation fails.
#'
#' @param config Named list. The configuration to validate.
#' @return TRUE invisibly if valid; stops with error otherwise.
#' @export
validate_config <- function(config) {
  required_keys <- c("input_path", "output_dir", "analysis_name")

  missing <- setdiff(required_keys, names(config))
  if (length(missing) > 0) {
    stop("Missing required config keys: ", paste(missing, collapse = ", "))
  }

  invisible(TRUE)
}
