#' Validate raw data structure
#'
#' Checks that a data frame has the expected columns, types,
#' and value ranges. Returns the data unchanged if valid;
#' stops with an informative error otherwise.
#'
#' @param data A data frame to validate.
#' @param config Named list of configuration parameters.
#' @return The input data frame, unchanged (for pipe compatibility).
#' @export
validate_data <- function(data, config) {
  # TODO: Add column checks via check_required_columns()
  # TODO: Add value range checks via check_value_ranges()
  # TODO: Add completeness checks
  data
}

#' Check that required columns exist in a data frame
#'
#' @param data A data frame.
#' @param expected_cols Character vector of required column names.
#' @return TRUE invisibly if valid; stops with error otherwise.
#' @export
check_required_columns <- function(data, expected_cols) {
  missing <- setdiff(expected_cols, colnames(data))
  if (length(missing) > 0) {
    stop("Missing required columns: ", paste(missing, collapse = ", "))
  }
  invisible(TRUE)
}

#' Check that values in a column fall within an expected range
#'
#' @param data A data frame.
#' @param col Character. Column name to check.
#' @param min_val Numeric. Minimum allowed value (inclusive).
#' @param max_val Numeric. Maximum allowed value (inclusive).
#' @return TRUE invisibly if valid; stops with error otherwise.
#' @export
check_value_ranges <- function(data, col, min_val, max_val) {
  vals <- data[[col]]
  out_of_range <- !is.na(vals) & (vals < min_val | vals > max_val)
  if (any(out_of_range)) {
    n_bad <- sum(out_of_range)
    stop(sprintf("%d values in column '%s' outside range [%s, %s]", n_bad, col, min_val, max_val))
  }
  invisible(TRUE)
}
