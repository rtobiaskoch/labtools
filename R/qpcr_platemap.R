# qpcr_platemap.R -- read an 8x12 platemap CSV and join it onto reader output.
#
# QuantStudio sample names are placeholders, so lab members type the real sample
# names into a plate-shaped grid (rows A-H, columns 1-12). This file turns that grid
# into one row per well and attaches it to the tidy results. No plotting here.

#' Read an 8x12 platemap CSV into one row per well
#'
#' The CSV is a grid: the first row holds column headers "1".."12", the first column
#' holds row letters "A".."H", and each remaining cell is a sample name. A UTF-8 BOM,
#' padding whitespace, empty trailing columns and empty trailing rows are tolerated.
#'
#' @param path Path to the platemap CSV file.
#' @return A tibble with 96 rows and columns `well_position` (e.g. "A1") and
#'   `sample_name` (character; `NA` for blank wells).
#' @export
read_platemap <- function(path) {
  # Read as a headerless character grid. Base read.csv is used (not readr) because
  # readr/vroom fixes the column count from the first line and warns when later rows
  # have extra fields (e.g. a stray trailing comma from Excel).
  # `path` comes from the caller; `field_counts` is the number of fields on each line.
  field_counts <- utils::count.fields(
    path, sep = ",", quote = "\"", blank.lines.skip = TRUE
  )
  # Name as many columns as the widest line so no row is ever truncated; short rows
  # are padded with NA (fill = TRUE). `raw_grid` is every CSV cell as text.
  raw_grid <- utils::read.csv(
    path,
    header = FALSE,
    col.names = paste0("col_", seq_len(max(field_counts))),
    colClasses = "character",
    na.strings = "",
    fill = TRUE,
    blank.lines.skip = TRUE,
    strip.white = TRUE,
    check.names = FALSE,
    encoding = "UTF-8"
  ) |>
    tibble::as_tibble()

  # Clean every cell: drop a stray BOM, trim padding, and turn "" into NA.
  clean_grid <- raw_grid |>
    dplyr::mutate(dplyr::across(
      dplyr::everything(),
      \(cell) dplyr::na_if(trimws(stringr::str_remove(cell, "^\ufeff")), "")
    ))

  # Drop columns and rows that are entirely empty (trailing commas, blank lines).
  keep_cols <- purrr::map_lgl(clean_grid, \(col) !all(is.na(col)))
  trimmed_grid <- clean_grid[, keep_cols, drop = FALSE]
  keep_rows <- !apply(is.na(trimmed_grid), 1, all)
  trimmed_grid <- trimmed_grid[keep_rows, , drop = FALSE]

  # First row = column headers, first column = row letters (taken from the grid).
  column_labels <- unlist(trimmed_grid[1, -1], use.names = FALSE)
  row_labels <- trimmed_grid[[1]][-1]

  if (!identical(row_labels, LETTERS[1:8]) ||
      !identical(column_labels, as.character(1:12))) {
    stop(
      "Platemap must have 8 rows (A-H) and 12 columns (1-12); found ",
      length(row_labels), " row(s) and ", length(column_labels), " column(s) in ",
      path, ".",
      call. = FALSE
    )
  }

  # Name the columns by plate column, then reshape to one row per well.
  plate_body <- trimmed_grid[-1, -1, drop = FALSE] |>
    rlang::set_names(column_labels) |>
    dplyr::mutate(row_letter = row_labels)

  plate_body |>
    tidyr::pivot_longer(
      cols = -"row_letter",
      names_to = "column_number",
      values_to = "sample_name"
    ) |>
    dplyr::mutate(well_position = paste0(.data$row_letter, .data$column_number)) |>
    dplyr::select("well_position", "sample_name")
}

#' Join platemap sample names onto QuantStudio results
#'
#' Keeps every results row (surveillance exports have two rows per well, one per
#' target); wells absent from, or blank in, the platemap get `NA`.
#'
#' @param results Tibble from [read_quantstudio_results()] with a `well_position` column.
#' @param platemap Tibble from [read_platemap()].
#' @return `results` with an added `sample_name` column.
#' @export
join_platemap <- function(results, platemap) {
  dplyr::left_join(results, platemap, by = "well_position")
}
