# qpcr_read.R -- read QuantStudio exports into one common tidy schema.
#
# One purpose: file -> tibble. No plotting, no statistics. Two export families are
# supported: the "classic" QuantStudio results workbook (several sheets, a "Results"
# sheet) and the Design & Analysis (D&A) exports (a single sheet named after the export).

#' Detect which QuantStudio export a results table came from
#'
#' @param header_names Character vector of column headers from the results table.
#' @return One of "classic", "da_standard_curve", "da_results".
#' @export
detect_quantstudio_format <- function(header_names) {
  if (all(c("CT", "Target Name") %in% header_names)) {
    "classic"
  } else if (all(c("Cq", "Quantity", "Slope") %in% header_names)) {
    "da_standard_curve"
  } else if ("Cq" %in% header_names && !"Quantity" %in% header_names) {
    "da_results"
  } else {
    stop(
      "This doesn't look like a QuantStudio Results or Standard Curve Result export. ",
      "Upload the 'Standard Curve Result' .xls (Design & Analysis) or the results ",
      "workbook (classic).",
      call. = FALSE
    )
  }
}

#' Read the metadata block above a QuantStudio results table
#'
#' The rows above the table are key/value pairs in the first two columns.
#'
#' @param path Path to a QuantStudio .xls export.
#' @return Named list: run_name, run_end, instrument, serial, software
#'   (NA_character_ where the export lacks the field).
#' @export
read_quantstudio_metadata <- function(path) {
  raw <- read_quantstudio_raw(path)

  # Key/value pairs: first two columns of every row above the header row.
  # `raw$sheet` is the whole sheet read with col_names = FALSE (see read_quantstudio_raw()).
  meta_rows <- raw$sheet[seq_len(raw$header_row - 1), 1:2]
  meta <- stats::setNames(as.character(meta_rows[[2]]), as.character(meta_rows[[1]]))

  # Look up a key; NA if the export does not have it.
  get_key <- function(key) {
    value <- unname(meta[key])
    if (length(value) == 0) NA_character_ else value
  }

  # Classic exports name the run "Experiment Name"; D&A exports only have the .eds file name.
  is_classic <- "Experiment Name" %in% names(meta)
  list(
    run_name   = if (is_classic) get_key("Experiment Name") else sub("\\.eds$", "", get_key("File Name")),
    run_end    = if (is_classic) get_key("Experiment Run End Time") else get_key("Run End Data/Time"), # sic
    instrument = get_key("Instrument Type"),
    serial     = get_key("Instrument Serial Number"),
    software   = get_key("Software Name and Version") # classic exports do not record this
  )
}

#' Read a QuantStudio results export into the common schema
#'
#' @param path Path to a classic results workbook or a D&A "Standard Curve Result" .xls.
#' @param require_amp If TRUE (default) a well is `detected` only when it has a numeric
#'   Cq AND the instrument's Amp Status is "AMP" (or "INCONCLUSIVE", see
#'   `count_inconclusive`). If FALSE, any numeric Cq counts.
#' @param count_inconclusive If TRUE (default) a well whose Amp Status is "INCONCLUSIVE" and
#'   that has a numeric Cq counts as `detected`, as if it were "AMP". The figures draw such
#'   wells as stars so they stay visible. If FALSE they are not detected, like "NO_AMP".
#'   Only used when `require_amp` is TRUE.
#' @return A tibble with columns well_position, target, task, reporter, cq_raw, cq,
#'   quantity, slope, intercept, r2, efficiency, amp_status, format, omit, detected,
#'   inconclusive (a numeric Cq with Amp Status "INCONCLUSIVE", whether or not it counts
#'   as detected). Columns absent from the export (e.g. slope in a D&A Results file) are
#'   NA_real_.
#' @export
read_quantstudio_results <- function(path, require_amp = TRUE, count_inconclusive = TRUE) {
  raw <- read_quantstudio_raw(path)

  # Re-read from the header row as all-text so "Undetermined" survives; numbers are
  # converted explicitly in standardise_quantstudio_table().
  results_table <- read_quantstudio_sheet(path, raw$sheet_name, skip = raw$header_row - 1)
  format <- detect_quantstudio_format(names(results_table))

  if (format == "da_results") {
    message(
      "This is a Design & Analysis 'Results' export, so there is no Quantity or standard-curve ",
      "fit. Upload the 'Standard Curve Result' export to get those."
    )
  }

  standardise_quantstudio_table(results_table, format, require_amp, count_inconclusive)
}

# ---- internal helpers ---------------------------------------------------------------

# Read one sheet as text. Unnamed columns are common in these exports, so repair is
# "minimal" (keeps names as-is, no "New names:" chatter).
read_quantstudio_sheet <- function(path, sheet, ...) {
  tryCatch(
    suppressMessages(
      readxl::read_excel(path, sheet = sheet, col_types = "text", .name_repair = "minimal", ...)
    ),
    error = function(e) {
      stop("Expected a QuantStudio .xls export that Excel can open (", basename(path),
           "): ", conditionMessage(e), call. = FALSE)
    }
  )
}

# Pick the sheet and locate the results-table header row (first row with "Well" in column 1).
# Returns list(sheet_name, header_row, sheet) where `sheet` is the unparsed sheet (no header).
read_quantstudio_raw <- function(path) {
  # Classic workbooks hold several sheets and the table is on "Results"; D&A has one sheet.
  sheet_names <- tryCatch(
    readxl::excel_sheets(path),
    error = function(e) {
      stop("Expected a QuantStudio .xls export that Excel can open (", basename(path),
           "): ", conditionMessage(e), call. = FALSE)
    }
  )
  sheet_name <- if ("Results" %in% sheet_names) "Results" else sheet_names[1]

  sheet <- read_quantstudio_sheet(path, sheet_name, col_names = FALSE)
  header_row <- which(sheet[[1]] == "Well")[1]
  if (is.na(header_row)) {
    # No results table at all: same guidance as an unrecognised table.
    detect_quantstudio_format(character(0))
  }
  list(sheet_name = sheet_name, header_row = header_row, sheet = sheet)
}

# Map a raw results table (all text) onto the common schema.
standardise_quantstudio_table <- function(results_table, format, require_amp,
                                          count_inconclusive = TRUE) {
  # Source column name for each common field, per export family.
  col_map <- if (format == "classic") {
    c(well_position = "Well Position", target = "Target Name", task = "Task", reporter = "Reporter",
      cq_raw = "CT", quantity = "Quantity", slope = "Slope", intercept = "Y-Intercept",
      r2 = "R(superscript 2)", efficiency = "Efficiency", amp_status = "Amp Status", omit = "Omit")
  } else {
    c(well_position = "Well Position", target = "Target", task = "Task", reporter = "Reporter",
      cq_raw = "Cq", quantity = "Quantity", slope = "Slope", intercept = "Y-Intercept",
      r2 = "R2", efficiency = "Efficiency", amp_status = "Amp Status", omit = "Omit")
  }

  # Pull each source column as a vector; a column the export lacks becomes all-NA text.
  pick_column <- function(source_name) {
    if (source_name %in% names(results_table)) {
      results_table[[source_name]]
    } else {
      rep(NA_character_, nrow(results_table))
    }
  }
  common <- tibble::as_tibble(purrr::map(col_map, pick_column))

  common |>
    dplyr::filter(!is.na(well_position)) |>
    dplyr::mutate(
      # Non-detects are text ("Undetermined" / "UNDETERMINED"); blank them before numeric parsing.
      cq = as.numeric(dplyr::if_else(toupper(cq_raw) == "UNDETERMINED", NA_character_, cq_raw)),
      dplyr::across(c(quantity, slope, intercept, r2, efficiency), as.numeric),
      amp_status = toupper(gsub(" ", "_", amp_status)), # "No Amp" -> "NO_AMP"
      omit = dplyr::coalesce(toupper(omit) == "TRUE", FALSE), # text "TRUE"/"FALSE" -> logical
      format = format,
      # INCONCLUSIVE call with a Cq to draw. The figures mark these wells with a star.
      inconclusive = !is.na(cq) & dplyr::coalesce(amp_status == "INCONCLUSIVE", FALSE),
      # Classic files report "Amp" for some wells with no Cq, so a numeric Cq is always required.
      # An inconclusive well counts as detected when `count_inconclusive` says so.
      detected = !is.na(cq) & (
        !require_amp |
          dplyr::coalesce(amp_status == "AMP", FALSE) |
          (count_inconclusive & inconclusive)
      )
    ) |>
    dplyr::select(
      well_position, target, task, reporter, cq_raw, cq, quantity, slope, intercept, r2,
      efficiency, amp_status, format, omit, detected, inconclusive
    )
}
