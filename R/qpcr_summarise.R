# qpcr_summarise.R -- collapse technical replicates into one row per sample/timepoint.
#
# Replicate Cq values are averaged on their native (log2-like) scale and replicate
# quantities on the log10 scale: copy numbers span orders of magnitude, so an arithmetic
# mean would be dominated by the highest well. Only detected wells enter the means.

# Columns summarise_replicates() adds to the grouping columns, in output order (single
# source of truth: the summary selects exactly these, and validate_qpcr_config() in
# R/qpcr_config.R reserves them so no name field can share a name with them).
qpcr_summary_columns <- c("n_wells", "n_detected", "mean_cq", "mean_log10_quantity",
                          "split_detection")

# Mean of a numeric vector, NA_real_ (not NaN) when the vector is empty.
mean_or_na <- function(x) {
  if (length(x) == 0) NA_real_ else mean(x)
}

#' Average technical replicates of each sample
#'
#' Wells are grouped by `target, sample_type, role, base_name, timepoint_label,
#' timepoint_x` plus any `field_names`. Means use detected wells only; `mean_cq` is the
#' mean Cq and `mean_log10_quantity` is the mean of `log10(quantity)` (wells with a
#' missing or non-positive quantity are left out). Both are `NA` when nothing qualifies.
#' This function does not require wells to be classified.
#'
#' @param wells Prepared wells tibble (see [check_run_qc()]); needs the grouping
#'   columns plus `cq`, `quantity` and `detected`.
#' @param field_names Names of extra name-field columns (e.g. `"dose"`) to group by. Pass
#'   `grouping_field_names(fields)` so fields with `group: false` (e.g. the plate) do not
#'   split a sample.
#' @return Ungrouped tibble with the grouping columns and `n_wells`, `n_detected`,
#'   `mean_cq`, `mean_log10_quantity`, `split_detection` (`0 < n_detected < n_wells`).
#' @export
#' @importFrom rlang .data
summarise_replicates <- function(wells, field_names = character()) {
  group_columns <- c("target", "sample_type", "role", "base_name",
                     "timepoint_label", "timepoint_x", field_names)

  wells |>
    dplyr::group_by(dplyr::across(dplyr::all_of(group_columns))) |>
    dplyr::summarise(
      n_wells = dplyr::n(),
      n_detected = sum(.data$detected),
      mean_cq = mean_or_na(.data$cq[.data$detected]),
      # Quantity can be NA (no curve) or <= 0; only positive values have a log10.
      mean_log10_quantity = mean_or_na(
        log10(.data$quantity[.data$detected & !is.na(.data$quantity) & .data$quantity > 0])
      ),
      split_detection = .data$n_detected > 0 & .data$n_detected < .data$n_wells,
      .groups = "drop"
    ) |>
    # Fixes the output columns to the shared constant (errors if the two ever drift).
    dplyr::select(dplyr::all_of(c(group_columns, qpcr_summary_columns)))
}
