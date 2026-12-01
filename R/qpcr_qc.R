# qpcr_qc.R -- run-level QC flags and the standard-curve check for qPCR wells.
#
# QC only INFORMS: check_run_qc() returns a table of things worth a look and never stops
# the analysis. The standard-curve check is different: assess_standard_curve() decides
# whether copy numbers may be shown at all, because a quantity is only meaningful when
# QuantStudio fitted a curve from wells that really are standards.
#
# Both functions expect wells that went through the reader, the platemap join, rule
# classification and name parsing (columns: well_position, target, task, cq, slope, r2,
# efficiency, amp_status, format, omit, detected, sample_name, role, base_name).

# Column names of the QC table (single source of truth for this file).
qpcr_qc_columns <- c("well_position", "target", "sample_name", "check", "detail")

# ---- internal helpers ---------------------------------------------------------------

# TRUE for wells QuantStudio used as STANDARD but whose platemap name is not recognised
# as a standard. A blank name is not a conflict (blank standards are expected). A named
# well with no role (NA) also counts: the name does not identify it as a standard.
# Shared by check_run_qc() and assess_standard_curve() so both agree.
# `wells` is the prepared wells tibble (needs task, sample_name, role).
find_standard_conflicts <- function(wells) {
  wells$task %in% "STANDARD" & !is.na(wells$sample_name) & !(wells$role %in% "standard")
}

# Build the QC rows for one check.
# `wells`     prepared wells tibble
# `flagged`   logical vector (one per well row) - TRUE where the check fires
# `check`     name of the check (string)
# `detail`    character vector (one per well row) explaining the flag
# Returns a tibble with the qpcr_qc_columns (0 rows when nothing is flagged).
flag_wells <- function(wells, flagged, check, detail) {
  flagged <- dplyr::coalesce(flagged, FALSE) # NA conditions never flag
  tibble::tibble(
    well_position = wells$well_position[flagged],
    target        = wells$target[flagged],
    sample_name   = wells$sample_name[flagged],
    check         = rep(check, sum(flagged)),
    detail        = detail[flagged]
  )
}

# First non-missing value of a numeric vector, NA_real_ when there is none.
first_non_na <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) NA_real_ else x[[1]]
}

# ---- exported functions -------------------------------------------------------------

#' Check a qPCR run for things worth a second look
#'
#' QC informs and never blocks: every flag is one row in the result, per well and
#' target (a duplex plate can give two rows for one well). Checks:
#' \describe{
#'   \item{`blank_well_has_data`}{blank platemap name, not a QuantStudio STANDARD, but a numeric Cq.}
#'   \item{`standard_conflict`}{QuantStudio used the well as a STANDARD but the platemap
#'     names it as something other than a standard.}
#'   \item{`ntc_conflict`}{QuantStudio marked the well NTC but the platemap names it as
#'     something other than a negative control.}
#'   \item{`cq_without_amp`}{a numeric Cq whose Amp Status is not "AMP" (e.g. "NO_AMP" or
#'     "INCONCLUSIVE"), whether or not it counts as detected (see `require_amp` and
#'     `count_inconclusive`; the detail says when it does).}
#'   \item{`neg_control_with_cq`}{a negative control with any numeric Cq.}
#'   \item{`pos_control_not_detected`}{a positive control that did not amplify.}
#'   \item{`unclassified`}{named well that no name rule matched.}
#'   \item{`empty_base_name`}{nothing is left of the name once timepoint/fields are removed.}
#'   \item{`omitted_in_quantstudio`}{QuantStudio marked the well Omit. It is only flagged: it
#'     still enters the averages and the standard count.}
#' }
#'
#' @param wells Tibble after reading, [join_platemap()], [classify_samples()] and
#'   [parse_name_fields()].
#' @return Tibble with columns `well_position, target, sample_name, check, detail`
#'   (zero rows if nothing is flagged).
#' @export
check_run_qc <- function(wells) {
  # Per-well facts used by several checks (all come from the `wells` columns).
  is_blank     <- is.na(wells$sample_name)
  has_cq       <- !is.na(wells$cq)
  # Cq to 2 decimals: the instrument's 5 decimals are noise in a sentence for a person.
  cq_text      <- paste0("Cq ", format(round(wells$cq, 2), nsmall = 2, trim = TRUE))
  is_qs_std    <- wells$task %in% "STANDARD"
  is_qs_ntc    <- wells$task %in% "NTC"
  role_text    <- dplyr::coalesce(wells$role, "no role")

  checks <- list(
    list(check = "blank_well_has_data",
         flagged = is_blank & !is_qs_std & has_cq,
         detail = paste0("Blank in the platemap but ", cq_text, ".")),
    list(check = "standard_conflict",
         flagged = find_standard_conflicts(wells),
         detail = paste0("QuantStudio standard, but the platemap name is a ", role_text, ".")),
    list(check = "ntc_conflict",
         flagged = is_qs_ntc & !is_blank & !(wells$role %in% "neg_control"),
         detail = paste0("QuantStudio NTC, but the platemap name is a ", role_text, ".")),
    # On the instrument's Amp Status itself (not `detected`), so the flag also fires when
    # require_amp = FALSE lets such a Cq count as detected.
    list(check = "cq_without_amp",
         flagged = has_cq & !(wells$amp_status %in% "AMP"),
         # Say when the well nevertheless enters the averages (an INCONCLUSIVE call is counted
         # as detected by default), so the flag is not read as "left out".
         detail = paste0(cq_text, " but Amp Status is ", dplyr::coalesce(wells$amp_status, "missing"), ".",
                         dplyr::if_else(wells$detected, " It is counted as detected.", ""))),
    list(check = "neg_control_with_cq",
         flagged = wells$role %in% "neg_control" & has_cq,
         detail = paste0("Negative control with ", cq_text, ".")),
    list(check = "pos_control_not_detected",
         flagged = wells$role %in% "pos_control" & !wells$detected,
         detail = rep("Positive control did not amplify.", nrow(wells))),
    list(check = "unclassified",
         flagged = !is_blank & is.na(wells$role),
         detail = rep("No name rule matches this sample name.", nrow(wells))),
    list(check = "empty_base_name",
         flagged = !is.na(wells$base_name) & wells$base_name == "",
         detail = rep("Nothing is left of the name after removing timepoint and fields.", nrow(wells))),
    # Flag only: an omitted well is NOT dropped from the means or the standard count.
    list(check = "omitted_in_quantstudio",
         flagged = wells$omit %in% TRUE,
         detail = rep("QuantStudio marked this well Omit; it is still included in averages.", nrow(wells)))
  )

  qc <- purrr::map(checks, function(x) flag_wells(wells, x$flagged, x$check, x$detail))
  dplyr::bind_rows(qc)
}

#' Decide whether copy numbers may be shown, per target
#'
#' Reasons are checked in this order and the first that fails becomes `reason`:
#' 1. the export is a D&A "Results" file (no quantities);
#' 2. QuantStudio reported no standard curve (all slopes missing);
#' 3. QuantStudio used wells as standards that the platemap names as samples/controls;
#' 4. fewer than `min_detected` standard wells amplified.
#'
#' @param wells Prepared wells tibble (see [check_run_qc()]).
#' @param min_detected Minimum number of detected standard wells per target.
#' @return Tibble with one row per target: `target, copies_available, reason, slope,
#'   r2, efficiency, n_standards_detected`. `reason` is `NA` when copies are available.
#' @export
assess_standard_curve <- function(wells, min_detected = 3) {
  # Shared with check_run_qc(): wells QuantStudio fitted as standards but named otherwise.
  wells_flagged <- dplyr::mutate(wells, standard_conflict = find_standard_conflicts(wells))

  # Zero-row template so an empty `wells` still returns the documented columns.
  template <- tibble::tibble(
    target = character(), copies_available = logical(), reason = character(),
    slope = numeric(), r2 = numeric(), efficiency = numeric(),
    n_standards_detected = integer()
  )

  assess_one_target <- function(target_wells, target) {
    n_detected <- sum(target_wells$task %in% "STANDARD" & target_wells$detected)
    conflict_wells <- target_wells$well_position[target_wells$standard_conflict]

    # First failing reason wins; NA when every check passes.
    reason <- if (any(target_wells$format %in% "da_results")) {
      "This export has no quantities. Upload the 'Standard Curve Result' file to get copies."
    } else if (all(is.na(target_wells$slope))) {
      paste0("QuantStudio reported no standard curve for ", target, ".")
    } else if (length(conflict_wells) > 0) {
      paste0("QuantStudio used ", paste(conflict_wells, collapse = ", "),
             " as standards, but the platemap names them as samples/controls.")
    } else if (n_detected < min_detected) {
      paste0("Only ", n_detected, " standard ", if (n_detected == 1) "well" else "wells",
             " amplified for ", target, "; at least ", min_detected, " are needed.")
    } else {
      NA_character_
    }

    tibble::tibble(
      target = target,
      copies_available = is.na(reason),
      reason = reason,
      slope = first_non_na(target_wells$slope),
      r2 = first_non_na(target_wells$r2),
      efficiency = first_non_na(target_wells$efficiency),
      n_standards_detected = as.integer(n_detected)
    )
  }

  # One list element per target, named by the target.
  by_target <- split(wells_flagged, wells_flagged$target)
  per_target <- unname(purrr::imap(by_target, assess_one_target))
  dplyr::bind_rows(c(list(template), per_target))
}

#' Keep copy numbers only where a valid standard curve supports them
#'
#' A quantity is only a copy number when QuantStudio fitted it from a trustworthy standard
#' curve (MIQE, Bustin et al. 2009), which [assess_standard_curve()] decides per target. This
#' is the ONE step that applies that decision to a table, so the replicate summary, the wells
#' table and the hover text can never show copies for a rejected curve. It works on both
#' the wells and the replicate summary:
#' * adds `copies_available` (logical, per target; `FALSE` for a target missing from
#'   `curve_status`);
#' * when `x` has `mean_log10_quantity` (the summary), sets it to `NA` where the target has
#'   no valid curve and on `role == "standard"` rows (the amount loaded into a standard is
#'   nominal, not a measurement).
#'
#' The wells' raw `quantity` (the instrument's value) is left as it is; read it together
#' with `copies_available`.
#'
#' @param x Wells tibble or replicate summary (from [summarise_replicates()]); needs
#'   `target`, and `role` when it has `mean_log10_quantity`.
#' @param curve_status Tibble from [assess_standard_curve()].
#' @return `x` with `copies_available` added (or replaced) and, for a summary, the gated
#'   `mean_log10_quantity`. The input is not modified.
#' @export
#' @examples
#' summary <- tibble::tibble(target = c("WNV", "WNV", "SLEV"), role = c("sample", "standard", "sample"),
#'                           mean_log10_quantity = c(3.1, 4, 2.2))
#' status <- tibble::tibble(target = c("WNV", "SLEV"), copies_available = c(TRUE, FALSE))
#' gate_copies(summary, status)
gate_copies <- function(x, curve_status) {
  # Targets whose curve passed every check (`%in% TRUE` treats NA as not available).
  valid_targets <- curve_status$target[curve_status$copies_available %in% TRUE]
  gated <- dplyr::mutate(x, copies_available = .data$target %in% valid_targets)

  if (!"mean_log10_quantity" %in% names(gated)) {
    return(gated)
  }
  dplyr::mutate(
    gated,
    mean_log10_quantity = dplyr::if_else(
      .data$copies_available & !(.data$role %in% "standard"),
      .data$mean_log10_quantity, NA_real_
    )
  )
}
