# qpcr_plot.R -- the three qPCR figures: samples over time, sample-type overview and
# the standard curve.
#
# All plot functions are pure: they take wells / summary / curve-status tibbles and
# return a ggplot object, never modifying their inputs. Shared conventions:
#   * Cq is shown on a reversed axis by default (low Cq = more template = "up").
#   * Non-detects (ND, no Cq) are not measurements, so they are drawn inside a grey band
#     at a position away from the measured values, and the axis label says "ND".
#   * theme_classic(); categorical colours from ColorBrewer "Dark2".
#
# Wells need the columns from the reader, platemap join, classification and name parsing
# (well_position, target, task, cq, quantity, detected, sample_name, sample_type, role,
# timepoint_label, timepoint_day, timepoint_x, plus any user field columns).

# Half the height (in y units) of the grey ND band drawn around the ND position.
nd_band_half_height <- 1

# ---- internal helpers ---------------------------------------------------------------

# Stop with a readable message when `data` lacks columns a plot needs.
# `data` is a tibble, `columns` the required names, `data_name` how to call it in the message.
assert_plot_columns <- function(data, columns, data_name) {
  missing_columns <- setdiff(columns, names(data))
  if (length(missing_columns) > 0) {
    stop("`", data_name, "` is missing column(s): ", paste(missing_columns, collapse = ", "),
         call. = FALSE)
  }
  invisible(data)
}

# Validate an optional "column name" argument (colour / linetype / facet).
# Returns NULL when `column` is NULL, otherwise the name once checked to be a single
# string present in every data frame in `frames`.
check_plot_column <- function(column, arg_name, frames) {
  if (is.null(column)) return(NULL)
  if (!is.character(column) || length(column) != 1 || is.na(column)) {
    stop("`", arg_name, "` must be NULL or a single column name.", call. = FALSE)
  }
  purrr::walk(frames, function(frame) {
    if (!column %in% names(frame)) {
      stop("`", arg_name, "` = \"", column, "\" is not a column of the data; ",
           "for name fields include it in summarise_replicates(field_names = ).", call. = FALSE)
    }
  })
  column
}

# Sorted unique values of `x` as text; numbers sort numerically (passage 2 before 10).
# Used so a numeric field becomes a discrete factor with the same levels in every layer.
discrete_levels <- function(x) {
  values <- unique(x[!is.na(x)])
  if (is.numeric(values)) as.character(sort(values)) else sort(as.character(values))
}

# Return `data` with a new factor column `new_name` (used as the colour / linetype value).
# `column` is the user's chosen column, or NULL -> every row gets `constant` (the legend
# is hidden later). `levels` are shared by every layer so legends line up.
add_discrete_column <- function(data, new_name, column, constant, levels) {
  values <- if (is.null(column)) rep(constant, nrow(data)) else as.character(data[[column]])
  data[[new_name]] <- factor(values, levels = levels)
  data
}

# Axis breaks for the measured values: pretty numbers inside the measured range only
# (so no tick lands inside or beyond the ND band). `values` are the measured y values.
measured_breaks <- function(values) {
  values <- values[is.finite(values)]
  if (length(values) == 0) return(numeric(0))
  candidate <- pretty(values)
  candidate[candidate >= min(values) & candidate <= max(values)]
}

# y scale with an extra tick labelled "ND" at `nd`.
# `values` measured y values; `nd` the ND position; `reverse` TRUE -> scale_y_reverse().
nd_y_scale <- function(values, nd, reverse, name) {
  breaks <- c(measured_breaks(values), nd)
  labels <- c(format(measured_breaks(values), trim = TRUE), "ND")
  if (reverse) {
    ggplot2::scale_y_reverse(name = name, breaks = breaks, labels = labels)
  } else {
    ggplot2::scale_y_continuous(name = name, breaks = breaks, labels = labels)
  }
}

# Discrete colour scale from ColorBrewer "Dark2". Dark2 has only 8 colours; with more
# levels (e.g. many sample names) the palette is interpolated rather than dropping points.
# `n_levels` is the number of colour levels, `name` the legend title.
dark2_colour_scale <- function(n_levels, name) {
  if (n_levels <= 8) {
    ggplot2::scale_colour_brewer(palette = "Dark2", name = name, drop = FALSE, na.value = "grey50")
  } else {
    palette <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(8, "Dark2"))(n_levels)
    ggplot2::scale_colour_manual(values = palette, name = name, drop = FALSE, na.value = "grey50")
  }
}

# Grey rectangle spanning the full width of every panel around the ND position `nd`.
nd_band_layer <- function(nd) {
  ggplot2::annotate(
    "rect", xmin = -Inf, xmax = Inf,
    ymin = nd - nd_band_half_height, ymax = nd + nd_band_half_height,
    fill = "grey80", alpha = 0.6
  )
}

# ---- exported functions -------------------------------------------------------------

#' Where non-detects are drawn on the y axis
#'
#' Non-detects have no Cq, so they are drawn in a separate "ND" band. For Cq the band
#' sits above the largest measured value (`ceiling(max) + 3`; on the usual reversed Cq
#' axis that is the bottom of the plot), or at 45 when nothing was measured. With
#' `reverse = FALSE` the band sits below the smallest value instead (`floor(min) - 1`,
#' or 0 when nothing was measured), which suits `log10(quantity)` where bigger is higher.
#'
#' @param values Numeric vector of measured values (NA allowed).
#' @param reverse `TRUE` (default) to place ND at the numerically larger end, `FALSE` at
#'   the smaller end.
#' @return A single number.
#' @export
nd_position <- function(values, reverse = TRUE) {
  values <- values[is.finite(values)] # drops NA and +/-Inf; avoids max(numeric(0)) = -Inf
  if (reverse) {
    if (length(values) == 0) 45 else ceiling(max(values)) + 3
  } else {
    if (length(values) == 0) 0 else floor(min(values)) - 1
  }
}

#' Plot samples over time
#'
#' One point per well (detected wells at their Cq or log10 copies, non-detects in a grey
#' "ND" band), a larger point for each replicate mean and lines joining the means of one
#' sample across timepoints. Only wells with a timepoint are shown. Reference timepoints
#' (such as "S", the stock) sit before day 0, separated by a dashed line. A mean where
#' replicates disagree on detection is drawn as a hollow point. Lines join detected
#' means directly; a timepoint where the sample was entirely ND is skipped, not bridged
#' by a drop to the ND band.
#'
#' @param wells Prepared wells tibble (see [check_run_qc()]).
#' @param summary Output of [summarise_replicates()]; include every name field you want
#'   to use for `colour`, `linetype` or `facet` in its `field_names`.
#' @param y_var `"cq"` or `"log10_quantity"`. The latter needs quantities in `wells`.
#' @param colour,linetype `NULL` or the name of a column (e.g. `"passage"`, `"base_name"`)
#'   to map to colour / line type. Numbers are treated as categories.
#' @param facet `NULL` or the name of a column to split panels by (default `"target"`).
#' @param reverse_cq_axis Reverse the Cq axis so low Cq (more template) is higher.
#'   Ignored for `"log10_quantity"`, which also leaves out STANDARD wells (their quantity is
#'   the amount loaded, not a result).
#' @return A ggplot object.
#' @export
#' @importFrom rlang .data %||%
plot_timecourse <- function(wells, summary, y_var = c("cq", "log10_quantity"),
                            colour = NULL, facet = "target", linetype = NULL,
                            reverse_cq_axis = TRUE) {
  y_var <- match.arg(y_var)
  assert_plot_columns(wells, c("task", "cq", "quantity", "detected", "timepoint_label",
                               "timepoint_day", "timepoint_x"), "wells")
  assert_plot_columns(summary, c("timepoint_label", "timepoint_x", "n_wells", "n_detected",
                                 "mean_cq", "mean_log10_quantity", "split_detection"), "summary")
  colour    <- check_plot_column(colour, "colour", list(wells, summary))
  linetype  <- check_plot_column(linetype, "linetype", list(wells, summary))
  facet     <- check_plot_column(facet, "facet", list(wells, summary))

  # A STANDARD well's quantity is the nominal amount that was loaded, not an estimate from
  # a curve, so it is not a result and never counts as "having quantities".
  if (y_var == "log10_quantity" && all(is.na(wells$quantity[!(wells$task %in% "STANDARD")]))) {
    stop("This run has no quantities to plot (no standard curve results); use y_var = \"cq\".",
         call. = FALSE)
  }

  # Only wells / summary rows that have a timepoint (blanks and untimed samples are skipped).
  wells_timed   <- dplyr::filter(wells, !is.na(.data$timepoint_label))
  if (y_var == "log10_quantity") {
    # Standards carry nominal, not measured, quantities (see above): leave them out.
    wells_timed <- dplyr::filter(wells_timed, !(.data$task %in% "STANDARD"))
  }
  summary_timed <- dplyr::filter(summary, !is.na(.data$timepoint_label))
  if (nrow(wells_timed) == 0) {
    stop("No wells have a timepoint, so there is nothing to plot over time. ",
         "Check the timepoint settings.", call. = FALSE)
  }

  # y value of every well and every mean. Wells that are not detected, or whose value
  # cannot be computed, have NA here; ND wells get the ND position below.
  y_label <- if (y_var == "cq") "Cq" else "log10 copies"
  well_value <- if (y_var == "cq") {
    ifelse(wells_timed$detected, wells_timed$cq, NA_real_)
  } else {
    # log10 only exists for positive quantities.
    positive <- !is.na(wells_timed$quantity) & wells_timed$quantity > 0
    ifelse(wells_timed$detected & positive, log10(wells_timed$quantity), NA_real_)
  }
  mean_value <- if (y_var == "cq") summary_timed$mean_cq else summary_timed$mean_log10_quantity

  # ND band: Cq puts it beyond the largest Cq; log10 copies put it below the smallest value.
  measured_values <- c(well_value, mean_value)
  nd <- nd_position(measured_values, reverse = (y_var == "cq"))

  # Wells to draw. A detected well with no usable quantity cannot be placed at all
  # (log10 view), so it is dropped; an undetected well sits in the ND band.
  wells_plot <- wells_timed |>
    dplyr::mutate(
      y_plot = dplyr::if_else(!wells_timed$detected, nd, well_value)
    ) |>
    dplyr::filter(!is.na(.data$y_plot))

  # Replicate means: line group = every grouping column of the summary except the
  # timepoint and the statistics, so one line per target x sample x field combination.
  statistic_columns <- c("timepoint_label", "timepoint_x", "n_wells", "n_detected",
                         "mean_cq", "mean_log10_quantity", "split_detection")
  line_columns <- setdiff(names(summary_timed), statistic_columns)
  summary_plot <- summary_timed |>
    dplyr::mutate(
      mean_y = mean_value,
      line_group = do.call(paste, c(as.list(summary_timed[line_columns]), sep = "|"))
    ) |>
    dplyr::filter(!is.na(.data$mean_y)) # all-ND means have no line or point

  # Shared discrete levels so colour / linetype agree between wells and means.
  levels_for <- function(column) {
    if (is.null(column)) "samples" else discrete_levels(c(wells_timed[[column]], summary_timed[[column]]))
  }
  colour_levels   <- levels_for(colour)
  linetype_levels <- levels_for(linetype)
  wells_plot <- wells_plot |>
    add_discrete_column("colour_value", colour, "samples", colour_levels) |>
    add_discrete_column("linetype_value", linetype, "samples", linetype_levels)
  summary_plot <- summary_plot |>
    add_discrete_column("colour_value", colour, "samples", colour_levels) |>
    add_discrete_column("linetype_value", linetype, "samples", linetype_levels)

  # x axis: one tick per timepoint, labelled with the timepoint text ("S", "d0", "d2", ...).
  x_ticks <- dplyr::distinct(wells_timed, .data$timepoint_x, .data$timepoint_label) |>
    dplyr::arrange(.data$timepoint_x)

  # Divider between the reference timepoints (no day number) and the first real day.
  reference_x <- wells_timed$timepoint_x[is.na(wells_timed$timepoint_day)]
  first_day   <- suppressWarnings(min(wells_timed$timepoint_day, na.rm = TRUE)) # Inf if none
  has_divider <- length(reference_x) > 0 && is.finite(first_day)
  divider_x   <- if (has_divider) (max(reference_x) + first_day) / 2 else NA_real_

  split_means <- dplyr::filter(summary_plot, .data$split_detection)
  whole_means <- dplyr::filter(summary_plot, !.data$split_detection)

  p <- ggplot2::ggplot() +
    nd_band_layer(nd) +
    # individual wells: small, translucent, nudged sideways so replicates do not overlap
    ggplot2::geom_point(
      data = wells_plot,
      ggplot2::aes(x = .data$timepoint_x, y = .data$y_plot, colour = .data$colour_value),
      shape = 16, size = 1.8, alpha = 0.5,
      position = ggplot2::position_jitter(width = 0.12, height = 0, seed = 1)
    ) +
    ggplot2::geom_line(
      data = summary_plot,
      ggplot2::aes(x = .data$timepoint_x, y = .data$mean_y, group = .data$line_group,
                   colour = .data$colour_value, linetype = .data$linetype_value),
      linewidth = 0.6
    ) +
    ggplot2::geom_point(
      data = whole_means,
      ggplot2::aes(x = .data$timepoint_x, y = .data$mean_y, colour = .data$colour_value),
      shape = 16, size = 3
    ) +
    # hollow: replicates disagree on detection, so the mean covers only the detected wells
    ggplot2::geom_point(
      data = split_means,
      ggplot2::aes(x = .data$timepoint_x, y = .data$mean_y, colour = .data$colour_value),
      shape = 21, fill = "white", size = 3, stroke = 1.1
    ) +
    ggplot2::scale_x_continuous(name = "Timepoint", breaks = x_ticks$timepoint_x,
                                labels = x_ticks$timepoint_label) +
    nd_y_scale(measured_values, nd, reverse = (y_var == "cq" && reverse_cq_axis), name = y_label) +
    dark2_colour_scale(length(colour_levels), name = colour) +
    ggplot2::scale_linetype_discrete(name = linetype, drop = FALSE) +
    ggplot2::labs(caption = "Hollow points: replicates disagree on detection") +
    ggplot2::theme_classic()

  if (has_divider) {
    p <- p + ggplot2::geom_vline(xintercept = divider_x, linetype = "dashed", colour = "grey40")
  }
  # No colour / linetype column chosen -> a single level, so a legend would say nothing.
  if (is.null(colour))   p <- p + ggplot2::guides(colour = "none")
  if (is.null(linetype)) p <- p + ggplot2::guides(linetype = "none")
  if (!is.null(facet)) {
    p <- p + ggplot2::facet_wrap(ggplot2::vars(.data[[facet]]))
  }
  p
}

#' Plot Cq by sample type
#'
#' Jittered Cq of every named well, grouped by sample type and split by target, with
#' non-detects in the grey "ND" band. Wells whose name says "standard" but that
#' QuantStudio did not run as standards are labelled `"std (off-target)"`, so a
#' standard that is actually a sample on another target is easy to spot. Wells with no
#' name (blank wells) are not shown.
#'
#' @param wells Prepared wells tibble (see [check_run_qc()]).
#' @param reverse_cq_axis Reverse the Cq axis so low Cq is higher.
#' @return A ggplot object whose data has the display label in `sample_type_plot`.
#' @export
#' @importFrom rlang .data
plot_sample_overview <- function(wells, reverse_cq_axis = TRUE) {
  assert_plot_columns(wells, c("target", "task", "cq", "detected", "sample_name",
                               "sample_type", "role"), "wells")

  nd <- nd_position(wells$cq[wells$detected])

  plot_data <- wells |>
    dplyr::filter(!is.na(.data$sample_name)) |>
    dplyr::mutate(
      # Display label: off-target standards and unmatched names get their own labels.
      sample_type_plot = dplyr::case_when(
        .data$role %in% "standard" & !(.data$task %in% "STANDARD") ~ "std (off-target)",
        is.na(.data$sample_type) ~ "unclassified",
        TRUE ~ .data$sample_type
      ),
      sample_type_plot = factor(.data$sample_type_plot, levels = sort(unique(.data$sample_type_plot))),
      y_plot = dplyr::if_else(.data$detected & !is.na(.data$cq), .data$cq, nd)
    )

  ggplot2::ggplot(plot_data, ggplot2::aes(x = .data$sample_type_plot, y = .data$y_plot,
                                          colour = .data$sample_type_plot)) +
    nd_band_layer(nd) +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = 0.2, height = 0, seed = 1),
                        alpha = 0.7, size = 2) +
    ggplot2::facet_wrap(ggplot2::vars(.data$target)) +
    nd_y_scale(plot_data$cq[plot_data$detected], nd, reverse = reverse_cq_axis, name = "Cq") +
    dark2_colour_scale(nlevels(plot_data$sample_type_plot), name = NULL) +
    ggplot2::guides(colour = "none") + # the x axis already names the sample type
    ggplot2::labs(x = "Sample type") +
    ggplot2::theme_classic() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}

#' Plot the standard curve
#'
#' Cq against log10(copies) for the detected standard wells of each target, with the
#' straight line QuantStudio fitted. Each panel title reads
#' `"<target>: slope <s>, R² <r2>, efficiency <e>%"`. A target whose copy numbers
#' cannot be trusted (see [assess_standard_curve()]) gets its `reason` written in its panel.
#'
#' @param wells Prepared wells tibble (see [check_run_qc()]); uses `task == "STANDARD"`
#'   wells that are detected and have a quantity, plus `intercept`.
#' @param curve_status Output of [assess_standard_curve()].
#' @return A ggplot object.
#' @export
#' @importFrom rlang .data
plot_standard_curve <- function(wells, curve_status) {
  assert_plot_columns(wells, c("target", "task", "cq", "quantity", "detected", "intercept"), "wells")
  assert_plot_columns(curve_status, c("target", "copies_available", "reason", "slope", "r2",
                                      "efficiency"), "curve_status")

  # Panel title per target: the fit statistics when the curve is usable, else the name.
  panel_labels <- curve_status |>
    dplyr::mutate(
      facet_label = dplyr::if_else(
        .data$copies_available,
        sprintf("%s: slope %.2f, R² %.3f, efficiency %.1f%%",
                .data$target, .data$slope, .data$r2, .data$efficiency),
        .data$target
      )
    )

  # Detected standards with a usable quantity (log10 needs a positive number), for targets
  # whose curve can be trusted; untrusted targets only show their reason.
  usable_targets <- curve_status$target[curve_status$copies_available]
  standards <- wells |>
    dplyr::filter(.data$task %in% "STANDARD", .data$detected, !is.na(.data$cq),
                  !is.na(.data$quantity), .data$quantity > 0,
                  .data$target %in% usable_targets) |>
    dplyr::mutate(log10_quantity = log10(.data$quantity)) |>
    dplyr::left_join(dplyr::select(panel_labels, "target", "facet_label"), by = "target") |>
    dplyr::mutate(facet_label = dplyr::coalesce(.data$facet_label, .data$target))

  # The line QuantStudio fitted (Cq = slope * log10(copies) + intercept), usable targets only.
  intercepts <- wells |>
    dplyr::group_by(.data$target) |>
    dplyr::summarise(intercept = first_non_na(.data$intercept), .groups = "drop")
  fit_lines <- panel_labels |>
    dplyr::filter(.data$copies_available) |>
    dplyr::left_join(intercepts, by = "target") |>
    dplyr::filter(!is.na(.data$slope), !is.na(.data$intercept))

  # Unavailable targets: write the reason (wrapped to fit a panel) in the middle of the
  # data, or at 0 when there are no points at all.
  middle <- function(x) if (length(x) == 0) 0 else mean(range(x))
  unavailable <- panel_labels |>
    dplyr::filter(!.data$copies_available) |>
    dplyr::mutate(
      reason = stringr::str_wrap(.data$reason, width = 45),
      x_text = middle(standards$log10_quantity),
      y_text = middle(standards$cq)
    )

  p <- ggplot2::ggplot(standards) +
    ggplot2::geom_abline(data = fit_lines,
                         ggplot2::aes(slope = .data$slope, intercept = .data$intercept),
                         colour = "grey40") +
    ggplot2::geom_point(data = standards,
                        ggplot2::aes(x = .data$log10_quantity, y = .data$cq),
                        colour = RColorBrewer::brewer.pal(3, "Dark2")[[1]], size = 2.5) +
    ggplot2::geom_text(data = unavailable,
                       ggplot2::aes(x = .data$x_text, y = .data$y_text, label = .data$reason),
                       size = 3.5, colour = "grey30", lineheight = 0.95) +
    ggplot2::facet_wrap(ggplot2::vars(.data$facet_label)) +
    ggplot2::labs(x = "log10 copies", y = "Cq") +
    ggplot2::theme_classic() +
    ggplot2::theme(strip.background = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(hjust = 0))

  # Nothing to plot on the axes (no usable curve for any target): hide the meaningless axis
  # numbers so only the explanation is left.
  if (nrow(standards) == 0) {
    p <- p + ggplot2::theme(axis.text = ggplot2::element_blank(),
                            axis.ticks = ggplot2::element_blank(),
                            axis.line = ggplot2::element_blank())
  }
  p
}
