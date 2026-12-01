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

# ---- colours: Dark2 for samples, a fixed red / gray for controls ------------------------
# Default colours of control samples (the settings `figures: pos_control_colour` and
# `neg_control_colour` override them): positive controls a warm red, negative controls a
# light gray. Hex codes, so they are the same in every figure and in the saved files.
qpcr_default_control_colours <- c(pos_control = "#D7301F", neg_control = "#BDBDBD")

# The two control colours for a figures settings list: the setting when given, else the
# default. `figures` is the `figures` block of the qpcr settings (or NULL). Pure; returns a
# character vector named pos_control / neg_control.
figures_control_colours <- function(figures) {
  c(pos_control = figures$pos_control_colour %||% qpcr_default_control_colours[["pos_control"]],
    neg_control = figures$neg_control_colour %||% qpcr_default_control_colours[["neg_control"]])
}

# `n` colours from ColorBrewer "Dark2". Dark2 has only 8 colours; with more levels (e.g.
# many sample names) the palette is interpolated rather than dropping points.
dark2_palette <- function(n) {
  if (n == 0) {
    return(character(0))
  }
  if (n <= 8) {
    # brewer.pal() needs n >= 3; the first n colours are the same as scale_colour_brewer's.
    RColorBrewer::brewer.pal(max(n, 3), "Dark2")[seq_len(n)]
  } else {
    grDevices::colorRampPalette(RColorBrewer::brewer.pal(8, "Dark2"))(n)
  }
}

# The control role of each colour level: "pos_control" / "neg_control" when EVERY well of that
# level has that role, else NA (a level that mixes controls and samples, e.g. colouring by
# target, is not a control). `levels` are the colour levels, `values` the level of each well and
# `roles` the role of each well (NULL when the table has no `role` column). Pure; returns a
# character vector named by `levels`.
level_roles <- function(levels, values, roles) {
  values <- as.character(values)
  vapply(stats::setNames(levels, levels), function(level) {
    in_level <- roles[values %in% level]
    if (length(in_level) > 0 && all(in_level %in% "pos_control")) {
      "pos_control"
    } else if (length(in_level) > 0 && all(in_level %in% "neg_control")) {
      "neg_control"
    } else {
      NA_character_
    }
  }, character(1))
}

# One colour per level: a control level gets its control colour, the rest take the Dark2
# palette in order (so controls no longer use up palette colours). `roles` is one entry per
# level (see level_roles()); `control_colours` the named pair from figures_control_colours().
# Pure; returns a character vector named by `levels`.
control_colour_values <- function(levels, roles, control_colours) {
  is_control <- !is.na(roles)
  values <- character(length(levels))
  values[is_control] <- unname(control_colours[roles[is_control]])
  values[!is_control] <- dark2_palette(sum(!is_control))
  stats::setNames(values, levels)
}

# Discrete colour scale for `levels` (see control_colour_values()); `name` is the legend title.
control_colour_scale <- function(levels, roles, control_colours, name) {
  ggplot2::scale_colour_manual(
    values = control_colour_values(levels, roles, control_colours),
    name = name, drop = FALSE, na.value = "grey50"
  )
}

# Plain y scale for the timecourse (non-detects are drawn at real y values, so there is
# no "ND" tick). `reverse` TRUE -> scale_y_reverse(); `name` is the axis title.
timecourse_y_scale <- function(reverse, name) {
  if (reverse) ggplot2::scale_y_reverse(name = name) else ggplot2::scale_y_continuous(name = name)
}

# Where non-detects are drawn, as text for the caption and tooltips ("Cq 40" or
# "the axis floor"). `y_var` is "cq" or "log10_quantity", `nd_cq` the Cq used for non-detects.
nd_note <- function(y_var, nd_cq) {
  if (y_var == "cq") paste0("Cq ", format(nd_cq)) else "the axis floor"
}

# ---- inconclusive wells: stars and the subtitle note ------------------------------------
# A well whose Amp Status is INCONCLUSIVE and that has a Cq counts as detected (the setting
# `detection$count_inconclusive`, see read_quantstudio_results()), so it sits at its own Cq
# like any detected well. It is drawn as a star (pch 8; plotly shows it as an asterisk
# marker) instead of a dot, and the figure's subtitle says what the star means.
inconclusive_shape <- 8

# One note per figure kind: the standard curve's line is QuantStudio's own fit, not ours.
inconclusive_note <- "Stars: inconclusive result (Amp Status INCONCLUSIVE); counted as detected."
inconclusive_note_curve <- paste0("Stars: inconclusive standards (Amp Status INCONCLUSIVE); ",
                                  "the line is QuantStudio's own fit.")

# Which wells are drawn as stars: inconclusive, detected and with a Cq. `wells` needs
# `detected` and `cq`; a table with no `inconclusive` column (hand-built, or from an older
# run) simply has no stars. Pure; one TRUE/FALSE per row.
is_inconclusive_star <- function(wells) {
  flag <- if ("inconclusive" %in% names(wells)) wells$inconclusive else rep(FALSE, nrow(wells))
  flag %in% TRUE & wells$detected %in% TRUE & !is.na(wells$cq)
}

# The star layer, or NULL when no well is a star: adding NULL to a ggplot changes nothing, so
# a plot without stars has no empty extra layer (and plotly no empty trace). `data` is the
# star rows only; `mapping` NULL inherits the plot's aesthetics. Other arguments go to geom_point().
star_layer <- function(data, mapping = NULL, ...) {
  if (nrow(data) == 0) {
    return(NULL)
  }
  ggplot2::geom_point(data = data, mapping = mapping, shape = inconclusive_shape, ...)
}

# Add the subtitle to a ggplot only when a star is drawn on it. Pure; returns the plot.
add_inconclusive_subtitle <- function(p, any_star, note = inconclusive_note) {
  if (any_star) p + ggplot2::labs(subtitle = note) else p
}

# The Cq at which the timecourse actually draws non-detects. Normally `nd_cq` (from
# `figures$nd_cq`), but when a DETECTED well on the timecourse (one with a timepoint) has a
# Cq >= nd_cq, non-detects would sit among real measurements; they are then drawn at
# max(nd_cq, ceiling(latest detected Cq) + 1) instead. `wells` is the wells tibble (needs
# cq, detected, timepoint_label). Pure; returns one number. The plot caption, the hover text
# and the app's on-screen note all use this value, and make_qpcr_plots() reports the change.
timecourse_nd_cq <- function(wells, nd_cq) {
  is_measured <- wells$detected %in% TRUE & !is.na(wells$cq) & !is.na(wells$timepoint_label)
  measured_cq <- wells$cq[is_measured]
  if (length(measured_cq) == 0 || max(measured_cq) < nd_cq) {
    return(nd_cq)
  }
  max(nd_cq, ceiling(max(measured_cq)) + 1)
}

# Tooltip text of every well: sample name (the CSU id), well, timepoint, Cq (or "ND" with
# where it is drawn), log10 copies when the well has a quantity AND `copies_available` (set by
# gate_copies()) is TRUE, and one line per name
# field ("Plate 1"). Lines are joined with <br> because plotly renders tooltips as HTML.
# `wells` is a wells tibble (needs sample_name, well_position, timepoint_label, cq,
# detected, quantity); `field_columns` the name-field columns to show; `nd_note` says where
# non-detects are drawn. Pure; returns one string per row of `wells`.
build_well_hover_text <- function(wells, field_columns = character(), nd_note = NULL) {
  cq_text <- dplyr::if_else(
    wells$detected & !is.na(wells$cq), paste0("Cq ", format_hover_number(wells$cq)),
    paste0("Cq ND", if (is.null(nd_note)) "" else paste0(" (plotted at ", nd_note, ")"))
  )
  # Copies only where gate_copies() found a valid curve for the target; wells that never
  # went through gate_copies() (no `copies_available` column) show no copies at all.
  copies_checked <- if ("copies_available" %in% names(wells)) wells$copies_available %in% TRUE else FALSE
  has_copies <- copies_checked & wells$detected & !is.na(wells$quantity) & wells$quantity > 0
  copies_text <- dplyr::if_else(
    has_copies, paste0("log10 copies ", format_hover_number(log10(dplyr::if_else(has_copies, wells$quantity, 1)))),
    NA_character_
  )
  # Stars say why they are stars (NA lines are dropped by paste_hover_lines()).
  star_text <- dplyr::if_else(is_inconclusive_star(wells), "Inconclusive result (Amp Status INCONCLUSIVE)",
                              NA_character_)
  paste_hover_lines(
    list(wells$sample_name, paste0("Well ", wells$well_position), wells$timepoint_label, cq_text, copies_text,
         star_text),
    field_hover_lines(wells, field_columns)
  )
}

# Tooltip text of every replicate mean (one row of the summary): sample, timepoint, the mean
# on the plotted scale (or "no replicate detected"), how many replicates were detected, and the
# grouping fields. `summary` is the summary tibble; `y_var` "cq" or "log10_quantity".
build_mean_hover_text <- function(summary, y_var, field_columns = character()) {
  mean_value <- if (y_var == "cq") summary$mean_cq else summary$mean_log10_quantity
  mean_label <- if (y_var == "cq") "mean Cq " else "mean log10 copies "
  mean_text <- dplyr::if_else(
    summary$n_detected == 0, "no replicate detected", paste0(mean_label, format_hover_number(mean_value))
  )
  paste_hover_lines(
    list(summary$base_name, summary$timepoint_label, mean_text,
         paste0(summary$n_detected, " of ", summary$n_wells, " wells detected")),
    field_hover_lines(summary, field_columns)
  )
}

# "Plate 1"-style lines for name-field columns: the field name with a capital letter and
# its value; NA where a row has no value. Returns a list of character vectors, one per field.
field_hover_lines <- function(data, field_columns) {
  purrr::map(rlang::set_names(field_columns), function(column) {
    value <- as.character(data[[column]])
    label <- paste0(toupper(substring(column, 1, 1)), substring(column, 2))
    dplyr::if_else(is.na(value), NA_character_, paste(label, value))
  })
}

# Join per-row text vectors into one string per row, separated by <br>, skipping NA (a line
# that does not apply to that row). `lines` and `field_lines` are lists of equal-length
# character vectors (one element per line of text); `field_lines` may be empty.
paste_hover_lines <- function(lines, field_lines = list()) {
  purrr::pmap_chr(c(unname(lines), unname(field_lines)), function(...) {
    paste(purrr::discard(c(...), is.na), collapse = "<br>")
  })
}

# Number for a tooltip: 2 decimals, no padding.
format_hover_number <- function(x) format(round(x, 2), nsmall = 2, trim = TRUE)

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
#' One point per well, a larger point for each replicate mean and lines joining the
#' means of one sample across timepoints. Only wells with a timepoint are shown. The
#' stock (`S`) and the day points of a sample share one line and one colour. Reference
#' timepoints (such as "S", the stock) sit before day 0, separated by a dashed line. A
#' mean where replicates disagree on detection is drawn as a hollow point, and a timepoint
#' where no replicate was detected as an open triangle (it marks the non-detect position,
#' not a measured mean).
#'
#' Non-detects are drawn, for display only, at Cq `nd_cq` (default 40) with no separate
#' band, and a sample's line passes through them: the line value of a sample at a
#' timepoint is the mean Cq of its detected wells, or `nd_cq` when none was detected. With
#' `y_var = "log10_quantity"` non-detects are drawn at the axis floor (one unit below the
#' smallest measured log10 copies, or 0 when nothing was measured) instead. The data
#' (`wells$cq`, `summary$mean_cq`) are not changed: non-detects stay `NA`.
#'
#' @param wells Prepared wells tibble (see [check_run_qc()]).
#' @param summary Output of [summarise_replicates()]; include every name field you want
#'   to use for `colour`, `linetype` or `facet` in its `field_names` (see
#'   [grouping_field_names()]). The lines are drawn per target x sample x those fields.
#' @param y_var `"cq"` or `"log10_quantity"`. The latter needs quantities in `wells`.
#' @param colour,linetype `NULL` or the name of a column (e.g. `"base_name"` to colour by
#'   sample) to map to colour / line type. Numbers are treated as categories.
#' @param facet `NULL` or the name of a column to split panels by (default `"target"`).
#' @param reverse_cq_axis Reverse the Cq axis so low Cq (more template) is higher.
#'   Ignored for `"log10_quantity"`, which also leaves out STANDARD wells (their quantity is
#'   the amount loaded, not a result).
#' @param nd_cq Cq at which non-detects are drawn (default 40). When a detected well on the
#'   timecourse has a Cq at or above it, non-detects are drawn at
#'   `max(nd_cq, ceiling(latest detected Cq) + 1)` instead, and the caption gives that value.
#'   Ignored for `"log10_quantity"`.
#' @param control_colours Named character vector `c(pos_control = , neg_control = )`: the
#'   colours of lines whose wells are all positive / all negative controls (default a warm
#'   red and a light gray). Every other colour level takes the next Dark2 colour. The
#'   settings `figures: pos_control_colour` / `neg_control_colour` give this vector through
#'   [make_qpcr_plots()].
#' @return A ggplot object.
#' @export
#' @importFrom rlang .data %||%
plot_timecourse <- function(wells, summary, y_var = c("cq", "log10_quantity"),
                            colour = NULL, facet = "target", linetype = NULL,
                            reverse_cq_axis = TRUE, nd_cq = 40,
                            control_colours = qpcr_default_control_colours) {
  build_timecourse_plot(wells, summary, y_var = match.arg(y_var), colour = colour, facet = facet,
                        linetype = linetype, reverse_cq_axis = reverse_cq_axis, nd_cq = nd_cq,
                        control_colours = control_colours, hover = FALSE)
}

# The timecourse builder behind plot_timecourse() and plot_timecourse_interactive().
# Same arguments as plot_timecourse() plus `hover`: when TRUE every layer's data gets a
# `text` column (the tooltip) and the plot maps it to the `text` aesthetic. That aesthetic
# is only for plotly, so it is mapped on the plot (not on individual layers: a layer-level
# unknown aesthetic makes ggplot2 warn) and only in the interactive builder.
build_timecourse_plot <- function(wells, summary, y_var, colour, facet, linetype,
                                  reverse_cq_axis, nd_cq, control_colours, hover) {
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

  # Measured y value of every well and every mean. Wells that are not detected, or whose
  # value cannot be computed, have NA here; non-detects get `nd_value` below.
  y_label <- if (y_var == "cq") "Cq" else "log10 copies"
  well_value <- if (y_var == "cq") {
    ifelse(wells_timed$detected, wells_timed$cq, NA_real_)
  } else {
    # log10 only exists for positive quantities.
    positive <- !is.na(wells_timed$quantity) & wells_timed$quantity > 0
    ifelse(wells_timed$detected & positive, log10(wells_timed$quantity), NA_real_)
  }
  mean_value <- if (y_var == "cq") summary_timed$mean_cq else summary_timed$mean_log10_quantity

  # Where non-detects are drawn (display only): Cq -> `nd_cq`, moved above the latest
  # detected Cq when it would sit among measurements (timecourse_nd_cq()); log10 copies ->
  # the axis floor, just below the smallest measured value.
  used_nd_cq <- timecourse_nd_cq(wells, nd_cq)
  nd_value <- if (y_var == "cq") used_nd_cq else nd_position(c(well_value, mean_value), reverse = FALSE)

  # Wells to draw. A detected well with no usable quantity cannot be placed at all
  # (log10 view), so it is dropped; a non-detect sits at `nd_value`.
  wells_plot <- wells_timed |>
    dplyr::mutate(
      y_plot = dplyr::if_else(!.data$detected, nd_value, well_value),
      # Inconclusive wells are drawn as stars instead of dots (see is_inconclusive_star()).
      is_star = is_inconclusive_star(wells_timed)
    ) |>
    dplyr::filter(!is.na(.data$y_plot))

  # Replicate means. The line value is the mean of the detected wells, or `nd_value` when
  # no replicate was detected, so a line never breaks at a non-detect. Line group = every
  # grouping column of the summary except the timepoint and the statistics, so one line
  # per target x sample x grouping field (the stock S and the days share one line).
  statistic_columns <- c("timepoint_label", "timepoint_x", "n_wells", "n_detected",
                         "mean_cq", "mean_log10_quantity", "split_detection", "copies_available")
  line_columns <- setdiff(names(summary_timed), statistic_columns)
  summary_plot <- summary_timed |>
    dplyr::mutate(
      mean_y = dplyr::if_else(.data$n_detected == 0, nd_value, mean_value),
      line_group = do.call(paste, c(as.list(summary_timed[line_columns]), sep = "|"))
    ) |>
    dplyr::filter(!is.na(.data$mean_y)) # detected but no usable quantity (log10 view)

  # Tooltips for the interactive version (see build_timecourse_plot's header comment).
  if (hover) {
    # Name fields are the wells columns the reader/classifier/parser do not create.
    field_columns <- setdiff(names(wells), qpcr_reserved_columns)
    wells_plot <- dplyr::mutate(
      wells_plot,
      text = build_well_hover_text(wells_plot, field_columns,
                                   nd_note = if (y_var == "cq") format(used_nd_cq) else "the axis floor")
    )
    summary_plot <- dplyr::mutate(
      summary_plot, text = build_mean_hover_text(summary_plot, y_var, intersect(field_columns, names(summary_plot)))
    )
  }

  # Shared discrete levels so colour / linetype agree between wells and means.
  levels_for <- function(column) {
    if (is.null(column)) "samples" else discrete_levels(c(wells_timed[[column]], summary_timed[[column]]))
  }
  colour_levels   <- levels_for(colour)
  # Which colour levels are controls (every well of the level is a pos / neg control). With no
  # colour column there is one level and nothing is a control.
  colour_roles <- if (is.null(colour)) {
    rep(NA_character_, length(colour_levels))
  } else {
    level_roles(colour_levels, wells_timed[[colour]],
                if ("role" %in% names(wells_timed)) wells_timed$role else NULL)
  }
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

  # Three kinds of mean, each with its own marker: every replicate detected (filled point),
  # replicates disagree (hollow point), no replicate detected (open triangle: the value is
  # only the display position of non-detects, not a measurement).
  split_means <- dplyr::filter(summary_plot, .data$split_detection)
  whole_means <- dplyr::filter(summary_plot, !.data$split_detection, .data$n_detected > 0)
  nd_means    <- dplyr::filter(summary_plot, .data$n_detected == 0)

  # With `hover` the tooltip column is mapped once, for the whole plot. Every data layer
  # below has a `text` column; the vline and the nd/band annotation carry their own data and
  # do not inherit it (geom_vline / annotate set inherit.aes = FALSE).
  base_mapping <- if (hover) ggplot2::aes(text = .data$text) else ggplot2::aes()

  p <- ggplot2::ggplot(mapping = base_mapping) +
    # individual wells: small, translucent, nudged sideways so replicates do not overlap
    ggplot2::geom_point(
      data = dplyr::filter(wells_plot, !.data$is_star),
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
    # open triangle: no replicate detected, drawn at the non-detect position only
    ggplot2::geom_point(
      data = nd_means,
      ggplot2::aes(x = .data$timepoint_x, y = .data$mean_y, colour = .data$colour_value),
      shape = 2, size = 3, stroke = 1.1
    ) +
    # star: an inconclusive well (counted as detected), at its own value, drawn last so it
    # stays on top. Same jitter seed as the dots so it sits in the same column.
    star_layer(
      dplyr::filter(wells_plot, .data$is_star),
      ggplot2::aes(x = .data$timepoint_x, y = .data$y_plot, colour = .data$colour_value),
      size = 2.6, stroke = 0.9,
      position = ggplot2::position_jitter(width = 0.12, height = 0, seed = 1)
    ) +
    ggplot2::scale_x_continuous(name = "Timepoint", breaks = x_ticks$timepoint_x,
                                labels = x_ticks$timepoint_label) +
    timecourse_y_scale(reverse = (y_var == "cq" && reverse_cq_axis), name = y_label) +
    control_colour_scale(colour_levels, colour_roles, control_colours, name = colour) +
    ggplot2::scale_linetype_discrete(name = linetype, drop = FALSE) +
    ggplot2::labs(caption = paste0("Hollow points: replicates disagree on detection\n",
                                   "Open triangles: no replicate detected\n",
                                   "Not detected: plotted at ", nd_note(y_var, used_nd_cq))) +
    ggplot2::theme_classic()

  if (has_divider) {
    p <- p + ggplot2::geom_vline(xintercept = divider_x, linetype = "dashed", colour = "grey40")
  }
  # Subtitle only when a star is on the plot.
  p <- add_inconclusive_subtitle(p, any(wells_plot$is_star))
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
#' @param control_colours Named character vector `c(pos_control = , neg_control = )`: the
#'   colours of the positive and negative control groups (default a warm red and a light
#'   gray). The other groups take Dark2 colours in order.
#' @return A ggplot object whose data has the display label in `sample_type_plot`.
#' @export
#' @importFrom rlang .data
plot_sample_overview <- function(wells, reverse_cq_axis = TRUE,
                                 control_colours = qpcr_default_control_colours) {
  build_overview_plot(wells, reverse_cq_axis = reverse_cq_axis, control_colours = control_colours,
                      hover = FALSE)
}

# The overview builder behind plot_sample_overview() and plot_overview_interactive().
# With `hover` TRUE the data gets a `text` column (tooltip), mapped for the whole plot
# (see build_timecourse_plot() for why it is not mapped on a layer).
build_overview_plot <- function(wells, reverse_cq_axis, control_colours, hover) {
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
      y_plot = dplyr::if_else(.data$detected & !is.na(.data$cq), .data$cq, nd),
      # Inconclusive wells are drawn as stars instead of dots (see is_inconclusive_star()).
      is_star = is_inconclusive_star(dplyr::pick(dplyr::everything()))
    )
  if (hover) {
    # Wells columns the reader/classifier/parser do not create are the name fields.
    field_columns <- setdiff(names(wells), qpcr_reserved_columns)
    plot_data <- dplyr::mutate(
      plot_data,
      text = paste_hover_lines(
        list(.data$sample_name, paste0("Well ", .data$well_position), paste0("Type ", .data$sample_type_plot),
             dplyr::if_else(.data$detected & !is.na(.data$cq), paste0("Cq ", format_hover_number(.data$cq)),
                            "Cq ND"),
             dplyr::if_else(.data$is_star, "Inconclusive result (Amp Status INCONCLUSIVE)", NA_character_)),
        field_hover_lines(plot_data, field_columns)
      )
    )
  }
  base_mapping <- if (hover) {
    ggplot2::aes(x = .data$sample_type_plot, y = .data$y_plot, colour = .data$sample_type_plot,
                 text = .data$text)
  } else {
    ggplot2::aes(x = .data$sample_type_plot, y = .data$y_plot, colour = .data$sample_type_plot)
  }

  p <- ggplot2::ggplot(plot_data, base_mapping) +
    nd_band_layer(nd) +
    ggplot2::geom_point(data = dplyr::filter(plot_data, !.data$is_star),
                        position = ggplot2::position_jitter(width = 0.2, height = 0, seed = 1),
                        alpha = 0.7, size = 2) +
    # star: an inconclusive well (counted as detected), drawn on top of the dots
    star_layer(dplyr::filter(plot_data, .data$is_star),
               position = ggplot2::position_jitter(width = 0.2, height = 0, seed = 1),
               size = 2.6, stroke = 0.9) +
    ggplot2::facet_wrap(ggplot2::vars(.data$target)) +
    nd_y_scale(plot_data$cq[plot_data$detected], nd, reverse = reverse_cq_axis, name = "Cq") +
    control_colour_scale(
      levels(plot_data$sample_type_plot),
      level_roles(levels(plot_data$sample_type_plot), plot_data$sample_type_plot, plot_data$role),
      control_colours, name = NULL
    ) +
    ggplot2::guides(colour = "none") + # the x axis already names the sample type
    ggplot2::labs(x = "Sample type") +
    ggplot2::theme_classic() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  add_inconclusive_subtitle(p, any(plot_data$is_star))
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
  # Slope and R² to 4 decimals: at 3, an R² of 0.9998 would print as "1.000".
  panel_labels <- curve_status |>
    dplyr::mutate(
      facet_label = dplyr::if_else(
        .data$copies_available,
        sprintf("%s: slope %.4f, R² %.4f, efficiency %.1f%%",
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
    dplyr::mutate(
      log10_quantity = log10(.data$quantity),
      # Inconclusive standards are drawn as stars instead of dots (see is_inconclusive_star()).
      is_star = is_inconclusive_star(dplyr::pick(dplyr::everything()))
    ) |>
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
    ggplot2::geom_point(data = dplyr::filter(standards, !.data$is_star),
                        ggplot2::aes(x = .data$log10_quantity, y = .data$cq),
                        colour = RColorBrewer::brewer.pal(3, "Dark2")[[1]], size = 2.5) +
    # star: an inconclusive standard (counted as detected, so it is on the plot)
    star_layer(dplyr::filter(standards, .data$is_star),
               ggplot2::aes(x = .data$log10_quantity, y = .data$cq),
               colour = RColorBrewer::brewer.pal(3, "Dark2")[[1]], size = 3, stroke = 0.9) +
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
  add_inconclusive_subtitle(p, any(standards$is_star), note = inconclusive_note_curve)
}
