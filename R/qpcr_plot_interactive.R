# qpcr_plot_interactive.R -- hoverable (plotly) versions of the timecourse and overview.
#
# They are the same figures as plot_timecourse() / plot_sample_overview(): the ggplot is
# built by the same internal builders (R/qpcr_plot.R) with `hover = TRUE`, which adds a
# `text` column (the tooltip) and then plotly::ggplotly() turns it into a widget showing
# only that text on hover. The CSU id (sample name), well, timepoint, plate and Cq are in
# the tooltip, so a point can be traced back to its well.
#
# Pure: they return a widget and write nothing (see save_qpcr_outputs() for the html files).

#' Interactive samples-over-time plot
#'
#' The [plot_timecourse()] figure as a plotly widget. Hovering a point shows
#' `"<sample name>"`, `"Well <position>"`, the timepoint, `"Cq <value>"` (or
#' `"Cq ND (plotted at 40)"` for a non-detect), `"log10 copies <value>"` when the well has
#' a quantity and one line per name field such as `"Plate 1"` (including fields with
#' `group: false`). Hovering a replicate mean shows the sample, timepoint, mean and how many
#' replicates were detected.
#'
#' @inheritParams plot_timecourse
#' @return A plotly htmlwidget.
#' @export
plot_timecourse_interactive <- function(wells, summary, y_var = c("cq", "log10_quantity"),
                                        colour = NULL, facet = "target", linetype = NULL,
                                        reverse_cq_axis = TRUE, nd_cq = 40) {
  p <- build_timecourse_plot(wells, summary, y_var = match.arg(y_var), colour = colour, facet = facet,
                             linetype = linetype, reverse_cq_axis = reverse_cq_axis, nd_cq = nd_cq,
                             hover = TRUE)
  # tooltip = "text": show only the text column, not plotly's default x/y/colour lines.
  plotly::ggplotly(p, tooltip = "text")
}

#' Interactive sample-type overview
#'
#' The [plot_sample_overview()] figure as a plotly widget; hovering a well shows its sample
#' name (CSU id), well, sample type, Cq (or ND) and name fields.
#'
#' @inheritParams plot_sample_overview
#' @return A plotly htmlwidget.
#' @export
plot_overview_interactive <- function(wells, reverse_cq_axis = TRUE) {
  p <- build_overview_plot(wells, reverse_cq_axis = reverse_cq_axis, hover = TRUE)
  plotly::ggplotly(p, tooltip = "text")
}
