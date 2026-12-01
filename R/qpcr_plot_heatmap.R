# qpcr_plot_heatmap.R -- the plate heatmap: the platemap drawn as an 8 x 12 grid.
#
# One panel per target. Each tile is a well: the sample name over the Cq, and the tile colour
# is the Cq, a LOW Cq (a lot of template) warm and a HIGH Cq cool. Wells that were not
# detected are gray "ND" tiles; wells with no sample name and no Cq are empty tiles. It
# shows every well of the plate, so a mistake in the platemap (a name in the wrong place, a
# signal in a blank well) is easy to see. Pure: it builds a ggplot and writes nothing.

# Colours of the heatmap: viridis "turbo", reversed so that the LOW end of the scale (low Cq,
# the strongest signal) is dark red and the HIGH end is dark blue / purple. `n` colours.
plate_heatmap_palette <- function(n = 256) {
  viridisLite::viridis(n, option = "turbo", direction = -1)
}

# One-line note for the subtitle when an inconclusive well is marked with "*" on a tile.
inconclusive_note_heatmap <- "* Inconclusive result (Amp Status INCONCLUSIVE); counted as detected."

# Break a long sample name over two lines at its LAST underscore ("CSU22912-1_d1" becomes
# "CSU22912-1" + "_d1"), so it fits in a tile. Names of `width` characters or fewer, and names
# with no underscore, are left alone. Vectorised; NA stays NA.
wrap_well_name <- function(name, width = 10) {
  too_long <- !is.na(name) & nchar(name) > width
  dplyr::if_else(too_long, stringr::str_replace(name, "_([^_]*)$", "\n_\\1"), name)
}

# "white" for tile colours dark enough to need light text, else "black". `fill` is a vector of
# colours (hex codes or names); brightness is the usual weighted sum of red, green and blue.
readable_text_colour <- function(fill) {
  rgb <- grDevices::col2rgb(fill)
  brightness <- 0.299 * rgb[1, ] + 0.587 * rgb[2, ] + 0.114 * rgb[3, ]
  unname(ifelse(brightness < 140, "white", "black"))
}

# A tile layer of one kind of tile with a FIXED fill, or NULL when there are none (adding
# NULL to a ggplot changes nothing, so a plate with no non-detects has no empty layer).
fixed_tile_layer <- function(data, fill, border = "white") {
  if (nrow(data) == 0) {
    return(NULL)
  }
  ggplot2::geom_tile(data = data, fill = fill, colour = border, linewidth = 0.6)
}

#' Plate heatmap: every well coloured by its Cq
#'
#' The platemap as an 8 x 12 grid (row A at the top, like the physical plate), one panel per
#' target. Each tile shows the sample name and, under it, the Cq to 2 decimals; the tile is
#' coloured by the Cq with low Cq **warm** (dark red) and high Cq **cool** (blue to purple),
#' on one scale for all panels. A well that was not detected is a gray tile marked `ND`; a
#' well with no sample name and no Cq is an empty tile (an unnamed well that has a Cq is
#' still coloured and shows its Cq, so a signal in a blank well is not hidden). A well whose
#' Amp Status is inconclusive and that counts as detected (see [read_quantstudio_results()])
#' is marked with `*` after its Cq, and the subtitle says so.
#'
#' @param wells Prepared wells tibble (see [check_run_qc()]): needs `well_position`, `target`,
#'   `sample_name`, `cq` and `detected` (`inconclusive` is used when present).
#' @return A ggplot object whose data has one row per well and target. It is larger than
#'   the other figures; [plate_heatmap_size()] gives the size to save it at.
#' @export
#' @importFrom rlang .data
plot_plate_heatmap <- function(wells) {
  assert_plot_columns(wells, c("well_position", "target", "sample_name", "cq", "detected"), "wells")

  has_cq <- wells$detected %in% TRUE & !is.na(wells$cq)
  # One colour scale for every panel, so the same Cq is the same colour everywhere.
  cq_range <- if (any(has_cq)) range(wells$cq[has_cq]) else c(NA_real_, NA_real_)
  if (!anyNA(cq_range) && cq_range[[1]] == cq_range[[2]]) {
    cq_range <- cq_range + c(-0.5, 0.5) # a single value would give a zero-width scale
  }
  palette <- plate_heatmap_palette(256)

  plate <- wells |>
    dplyr::mutate(
      # "A1" -> row letter "A" and column number 1 (well_position is letter + number).
      row_letter = stringr::str_sub(.data$well_position, 1, 1),
      column_number = as.integer(stringr::str_sub(.data$well_position, 2)),
      has_name = !(is.na(.data$sample_name) | trimws(.data$sample_name) == ""),
      has_cq = has_cq,
      is_star = is_inconclusive_star(wells),
      # Second line of the label: the Cq (with "*" for an inconclusive well) or "ND".
      cq_text = dplyr::if_else(
        .data$has_cq,
        paste0(format(round(.data$cq, 2), nsmall = 2, trim = TRUE), dplyr::if_else(.data$is_star, "*", "")),
        "ND"
      ),
      label = dplyr::case_when(
        .data$has_name ~ paste0(wrap_well_name(.data$sample_name), "\n", .data$cq_text),
        .data$has_cq ~ .data$cq_text,          # a signal in an unnamed well is still shown
        TRUE ~ NA_character_                   # empty well: nothing to write
      ),
      # The colour each tile ends up with, to choose black or white text for it.
      tile_fill = dplyr::case_when(
        .data$has_cq ~ palette[1 + round(255 * (.data$cq - cq_range[[1]]) / (cq_range[[2]] - cq_range[[1]]))],
        .data$has_name ~ "grey85",
        TRUE ~ "white"
      ),
      text_colour = readable_text_colour(.data$tile_fill)
    )

  # Tiles in three kinds: coloured by Cq, gray non-detects (named wells), empty wells.
  coloured_tiles <- if (any(has_cq)) {
    list(
      ggplot2::geom_tile(data = dplyr::filter(plate, .data$has_cq), ggplot2::aes(fill = .data$cq),
                         colour = "white", linewidth = 0.6),
      ggplot2::scale_fill_gradientn(colours = palette, limits = cq_range, name = "Cq\n(low = warm)")
    )
  }

  p <- ggplot2::ggplot(plate, ggplot2::aes(x = .data$column_number, y = .data$row_letter)) +
    coloured_tiles +
    fixed_tile_layer(dplyr::filter(plate, !.data$has_cq, .data$has_name), "grey85") +
    # Empty wells get a faint outline, so the shape of the plate stays visible.
    fixed_tile_layer(dplyr::filter(plate, !.data$has_cq, !.data$has_name), "white", border = "grey88") +
    # na.rm: empty wells have no label, which is expected, not a warning.
    ggplot2::geom_text(ggplot2::aes(label = .data$label, colour = .data$text_colour),
                       size = 3, lineheight = 0.9, na.rm = TRUE) +
    ggplot2::scale_colour_identity() +
    # Row A at the top and columns 1-12 along the top, like the physical plate.
    ggplot2::scale_y_discrete(limits = rev, name = NULL) +
    ggplot2::scale_x_continuous(breaks = 1:12, position = "top", name = NULL, expand = c(0, 0)) +
    ggplot2::facet_wrap(ggplot2::vars(.data$target), ncol = 1) +
    ggplot2::labs(caption = "Gray: not detected (ND). Empty tiles: wells with no sample name and no Cq.") +
    ggplot2::theme_classic() +
    ggplot2::theme(axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
                   strip.background = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(hjust = 0, face = "bold"))

  add_inconclusive_subtitle(p, any(plate$is_star), note = inconclusive_note_heatmap)
}

#' Size to save the plate heatmap at
#'
#' The heatmap has 12 columns of tiles with text in them, so it is saved wider than the other
#' figures (1.5 x the figure width) and 0.8 x the figure height for each target (one panel
#' per target, stacked).
#'
#' @param plot The ggplot from [plot_plate_heatmap()].
#' @param figures The `figures` settings (`width` and `height` in inches).
#' @return Named numeric vector `c(width = , height = )` in inches.
#' @export
plate_heatmap_size <- function(plot, figures) {
  n_targets <- max(1, dplyr::n_distinct(plot$data$target))
  c(width = (figures$width %||% 8) * 1.5, height = (figures$height %||% 6) * 0.8 * n_targets)
}
