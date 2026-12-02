# qpcr_plot_heatmap.R -- the plate heatmap: the platemap drawn as an 8 x 12 grid.
#
# One panel per target. Each tile is a well: the sample name over the Cq. The tile colour is
# the Cq relative to the AVERAGE Cq of the plate: a Cq at or below the average is red (a LOW
# Cq, a lot of template, is the deepest red) and a Cq above it is blue (the highest Cq is the
# deepest blue). Every coloured well is clearly red or blue; there is no white middle. Wells that were not
# detected are gray "ND" tiles; wells with no sample name and no Cq are empty tiles. It
# shows every well of the plate, so a mistake in the platemap (a name in the wrong place, a
# signal in a blank well) is easy to see. Pure: it builds a ggplot and writes nothing.

# The two colour ramps of the heatmap, each from the lightest to the deepest shade (ColorBrewer
# "Reds" and "Blues", without the near-white steps, so even a well close to the average is
# clearly red or blue). Each ramp is listed in the order plate_heatmap_fill() walks it:
# `below` from the lowest Cq (deepest red) to the average (lightest red), `above` from just
# above the average (lightest blue) to the highest Cq (deepest blue).
plate_heatmap_ramps <- list(
  below = c("#A50F15", "#DE2D26", "#FB6A4A", "#FCAE91"),
  above = c("#BDD7E7", "#6BAED6", "#3182BD", "#08519C")
)

# The fill colour of each Cq: red for a Cq at or below `centre` (the average), blue above it,
# deeper the further it is from `centre`. `low` and `high` are the Cq range that gets the
# deepest shades. Colours are interpolated in Lab space, like ggplot2's own gradients. NA stays
# NA. Pure; returns one colour (hex code) per value of `cq`.
plate_heatmap_fill <- function(cq, low, centre, high) {
  # 0 at `from`, 1 at `to`, clamped; 1 when the two coincide (nothing to spread over).
  position <- function(x, from, to) {
    if (to > from) pmin(pmax((x - from) / (to - from), 0), 1) else rep(1, length(x))
  }
  ramp <- function(colours, t) {
    if (length(t) == 0) {
      return(character(0))
    }
    grDevices::rgb(grDevices::colorRamp(colours, space = "Lab")(t), maxColorValue = 255)
  }
  fill <- rep(NA_character_, length(cq))
  is_below <- !is.na(cq) & cq <= centre
  is_above <- !is.na(cq) & cq > centre
  # Below: 0 = lowest Cq (deepest red) .. 1 = the average (lightest red).
  if (any(is_below)) {
    fill[is_below] <- ramp(plate_heatmap_ramps$below, position(cq[is_below], low, centre))
  }
  # Above: 0 = just above the average (lightest blue) .. 1 = highest Cq (deepest blue).
  if (any(is_above)) {
    fill[is_above] <- ramp(plate_heatmap_ramps$above, position(cq[is_above], centre, high))
  }
  fill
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

# A Cq to one decimal, for the colour bar and the caption ("23.6").
format_cq <- function(x) format(round(x, 1), nsmall = 1, trim = TRUE)

# The colour scale of the heatmap: the red side below `centre`, the blue side above it, with a
# step at the average. It is built from many colours from plate_heatmap_fill(), so the colour
# bar and the tiles (and the black / white text chosen for them) cannot disagree. The bar is
# labelled at the lowest Cq, the average and the highest Cq.
plate_heatmap_fill_scale <- function(cq_range, centre, steps = 40) {
  low <- cq_range[[1]]
  high <- cq_range[[2]]
  # The blue side starts a hair above the centre, so the two sides do not share a position.
  nudge <- (high - low) * 1e-6
  grid <- c(seq(low, centre, length.out = steps), seq(centre + nudge, high, length.out = steps))
  ggplot2::scale_fill_gradientn(
    colours = plate_heatmap_fill(grid, low, centre, high),
    values = (grid - low) / (high - low),
    limits = c(low, high),
    breaks = c(low, centre, high),
    labels = c(format_cq(low), paste0(format_cq(centre), " (avg)"), format_cq(high)),
    name = "Cq"
  )
}

#' Plate heatmap: every well coloured by its Cq
#'
#' The platemap as an 8 x 12 grid (row A at the top, like the physical plate), one panel per
#' target. Each tile shows the sample name and, under it, the Cq to 2 decimals. The tile is
#' coloured by the Cq relative to the **average** Cq of the detected wells: **red** at or below
#' the average (the lowest Cq is the deepest red) and **blue** above it (the highest Cq is the
#' deepest blue). Every coloured well is clearly red or blue (there is no white middle), on one
#' scale for all panels, and the colour bar marks the average. A well that was not detected is a gray tile marked `ND`; a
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
  # One colour scale for every panel, so the same Cq is the same colour everywhere. Its centre
  # is the average Cq of the detected wells drawn: red at or below it, blue above it.
  cq_range <- if (any(has_cq)) range(wells$cq[has_cq]) else c(NA_real_, NA_real_)
  cq_centre <- if (any(has_cq)) mean(wells$cq[has_cq]) else NA_real_
  if (!anyNA(cq_range) && cq_range[[1]] == cq_range[[2]]) {
    cq_range <- cq_range + c(-0.5, 0.5) # a single value would give a zero-width scale
  }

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
        .data$has_cq ~ plate_heatmap_fill(.data$cq, cq_range[[1]], cq_centre, cq_range[[2]]),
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
      plate_heatmap_fill_scale(cq_range, cq_centre)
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
    ggplot2::labs(caption = paste0(
      if (any(has_cq)) paste0("Red: Cq at or below the average of the detected wells (", format_cq(cq_centre),
                              "); blue: above it. ") else "",
      "Gray: not detected (ND). Empty tiles: wells with no sample name and no Cq."
    )) +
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
