# Pieces shared by the scatter-type plots (volcano_plot(), effect_vs_maf()).
# Hits are drawn as in manhattan()'s main panel, so the same variant looks the
# same in every plot of the package.

# Frequency classes and their colours. Significant variants with no frequency
# get their own neutral class rather than silently looking like noise.
.class_palette <- function(sumstats, has_maf, maf_breaks, colours, floor_logp) {
  classes <- if (has_maf) {
    .maf_classes(sumstats$maf, maf_breaks)
  } else {
    factor(rep("all", nrow(sumstats)))
  }
  n_classes <- nlevels(classes)
  palette <- if (has_maf) colours %||% maf_colours(n_classes) else (colours %||% maf_colours(1))[1]
  if (length(palette) < n_classes) {
    stop("`colours` needs ", n_classes, " colours.", call. = FALSE)
  }
  palette <- stats::setNames(palette[seq_len(n_classes)], levels(classes))
  if (has_maf && anyNA(classes[sumstats$logp >= floor_logp])) {
    classes <- factor(classes, levels = c(levels(classes), "Unknown"))
    classes[is.na(classes)] <- "Unknown"
    palette <- c(palette, Unknown = .ink$unknown)
  }
  return(list(class = classes, pal = palette))
}

# Hits: genome-wide significant ones solid, suggestive peaks as hollow rings,
# both in their colour (`hits$col`, scaled by `colour_spec`). `shape` is mapped
# to the tier only to get a legend entry for it, when there is a suggestive line.
# Rows with `flag` TRUE (lead variants whose effects disagree with their own
# case/control allele frequencies, see find_artifacts()) get a black ring.
.hit_layers <- function(hits, colour_spec, legend, sig_logp, suggestive_logp, point_scale) {
  if (!nrow(hits)) return(NULL)
  if (is.null(hits$flag)) hits$flag <- FALSE
  hits <- hits[order(hits$stack), ]   # rarest last, i.e. on top
  strong <- hits[hits$tier == "gws", ]
  weak <- hits[hits$tier == "suggestive", ]
  flagged <- hits[hits$flag & hits$tier == "gws", ]
  return(list(
    ggplot2::geom_point(data = weak, ggplot2::aes(x = .data$x, y = .data$y,
                                                  colour = .data$col, shape = .data$tier),
                        fill = "white", stroke = 0.6 * point_scale,
                        size = 1.45 * point_scale),
    ggplot2::geom_point(data = strong, ggplot2::aes(x = .data$x, y = .data$y,
                                                    fill = .data$col, shape = .data$tier),
                        colour = "white", stroke = 0.25 * point_scale,
                        size = 1.7 * point_scale),
    if (nrow(flagged)) {
      ggplot2::geom_point(data = flagged, ggplot2::aes(x = .data$x, y = .data$y),
                          shape = 1, colour = .ink$primary, stroke = 0.5 * point_scale,
                          size = 3.1 * point_scale)
    },
    # The colour legend comes from the solid points, or from the rings when
    # nothing is genome-wide significant.
    if (nrow(strong)) colour_spec$fill(legend = legend),
    colour_spec$colour(legend = legend && !nrow(strong)),
    ggplot2::scale_shape_manual(
      values = c(gws = 21, suggestive = 21), limits = c("gws", "suggestive"),
      labels = parse(text = paste("italic(P) <",
                                  vapply(10^-c(sig_logp, suggestive_logp %||% sig_logp),
                                         .p_value_plotmath, ""))),
      name = NULL,
      guide = if (!is.null(suggestive_logp)) {
        ggplot2::guide_legend(order = 2, override.aes = list(
          fill = c(.ink$secondary, "white"), colour = c("white", .ink$secondary),
          stroke = c(0.25, 0.6), size = c(3, 2.6)
        ))
      } else {
        "none"
      }
    )
  ))
}

# Significance lines, as in manhattan(): their P-values are named on a
# right-hand axis (see .logp_axis()).
.threshold_lines <- function(sig_logp, suggestive_logp) {
  return(list(
    if (!is.null(suggestive_logp)) {
      ggplot2::geom_hline(yintercept = suggestive_logp, colour = .ink$muted,
                          linewidth = 0.25, linetype = "13")
    },
    ggplot2::geom_hline(yintercept = sig_logp, colour = .ink$secondary, linewidth = 0.3,
                        linetype = "22")
  ))
}

# A -log10(P) axis (see .logp_compressor()), with the significance lines' P-values
# on the right; `below` is space under 0, as a fraction of the axis.
.logp_axis <- function(logp_compression, max_logp, ymax, sig_logp, suggestive_logp,
                       below = 0) {
  y_breaks <- .logp_breaks(logp_compression, max_logp)
  threshold_logps <- c(sig_logp, suggestive_logp)
  return(ggplot2::scale_y_continuous(
    breaks = y_breaks$at, labels = y_breaks$labels, limits = c(0, ymax),
    expand = ggplot2::expansion(mult = c(below, 0)),
    sec.axis = ggplot2::dup_axis(name = NULL, breaks = threshold_logps,
                                 labels = parse(text = vapply(10^-threshold_logps,
                                                              .p_value_plotmath, "")))
  ))
}

# Lead variants in the order they are labelled: alternately the next one by
# each score (highest first), so a short label budget names the extremes of
# both of a plot's axes rather than only the most significant loci.
.label_order <- function(leads, ...) {
  ranked <- lapply(list(...), function(score) leads[order(-score)])
  return(unique(as.vector(do.call(rbind, ranked))))
}

# Locus labels (see .locus_labels()) placed with ggrepel, repelling from the
# points in `nearby_points` too: a coarse grid of the hits (thinned by the
# caller, on the axes as drawn) is enough for that and keeps ggrepel fast.
.repel_labels <- function(locus_labels, nearby_points, base_size, nudge_y = 0,
                          ylim = c(NA, NA)) {
  if (!nrow(locus_labels)) return(NULL)
  repel_data <- rbind(locus_labels[, c("x", "y", "label", "fontface", "colour")],
                      data.frame(x = nearby_points$x, y = nearby_points$y,
                                 label = character(nrow(nearby_points)),
                                 fontface = rep("plain", nrow(nearby_points)),
                                 colour = rep(.ink$primary, nrow(nearby_points))))
  return(ggrepel::geom_text_repel(
    data = repel_data,
    mapping = ggplot2::aes(x = .data$x, y = .data$y, label = .data$label,
                           fontface = .data$fontface),
    colour = repel_data$colour, size = base_size * .text_size$label / ggplot2::.pt,
    family = .font_family(), min.segment.length = 0, segment.colour = .ink$muted,
    segment.size = 0.25, bg.colour = "white", bg.r = 0.12, max.overlaps = Inf, seed = 42,
    direction = "both", nudge_y = nudge_y,
    ylim = ylim, box.padding = 0.4, point.padding = 0.15, force = 3
  ))
}

# A broken-axis mark where an axis changes scale: a white gap across the
# panel between `lower` and `upper` (data units). The gap interrupts bands, grid
# and points, and the axis labels' jump (20, 50, 100) says the rest. Hairlines
# along the gap read as two reference lines, and slanted "//" strokes at its
# ends as stray marks (round 17). `axis = "y"` breaks a vertical axis (a
# horizontal gap), `"x"` a horizontal one.
.break_mark <- function(lower, upper, axis = c("y", "x")) {
  axis <- match.arg(axis)
  if (axis == "y") {
    return(ggplot2::annotate("rect", xmin = -Inf, xmax = Inf, ymin = lower, ymax = upper,
                             fill = "white", colour = NA))
  } else {
    return(ggplot2::annotate("rect", ymin = -Inf, ymax = Inf, xmin = lower, xmax = upper,
                             fill = "white", colour = NA))
  }
}

# The broken-axis mark (see .break_mark()) across an effect axis (see
# .effect_axis()) at +-`at`, for `axis = "x"` or `"y"`. Drawn over a dense
# cloud of points, it shows where the axis changes scale.
.effect_break <- function(effect_axis_spec, top, signed, axis = c("y", "x")) {
  axis <- match.arg(axis)
  if (is.null(effect_axis_spec$at)) return(NULL)
  gap <- 0.025 * effect_axis_spec$trans$transform(top)
  edges <- c(effect_axis_spec$at - gap,
             effect_axis_spec$trans$inverse(effect_axis_spec$at + gap))
  sides <- if (signed) c(1, -1) else 1
  return(lapply(sides, function(side_sign) {
    gap_edges <- sort(side_sign * edges)
    return(.break_mark(gap_edges[1], gap_edges[2], axis))
  }))
}

# A rule along the foot of a -log10(P) panel that has an effect track beneath
# it: the ground the towers stand on, so the two panels read apart. It is the
# heaviest rule on the page, but only by enough to be the ground: twice the
# significance line, not the loudest thing in the figure.
.ground_width <- 0.6

.ground_rule <- function() {
  return(ggplot2::theme(axis.line.x.bottom = ggplot2::element_line(colour = .ink$secondary,
                                                                   linewidth = .ground_width)))
}

# Text as a plotmath string constant, quotes escaped.
.plotmath_string <- function(text) sprintf("'%s'", gsub("'", "\\\\'", text))

# Axis title for effects: |beta| or the OR of the risk allele (magnitudes), or
# beta / OR per minor (or effect) allele (signed).
.effect_title <- function(signed, log_or, allele) {
  if (!signed) return(if (log_or) "OR (risk allele)" else quote(group("|", beta, "|")))
  allele_text <- if (identical(allele, "minor")) "(minor allele)" else "(effect allele)"
  return(if (log_or) paste("OR", allele_text) else bquote(beta ~ .(allele_text)))
}
