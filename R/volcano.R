#' Volcano plot: effect size against significance
#'
#' @description
#' Plots each variant's effect size against its -log10(P), in the style of
#' [manhattan()]: a grey cloud for the bulk of the genome, colour for the hits.
#'
#' * **Effects are signed**, oriented to the minor allele where an allele
#'   frequency is available (see `effect_allele` in [standardise_sumstats()]),
#'   so that the sign means the same thing at every locus. Odds ratios are drawn
#'   on the log scale and labelled as odds ratios.
#' * **Hits are coloured by minor allele frequency**, as in [manhattan()]:
#'   variants past the significance line are solid, peaks that only reach the
#'   `suggestive` line are hollow rings, and everything else is a grey cloud,
#'   thinned where points would be drawn on top of each other.
#' * **The effect axis reacts to the data.** Rare variants have large standard
#'   errors, so even null ones can have large estimates. The axis is linear
#'   unless a few estimates dwarf the lead effects; then, as on the effect track
#'   of [manhattan()], it breaks and puts the outliers on a log scale
#'   (`effect_scale`).
#' * **Loci are labelled** with their nearest gene (or `labels`), one label per
#'   locus: alternately the most significant remaining locus and the largest
#'   remaining effect, so both the top and the outer edges of the plot are
#'   named within `max_labels`.
#' * **Effects that disagree with their own allele frequencies are flagged.**
#'   For binary traits whose summary statistics report the allele frequency
#'   among cases and among controls, a lead variant whose reported effect
#'   disagrees with the crude odds ratio those frequencies imply (by an order
#'   of magnitude and at least three standard errors) is marked with a black ring; see
#'   [find_artifacts()].
#'
#' @inheritParams manhattan
#' @param labels How to label loci, as in [manhattan()]: `"nearest_gene"`,
#'   `"snp"`, a column name, a data frame of labels, or `NULL` for none.
#' @param max_labels Label at most this many loci (see above for which).
#' @param effect_scale How the effect axis reacts to the data: `"auto"` (the
#'   default; linear, breaking for outlying estimates), `"sqrt"` or `"linear"`.
#'   See [manhattan()].
#'
#' @return A ggplot.
#' @export
#' @examples
#' gwas <- simulate_gwas(n_variants = 2e5)
#' volcano_plot(gwas)
volcano_plot <- function(data, ..., build = c("GRCh38", "GRCh37"), threshold = 5e-8,
                         suggestive = NULL, labels = "nearest_gene", max_labels = 20,
                         window = 5e5, effect_scale = c("auto", "sqrt", "linear"),
                         maf_breaks = c(0.001, 0.01, 0.05), colours = NULL,
                         y_compress = "auto", base_size = 10, point_size = 1) {
  build <- match.arg(build)
  effect_scale <- match.arg(effect_scale)
  label_col <- if (is.character(labels) && length(labels) == 1L &&
                     !labels %in% c("nearest_gene", "snp")) labels
  sumstats <- .standardise(data, ..., keep = label_col, ids = FALSE, ccafs = TRUE)
  if (!isTRUE(attr(sumstats, "has_effect"))) {
    stop("volcano_plot() needs effect size and standard error columns; ",
         "name them with `beta =` (or `or =`) and `se =`.", call. = FALSE)
  }
  sig_logp <- -log10(threshold)
  if (!is.null(suggestive) && suggestive <= threshold) {
    stop("`suggestive` must be a larger P-value than `threshold`.", call. = FALSE)
  }
  suggestive_logp <- if (!is.null(suggestive)) -log10(suggestive)
  floor_logp <- suggestive_logp %||% sig_logp
  has_maf <- isTRUE(attr(sumstats, "has_maf"))
  if (!has_maf) message("No allele frequency column found; hits are drawn in one colour.")
  log_or <- identical(attr(sumstats, "effect_scale"), "log_or")
  allele <- attr(sumstats, "effect_allele")

  # a variant with no estimate has no place on the x axis
  sumstats <- sumstats[is.finite(sumstats$beta), ]
  sumstats$x <- sumstats$beta
  max_logp <- max(sumstats$logp)
  # A table of labels can name any variant, so it is matched before thinning.
  if (is.data.frame(labels)) labels <- .label_table(labels, sumstats)

  # The effect axis is set by the lead effects, as on manhattan()'s track.
  clumps <- .clump_loci(sumstats, floor_logp, window)
  lead_abs <- abs(sumstats$beta[clumps$lead[sumstats$logp[clumps$lead] >= sig_logp]])
  top <- max(abs(sumstats$beta))
  effect_axis_spec <- .effect_axis(lead_abs, top, effect_scale, max_estimate = top)

  # Thin the grey cloud on the axis as drawn, then work on far fewer rows.
  # Every hit survives (.thin_points() only drops points below `floor_logp`), so the
  # lead variants are carried through as a flag.
  keep <- .thin_points(effect_axis_spec$trans$transform(sumstats$x), sumstats$logp,
                       below = floor_logp)
  sumstats$lead <- FALSE
  sumstats$lead[clumps$lead] <- TRUE
  sumstats <- sumstats[keep, ]
  leads <- which(sumstats$lead)
  leads <- .label_order(leads, sumstats$logp[leads], abs(sumstats$beta[leads]))
  # Lead variants whose effects disagree with their own case/control allele
  # frequencies (see find_artifacts()), marked with a ring among the hits.
  sumstats$flag <- seq_len(nrow(sumstats)) %in%
    .artifact_flags(sumstats, threshold, window, build)

  class_palette <- .class_palette(sumstats, has_maf, maf_breaks, colours, floor_logp)
  sumstats$class <- class_palette$class
  colour_spec <- .colour_spec(sumstats, has_maf, "binned", class_palette$pal, NULL, floor_logp)
  sumstats$col <- colour_spec$values
  sumstats$stack <- colour_spec$stack

  logp_compression <- .logp_compressor(max_logp, sig_logp, y_compress)
  sumstats$y <- logp_compression$f(sumstats$logp)
  # The cloud stays grey. Tinting it by frequency class shows each class's fan,
  # but tints calm enough not to compete with the hits can't be told apart with
  # colour blindness (deutan delta-E 3.9 between the aqua and orange tints).
  noise <- sumstats[sumstats$logp < floor_logp, ]
  hits <- sumstats[sumstats$logp >= floor_logp, ]
  hits$tier <- factor(ifelse(hits$logp >= sig_logp, "gws", "suggestive"),
                      levels = c("gws", "suggestive"))
  y_max <- max(logp_compression$f(max_logp) * 1.1, sig_logp * 1.6)
  point_scale <- point_size * base_size / 10

  locus_labels <- .locus_labels(labels, label_col, sumstats, leads, sig_logp, build,
                                max_labels)
  locus_labels$y <- logp_compression$f(locus_labels$logp)
  nearby_hits <- hits[.thin_points(effect_axis_spec$trans$transform(hits$x), hits$y,
                                   below = Inf, nx = 600, ny_per_unit = 1), ]

  plot <- ggplot2::ggplot()
  if (!is.null(logp_compression$at)) {
    plot <- plot + .axis_break(logp_compression$at, y_max)
  }
  plot <- plot +
    ggplot2::geom_vline(xintercept = 0, colour = .ink$axis, linewidth = 0.4) +
    ggplot2::geom_point(data = noise, ggplot2::aes(x = .data$x, y = .data$y),
                        colour = .ink$noise, size = 0.45 * point_scale, stroke = 0) +
    .effect_break(effect_axis_spec, top, signed = TRUE, axis = "x") +
    .threshold_lines(sig_logp, suggestive_logp) +
    .hit_layers(hits, colour_spec, legend = has_maf, sig_logp, suggestive_logp, point_scale) +
    .repel_labels(locus_labels, nearby_hits, base_size, nudge_y = 0.04 * y_max,
                  ylim = c(sig_logp + 0.03 * y_max, NA)) +
    ggplot2::scale_x_continuous(
      transform = effect_axis_spec$trans, limits = c(-top, top),
      breaks = .track_breaks(effect_axis_spec, top, signed = TRUE, log_or = log_or,
                             roomy = TRUE),
      labels = function(effect_breaks) .as_plotmath(.effect_labels(effect_breaks, log_or)),
      expand = ggplot2::expansion(mult = 0.03)
    ) +
    .logp_axis(logp_compression, max_logp, y_max, sig_logp, suggestive_logp) +
    ggplot2::labs(x = .effect_title(signed = TRUE, log_or, allele),
                  y = expression(-log[10](italic(P)))) +
    theme_maffect(base_size = base_size) + .legend_on_top(base_size) +
    ggplot2::theme(
      panel.grid.major.x = ggplot2::element_line(colour = .ink$grid, linewidth = 0.3),
      axis.text.y.right = ggplot2::element_text(colour = .ink$muted,
                                                size = base_size * .text_size$note,
                                                hjust = 0)
    )
  return(plot)
}
