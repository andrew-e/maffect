#' Effect size against minor allele frequency
#'
#' @description
#' Plots each variant's effect size against its minor allele frequency, the
#' view that shows how rare variants with large effects and common variants
#' with small ones fit together in one GWAS.
#'
#' * **Frequency is on a log scale**, which spreads out the rare end where most
#'   variants are. Alternating bands mark the frequency classes of [manhattan()]
#'   (`maf_breaks`).
#' * **Significance is shown by style, not colour** (frequency is already on the
#'   x axis): genome-wide significant variants are solid, peaks that only reach
#'   the `suggestive` line are hollow rings, and everything else is a grey cloud,
#'   thinned where points would be drawn on top of each other.
#' * **Effects are |beta| by default** (or the odds ratio of the risk allele):
#'   the size of an effect, whichever allele the GWAS reported. With
#'   `effects = "signed"`, beta is oriented to the minor allele.
#' * **The effect axis reacts to the data**, as on [manhattan()]'s effect
#'   track: linear, unless a few estimates dwarf the lead effects; then it
#'   breaks (at 3 times the median lead effect, rounded) and puts the outliers
#'   on a log scale (`effect_scale`).
#' * **Genome-wide significant loci are labelled** with their nearest gene (or
#'   `labels`), at their lead variant: alternately the largest remaining effect
#'   and the most significant remaining locus, so the most elevated points and
#'   the strongest signals are both named within `max_labels`.
#' * **Effects that disagree with their own allele frequencies are flagged.**
#'   For binary traits whose summary statistics report the allele frequency
#'   among cases and among controls, a lead variant whose reported effect
#'   disagrees with the crude odds ratio those frequencies imply (by an order
#'   of magnitude and at least three standard errors) is marked with a black ring; see
#'   [find_artifacts()].
#' * **The detection boundary** is the smallest effect this study could have
#'   found at each frequency, drawn as a curve beneath the cloud: a true effect
#'   below it is invisible to this study, whatever the biology. The typical
#'   standard error grows as `c / sqrt(2f(1 - f))` with frequency *f*, for
#'   quantitative traits and log odds ratios alike, and its constant *c* (the
#'   sample size, case/control balance and test calibration of the study as
#'   actually run, not an idealised one) is estimated from the variants
#'   themselves: the median of `SE x sqrt(2f(1 - f))`. The boundary is then
#'   `(z(1 - alpha/2) + z(power)) x typical SE`, with `alpha` the `threshold`
#'   and `z()` the standard normal quantile.
#'   `detection = FALSE` removes it; `power` sets the level, or levels. Each
#'   level is named in the right-hand margin, and a curve stops where it
#'   leaves the effect axis at the rare end.
#'
#' Variants without an allele frequency, or with a frequency of 0, are left out.
#' Effects are not corrected for winner's curse, which inflates rare variants
#' the most.
#'
#' @inheritParams volcano_plot
#' @param effects `"magnitude"` (the default): |beta|, or the odds ratio of the
#'   risk allele. `"signed"`: beta, oriented to the minor allele where an allele
#'   frequency column says which allele that is.
#' @param detection Draw the detection boundary (see above).
#' @param power Power of the detection boundary: a number between 0 and 1, or
#'   several, one curve each.
#' @param maf_breaks Boundaries of the minor allele frequency classes, marked by
#'   alternating bands and axis ticks.
#'
#' @return A ggplot.
#' @export
#' @examples
#' gwas <- simulate_gwas(n_variants = 2e5)
#' effect_vs_maf(gwas)
effect_vs_maf <- function(data, ..., build = c("GRCh38", "GRCh37"),
                          effects = c("magnitude", "signed"), threshold = 5e-8,
                          suggestive = NULL, labels = "nearest_gene", max_labels = 10,
                          window = 5e5, effect_scale = c("auto", "sqrt", "linear"),
                          maf_breaks = c(0.001, 0.01, 0.05), base_size = 10,
                          point_size = 1, detection = TRUE, power = 0.8) {
  build <- match.arg(build)
  effects <- match.arg(effects)
  effect_scale <- match.arg(effect_scale)
  if (any(power <= 0 | power >= 1, na.rm = TRUE)) {
    stop("`power` is a power, not a percentage: give it between 0 and 1 (e.g. 0.8).",
         call. = FALSE)
  }
  signed <- effects == "signed"
  label_col <- if (is.character(labels) && length(labels) == 1L &&
                     !labels %in% c("nearest_gene", "snp")) labels
  sumstats <- .standardise(data, ..., keep = label_col, ids = FALSE, ccafs = TRUE)
  if (!isTRUE(attr(sumstats, "has_effect"))) {
    stop("effect_vs_maf() needs effect size and standard error columns; ",
         "name them with `beta =` (or `or =`) and `se =`.", call. = FALSE)
  }
  if (!isTRUE(attr(sumstats, "has_maf"))) {
    stop("effect_vs_maf() needs an allele frequency column; ",
         "name it with `maf =` or `eaf =`.", call. = FALSE)
  }
  sig_logp <- -log10(threshold)
  if (!is.null(suggestive) && suggestive <= threshold) {
    stop("`suggestive` must be a larger P-value than `threshold`.", call. = FALSE)
  }
  suggestive_logp <- if (!is.null(suggestive)) -log10(suggestive)
  floor_logp <- suggestive_logp %||% sig_logp
  log_or <- identical(attr(sumstats, "effect_scale"), "log_or")
  allele <- attr(sumstats, "effect_allele")

  sumstats <- sumstats[is.finite(sumstats$beta) & is.finite(sumstats$maf) & sumstats$maf > 0, ]
  # The typical standard error's constant, from every variant that has an SE,
  # before any thinning (see .detection_boundary()).
  se_constant <- if (detection) .typical_se_constant(sumstats)
  sumstats$y <- if (signed) sumstats$beta else abs(sumstats$beta)
  # Rows are tracked by index while labels are matched (a table of labels can
  # name any variant, so it is matched before thinning).
  sumstats$x <- seq_len(nrow(sumstats))
  if (is.data.frame(labels)) labels <- .label_table(labels, sumstats)
  clumps <- .clump_loci(sumstats, floor_logp, window)
  gws_leads <- clumps$lead[sumstats$logp[clumps$lead] >= sig_logp]
  locus_labels <- .locus_labels(labels, label_col, sumstats,
                                .label_order(gws_leads, abs(sumstats$beta[gws_leads]),
                                             sumstats$logp[gws_leads]),
                                sig_logp, build, max_labels)
  locus_labels$y <- sumstats$y[locus_labels$x]
  locus_labels$x <- log10(sumstats$maf[locus_labels$x])

  top <- max(abs(sumstats$y))
  effect_axis_spec <- .effect_axis(abs(sumstats$beta[gws_leads]), top, effect_scale,
                                   max_estimate = top)
  y_limits <- if (signed) c(-top, top) else c(0, top)

  # Frequency goes on the x axis as log10(MAF), labelled in percent. Thin the
  # grey cloud on the axes as drawn.
  sumstats$x <- log10(sumstats$maf)
  cloud_rows <- which(sumstats$logp < floor_logp)
  y_transformed <- effect_axis_spec$trans$transform(sumstats$y[cloud_rows])
  y_scaled <- (y_transformed - min(y_transformed)) /
    max(diff(range(y_transformed)), 1e-12) * 1500
  keep <- c(cloud_rows[.thin_points(sumstats$x[cloud_rows], y_scaled, below = Inf, nx = 3000,
                                    ny_per_unit = 1)],
            which(sumstats$logp >= floor_logp))
  sumstats <- sumstats[sort(keep), ]
  # Lead variants whose effects disagree with their own case/control allele
  # frequencies (see find_artifacts()), marked with a ring among the hits.
  sumstats$flag <- seq_len(nrow(sumstats)) %in%
    .artifact_flags(sumstats, threshold, window, build)

  noise <- sumstats[sumstats$logp < floor_logp, ]
  hits <- sumstats[sumstats$logp >= floor_logp, ]
  hits$tier <- factor(ifelse(hits$logp >= sig_logp, "gws", "suggestive"),
                      levels = c("gws", "suggestive"))
  # One colour for the hits: frequency is the x axis.
  hits$class <- factor(rep("all", nrow(hits)))
  colour_spec <- .colour_spec(hits, FALSE, "binned", c(all = maf_colours(1)), NULL, floor_logp)
  hits$col <- colour_spec$values
  hits$stack <- colour_spec$stack
  nearby_hits <- hits[.thin_points(hits$x, effect_axis_spec$trans$transform(hits$y),
                                   below = Inf, nx = 600, ny_per_unit = 30), ]
  point_scale <- point_size * base_size / 10

  # Frequency classes as alternating bands, rarest at the left.
  min_maf <- 10^floor(min(sumstats$x))
  band_edges <- log10(sort(unique(c(min_maf, maf_breaks[maf_breaks > min_maf & maf_breaks < 0.5],
                                    0.5))))
  bands <- data.frame(xmin = band_edges[-length(band_edges)], xmax = band_edges[-1])
  bands <- bands[seq_len(nrow(bands)) %% 2 == 0, ]
  breaks <- sort(unique(c(10^seq(log10(min_maf), -1), maf_breaks, 0.5)))
  breaks <- breaks[breaks >= min_maf & breaks <= 0.5]

  # The detection boundary, over the drawn frequency range and on the axis.
  boundary <- if (detection) {
    .detection_boundary(se_constant, min_maf, threshold, power, signed)
  }
  boundary <- .clip_boundary(boundary, top)

  maf_plot <- ggplot2::ggplot() +
    ggplot2::annotate("rect", xmin = bands$xmin, xmax = bands$xmax, ymin = -Inf, ymax = Inf,
                      fill = .ink$band, colour = NA) +
    ggplot2::geom_hline(yintercept = 0, colour = .ink$axis, linewidth = 0.4) +
    ggplot2::geom_point(data = noise, ggplot2::aes(x = .data$x, y = .data$y),
                        colour = .ink$noise, size = 0.45 * point_scale, stroke = 0) +
    .effect_break(effect_axis_spec, top, signed = signed, axis = "y") +
    .boundary_layers(boundary) +
    .hit_layers(hits, colour_spec, legend = FALSE, sig_logp, suggestive_logp, point_scale) +
    .repel_labels(locus_labels, nearby_hits, base_size) +
    ggplot2::scale_x_continuous(
      limits = log10(c(min_maf, 0.5)), breaks = log10(breaks),
      expand = ggplot2::expansion(mult = 0.02),
      labels = paste0(format(breaks * 100, drop0trailing = TRUE, trim = TRUE,
                             scientific = FALSE), "%")
    ) +
    ggplot2::scale_y_continuous(
      transform = effect_axis_spec$trans, limits = y_limits, oob = scales::oob_squish,
      breaks = .track_breaks(effect_axis_spec, top, signed = signed, log_or = log_or,
                             roomy = TRUE),
      labels = function(effect_breaks) .as_plotmath(.effect_labels(effect_breaks, log_or)),
      expand = ggplot2::expansion(mult = c(if (signed) 0.04 else 0.01, 0.04)),
      sec.axis = .boundary_axis(boundary)
    ) +
    ggplot2::labs(x = "Minor allele frequency", y = .effect_title(signed, log_or, allele)) +
    theme_maffect(base_size = base_size) + .legend_on_top(base_size) +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_blank(),
      axis.text.y.right = ggplot2::element_text(colour = .ink$muted, hjust = 0,
                                                size = base_size * .text_size$note)
    )
  return(maf_plot)
}

# The constant of the typical standard error: SE(beta) ~ c / sqrt(2 f (1 - f))
# with frequency f, for quantitative traits and log odds ratios alike. c is
# estimated as the median of SE x sqrt(2 f (1 - f)) over the variants that have
# an SE, so it absorbs the sample size, the case/control balance and the
# calibration of the test as actually run, rather than an idealised study.
.typical_se_constant <- function(sumstats) {
  usable <- is.finite(sumstats$se) & is.finite(sumstats$maf) & sumstats$maf > 0
  if (!any(usable)) return(NA_real_)
  return(stats::median(sumstats$se[usable] *
                         sqrt(2 * sumstats$maf[usable] * (1 - sumstats$maf[usable]))))
}

# The detection boundary over the frequency range [min_maf, 0.5]: the smallest
# effect this study could detect at each frequency, at each of the given
# powers, (z(1 - alpha/2) + z(power)) x c / sqrt(2 f (1 - f)), with alpha the
# significance threshold. Mirrored about zero for signed effects. One curve
# per power (and side), distinguished by `curve`.
.detection_boundary <- function(se_constant, min_maf, threshold, power, signed) {
  if (!is.finite(se_constant)) return(NULL)
  freq <- 10^seq(log10(min_maf), log10(0.5), length.out = 200)
  se <- se_constant / sqrt(2 * freq * (1 - freq))   # the typical SE at each frequency
  sides <- if (signed) c(1, -1) else 1
  curves <- unlist(
    lapply(sort(power), function(power_level) {
      z_multiplier <- stats::qnorm(1 - threshold / 2) + stats::qnorm(power_level)
      return(lapply(sides, function(side) {
        return(data.frame(curve = paste(power_level, side, sep = "-"), power = power_level,
                          side = side, x = log10(freq), y = side * z_multiplier * se,
                          stringsAsFactors = FALSE))
      }))
    }),
    recursive = FALSE
  )
  return(do.call(rbind, curves))
}

# The boundary where it is on the axis: a curve that rises past the top of the
# effect axis (at the rare end) stops at the panel's edge, rather than being
# squished flat along it, which would read as a boundary that levels off.
.clip_boundary <- function(boundary, top) {
  if (is.null(boundary)) return(NULL)
  clipped <- lapply(split(boundary, boundary$curve), function(curve) {
    above_top <- abs(curve$y) > top
    if (!any(above_top)) return(curve)
    if (all(above_top)) return(NULL)
    # The curve falls with frequency: it meets the edge after its last point
    # above it.
    last_above <- max(which(above_top))
    fraction <- (abs(curve$y[last_above]) - top) /
      (abs(curve$y[last_above]) - abs(curve$y[last_above + 1]))
    edge <- curve[last_above, ]
    edge$x <- curve$x[last_above] + fraction * (curve$x[last_above + 1] - curve$x[last_above])
    edge$y <- sign(curve$y[last_above]) * top
    return(rbind(edge, curve[!above_top, ]))
  })
  clipped <- do.call(rbind, clipped)
  return(if (is.null(clipped) || !nrow(clipped)) NULL else clipped)
}

# The boundary's curve(s), over the cloud.
.boundary_layers <- function(boundary) {
  if (is.null(boundary)) return(NULL)
  return(ggplot2::geom_line(
    data = boundary, ggplot2::aes(x = .data$x, y = .data$y, group = .data$curve),
    colour = .ink$secondary, linewidth = 0.35
  ))
}

# Each power is named in the right-hand margin, level with the common end of
# its curve (where it sits lowest), as the P-values of the significance lines
# are on the other plots: there no hit can cover it.
.boundary_axis <- function(boundary) {
  if (is.null(boundary)) return(ggplot2::waiver())
  upper_curves <- boundary[boundary$side == 1, ]
  curve_ends <- upper_curves[!duplicated(upper_curves$power, fromLast = TRUE), ]
  return(ggplot2::dup_axis(name = NULL, breaks = curve_ends$y,
                           labels = sprintf("%g%% power", 100 * curve_ends$power)))
}
