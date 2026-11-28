#' Manhattan plot with effect sizes, allele frequency and genes
#'
#' @description
#' Draws a Manhattan plot that answers three questions a classic one can't.
#'
#' * **How big is each effect, and how precise?** Beneath the chromosome axis an
#'   aligned track shows the size of each lead variant's effect (|beta|, or the
#'   odds ratio of the risk allele) with its 95% confidence interval, so every
#'   tower of P-values stands directly above its own effect estimate.
#' * **Is the signal from a common or a rare variant?** Significant variants are
#'   coloured by minor allele frequency, by class (blue, aqua, orange) or on a
#'   continuous scale. The effect track also shows the strongest variant of each frequency
#'   class within a locus, whenever it is too significant to be an LD shadow of
#'   the locus lead, so allelic series (a common and a rare signal at the same
#'   gene) become visible.
#' * **Which genes?** Each locus is labelled with its nearest gene, or with your
#'   own labels.
#'
#' @param data GWAS summary statistics, one row per variant. Columns are
#'   detected automatically; see [standardise_sumstats()].
#' @param ... Column names and options passed to [standardise_sumstats()], for
#'   example `chr = "CHROM", pos = "GENPOS", eaf = "A1FREQ"`, or
#'   `effect_allele = "as_is"`.
#' @param build Genome build of the positions, used for gene labels.
#' @param threshold Genome-wide significance threshold.
#' @param suggestive Optional suggestive threshold (e.g. `1e-5`). Adds a faint
#'   line, draws peaks that reach it but not `threshold` as hollow rings in
#'   their frequency colour, labels them in grey (`label_suggestive`) and puts
#'   them on the effect track as hollow points (`track_suggestive`). Variants
#'   between the lines that belong to a genome-wide significant locus stay
#'   grey: they are the base of that locus's tower, not a peak of their own.
#' @param label_suggestive Label suggestive loci (after all genome-wide
#'   significant ones, within `max_labels`).
#' @param track_suggestive Show suggestive loci on the effect track. Their
#'   effects are the most inflated by winner's curse, and a rare variant that
#'   only reaches the suggestive line sits high on the track simply because
#'   its standard error is large.
#' @param labels How to label loci: `"nearest_gene"` (the default), `"snp"`
#'   (variant IDs), the name of a column in `data` (its value at the lead
#'   variant), a data frame of your own labels, or `NULL` for none. A label data
#'   frame needs a `label` column and either `snp` or `chr` + `pos`; an optional
#'   `fontface` column (`"plain"`, `"bold"`, `"italic"`, `"bold.italic"`) styles
#'   individual labels, e.g. to set novel loci in bold.
#' @param max_labels Label at most this many loci (the most significant).
#' @param window Half-width, in base pairs, used to group significant variants
#'   into loci; see [find_loci()].
#' @param effects What the effect track shows (it needs effect and standard
#'   error columns). `"magnitude"` (the default): |beta| with its 95% CI, i.e.
#'   the effect per copy of the trait-increasing allele, or for odds ratios
#'   the OR of the risk allele. The sign of a single variant's effect only
#'   reflects which allele the GWAS reported, so at a glance the size is what
#'   matters. A lead variant whose effect disagrees with its own case/control
#'   allele frequencies (by an order of magnitude and at least three standard errors;
#'   binary traits whose summary statistics report them) is marked with a
#'   black ring; see [find_artifacts()].
#'   `"signed"`: beta with its sign, oriented to the minor allele when an allele
#'   frequency is available (see `effect_allele` in [standardise_sumstats()]),
#'   for lead variants only (`track_variants` is ignored: LD proxies are
#'   reported against arbitrary alleles, so their signs mean nothing next to
#'   the lead's).
#'   `"none"` (or `FALSE`): no track.
#' @param effect_scale How the effect track's axis reacts to the data.
#'   `"auto"` (the default): linear, so effects are drawn in proportion, unless
#'   a few estimates dwarf the rest. Then, as on the P-value axis, the axis
#'   breaks (at 3 times the median lead effect, rounded) and the outliers go on
#'   a log scale in the top 25-45% of the track. The break is triggered by more
#'   than twice that value among the point estimates; wide confidence
#'   intervals alone don't count. `"sqrt"`: a smooth square-root scale.
#'   `"linear"`: never break.
#' @param allelic_series If `TRUE` (the default), the effect track adds the
#'   strongest variant of each other frequency class in a locus, when its
#'   z-statistic exceeds the most that LD with the locus lead could produce
#'   (allele frequencies cap the possible LD). If `FALSE`, the track shows one
#'   variant per locus.
#' @param maf_breaks Boundaries of the minor allele frequency classes. The
#'   default, `c(0.001, 0.01, 0.05)`, gives ultra-rare (< 0.1%), rare
#'   (0.1-1%), low-frequency (1-5%) and common (>= 5%) classes.
#' @param maf_scale `"binned"` (the default) colours significant variants by
#'   frequency class (see `maf_breaks`), one distinct hue per class, so that
#'   rare variants stand out. `"continuous"` colours them by log10(MAF) on a
#'   colour ramp, with no cut-offs: from the rarest hit's order of magnitude
#'   (at least down to 0.1%) up to 10%, above which all common variants share
#'   one colour (differences between 10% and 40% don't matter here, and
#'   spending colour on them only mottles the towers). Either way the colour
#'   follows the minor allele frequency, which, unlike the effect allele
#'   frequency, doesn't depend on which allele the GWAS reported. Both default
#'   palettes are colour-blind safe.
#' @param colours For `maf_scale = "binned"`, one colour per frequency class,
#'   most common first (default [maf_colours()]); for `"continuous"`, a colour
#'   ramp from common to rare (default [maf_ramp()]).
#' @param y_compress Where to break the y axis, in -log10(P). Below the break
#'   the axis is linear; above it -log10(P) is on a log scale given about 15%
#'   of the panel height per decade (12-35% in total, and never more than a
#'   linear axis would give it), so the long tails keep their order without
#'   taking space from the threshold region. `"auto"` (the default) breaks at
#'   2.5 times the significance line, rounded (20 for 5e-8), and only once the
#'   data climb to about twice that line; a number sets the break; `FALSE`
#'   turns it off.
#' @param track_height Fraction of the figure height given to the effect track.
#' @param track_variants `"all"` (the default) shows every variant drawn in
#'   colour in the main panel: lead variants as large points with their 95%
#'   CI, every other hit as a small point without a CI (dots for genome-wide
#'   significant variants, rings for suggestive peaks, grey for the bases of
#'   towers). Most of these are LD proxies, whose expected |beta| is the
#'   lead's shrunk by their correlation, so they sit just below the lead. LD
#'   with the lead can never lift a proxy's expected |beta| above the lead's,
#'   so a point clearly above its lead (allowing for the wide CIs of rare
#'   variants) points to a second signal. Caution: rare variants that only
#'   reach the suggestive line sit high simply because their standard errors
#'   are large. `"leads"` shows only the lead variants (one number per locus,
#'   plus any allelic-series extras), and is always used for signed effects.
#' @param track_direction `"up"` (the default) draws the effect track rising
#'   from its own baseline; `"down"` hangs it from the Manhattan's axis, like a
#'   reflection of the skyline.
#' @param label_angle `0` for horizontal labels, `90` for vertical labels
#'   (which pack better when there are many loci).
#' @param base_size Base font size, in points.
#' @param point_size Multiplier for point sizes.
#'
#' @return A patchwork object, or a ggplot when there is no effect track. Add a
#'   title with `+ patchwork::plot_annotation(title = "...")`.
#' @export
#' @examples
#' gwas <- simulate_gwas(n_variants = 2e5)
#' manhattan(gwas)
manhattan <- function(data, ..., build = c("GRCh38", "GRCh37"),
                      threshold = 5e-8, suggestive = NULL,
                      labels = "nearest_gene", label_suggestive = TRUE,
                      track_suggestive = TRUE,
                      max_labels = 40, window = 5e5,
                      effects = c("magnitude", "signed", "none"),
                      effect_scale = c("auto", "sqrt", "linear"),
                      allelic_series = TRUE,
                      maf_scale = c("binned", "continuous"),
                      maf_breaks = c(0.001, 0.01, 0.05), colours = NULL,
                      y_compress = "auto", track_height = 0.22,
                      track_variants = c("all", "leads"),
                      track_direction = c("up", "down"),
                      label_angle = 0, base_size = 10, point_size = 1) {
  build <- match.arg(build)
  effect_scale <- match.arg(effect_scale)
  track_direction <- match.arg(track_direction)
  track_variants <- match.arg(track_variants)
  maf_scale <- match.arg(maf_scale)
  if (isTRUE(effects)) effects <- "magnitude"
  if (is.null(effects) || isFALSE(effects)) effects <- "none"
  effects <- match.arg(effects)
  if (effects == "signed" && track_variants == "all") {
    # Proxies are reported against arbitrary alleles, so their signs are
    # meaningless next to the lead's: signed effects show lead variants only.
    track_variants <- "leads"
  }
  label_col <- if (is.character(labels) && length(labels) == 1L &&
                     !labels %in% c("nearest_gene", "snp")) labels
  sumstats <- .standardise(data, ..., keep = label_col, ids = FALSE, ccafs = TRUE)
  sig_logp <- -log10(threshold)
  if (!is.null(suggestive) && suggestive <= threshold) {
    stop("`suggestive` must be a larger P-value than `threshold`.", call. = FALSE)
  }
  suggestive_logp <- if (!is.null(suggestive)) -log10(suggestive)
  floor_logp <- suggestive_logp %||% sig_logp   # variants at or above this are "hits"

  layout <- .genome_layout(sumstats)
  sumstats$x <- .genome_x(sumstats$chr, sumstats$pos, layout)
  max_logp <- max(sumstats$logp)
  # A table of labels can name any variant, so it is matched before thinning.
  if (is.data.frame(labels)) labels <- .label_table(labels, sumstats)
  # Below the lowest line only one point per cell of a fine grid is drawn (see
  # .thin_points()). Every hit is kept, so all that follows works on far fewer rows.
  sumstats <- sumstats[.thin_points(sumstats$x, sumstats$logp, below = floor_logp), ]
  # Lead variants whose effects disagree with their own case/control allele
  # frequencies (see find_artifacts()), marked with a ring on the effect track.
  flag_rows <- .artifact_flags(sumstats, threshold, window, build)
  has_maf <- isTRUE(attr(sumstats, "has_maf"))
  colour_setup <- .colour_setup(sumstats, has_maf, maf_scale, maf_breaks, colours, floor_logp)
  colour_spec <- colour_setup$cs
  sumstats[c("class", "col", "stack")] <- colour_setup[c("class", "col", "stack")]

  locus_info <- .locus_setup(sumstats, floor_logp, sig_logp, window, labels, label_col,
                             label_suggestive, build, max_labels)
  sumstats <- locus_info$d
  clumps <- locus_info$cl
  locus_labels <- locus_info$lab
  logp_compression <- .logp_compressor(max_logp, sig_logp, y_compress)

  on_track <- locus_info$strong_locus | (track_suggestive & !is.null(suggestive_logp))
  has_effects <- effects != "none" && isTRUE(attr(sumstats, "has_effect")) && any(on_track)
  if (effects != "none" && !isTRUE(attr(sumstats, "has_effect"))) {
    message("No effect size and standard error columns found; drawing without the effect track.")
  }

  # Over a rising track, the floor stands a little above the ground line
  # (.ground_rule()), so that the line reads as its own; a hanging track hangs
  # straight from it.
  main_plot <- .main_panel(sumstats, max_logp, layout, logp_compression, sig_logp,
                           suggestive_logp, locus_labels, colour_spec, has_maf,
                           label_angle, base_size, point_size,
                           x_axis = !has_effects,
                           floor_gap = if (has_effects && track_direction == "up") 0.03 else 0)
  if (!has_effects) return(main_plot)

  track_data <- .track_setup(sumstats, clumps, sig_logp, floor_logp, window,
                             allelic_series && has_maf, track_suggestive, track_variants,
                             flag = flag_rows)
  track_leads <- track_data$eff
  cloud <- track_data$cloud
  track_plot <- .effect_panel(track_leads, cloud, layout, colour_spec, mode = effects,
                              scale = effect_scale,
                              log_or = identical(attr(sumstats, "effect_scale"), "log_or"),
                              allele = attr(sumstats, "effect_allele"),
                              down = track_direction == "down",
                              base_size = base_size, point_size = point_size)
  # A bold ground line under the towers, and a little air before a track that
  # rises from its own baseline (a hanging track hangs from that line).
  main_plot <- main_plot + .ground_rule() +
    ggplot2::theme(plot.margin = ggplot2::margin(6, 10, 0, 6))
  gap <- if (track_direction == "down") 2 else 8
  track_plot <- track_plot + ggplot2::theme(plot.margin = ggplot2::margin(gap, 10, 4, 6))
  # Titles added with plot_annotation() take the theme's (large, centred) style.
  manhattan_plot <- patchwork::wrap_plots(main_plot, track_plot, ncol = 1,
                                          heights = c(1 - track_height, track_height)) +
    patchwork::plot_annotation(theme = theme_maffect(base_size = base_size))
  return(manhattan_plot)
}

`%||%` <- function(value, fallback) if (is.null(value)) fallback else value

# Frequency classes, palette and colour scales for the (thinned) variants in
# `sumstats`: the class of each row, the value its colour is mapped from (`col`), its
# drawing order (`stack`) and the scales (`cs`, see .colour_spec()).
# miami_plot() calls this once on both GWAS together, so that the two halves
# share one palette.
.colour_setup <- function(sumstats, has_maf, maf_scale, maf_breaks, colours, floor_logp) {
  classes <- if (has_maf) {
    .maf_classes(sumstats$maf, maf_breaks)
  } else {
    factor(rep("all", nrow(sumstats)))
  }
  n_classes <- nlevels(classes)
  binned_colours <- if (maf_scale == "binned") colours
  palette <- if (has_maf) {
    binned_colours %||% maf_colours(n_classes)
  } else {
    (binned_colours %||% maf_colours(1))[1]
  }
  if (length(palette) < n_classes) {
    stop("`colours` needs ", n_classes, " colours.", call. = FALSE)
  }
  palette <- stats::setNames(palette[seq_len(n_classes)], levels(classes))
  # Significant variants with no frequency get their own neutral class rather
  # than silently looking like noise.
  if (has_maf && anyNA(classes[sumstats$logp >= floor_logp])) {
    classes <- factor(classes, levels = c(levels(classes), "Unknown"))
    classes[is.na(classes)] <- "Unknown"
    palette <- c(palette, Unknown = .ink$unknown)
  }
  sumstats$class <- classes
  colour_spec <- .colour_spec(sumstats, has_maf, maf_scale, palette,
                              if (maf_scale == "continuous") colours, floor_logp)
  return(list(class = classes, col = colour_spec$values, stack = colour_spec$stack,
              cs = colour_spec))
}

# Loci (found down to the lowest line) and their labels. Adds
# `in_strong_locus` to `sumstats`.
.locus_setup <- function(sumstats, floor_logp, sig_logp, window, labels, label_col,
                         label_suggestive, build, max_labels) {
  # Genome-wide significant leads come first because clumping works in order
  # of significance.
  clumps <- .clump_loci(sumstats, floor_logp, window)
  # Variants between the two lines that belong to a genome-wide significant
  # locus are just the base of its tower, not a suggestive peak.
  strong_locus <- sumstats$logp[clumps$lead] >= sig_logp
  sumstats$in_strong_locus <- FALSE
  sumstats$in_strong_locus[clumps$member[strong_locus[clumps$locus_of]]] <- TRUE
  label_leads <- if (label_suggestive) clumps$lead else clumps$lead[strong_locus]
  locus_labels <- .locus_labels(labels, label_col, sumstats, label_leads, sig_logp, build,
                                max_labels)
  return(list(d = sumstats, cl = clumps, strong_locus = strong_locus, lab = locus_labels))
}

# Lead variants (`eff`) and, for `track_variants = "all"`, every other hit
# (`cloud`) for the effect track. `flag`: the rows of `sumstats` whose lead variants
# disagree with their own case/control allele frequencies (see
# find_artifacts()), marked with a ring on the track.
.track_setup <- function(sumstats, clumps, sig_logp, floor_logp, window, allelic_series,
                         track_suggestive, track_variants, flag = integer(0)) {
  track_leads <- .track_variants(sumstats, clumps, sig_logp, window, allelic_series,
                                 suggestive = track_suggestive)
  track_leads$flag <- track_leads$row %in% flag
  cloud <- if (track_variants == "all") {
    .track_cloud(sumstats, track_leads$row, if (track_suggestive) floor_logp else sig_logp,
                 sig_logp)
  }
  return(list(eff = track_leads, cloud = cloud))
}

# Minor allele frequency classes, as a factor ordered from common to rare.
# Levels are ASCII ("< 1%", "1-5%", ">= 5%"); .maf_legend_labels() turns them
# into typeset legend labels.
.maf_classes <- function(maf, breaks) {
  breaks <- sort(unique(breaks))
  as_percent <- function(fraction) format(fraction * 100, drop0trailing = TRUE, trim = TRUE)
  n_breaks <- length(breaks)
  class_labels <- c(paste0("< ", as_percent(breaks[1]), "%"),
                    if (n_breaks > 1) {
                      paste0(as_percent(breaks[-n_breaks]), "-", as_percent(breaks[-1]), "%")
                    },
                    paste0(">= ", as_percent(breaks[n_breaks]), "%"))
  maf_class <- cut(maf, c(0, breaks, 0.5 + 1e-9), labels = class_labels, right = FALSE,
                   include.lowest = TRUE)
  # Reverse the levels by reversing the codes: factor(maf_class, levels = rev(class_labels))
  # gives the same, but goes through text, which is slow on millions of rows.
  return(structure(length(class_labels) + 1L - as.integer(maf_class), levels = rev(class_labels),
                   class = "factor"))
}

# Legend labels via plotmath, so that ">=" is set as a proper symbol on every
# graphics device (raw Unicode text fails on the default pdf() device).
.maf_legend_labels <- function(levels) {
  return(as.expression(lapply(levels, function(level) {
    return(if (startsWith(level, ">= ")) bquote("" >= .(substring(level, 4))) else level)
  })))
}

# How points are coloured, shared by both panels: the column to map (`values`),
# the drawing order (`stack`: rarest drawn last, on top) and the fill and colour
# scales. Binned: one colour per frequency class. Continuous: log10(MAF) on a
# colour ramp, with conventional cut-offs as ticks.
.colour_spec <- function(sumstats, has_maf, maf_scale, palette, ramp, floor_logp) {
  if (!has_maf || maf_scale == "binned") {
    fill <- function(legend = TRUE) {
      return(ggplot2::scale_fill_manual(
        values = palette, labels = .maf_legend_labels(names(palette)), drop = FALSE,
        name = "Minor allele frequency",
        guide = if (legend) {
          ggplot2::guide_legend(order = 1, override.aes = list(shape = 21, colour = "white",
                                                               size = 3))
        } else {
          "none"
        }
      ))
    }
    colour <- function(legend = FALSE) {
      return(ggplot2::scale_colour_manual(
        values = palette, labels = .maf_legend_labels(names(palette)), drop = FALSE,
        name = "Minor allele frequency",
        guide = if (legend) {
          ggplot2::guide_legend(order = 1, override.aes = list(shape = 21, fill = "white",
                                                               stroke = 0.8, size = 2.6))
        } else {
          "none"
        }
      ))
    }
    # Rarest drawn last (on top); unknown frequency first (underneath).
    stack <- ifelse(sumstats$class %in% "Unknown", 0L, as.integer(sumstats$class))
    return(list(values = sumstats$class, stack = stack, fill = fill, colour = colour))
  }
  ramp <- ramp %||% maf_ramp()
  # The rare end of the scale follows the data: down to the rarest hit's
  # order of magnitude, and at least down to 0.1%.
  hit_maf <- sumstats$maf[sumstats$logp >= floor_logp & is.finite(sumstats$maf) &
                            sumstats$maf > 0]
  min_maf <- min(1e-3, if (length(hit_maf)) 10^floor(log10(min(hit_maf))) else 1e-3)
  # Above 10% the colour stops changing: differences between common variants
  # (10% vs 40%) don't matter here, and spending colour on them only mottles
  # the towers. The gradient goes where frequency matters, rare to common.
  max_maf <- 0.1
  limits <- log10(c(min_maf, max_maf))
  breaks <- c(1e-5, 1e-4, 1e-3, 1e-2, max_maf)
  breaks <- breaks[breaks >= min_maf]
  # Labels go through plotmath so ">=" is a real symbol on every device.
  percent <- paste0(format(breaks * 100, drop0trailing = TRUE, trim = TRUE,
                           scientific = FALSE), "%")
  tick_labels <- .as_plotmath(c(sprintf("'%s'", percent[-length(percent)]),
                                sprintf("'' >= '%s'", percent[length(percent)])))
  gradient <- function(scale_function, legend) {
    return(scale_function(colours = rev(ramp), limits = limits, breaks = log10(breaks),
                          labels = tick_labels,
                          oob = scales::oob_squish, na.value = .ink$unknown,
                          name = "Minor allele frequency",
                          guide = if (legend) {
                            ggplot2::guide_colourbar(order = 1, theme = ggplot2::theme(
                              legend.key.width = ggplot2::unit(8, "lines"),
                              legend.key.height = ggplot2::unit(0.45, "lines"),
                              legend.title.position = "left",
                              legend.title = ggplot2::element_text(vjust = 1,
                                                                   margin = ggplot2::margin(r = 6))
                            ))
                          } else {
                            "none"
                          }))
  }
  return(list(values = log10(pmin(pmax(sumstats$maf, min_maf), max_maf)),
              stack = ifelse(is.na(sumstats$maf), -Inf, -sumstats$maf),
              fill = function(legend = TRUE) gradient(ggplot2::scale_fill_gradientn, legend),
              colour = function(legend = FALSE) gradient(ggplot2::scale_colour_gradientn, legend)))
}

# Distance clumping on a standardised table. Returns the row index of each
# lead variant and, for every significant variant, the locus it belongs to.
.clump_loci <- function(sumstats, min_logp, window) {
  hit_rows <- which(sumstats$logp >= min_logp)
  ordered_rows <- hit_rows[order(-sumstats$logp[hit_rows])]
  ordered_chr <- sumstats$chr[ordered_rows]
  ordered_pos <- sumstats$pos[ordered_rows]
  locus_of <- rep(NA_integer_, length(ordered_rows))
  leads <- integer(0)
  for (rank in seq_along(ordered_rows)) {
    if (!is.na(locus_of[rank])) next
    leads <- c(leads, rank)
    claimed <- is.na(locus_of) & ordered_chr == ordered_chr[rank] &
      abs(ordered_pos - ordered_pos[rank]) <= window
    locus_of[claimed] <- length(leads)
  }
  return(list(lead = ordered_rows[leads], member = ordered_rows, locus_of = locus_of))
}

# |z| from -log10(P), without underflow.
.z_from_logp <- function(logp) {
  return(abs(stats::qnorm(-logp * log(10) - log(2), log.p = TRUE)))
}

# The largest possible correlation between two biallelic variants with minor
# allele frequencies maf_a and maf_b.
.max_ld_r <- function(maf_a, maf_b) {
  lower_maf <- pmin(maf_a, maf_b)
  upper_maf <- pmax(maf_a, maf_b)
  return(sqrt(lower_maf * (1 - upper_maf) / (upper_maf * (1 - lower_maf))))
}

# Variants for the effect track: the lead of every genome-wide significant
# locus (and, with `suggestive = TRUE`, of every suggestive locus), plus (for
# allelic series) the lead of each other frequency class in a genome-wide
# significant locus when it is too significant to be explained by LD with the
# locus lead.
.track_variants <- function(sumstats, clumps, sig_logp, window, allelic_series,
                            suggestive = FALSE) {
  rows <- if (suggestive) {
    clumps$lead
  } else {
    clumps$lead[sumstats$logp[clumps$lead] >= sig_logp]
  }
  if (allelic_series && length(clumps$member)) {
    locus_of <- clumps$locus_of
    for (level in setdiff(levels(sumstats$class), "Unknown")) {
      class_members <- clumps$member[sumstats$class[clumps$member] %in% level]
      if (!length(class_members)) next
      class_clumps <- .clump_loci(sumstats[class_members, c("chr", "pos", "logp")], sig_logp,
                                  window)
      candidates <- class_members[class_clumps$lead]
      candidate_leads <- clumps$lead[locus_of[match(candidates, clumps$member)]]
      beyond_ld <- candidates != candidate_leads &
        .z_from_logp(sumstats$logp[candidates]) >
          .max_ld_r(sumstats$maf[candidates], sumstats$maf[candidate_leads]) *
            .z_from_logp(sumstats$logp[candidate_leads]) + 2
      rows <- c(rows, candidates[!is.na(beyond_ld) & beyond_ld])
    }
  }
  rows <- unique(rows)
  out <- sumstats[rows, c("chr", "pos", "x", "snp", "logp", "beta", "se", "maf", "class",
                          "col", "stack")]
  out$row <- rows
  out$lead <- rows %in% clumps$lead
  out$strong <- out$logp >= sig_logp
  return(out[is.finite(out$beta) & is.finite(out$se), ])
}

# Every other variant drawn in colour (or as a ring, or as the grey base of a
# tower) in the main panel, for `track_variants = "all"`: the same points get
# the same look in both panels. Thinned to one point per cell of a fine grid.
.track_cloud <- function(sumstats, lead_rows, floor_logp, sig_logp) {
  rows <- which(sumstats$logp >= floor_logp & is.finite(sumstats$beta) &
                  is.finite(sumstats$se))
  rows <- setdiff(rows, lead_rows)
  out <- sumstats[rows, c("x", "beta", "se", "class", "col", "stack", "logp",
                          "in_strong_locus")]
  out$tier <- factor(ifelse(out$logp >= sig_logp, "gws",
                            ifelse(out$in_strong_locus, "base", "suggestive")),
                     levels = c("base", "suggestive", "gws"))
  if (!nrow(out)) return(out)
  keep <- .thin_points(out$x, sqrt(abs(out$beta)), below = Inf, nx = 3000, ny_per_unit = 300,
                       group = (as.integer(out$class) - 1L) * 3L + as.integer(out$tier))
  return(out[keep, ])
}

# Label table for the main panel. Labels of loci that are only suggestive are
# set in a quieter ink than genome-wide significant ones.
.locus_labels <- function(labels, label_col, sumstats, leads, sig_logp, build, max_labels) {
  out <- .locus_label_text(labels, label_col, sumstats, leads, build, max_labels)
  out$colour <- ifelse(out$logp >= sig_logp, .ink$primary, .ink$muted)
  return(out)
}

.locus_label_text <- function(labels, label_col, sumstats, leads, build, max_labels) {
  empty <- data.frame(x = numeric(0), logp = numeric(0), label = character(0),
                      fontface = character(0), stringsAsFactors = FALSE)
  if (is.null(labels) || isFALSE(labels)) return(empty)
  if (is.data.frame(labels)) return(labels)   # already matched by .label_table()
  lead_rows <- utils::head(leads, max_labels)
  if (!length(lead_rows)) return(empty)
  if (identical(labels, "nearest_gene")) {
    label_text <- nearest_gene(sumstats$chr[lead_rows], sumstats$pos[lead_rows],
                               build = build)$gene
    label_text[is.na(label_text)] <- .variant_id(sumstats, lead_rows)[is.na(label_text)]
    fontface <- "italic"
  } else if (identical(labels, "snp")) {
    label_text <- .variant_id(sumstats, lead_rows)
    fontface <- "plain"
  } else {
    label_text <- as.character(sumstats[[label_col]][lead_rows])
    fontface <- "plain"
  }
  return(data.frame(x = sumstats$x[lead_rows], logp = sumstats$logp[lead_rows], label = label_text,
                    fontface = fontface, stringsAsFactors = FALSE))
}

# A table of labels, matched to the data by variant ID or by position. Any
# variant can be labelled, so this runs on every row, before thinning.
.label_table <- function(labels, sumstats, warn = TRUE) {
  if (!"label" %in% names(labels)) {
    stop("A label data frame needs a `label` column.", call. = FALSE)
  }
  if (!"snp" %in% names(labels) && !all(c("chr", "pos") %in% names(labels))) {
    stop("A label data frame needs a `snp` column, or `chr` and `pos` columns.",
         call. = FALSE)
  }
  matched_rows <- .match_variants(labels, sumstats)
  if (warn && anyNA(matched_rows)) {
    warning(sum(is.na(matched_rows)), " labelled variant(s) not found in the data.",
            call. = FALSE)
  }
  fontface <- if ("fontface" %in% names(labels)) as.character(labels$fontface) else "plain"
  out <- data.frame(x = sumstats$x[matched_rows], logp = sumstats$logp[matched_rows],
                    label = as.character(labels$label),
                    fontface = rep_len(fontface, length(matched_rows)),
                    stringsAsFactors = FALSE)
  return(out[!is.na(matched_rows), ])
}

# Chromosome numbers at the note size, the smallest text of the package: the
# short chromosomes 19-22 are close together, and at the axis size a wider
# typeface (Avenir Next) loses 21 to the overlap check at 8 in.
.chr_axis_text <- function(base_size) {
  return(ggplot2::theme(axis.text.x = ggplot2::element_text(size = base_size * .text_size$note)))
}

# `top_title` adds a title above the panel, below any legend (miami_plot()
# names its upper half this way).
.genome_x_scale <- function(layout, labels = TRUE, top_title = NULL) {
  return(ggplot2::scale_x_continuous(
    breaks = layout$mid,
    labels = if (labels) layout$chr else NULL,
    limits = c(min(layout$start), max(layout$end)),
    expand = ggplot2::expansion(0),
    guide = ggplot2::guide_axis(check.overlap = TRUE),
    sec.axis = if (is.null(top_title)) {
      ggplot2::waiver()
    } else {
      ggplot2::dup_axis(name = top_title, breaks = NULL, labels = NULL)
    }
  ))
}

.band_layer <- function(layout) {
  even_chromosomes <- layout[layout$index %% 2 == 0, ]
  return(ggplot2::annotate("rect", xmin = even_chromosomes$start, xmax = even_chromosomes$end,
                           ymin = -Inf, ymax = Inf, fill = .ink$band, colour = NA))
}

# Break the panel where the -log10(P) axis switches to its compressed scale
# (see .logp_compressor()), with the broken-axis mark (see .break_mark()).
.axis_break <- function(at, ymax) {
  gap <- 0.008 * ymax
  return(.break_mark(at - gap, at + gap, "y"))
}

# "5e-08" -> plotmath for 5 x 10^-8
.p_value_plotmath <- function(p_value) {
  exponent <- floor(log10(p_value))
  mantissa <- signif(p_value / 10^exponent, 2)
  if (mantissa == 1) {
    return(sprintf("10^%d", exponent))
  } else {
    return(sprintf("%s %%*%% 10^%d", format(mantissa), exponent))
  }
}

# `sumstats` is already thinned (see manhattan()); `max_logp` is the top before thinning.
# With `down = TRUE` the panel hangs from its top edge (the lower half of a
# Miami plot): -log10(P) is drawn negated and labelled as positive, which
# keeps ggrepel's nudges and limits simple.
.main_panel <- function(sumstats, max_logp, layout, logp_compression, sig_logp,
                        suggestive_logp, locus_labels, colour_spec, has_maf,
                        label_angle, base_size, point_size, x_axis, floor_gap = 0,
                        down = FALSE, legend = TRUE, top_title = NULL) {
  y_sign <- if (down) -1 else 1
  floor_logp <- suggestive_logp %||% sig_logp
  point_data <- sumstats[, c("x", "logp", "class", "col", "stack", "in_strong_locus")]
  point_data$y <- y_sign * logp_compression$f(point_data$logp)
  tower_base <- point_data$logp >= floor_logp & point_data$logp < sig_logp &
    point_data$in_strong_locus
  noise <- point_data[point_data$logp < floor_logp | tower_base, ]
  hits <- point_data[point_data$logp >= floor_logp & !tower_base, ]
  hits$tier <- factor(ifelse(hits$logp >= sig_logp, "gws", "suggestive"),
                      levels = c("gws", "suggestive"))
  hits <- hits[order(hits$stack), ]   # rarest last, i.e. on top
  strong <- hits[hits$tier == "gws", ]
  weak <- hits[hits$tier == "suggestive", ]

  y_top <- logp_compression$f(max_logp)
  ymax <- max(y_top * 1.1, sig_logp * 1.6)
  y_breaks <- .logp_breaks(logp_compression, max_logp)
  point_scale <- point_size * base_size / 10

  plot <- ggplot2::ggplot() + .band_layer(layout)
  if (!is.null(logp_compression$at)) {
    plot <- plot + .axis_break(y_sign * logp_compression$at, ymax)
  }
  plot <- plot +
    ggplot2::geom_point(data = noise, ggplot2::aes(x = .data$x, y = .data$y),
                        colour = .ink$noise, size = 0.45 * point_scale, stroke = 0)
  if (!is.null(suggestive_logp)) {
    plot <- plot + ggplot2::geom_hline(yintercept = y_sign * suggestive_logp,
                                       colour = .ink$muted, linewidth = 0.25,
                                       linetype = "13")
  }
  # Suggestive hits are hollow rings in their frequency colour; genome-wide
  # significant hits are solid. Both map `shape` to the tier only to get a
  # legend entry for it.
  plot <- plot +
    ggplot2::geom_hline(yintercept = y_sign * sig_logp, colour = .ink$secondary,
                        linewidth = 0.3, linetype = "22")
  # With no hits at all there is nothing to colour (and empty manual scales
  # only produce warnings). Legend keys are drawn for every class, even one
  # with no hits in this panel (the other half of a Miami plot may have them).
  if (nrow(hits)) plot <- plot +
    ggplot2::geom_point(data = weak, ggplot2::aes(x = .data$x, y = .data$y,
                                                  colour = .data$col, shape = .data$tier),
                        fill = "white", stroke = 0.6 * point_scale,
                        size = 1.45 * point_scale, show.legend = TRUE) +
    ggplot2::geom_point(data = strong, ggplot2::aes(x = .data$x, y = .data$y,
                                                    fill = .data$col, shape = .data$tier),
                        colour = "white", stroke = 0.25 * point_scale,
                        size = 1.7 * point_scale, show.legend = TRUE) +
    # The frequency legend comes from the solid points, or from the rings when
    # nothing is genome-wide significant.
    (if (nrow(strong)) colour_spec$fill(legend = legend && has_maf)) +
    colour_spec$colour(legend = legend && has_maf && !nrow(strong)) +
    ggplot2::scale_shape_manual(
      values = c(gws = 21, suggestive = 21), limits = c("gws", "suggestive"),
      labels = parse(text = paste("italic(P) <",
                                  vapply(10^-c(sig_logp, suggestive_logp %||% sig_logp),
                                         .p_value_plotmath, ""))),
      name = NULL,
      guide = if (legend && !is.null(suggestive_logp)) {
        ggplot2::guide_legend(order = 2, override.aes = list(
          fill = c(.ink$secondary, "white"), colour = c("white", .ink$secondary),
          stroke = c(0.25, 0.6), size = c(3, 2.6)
        ))
      } else {
        "none"
      }
    )

  if (nrow(locus_labels)) {
    locus_labels$y <- y_sign * logp_compression$f(locus_labels$logp)
    # Labels repel from every significant point, not just the labelled ones;
    # a coarse grid of hits is enough for that and keeps ggrepel fast.
    nearby_hits <- hits[.thin_points(hits$x, hits$y, below = Inf, nx = 600,
                                     ny_per_unit = 1), ]
    repel_data <- rbind(locus_labels[, c("x", "y", "label", "fontface", "colour")],
                        data.frame(x = nearby_hits$x, y = nearby_hits$y, label = "",
                                   fontface = "plain", colour = .ink$primary))
    repel_args <- list(
      data = repel_data,
      mapping = ggplot2::aes(x = .data$x, y = .data$y, label = .data$label,
                             fontface = .data$fontface),
      colour = repel_data$colour, size = base_size * .text_size$label / ggplot2::.pt,
      family = .font_family(), min.segment.length = 0, segment.colour = .ink$muted,
      segment.size = 0.25,
      # A white halo keeps a label legible where it crosses a line or a point.
      bg.colour = "white", bg.r = 0.12, max.overlaps = Inf, seed = 42
    )
    # Labels stay above the lowest line any of them belongs to: suggestive
    # labels may sit between the two lines, beside their own peaks, rather
    # than being packed in above the significance line among the towers.
    label_floor <- (if (any(locus_labels$logp < sig_logp)) suggestive_logp else sig_logp) +
      0.03 * ymax
    plot <- plot + if (label_angle == 0) {
      do.call(ggrepel::geom_text_repel, c(repel_args, list(
        direction = "both", nudge_y = y_sign * 0.04 * ymax,
        ylim = if (down) c(NA, -label_floor) else c(label_floor, NA),
        box.padding = 0.4, point.padding = 0.15, force = 3
      )))
    } else {
      do.call(ggrepel::geom_text_repel, c(repel_args, list(
        angle = label_angle, hjust = if (down) 1 else 0, direction = "x",
        nudge_y = y_sign * 0.03 * ymax, box.padding = 0.1
      )))
    }
  }

  # Threshold P-values are named on a right-hand axis, level with their lines,
  # where no data point can cover them.
  threshold_logps <- c(sig_logp, suggestive_logp)
  threshold_labels <- parse(text = vapply(10^-threshold_logps, .p_value_plotmath, ""))
  main_panel <- plot +
    .genome_x_scale(layout, labels = x_axis, top_title = top_title) +
    ggplot2::scale_y_continuous(
      breaks = y_sign * y_breaks$at, labels = y_breaks$labels,
      limits = if (down) c(-ymax, 0) else c(0, ymax),
      expand = ggplot2::expansion(mult = if (down) c(0, floor_gap) else c(floor_gap, 0)),
      sec.axis = ggplot2::dup_axis(name = NULL, breaks = y_sign * threshold_logps,
                                   labels = threshold_labels)
    ) +
    ggplot2::labs(x = if (x_axis) "Chromosome" else NULL,
                  y = expression(-log[10](italic(P)))) +
    theme_maffect(base_size = base_size) + .chr_axis_text(base_size) +
    ggplot2::theme(axis.text.y.right = ggplot2::element_text(colour = .ink$muted,
                                                             size = base_size * .text_size$note,
                                                             hjust = 0)) +
    if (!x_axis) ggplot2::theme(axis.text.x = ggplot2::element_blank())
  return(main_panel)
}

# The effect track. "magnitude" draws |beta| +/- 95% CI, i.e. the effect per
# trait-increasing allele (for odds ratios, the OR of the risk allele): the
# sign of a single variant's effect depends only on which allele the GWAS
# reported, so at a glance the size is what matters. "signed" keeps the sign
# (oriented to the minor allele where an allele frequency is available).
#
# "mirror" (miami_plot()) draws two GWAS in one panel: |beta| of the rows with
# `side` = 1 rises from the zero line, |beta| of those with `side` = -1 hangs
# below it, on one shared axis.
.effect_panel <- function(track_leads, cloud, layout, colour_spec, mode, scale, log_or,
                          allele, down, base_size, point_size) {
  mirror <- mode == "mirror"
  if (mode == "magnitude" || mirror) {
    side <- if (mirror) track_leads$side else 1
    magnitude <- abs(track_leads$beta)
    track_leads$y <- side * magnitude
    track_leads$ci_lower <- side * pmax(magnitude - 1.96 * track_leads$se, 0)
    track_leads$ci_upper <- side * (magnitude + 1.96 * track_leads$se)
  } else {
    track_leads$y <- track_leads$beta
    track_leads$ci_lower <- track_leads$beta - 1.96 * track_leads$se
    track_leads$ci_upper <- track_leads$beta + 1.96 * track_leads$se
  }
  if (is.null(cloud)) {
    cloud <- data.frame(x = numeric(0), beta = numeric(0), col = track_leads$col[0],
                        stack = numeric(0), side = numeric(0),
                        tier = factor(character(0), levels = c("base", "suggestive", "gws")))
  }
  cloud$y <- if (mirror) {
    cloud$side * abs(cloud$beta)
  } else if (mode == "magnitude") {
    abs(cloud$beta)
  } else {
    cloud$beta
  }
  # Room for every estimate, but don't let one very wide interval squash the
  # rest; intervals beyond the limits are clipped at the edge.
  top <- max(min(max(abs(c(track_leads$ci_lower, track_leads$ci_upper))),
                 1.6 * max(abs(track_leads$y))),
             abs(cloud$y))
  limits <- if (mode == "magnitude") c(0, top) else c(-top, top)
  effect_axis_spec <- .effect_axis(abs(track_leads$y[track_leads$lead & track_leads$strong]),
                                   top, scale,
                                   max_estimate = max(abs(c(track_leads$y, cloud$y))))
  breaks <- .track_breaks(effect_axis_spec, top, signed = mode != "magnitude",
                          log_or = log_or)
  breaks <- breaks[breaks >= limits[1]]
  # Hanging from the axis, the track's zero is the Manhattan's zero: label once.
  if (down) breaks <- breaks[breaks != 0]
  point_scale <- point_size * base_size / 10
  track_leads <- track_leads[order(track_leads$stack), ]
  strong <- track_leads[track_leads$strong, ]
  weak <- track_leads[!track_leads$strong, ]
  flagged <- strong[!is.null(strong$flag) & strong$flag, ]

  y_title <- if (mode != "signed") {
    if (log_or) "OR (risk allele)" else quote(group("|", beta, "|"))
  } else {
    allele_text <- if (identical(allele, "minor")) "(minor allele)" else "(effect allele)"
    if (log_or) paste("OR", allele_text) else bquote(beta ~ .(allele_text))
  }

  cloud <- cloud[order(cloud$tier, cloud$stack), ]
  small_point_size <- 0.95 * point_scale

  plot <- ggplot2::ggplot(track_leads) + .band_layer(layout)
  # The same broken-axis mark as on the P-value axis.
  plot <- plot + .effect_break(effect_axis_spec, top, signed = mode != "magnitude",
                               axis = "y")
  track_panel <- plot +
    ggplot2::geom_hline(yintercept = 0, colour = .ink$axis, linewidth = 0.4) +
    ggplot2::geom_point(data = cloud[cloud$tier == "base", ],
                        ggplot2::aes(x = .data$x, y = .data$y),
                        colour = .ink$noise, size = 0.6 * point_scale, stroke = 0) +
    ggplot2::geom_point(data = cloud[cloud$tier == "suggestive", ],
                        ggplot2::aes(x = .data$x, y = .data$y, colour = .data$col),
                        shape = 1, stroke = 0.35 * point_scale, size = small_point_size) +
    ggplot2::geom_point(data = cloud[cloud$tier == "gws", ],
                        ggplot2::aes(x = .data$x, y = .data$y, colour = .data$col),
                        shape = 16, size = small_point_size, alpha = 0.8) +
    ggplot2::geom_segment(ggplot2::aes(x = .data$x, xend = .data$x, y = 0, yend = .data$y),
                          colour = "#cfcec7", linewidth = 0.35) +
    ggplot2::geom_segment(ggplot2::aes(x = .data$x, xend = .data$x, y = .data$ci_lower,
                                       yend = .data$ci_upper, colour = .data$col),
                          linewidth = 0.8, alpha = 0.55, lineend = "round") +
    ggplot2::geom_point(data = weak, ggplot2::aes(x = .data$x, y = .data$y, colour = .data$col),
                        shape = 21, fill = "white", stroke = 0.55 * point_scale,
                        size = 1.8 * point_scale) +
    ggplot2::geom_point(data = strong, ggplot2::aes(x = .data$x, y = .data$y, fill = .data$col),
                        shape = 21, colour = "white", stroke = 0.3 * point_scale,
                        size = 2.1 * point_scale) +
    # A lead variant whose effect disagrees with its own case/control allele
    # frequencies: a black ring around its point (see find_artifacts()).
    (if (nrow(flagged)) ggplot2::geom_point(
      data = flagged, ggplot2::aes(x = .data$x, y = .data$y),
      shape = 1, colour = .ink$primary, stroke = 0.5 * point_scale,
      size = 3.7 * point_scale
    )) +
    (if (nrow(strong)) colour_spec$fill(legend = FALSE)) +   # no fill data, no fill scale
    colour_spec$colour() +
    .genome_x_scale(layout) +
    ggplot2::scale_y_continuous(
      transform = .track_transform(effect_axis_spec$trans, down),
      limits = limits, oob = scales::oob_squish, breaks = breaks,
      # Both halves of a Miami plot are magnitudes: label them as such.
      labels = function(tick_values) {
        return(.as_plotmath(.effect_labels(if (mirror) abs(tick_values) else tick_values, log_or)))
      },
      expand = ggplot2::expansion(mult = c(0.06, 0.06))
    ) +
    ggplot2::labs(x = "Chromosome", y = y_title) +
    theme_maffect(base_size = base_size) + .chr_axis_text(base_size) +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())
  return(track_panel)
}

# The effect axis transform, optionally flipped so the track hangs down from
# its zero line.
.track_transform <- function(axis_transform, down = FALSE) {
  if (!down) return(axis_transform)
  return(scales::new_transform(
    paste0(axis_transform$name, "-down"),
    transform = function(value) -axis_transform$transform(value),
    inverse = function(value) axis_transform$inverse(-value)
  ))
}
