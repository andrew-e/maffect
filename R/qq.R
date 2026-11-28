#' QQ plot of GWAS P-values, by allele frequency, with genomic inflation
#'
#' @description
#' Plots each variant's observed -log10(P) against the value expected if no
#' variant were associated. By default there is one curve per minor allele
#' frequency class, in the same colours as [manhattan()], each compared with
#' its own expected distribution: test statistics for rare variants are often
#' calibrated differently from common ones, and a single curve hides that.
#' The genomic inflation factor, \eqn{\lambda_{GC}}, is printed on the plot,
#' for all variants and for each class.
#'
#' * **Genomic inflation** is the median of the 1-df chi-square statistics
#'   implied by the P-values, divided by its expected value (0.455). It is
#'   computed from every variant, before any thinning for plotting. It assumes
#'   1-df tests: gene-based or 2-df tests break it. Under polygenicity the
#'   common-variant \eqn{\lambda} grows with sample size even without
#'   confounding (the LD score regression intercept tells the two apart), and
#'   P-values already corrected by genomic control give \eqn{\lambda \approx 1}
#'   by construction.
#' * **Rare variants** are often conservative (\eqn{\lambda < 1}, a curve below
#'   the diagonal) with saddlepoint (SPA) or Firth tests of binary traits, and
#'   with low minor allele counts. \eqn{\lambda > 1} in a rare class of an
#'   unbalanced binary trait tested without SPA suggests miscalibration.
#' * **The grey bands** are pointwise 95% intervals for each class's ordered
#'   P-values under the null (from the Beta distribution of uniform order
#'   statistics), one per class: smaller classes have wider bands that end
#'   earlier.
#' * **Other strata.** `by` can also name a column, for example `"chr"`, or a
#'   binned imputation quality score kept with `keep =`. Up to four groups are
#'   drawn as coloured curves on one plot; more get a panel each, with their
#'   \eqn{\lambda} in the panel title, because more than four colours cannot
#'   all stay distinguishable with colour blindness.
#'
#' Below the significance line, points that would be drawn on top of each
#' other are thinned (as in [manhattan()]), so millions of variants plot
#' quickly.
#'
#' @inheritParams manhattan
#' @param by `"maf"` (the default) draws one curve per minor allele frequency
#'   class (see `maf_breaks`); `"none"` draws one curve for all variants. Without
#'   an allele frequency column there is one curve. Any other value names a
#'   column of the standardised data (see [standardise_sumstats()]): `"chr"`,
#'   or a column of `data` kept with `keep = "<column>"`. There is one curve (or
#'   panel) per value, and variants with no value form an "Unknown" group. A
#'   continuous column should be binned first: at most 30 groups are drawn.
#' @param colours One colour per frequency class (or group), most common first
#'   (default [maf_colours()]); for `by = "none"`, the colour of the one curve.
#' @param lambda Print \eqn{\lambda_{GC}} on the plot: for all variants in the
#'   corner of the panel (or the subtitle, with a panel per group) and, for
#'   classes of at least 1,000 variants, in the legend (or panel titles).
#' @param ci Draw the pointwise 95% bands.
#' @param threshold Genome-wide significance threshold, drawn as a line.
#'
#' @return A ggplot.
#' @export
#' @examples
#' gwas <- simulate_gwas(n_variants = 2e5)
#' qq_plot(gwas)
qq_plot <- function(data, ..., by = c("maf", "none"), maf_breaks = c(0.001, 0.01, 0.05),
                    colours = NULL, lambda = TRUE, ci = TRUE, threshold = 5e-8,
                    y_compress = "auto", base_size = 10, point_size = 1) {
  by <- by[1]   # "maf" by default
  if (!is.character(by) || is.na(by)) {
    stop("`by` must be \"maf\", \"none\" or a column name.", call. = FALSE)
  }
  sumstats <- .standardise(data, ..., ids = FALSE)
  if (!by %in% c("maf", "none", names(sumstats))) {
    stop(sprintf(paste0("`by` must be \"maf\", \"none\" or a column of the standardised ",
                        "data (%s). To use another column of `data`, keep it too: ",
                        "`keep = \"%s\"`."), paste(names(sumstats), collapse = ", "), by),
         call. = FALSE)
  }
  sig_logp <- -log10(threshold)
  logp <- sumstats$logp
  if (by == "maf" && !isTRUE(attr(sumstats, "has_maf"))) {
    message("No allele frequency column found; drawing one curve for all variants.")
    by <- "none"
  }

  # A QQ plot assumes every tested variant is there: about half the P-values
  # should be above 0.5 (still about 42% with lambda = 1.5).
  above_half <- mean(logp < log10(2))
  if (above_half < 0.25) {
    warning(sprintf(paste0("Only %.0f%% of P-values are above 0.5 (about 50%% expected): ",
                           "the data look filtered. The QQ plot assumes every tested variant ",
                           "is included; genomic inflation is not shown."), 100 * above_half),
            call. = FALSE)
    lambda <- FALSE
  }
  at_one <- mean(logp == 0)
  if (at_one >= 0.01) {
    warning(sprintf(paste0("%.1f%% of P-values are exactly 1 (failed or degenerate tests?); ",
                           "they deflate genomic inflation."), 100 * at_one), call. = FALSE)
  }

  # Strata: frequency classes or the values of a column, with variants of
  # unknown frequency (or value) as their own class rather than dropped. Up to
  # four strata are told apart by colour (the frequency-class palette, which
  # stays distinguishable with colour blindness); more get a panel each.
  facet <- FALSE
  if (by == "none") {
    variant_stratum <- factor(rep("all", length(logp)))
    palette <- c(all = (colours %||% maf_colours(1))[1])
  } else {
    by_values <- if (by == "maf") NULL else sumstats[[by]]
    variant_stratum <- if (by == "maf") {
      .maf_classes(sumstats$maf, maf_breaks)
    } else if (by == "chr") {
      factor(by_values, intersect(.chr_levels, unique(by_values)))
    } else if (is.factor(by_values)) {
      droplevels(by_values)
    } else {
      factor(by_values)
    }
    n_strata <- nlevels(variant_stratum)
    if (n_strata > 30) {
      stop(sprintf(paste0("`by = \"%s\"` gives %d groups, too many to draw; ",
                          "bin a continuous column first."),
                   by, n_strata), call. = FALSE)
    }
    facet <- n_strata > 4
    palette <- if (facet) rep(maf_colours(1), n_strata) else colours %||% maf_colours(n_strata)
    if (length(palette) < n_strata) stop("`colours` needs ", n_strata, " colours.", call. = FALSE)
    palette <- stats::setNames(palette[seq_len(n_strata)], levels(variant_stratum))
    if (anyNA(variant_stratum)) {
      variant_stratum <- factor(variant_stratum, levels = c(levels(variant_stratum), "Unknown"))
      variant_stratum[is.na(variant_stratum)] <- "Unknown"
      palette <- c(palette, Unknown = if (facet) maf_colours(1) else .ink$unknown)
    }
  }

  # Expected -log10(P) of the k-th smallest of n uniform P-values, within each
  # class: sort once by class, then by P.
  stratum_index <- as.integer(variant_stratum)
  stratum_size <- tabulate(stratum_index, nlevels(variant_stratum))
  sort_order <- order(stratum_index, -logp, method = "radix")
  sorted_logp <- logp[sort_order]
  stratum_index <- stratum_index[sort_order]
  block_start <- c(0, cumsum(stratum_size))
  expected <- -log10((seq_along(sorted_logp) - block_start[stratum_index] - 0.5) /
                       stratum_size[stratum_index])

  # Genomic inflation, from the median P-value: overall, and per class from the
  # middle of each class's sorted block.
  lambda_all <- .lambda_gc(stats::median(logp))
  stratum_lambda <- vapply(seq_along(stratum_size), function(level_index) {
    size <- stratum_size[level_index]
    if (!size) return(NA_real_)
    offset <- block_start[level_index]
    median_logp <- if (size %% 2) {
      sorted_logp[offset + (size + 1) / 2]
    } else {
      (sorted_logp[offset + size / 2] + sorted_logp[offset + size / 2 + 1]) / 2
    }
    return(.lambda_gc(median_logp))
  }, 0)

  max_logp <- max(sorted_logp)
  logp_compression <- .logp_compressor(max_logp, sig_logp, y_compress)
  keep <- .thin_points(expected, sorted_logp, below = sig_logp, group = stratum_index)
  point_data <- data.frame(x = expected[keep], y = logp_compression$f(sorted_logp[keep]),
                           cls = factor(levels(variant_stratum)[stratum_index[keep]],
                                        levels(variant_stratum)),
                           g = stratum_index[keep])
  # Rarest drawn last (on top); unknown frequency first (underneath).
  point_data <- point_data[order(ifelse(point_data$cls %in% "Unknown", 0L, point_data$g)), ]

  present <- levels(variant_stratum)[stratum_size > 0]
  bands <- do.call(rbind, lapply(which(stratum_size > 0), function(level_index) {
    rank <- unique(round(10^seq(0, log10(stratum_size[level_index]), length.out = 500)))
    return(data.frame(cls = levels(variant_stratum)[level_index],
                      x = -log10((rank - 0.5) / stratum_size[level_index]),
                      ci_lower = logp_compression$f(
                        -log10(stats::qbeta(0.975, rank, stratum_size[level_index] - rank + 1))
                      ),
                      ci_upper = logp_compression$f(
                        -log10(stats::qbeta(0.025, rank, stratum_size[level_index] - rank + 1))
                      )))
  }))
  x_max <- max(expected)
  diagonal <- data.frame(x = seq(0, x_max, length.out = 200))
  diagonal$y <- logp_compression$f(diagonal$x)
  y_max <- max(logp_compression$f(max_logp), logp_compression$f(sig_logp), x_max) * 1.06
  y_breaks <- .logp_breaks(logp_compression, max_logp)
  point_scale <- point_size * base_size / 10

  format_lambda <- function(value) formatC(value, format = "f", digits = 3)
  # Per-class lambda only where it is precise enough to read (SE ~ 2.3/sqrt(n)):
  # in the legend, or in each panel's title.
  show_stratum_lambda <- lambda & stratum_size >= 1000
  legend_labels <- .maf_legend_labels(present)
  if (any(show_stratum_lambda)) {
    legend_labels <- as.expression(lapply(seq_along(present), function(position) {
      level_index <- match(present[position], levels(variant_stratum))
      if (!show_stratum_lambda[level_index]) {
        return(legend_labels[[position]])
      } else {
        return(bquote(.(legend_labels[[position]]) ~ ~ ~
                        lambda == .(format_lambda(stratum_lambda[level_index]))))
      }
    }))
  }
  if (facet) {
    strip <- vapply(present, function(level) {
      level_index <- match(level, levels(variant_stratum))
      return(paste0(.plotmath_string(level),
                    if (show_stratum_lambda[level_index]) {
                      paste0(" ~~~ lambda == '", format_lambda(stratum_lambda[level_index]), "'")
                    }))
    }, "")
    point_data$strip <- factor(strip[as.character(point_data$cls)], levels = unname(strip))
    bands$strip <- factor(strip[as.character(bands$cls)], levels = unname(strip))
  }

  plot <- ggplot2::ggplot()
  if (ci) {
    plot <- plot + ggplot2::geom_ribbon(
      data = bands,
      ggplot2::aes(x = .data$x, ymin = .data$ci_lower, ymax = .data$ci_upper, group = .data$cls),
      fill = .ink$noise, alpha = 0.2, colour = NA
    )
  }
  if (!is.null(logp_compression$at)) plot <- plot + .axis_break(logp_compression$at, y_max)
  plot <- plot +
    ggplot2::geom_line(data = diagonal, ggplot2::aes(x = .data$x, y = .data$y),
                       colour = .ink$secondary, linewidth = 0.35) +
    ggplot2::geom_hline(yintercept = sig_logp, colour = .ink$secondary, linewidth = 0.3,
                        linetype = "22") +
    ggplot2::geom_point(data = point_data,
                        ggplot2::aes(x = .data$x, y = .data$y, colour = .data$cls),
                        size = 0.9 * point_scale, stroke = 0) +
    ggplot2::scale_colour_manual(
      values = palette, limits = present, labels = legend_labels,
      name = if (by == "maf") "Minor allele frequency" else by,
      guide = if (by != "none" && !facet) {
        ggplot2::guide_legend(nrow = if (length(present) > 2) 2 else 1, byrow = TRUE,
                              override.aes = list(size = 2.6 * point_scale))
      } else {
        "none"
      }
    )
  if (facet) {
    plot <- plot + ggplot2::facet_wrap(~strip, labeller = ggplot2::label_parsed)
    if (lambda) {
      plot <- plot +
        ggplot2::labs(subtitle = bquote(lambda[GC] == .(format_lambda(lambda_all)) ~
                                          "for all variants"))
    }
  } else if (lambda) {
    plot <- plot + ggplot2::annotate("text", x = 0, y = y_max, hjust = 0, vjust = 1, parse = TRUE,
                                     label = sprintf("lambda[GC] == '%s'",
                                                     format_lambda(lambda_all)),
                                     size = base_size * .text_size$legend / ggplot2::.pt,
                                     colour = .ink$primary, family = .font_family())
  }
  plot <- plot +
    ggplot2::scale_x_continuous(limits = c(0, x_max * 1.02), expand = ggplot2::expansion(0)) +
    ggplot2::scale_y_continuous(
      breaks = y_breaks$at, labels = y_breaks$labels, limits = c(0, y_max),
      expand = ggplot2::expansion(0),
      sec.axis = ggplot2::dup_axis(name = NULL, breaks = sig_logp,
                                   labels = parse(text = .p_value_plotmath(threshold)))
    ) +
    ggplot2::labs(x = expression(Expected ~ -log[10](italic(P))),
                  y = expression(Observed ~ -log[10](italic(P)))) +
    theme_maffect(base_size = base_size) + .legend_on_top(base_size) +
    ggplot2::theme(
      panel.grid.major.x = ggplot2::element_line(colour = .ink$grid, linewidth = 0.3),
      axis.text.y.right = ggplot2::element_text(colour = .ink$muted,
                                                size = base_size * .text_size$note,
                                                hjust = 0)
    )
  return(plot)
}

# Genomic inflation from the median -log10(P): the 1-df chi-square at the
# median P-value over its expected median, on the log scale so that it never
# underflows.
.lambda_gc <- function(median_logp) {
  lambda_gc <- stats::qchisq(-median_logp * log(10), df = 1, lower.tail = FALSE, log.p = TRUE) /
    stats::qchisq(0.5, df = 1)
  return(lambda_gc)
}
