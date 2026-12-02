# Genome layout, point thinning and axis transforms.

# One row per chromosome present in `sumstats`, in karyotype order, with its offset on
# the concatenated genome axis. Chromosomes are drawn from position 0 so that
# positions stay comparable to the genome, separated by a small gap.
.genome_layout <- function(sumstats, gap = 0.006) {
  chrs <- intersect(.chr_levels, unique(sumstats$chr))
  # Split the positions once (the slow part on millions of rows), then take
  # each chromosome's range.
  by_chr <- split(sumstats$pos, factor(sumstats$chr, chrs))
  chr_min <- vapply(by_chr, min, 0, USE.NAMES = FALSE)
  chr_max <- vapply(by_chr, max, 0, USE.NAMES = FALSE)
  gap_width <- gap * sum(chr_max)
  offset <- c(0, cumsum(chr_max + gap_width))[seq_along(chrs)]
  return(data.frame(chr = chrs, offset = offset, start = offset - gap_width / 2,
                    end = offset + chr_max + gap_width / 2, mid = offset + (chr_min + chr_max) / 2,
                    index = seq_along(chrs), stringsAsFactors = FALSE))
}

.genome_x <- function(chr, pos, layout) {
  return(pos + layout$offset[match(chr, layout$chr)])
}

# Drop points that would be drawn on top of an identical-looking point. Only
# points below `below` (in -log10 P) are thinned: the noise floor of a GWAS is
# millions of points that render as a solid band, and keeping one per cell of a
# fine grid changes nothing visible while making plotting fast.
.thin_points <- function(x_position, logp, below, nx = 3000, ny_per_unit = 40, group = NULL) {
  is_low <- logp < below
  x_range <- range(x_position)
  x_cell <- floor((x_position - x_range[1]) / max(diff(x_range), 1) * nx)
  y_cell <- floor(logp * ny_per_unit)
  cell_key <- x_cell * 1e6 + y_cell
  if (!is.null(group)) cell_key <- cell_key * 100 + as.integer(group)
  return(!(is_low & duplicated(cell_key)))
}

# Compress the y axis above `break_at` (in -log10 P). Below `break_at` the axis is
# linear, which is where the decisions are made (the threshold region); above
# it, -log10 P goes on a log scale that gets a fixed share of the panel height
# per decade (`per_decade`, between 12% and 35% in total, and never more than
# a linear axis would give it), so the long tails keep their order without
# eating the plot. Nothing happens unless the data go above the break, and an
# automatic break is only made once the data clear about twice `break_at`: a break
# for a locus barely past the line (a regional plot whose lead is at 23) is
# clutter for almost no gain.
.logp_compressor <- function(max_logp, sig_logp, y_compress = "auto", per_decade = 0.15) {
  break_at <- if (is.null(y_compress) || isFALSE(y_compress)) {
    NULL
  } else if (is.numeric(y_compress)) {
    y_compress
  } else {
    .auto_compress_at(sig_logp)
  }
  if (is.null(break_at) || max_logp <= break_at) {
    return(list(f = identity, at = NULL))
  }
  if (!is.numeric(y_compress) && max_logp <= 2 * break_at) {
    return(list(f = identity, at = NULL))
  }
  # Never give the tail more height than a linear axis would have.
  tail_fraction <- min(0.35, max(0.12, per_decade * log10(max_logp / break_at)),
                       (max_logp - break_at) / max_logp)
  axis_top <- break_at / (1 - tail_fraction)
  height_per_decade <- (axis_top - break_at) / log10(max_logp / break_at)
  return(list(
    f = function(logp) {
      return(ifelse(logp <= break_at, logp,
                    break_at + height_per_decade * log10(pmax(logp, break_at) / break_at)))
    },
    at = break_at
  ))
}

# By default the break sits at about 2.5 times the significance line (20 for
# P = 5e-8), keeping the threshold region large.
.auto_compress_at <- function(sig_logp) {
  return(.round_up_to_step(max(15, 2.5 * sig_logp)))
}

.round_up_to_step <- function(value) {
  step <- if (value <= 20) 5 else if (value <= 100) 10 else if (value <= 500) 50 else 100
  return(ceiling(value / step) * step)
}

.logp_breaks <- function(logp_compression, max_logp) {
  if (is.null(logp_compression$at)) {
    breaks <- scales::breaks_extended(n = 5)(c(0, max_logp))
    breaks <- breaks[breaks >= 0 & breaks <= max_logp * 1.1]
    return(list(at = breaks, labels = breaks))
  }
  linear_breaks <- scales::breaks_extended(n = 5)(c(0, logp_compression$at))
  linear_breaks <- linear_breaks[linear_breaks >= 0 & linear_breaks <= logp_compression$at]
  # Above the break: 1-2-5 values at least a quarter of a decade apart (on the
  # log scale) from the break and from each other.
  candidates <- c(1, 2, 5) * rep(10^(1:4), each = 3)
  candidates <- candidates[candidates > logp_compression$at & candidates <= max_logp * 1.05]
  upper_breaks <- numeric(0)
  last_break <- logp_compression$at
  for (candidate in candidates) {
    if (log10(candidate / last_break) >= 0.25) {
      upper_breaks <- c(upper_breaks, candidate)
      last_break <- candidate
    }
  }
  # A tail too short for those still gets one label, so the jump in the axis
  # numbers shows where the scale changes: the largest finer round value in
  # it, at least a tenth of a decade above the break.
  if (!length(upper_breaks)) {
    fine_values <- c(1, 1.2, 1.5, 2, 2.5, 3, 4, 5, 6, 8) * rep(10^(1:4), each = 10)
    fine_values <- fine_values[fine_values > logp_compression$at & fine_values <= max_logp &
                                 log10(fine_values / logp_compression$at) >= 0.1]
    if (length(fine_values)) upper_breaks <- max(fine_values)
  }
  breaks <- c(linear_breaks, upper_breaks)
  return(list(at = logp_compression$f(breaks), labels = breaks))
}

.signed_sqrt <- function() {
  return(scales::new_transform(
    "signed_sqrt",
    transform = function(value) sign(value) * sqrt(abs(value)),
    inverse = function(value) sign(value) * value^2
  ))
}

# Symmetric breaks for an effect axis. On the square-root scale: the largest
# round value inside the limits, about a quarter of it (half-way up on that
# scale) and zero. On the linear scale: ordinary pretty breaks.
.effect_breaks <- function(limits, scale = c("sqrt", "linear"), log_or = FALSE) {
  scale <- match.arg(scale)
  max_abs <- max(abs(limits))
  inside <- function(breaks) {
    return(sort(unique(breaks[breaks >= -max_abs - 1e-12 & breaks <= max_abs + 1e-12])))
  }
  if (scale == "linear" && !log_or) {
    return(inside(scales::breaks_extended(n = 5)(c(-max_abs, max_abs))))
  }
  if (log_or) {
    top_candidates <- log(c(1.02, 1.05, 1.1, 1.2, 1.5, 2, 3, 5, 10, 20, 50))
    mid_candidates <- top_candidates
  } else {
    top_candidates <- c(1, 2, 3, 4, 5) * rep(10^(-4:3), each = 5)
    mid_candidates <- c(1, 2, 5) * rep(10^(-4:3), each = 3)
  }
  top <- max(c(top_candidates[top_candidates <= max_abs], top_candidates[1]))
  mid <- mid_candidates[which.min(abs(log(mid_candidates /
                                            (top / if (scale == "sqrt") 4 else 2))))]
  if (mid >= top) mid <- NULL
  return(inside(c(-top, -mid, 0, mid, top)))
}

# Tick labels for the effect axis, as plain ASCII text ("-0.1"). They are drawn
# through plotmath (see .as_plotmath), which sets a true minus sign on every
# graphics device, including pdf().
.effect_labels <- function(breaks, log_or = FALSE) {
  values <- if (log_or) exp(breaks) else breaks
  labels <- trimws(formatC(values, format = "fg", digits = 2))
  labels[abs(breaks) < 1e-12] <- if (log_or) "1" else "0"
  return(labels)
}

.as_plotmath <- function(labels) {
  labels[is.na(labels)] <- "''"
  return(parse(text = labels))
}

# The effect axis. "auto": linear, so effects are drawn in proportion, unless
# a few estimates dwarf the rest (more than twice a break set at 3x the median
# lead effect); then the axis breaks there and the outliers go on a log scale
# in the top 25-45% of the track, as on the P-value axis. "sqrt": a smooth
# square-root scale. "linear": no break.
.effect_axis <- function(lead_abs, top, scale = c("auto", "sqrt", "linear"),
                         max_estimate = max(lead_abs)) {
  scale <- match.arg(scale)
  linear <- list(trans = scales::transform_identity(), at = NULL, scale = "linear")
  if (scale == "sqrt") return(list(trans = .signed_sqrt(), at = NULL, scale = "sqrt"))
  if (scale == "linear" || !length(lead_abs)) return(linear)
  break_at <- .round_up_to_nice(3 * stats::median(lead_abs))
  # Break for outlying estimates only; wide intervals alone don't count.
  if (!is.finite(break_at) || max_estimate <= 2 * break_at) return(linear)
  decades <- log10(top / break_at)
  tail_fraction <- min(0.45, max(0.25, 0.35 * decades), (top - break_at) / top)
  height_per_decade <- (break_at / (1 - tail_fraction) - break_at) / decades
  return(list(trans = .broken_log_transform(break_at, height_per_decade), at = break_at,
              scale = "broken"))
}

.round_up_to_nice <- function(value) {
  nice <- c(1, 2, 3, 5) * rep(10^(-5:4), each = 4)
  return(min(nice[nice >= value]))
}

# Linear up to `break_at` (in absolute value), log10 above it; symmetric about zero.
.broken_log_transform <- function(break_at, height_per_decade) {
  return(scales::new_transform(
    "broken_log",
    transform = function(effect) {
      abs_effect <- abs(effect)
      axis_position <- sign(effect) * ifelse(abs_effect <= break_at, abs_effect,
                                             break_at + height_per_decade *
                                               log10(pmax(abs_effect, break_at) / break_at))
      return(axis_position)
    },
    inverse = function(axis_value) {
      abs_axis_value <- abs(axis_value)
      effect_value <- sign(axis_value) *
        ifelse(abs_axis_value <= break_at, abs_axis_value,
               break_at * 10^((abs_axis_value - break_at) / height_per_decade))
      return(effect_value)
    }
  ))
}

# Ticks for the effect axis.
.track_breaks <- function(effect_axis_spec, top, signed, log_or, roomy = FALSE) {
  if (is.null(effect_axis_spec$at)) {
    if (effect_axis_spec$scale == "linear" && !signed && !log_or) {
      breaks <- scales::breaks_extended(n = 4)(c(0, top))
      return(breaks[breaks >= 0 & breaks <= top + 1e-12])
    }
    return(.effect_breaks(c(-top, top), if (effect_axis_spec$scale == "sqrt") "sqrt" else "linear",
                          log_or))
  }
  if (log_or) {
    candidates <- log(c(1.02, 1.05, 1.1, 1.2, 1.5, 2, 3, 5, 10, 20, 50, 100))
    linear_breaks <- utils::tail(candidates[candidates <= effect_axis_spec$at], 2)
  } else {
    candidates <- c(1, 2, 5) * rep(10^(-4:3), each = 3)
    linear_breaks <- scales::breaks_extended(n = 3)(c(0, effect_axis_spec$at))
    linear_breaks <- linear_breaks[linear_breaks > 0 & linear_breaks <= effect_axis_spec$at]
  }
  upper_breaks <- numeric(0)
  last_break <- effect_axis_spec$at
  # The compressed zone is only part of a short track: keep its ticks at least
  # ~half a decade apart.
  for (candidate in candidates[candidates > effect_axis_spec$at & candidates <= top * 1.05]) {
    if (log10(candidate / last_break) >= 0.45) {
      upper_breaks <- c(upper_breaks, candidate)
      last_break <- candidate
    }
  }
  # A compressed zone without a tick can't be read at all: fall back to the
  # largest round value inside it, clear of the break.
  if (!length(upper_breaks)) {
    fine_values <- if (log_or) {
      log(c(1.1, 1.2, 1.3, 1.5, 1.75, 2, 2.5, 3, 4, 5, 7.5, 10, 15, 20, 30, 50, 75, 100))
    } else {
      c(1, 1.5, 2, 2.5, 3, 4, 5, 7) * rep(10^(-4:3), each = 8)
    }
    to_axis <- effect_axis_spec$trans$transform
    clear_of_break <- fine_values[fine_values > effect_axis_spec$at & fine_values <= top &
                                    to_axis(fine_values) - to_axis(effect_axis_spec$at) >=
                                      0.1 * to_axis(top)]
    upper_breaks <- utils::tail(clear_of_break, 1)
  }
  # On a signed track each half is short: drop the tick at the break itself
  # when there is one above it, or the two collide. A full-height (or
  # full-width) panel has room for both, and the break is the tick that says
  # where the scale changes.
  if (signed && !roomy && length(upper_breaks)) {
    linear_breaks <- linear_breaks[abs(linear_breaks - effect_axis_spec$at) > 1e-12]
  }
  breaks <- c(0, linear_breaks, upper_breaks)
  if (signed) breaks <- c(-rev(breaks[breaks > 0]), breaks)
  return(breaks)
}
