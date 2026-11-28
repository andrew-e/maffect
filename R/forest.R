#' Forest plot of the lead variant of each locus
#'
#' @description
#' One row per genome-wide significant locus (found by [find_loci()]): the lead
#' variant's effect with its 95% confidence interval, largest effects at the
#' top.
#'
#' * **Effects are signed**, oriented to the minor allele where an allele
#'   frequency is available (see `effect_allele` in [standardise_sumstats()]).
#'   Odds ratios are drawn on the log scale, so that intervals are symmetric,
#'   and labelled as odds ratios.
#' * **Lead variants are coloured by minor allele frequency**, as in
#'   [manhattan()].
#' * **Rows are labelled** with the nearest gene and the variant ID, or the ID
#'   alone with `annotate = NULL`.
#' * **The effect axis reacts to the data**: linear, unless a few effects dwarf
#'   the rest; then, as on the effect track of [manhattan()], it breaks and puts
#'   the outliers on a log scale. Confidence intervals beyond the axis are
#'   clipped at its edge.
#'
#' Lead-variant effects are not corrected for winner's curse, which inflates
#' rare variants and loci just past the threshold the most.
#'
#' @section Comparing two GWAS:
#' With `compare`, each row is one variant with both GWAS's estimates side by
#' side: the first GWAS above (circles), the second below (diamonds), and
#' alternate variants shaded so that each pair reads as a group.
#'
#' * **Which variants.** Loci are found in each GWAS, and loci of the two within
#'   `window` of each other are merged: each region is represented by the lead
#'   variant of whichever GWAS is more significant there, and that same variant
#'   is looked up in the other GWAS (by ID, or by position when it is the only
#'   variant there).
#' * **Hollow points** are estimates that don't reach `threshold` in their own
#'   GWAS, so a signal found in one GWAS and only nominal in the other stands
#'   out. A variant missing from one GWAS has a single point.
#' * **Alleles.** Effects are compared per the same allele. When both GWAS have
#'   effect and other allele columns (detected, or named with `ea =` and
#'   `oa =`), the second GWAS's effects are aligned to the first's alleles, and
#'   variants whose alleles don't match (a strand flip, or a different variant)
#'   lose the second estimate. Without alleles, both are per the minor allele
#'   of each GWAS (with allele frequencies) or as reported; variants with a
#'   minor allele frequency above 40% in either are listed, since their minor
#'   alleles may differ.
#'
#' @inheritParams find_loci
#' @inheritParams volcano_plot
#' @param max_loci Show at most this many loci (the most significant), still
#'   ordered by effect size. Each row needs about 0.15 inches of figure height
#'   (about 0.25 with `compare`).
#' @param effect_scale How the effect axis reacts to the data: `"auto"` (the
#'   default; linear, breaking for outlying effects) or `"linear"`.
#' @param compare Optional summary statistics of a second GWAS, drawn beside
#'   the first for every locus of either (see "Comparing two GWAS"). Column
#'   names in `...` apply to both; when the files differ, standardise each with
#'   [standardise_sumstats()] first (naming `ea` and `oa` to keep alleles).
#' @param names Names of the two GWAS for the legend, with `compare`. By
#'   default, the expressions passed as `data` and `compare`.
#'
#' @return A ggplot.
#' @export
#' @examples
#' gwas <- simulate_gwas(n_variants = 2e5)
#' forest_plot(gwas)
#'
#' # A second GWAS of the same variants: weaker signals, its own noise.
#' replication <- gwas
#' z <- 0.75 * gwas$BETA / gwas$SE + sqrt(1 - 0.75^2) * rnorm(nrow(gwas))
#' replication$BETA <- z * gwas$SE
#' replication$P <- 2 * pnorm(-abs(z))
#' forest_plot(gwas, compare = replication, max_loci = 20)
forest_plot <- function(data, ..., compare = NULL, names = NULL,
                        build = c("GRCh38", "GRCh37"), threshold = 5e-8,
                        window = 5e5, annotate = "nearest_gene", max_loci = 40,
                        effect_scale = c("auto", "linear"),
                        maf_breaks = c(0.001, 0.01, 0.05), colours = NULL,
                        base_size = 10, point_size = 1) {
  build <- match.arg(build)
  effect_scale <- match.arg(effect_scale)
  if (!is.null(compare)) {
    names <- names %||% c(deparse1(substitute(data)), deparse1(substitute(compare)))
    if (length(names) != 2L) stop("`names` must name the two GWAS.", call. = FALSE)
    return(.forest_compare(data, compare, ..., names = as.character(names), build = build,
                           threshold = threshold, window = window, annotate = annotate,
                           max_loci = max_loci, effect_scale = effect_scale,
                           maf_breaks = maf_breaks, colours = colours,
                           base_size = base_size, point_size = point_size))
  }
  sumstats <- .standardise(data, ..., ids = FALSE)
  if (!isTRUE(attr(sumstats, "has_effect"))) {
    stop("forest_plot() needs effect size and standard error columns; ",
         "name them with `beta =` (or `or =`) and `se =`.", call. = FALSE)
  }
  log_or <- identical(attr(sumstats, "effect_scale"), "log_or")
  allele <- attr(sumstats, "effect_allele")
  has_maf <- isTRUE(attr(sumstats, "has_maf"))
  sig_logp <- -log10(threshold)

  loci <- find_loci(sumstats, threshold = threshold, window = window, annotate = annotate,
                    build = build)
  loci <- loci[is.finite(loci$beta) & is.finite(loci$se), ]
  if (!nrow(loci)) return(.forest_empty(threshold, log_or, allele, base_size))
  if (nrow(loci) > max_loci) {
    message("Showing the ", max_loci, " most significant of ", nrow(loci),
            " loci; set `max_loci` to show more.")
    loci <- loci[seq_len(max_loci), ]   # find_loci() lists them by significance
  }

  # Rows from the largest |beta| (top) down; factor levels run bottom to top.
  loci <- loci[order(abs(loci$beta)), ]
  gene <- if ("gene" %in% names(loci)) loci$gene else rep(NA_character_, nrow(loci))
  row_labels <- .forest_row_labels(gene, loci$snp)
  loci$row <- factor(seq_len(nrow(loci)))
  loci$ci_lower <- loci$beta - 1.96 * loci$se
  loci$ci_upper <- loci$beta + 1.96 * loci$se

  class_palette <- .class_palette(loci, has_maf, maf_breaks, colours, floor_logp = sig_logp)
  loci$class <- class_palette$class

  # Room for every estimate, but one very wide interval doesn't squash the rest
  # (as on manhattan()'s effect track).
  top <- max(min(max(abs(c(loci$ci_lower, loci$ci_upper))), 1.6 * max(abs(loci$beta))), 1e-12)
  effect_axis_spec <- .effect_axis(abs(loci$beta), top, effect_scale,
                                   max_estimate = max(abs(loci$beta)))
  point_scale <- point_size * base_size / 10

  forest <- ggplot2::ggplot(loci, ggplot2::aes(y = .data$row)) +
    .effect_break(effect_axis_spec, top, signed = TRUE, axis = "x") +
    ggplot2::geom_vline(xintercept = 0, colour = .ink$axis, linewidth = 0.4) +
    ggplot2::geom_linerange(ggplot2::aes(xmin = .data$ci_lower, xmax = .data$ci_upper),
                            colour = .ink$muted, linewidth = 0.6) +
    ggplot2::geom_point(ggplot2::aes(x = .data$beta, fill = .data$class), shape = 21,
                        colour = "white", stroke = 0.3 * point_scale, size = 2.4 * point_scale) +
    ggplot2::scale_fill_manual(
      values = class_palette$pal, labels = .maf_legend_labels(names(class_palette$pal)),
      drop = FALSE, name = "Minor allele frequency",
      guide = if (has_maf) {
        ggplot2::guide_legend(override.aes = list(size = 3))
      } else {
        "none"
      }
    ) +
    ggplot2::scale_x_continuous(
      transform = effect_axis_spec$trans, limits = c(-top, top), oob = scales::oob_squish,
      breaks = .track_breaks(effect_axis_spec, top, signed = TRUE, log_or = log_or),
      labels = function(effect_breaks) .as_plotmath(.effect_labels(effect_breaks, log_or)),
      expand = ggplot2::expansion(mult = 0.04)
    ) +
    ggplot2::scale_y_discrete(labels = .as_plotmath(row_labels$left),
                              sec.axis = .forest_id_axis(row_labels)) +
    ggplot2::labs(x = .effect_title(signed = TRUE, log_or, allele), y = NULL) +
    theme_maffect(base_size = base_size) + .legend_on_top(base_size) +
    .forest_label_theme(base_size) +
    ggplot2::theme(
      panel.grid.major.x = ggplot2::element_line(colour = .ink$grid, linewidth = 0.3)
    )
  return(forest)
}

.forest_empty <- function(threshold, log_or, allele, base_size) {
  p_expression <- parse(text = paste("italic(P) <", .p_value_plotmath(threshold)))[[1]]
  message("No loci reach P < ", format(threshold), "; the forest plot is empty.")
  empty_forest <- ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0, y = 0, colour = .ink$muted, family = .font_family(),
                      size = base_size * .text_size$legend / ggplot2::.pt,
                      label = deparse(bquote("No loci reach" ~ .(p_expression))), parse = TRUE) +
    ggplot2::labs(x = .effect_title(signed = TRUE, log_or, allele), y = NULL) +
    theme_maffect(base_size = base_size) +
    ggplot2::theme(axis.text = ggplot2::element_blank(),
                   panel.grid.major.y = ggplot2::element_blank())
  return(empty_forest)
}

# Row labels, as plotmath: the nearest gene on the left, in ink, and its
# variant ID on the right, in muted ink, so the names read first; a variant
# without a gene has its ID on the left. Beside a gene name, chr:pos:ref:alt
# IDs are shortened to chr:pos: the alleles would make them half the width of
# a single-column figure.
.forest_row_labels <- function(gene, snp) {
  return(list(left = ifelse(is.na(gene), .plotmath_string(snp),
                            sprintf("italic(%s)", .plotmath_string(gene))),
              right = ifelse(is.na(gene), "''", .plotmath_string(.short_variant_id(snp)))))
}

# The right-hand axis of variant IDs, when any row has a gene on the left.
.forest_id_axis <- function(row_labels) {
  if (all(row_labels$right == "''")) return(ggplot2::waiver())
  return(ggplot2::dup_axis(name = NULL, labels = .as_plotmath(row_labels$right)))
}

# Row-label styling shared by the forest plots: genes in ink, IDs muted.
.forest_label_theme <- function(base_size) {
  return(ggplot2::theme(
    axis.text.y = ggplot2::element_text(colour = .ink$primary),
    axis.text.y.right = ggplot2::element_text(colour = .ink$muted, hjust = 0,
                                              size = base_size * .text_size$note)
  ))
}

# forest_plot(compare = ): both GWAS's estimates for one variant per region,
# side by side.
.forest_compare <- function(data, compare, ..., names, build, threshold, window, annotate,
                            max_loci, effect_scale, maf_breaks, colours, base_size,
                            point_size) {
  # The two standardised GWAS, first then second.
  sumstats <- list(.standardise(data, ..., ids = FALSE, alleles = TRUE),
                   .standardise(compare, ..., ids = FALSE, alleles = TRUE))
  for (gwas_index in 1:2) {
    if (!isTRUE(attr(sumstats[[gwas_index]], "has_effect"))) {
      stop("forest_plot() needs effect size and standard error columns in both GWAS (",
           names[gwas_index], " has none); name them with `beta =` (or `or =`) and `se =`.",
           call. = FALSE)
    }
  }
  effect_scales <- vapply(sumstats, function(gwas_sumstats) attr(gwas_sumstats, "effect_scale"), "")
  if (effect_scales[1] != effect_scales[2]) {
    stop("One GWAS reports odds ratios and the other betas; they can't share an axis.",
         call. = FALSE)
  }
  log_or <- effect_scales[1] == "log_or"
  # With alleles in both, the second GWAS is aligned to the first: effects are
  # per the first GWAS's (minor, if oriented) allele.
  oriented <- vapply(sumstats, function(gwas_sumstats) attr(gwas_sumstats, "effect_allele"), "")
  aligned <- all(vapply(sumstats, function(gwas_sumstats) "allele" %in% names(gwas_sumstats),
                        logical(1)))
  allele <- if (aligned) oriented[1] else if (all(oriented == "minor")) "minor" else "as_is"
  has_maf <- any(vapply(sumstats, function(gwas_sumstats) isTRUE(attr(gwas_sumstats, "has_maf")),
                        logical(1)))
  sig_logp <- -log10(threshold)

  # One variant per region: loci of the two GWAS are pooled and clumped, so
  # each region is represented by the lead of whichever GWAS is stronger there.
  loci <- lapply(sumstats, function(gwas_sumstats) {
    gwas_loci <- find_loci(gwas_sumstats, threshold = threshold, window = window,
                           annotate = FALSE)
    return(gwas_loci[is.finite(gwas_loci$beta) & is.finite(gwas_loci$se),
                     c("chr", "pos", "snp", "logp")])
  })
  pooled_loci <- rbind(loci[[1]], loci[[2]])
  if (!nrow(pooled_loci)) return(.forest_empty(threshold, log_or, allele, base_size))
  clumps <- .clump_loci(pooled_loci, sig_logp, window)
  region_leads <- pooled_loci[clumps$lead, ]   # most significant first
  if (nrow(region_leads) > max_loci) {
    message("Showing the ", max_loci, " most significant of ", nrow(region_leads),
            " loci; set `max_loci` to show more.")
    region_leads <- region_leads[seq_len(max_loci), ]
  }
  rownames(region_leads) <- NULL
  matched_rows <- lapply(sumstats, function(gwas_sumstats) {
    return(.match_variants(region_leads, gwas_sumstats, unique_pos = TRUE))
  })

  # Both GWAS's estimates, long: one row per variant and GWAS.
  estimates <- do.call(rbind, lapply(1:2, function(gwas_index) {
    variant_rows <- matched_rows[[gwas_index]]
    return(data.frame(group = seq_len(nrow(region_leads)), gwas = names[gwas_index], k = gwas_index,
                      beta = sumstats[[gwas_index]]$beta[variant_rows],
                      se = sumstats[[gwas_index]]$se[variant_rows],
                      logp = sumstats[[gwas_index]]$logp[variant_rows],
                      maf = sumstats[[gwas_index]]$maf[variant_rows],
                      allele = if ("allele" %in% names(sumstats[[gwas_index]]))
                        sumstats[[gwas_index]]$allele[variant_rows] else NA_character_,
                      other = if ("other_allele" %in% names(sumstats[[gwas_index]]))
                        sumstats[[gwas_index]]$other_allele[variant_rows] else NA_character_,
                      stringsAsFactors = FALSE))
  }))
  estimates <- .align_alleles(estimates, region_leads, names)
  estimates <- estimates[is.finite(estimates$beta) & is.finite(estimates$se), ]
  for (gwas_index in 1:2) {
    n_missing <- sum(!seq_len(nrow(region_leads)) %in%
                       estimates$group[estimates$k == gwas_index])
    if (n_missing) {
      message(n_missing, " of ", nrow(region_leads), " variants have no estimate in ",
              names[gwas_index], ".")
    }
  }

  # Groups from the largest |beta| (top) down; the first GWAS above the second.
  largest_effect <- vapply(seq_len(nrow(region_leads)), function(group) {
    return(max(abs(estimates$beta[estimates$group == group]), 0))
  }, 0)
  group_rank <- order(order(largest_effect))   # 1 = smallest, at the bottom
  estimates$y <- group_rank[estimates$group] + ifelse(estimates$k == 1, 0.18, -0.18)
  gene <- if (isTRUE(annotate == "nearest_gene")) {
    nearest_gene(region_leads$chr, region_leads$pos, build = build)$gene
  } else {
    rep(NA_character_, nrow(region_leads))
  }
  row_labels <- lapply(.forest_row_labels(gene, region_leads$snp),
                       function(side_labels) side_labels[order(group_rank)])
  estimates$ci_lower <- estimates$beta - 1.96 * estimates$se
  estimates$ci_upper <- estimates$beta + 1.96 * estimates$se

  class_palette <- .class_palette(estimates, has_maf, maf_breaks, colours, floor_logp = 0)
  estimates$class <- class_palette$class
  estimates$gwas <- factor(estimates$gwas, levels = names)
  strong <- estimates[estimates$logp >= sig_logp, ]
  weak <- estimates[estimates$logp < sig_logp, ]

  top <- max(min(max(abs(c(estimates$ci_lower, estimates$ci_upper))),
                 1.6 * max(abs(estimates$beta))),
             1e-12)
  effect_axis_spec <- .effect_axis(abs(strong$beta), top, effect_scale,
                                   max_estimate = max(abs(estimates$beta)))
  point_scale <- point_size * base_size / 10
  n_variants <- nrow(region_leads)
  bands <- seq_len(n_variants)[seq_len(n_variants) %% 2 == 0]
  shapes <- stats::setNames(c(21, 23), names)
  p_expression <- parse(text = paste("italic(P) >=", .p_value_plotmath(threshold)))[[1]]

  forest <- ggplot2::ggplot(estimates, ggplot2::aes(y = .data$y)) +
    ggplot2::annotate("rect", xmin = -Inf, xmax = Inf, ymin = bands - 0.5, ymax = bands + 0.5,
                      fill = .ink$band, colour = NA) +
    .effect_break(effect_axis_spec, top, signed = TRUE, axis = "x") +
    ggplot2::geom_vline(xintercept = 0, colour = .ink$axis, linewidth = 0.4) +
    ggplot2::geom_linerange(ggplot2::aes(xmin = .data$ci_lower, xmax = .data$ci_upper),
                            colour = .ink$muted, linewidth = 0.6) +
    ggplot2::geom_point(data = weak, ggplot2::aes(x = .data$beta, colour = .data$class,
                                                  shape = .data$gwas),
                        fill = "white", stroke = 0.7 * point_scale, size = 2 * point_scale) +
    ggplot2::geom_point(data = strong, ggplot2::aes(x = .data$beta, fill = .data$class,
                                                    shape = .data$gwas),
                        colour = "white", stroke = 0.3 * point_scale, size = 2.4 * point_scale,
                        show.legend = TRUE) +
    ggplot2::scale_fill_manual(
      values = class_palette$pal, labels = .maf_legend_labels(names(class_palette$pal)),
      drop = FALSE, name = "Minor allele frequency",
      guide = if (has_maf) {
        ggplot2::guide_legend(order = 1, override.aes = list(shape = 21, size = 3))
      } else {
        "none"
      }
    ) +
    ggplot2::scale_colour_manual(values = class_palette$pal, drop = FALSE, guide = "none") +
    ggplot2::scale_shape_manual(
      values = shapes, limits = names, name = NULL,
      guide = ggplot2::guide_legend(
        order = 2, override.aes = list(fill = .ink$secondary, colour = "white", size = 3)
      )
    ) +
    ggplot2::scale_x_continuous(
      transform = effect_axis_spec$trans, limits = c(-top, top), oob = scales::oob_squish,
      breaks = .track_breaks(effect_axis_spec, top, signed = TRUE, log_or = log_or),
      labels = function(effect_breaks) .as_plotmath(.effect_labels(effect_breaks, log_or)),
      expand = ggplot2::expansion(mult = 0.04)
    ) +
    ggplot2::scale_y_continuous(breaks = seq_len(n_variants),
                                labels = .as_plotmath(row_labels$left),
                                limits = c(0.5, n_variants + 0.5),
                                expand = ggplot2::expansion(0),
                                sec.axis = .forest_id_axis(row_labels)) +
    ggplot2::labs(x = .effect_title(signed = TRUE, log_or, allele), y = NULL,
                  caption = bquote("Hollow:" ~ .(p_expression) ~ "in that GWAS")) +
    theme_maffect(base_size = base_size) + .legend_on_top(base_size) +
    .forest_label_theme(base_size) +
    ggplot2::theme(
      panel.grid.major.x = ggplot2::element_line(colour = .ink$grid, linewidth = 0.3),
      panel.grid.major.y = ggplot2::element_blank(),
      # The two legends' keys on one line, though only the first has a title.
      legend.box.just = "bottom"
    )
  return(forest)
}

# Orient the second GWAS's estimates (`estimates$k == 2`) to the first's alleles,
# group by group. Where either lacks alleles, effects stay as standardised,
# and variants common enough for the minor allele to differ are listed.
.align_alleles <- function(estimates, region_leads, names) {
  first <- estimates[estimates$k == 1, ]
  second <- estimates[estimates$k == 2, ]
  both_have_alleles <- !is.na(first$allele) & !is.na(first$other) &
    !is.na(second$allele) & !is.na(second$other)
  same <- both_have_alleles & second$allele == first$allele & second$other == first$other
  swap <- both_have_alleles & second$allele == first$other & second$other == first$allele
  mismatched <- both_have_alleles & !same & !swap & is.finite(second$beta)
  second$beta[swap] <- -second$beta[swap]
  if (any(mismatched)) {
    message("Alleles of ", sum(mismatched), " variant(s) differ between the two GWAS (strand ",
            "flips or different variants), so ", names[2], "'s estimate is left out: ",
            paste(region_leads$snp[mismatched], collapse = ", "), ".")
    second$beta[mismatched] <- NA
  }
  unsure <- !both_have_alleles & is.finite(first$beta) & is.finite(second$beta) &
    pmax(first$maf, second$maf, na.rm = TRUE) > 0.4
  unsure[is.na(unsure)] <- FALSE
  if (any(unsure)) {
    message("Without allele columns in both GWAS, effects are compared per each GWAS's ",
            "minor allele (or as reported); these variants have a minor allele frequency ",
            "above 40%, so their minor alleles may differ: ",
            paste(region_leads$snp[unsure], collapse = ", "), ".")
  }
  estimates[estimates$k == 2, ] <- second
  return(estimates)
}

.short_variant_id <- function(snp) {
  return(sub("^((chr)?[0-9XYMT]+[:_][0-9]+)[:_][^:_]+[:_][^:_]+$", "\\1", snp, ignore.case = TRUE))
}
