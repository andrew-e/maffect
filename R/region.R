#' Regional Manhattan plot, with linkage disequilibrium
#'
#' @description
#' Zooms in on one region of the genome, in the spirit of LocusZoom: every
#' variant's -log10(P) by position, coloured by its linkage disequilibrium
#' (LD) with the lead variant, above an effect track and a gene track. Unlike a
#' classic regional plot it keeps what a [manhattan()] plot adds:
#'
#' * **LD with the lead is the colour**: r² in five bins (`ld_breaks`), from
#'   light (no LD) to dark (r² >= 0.8), fetched from LDlink (see [ld_proxy()])
#'   or taken from a table of your own. Variants with no LD information are
#'   drawn hollow. A variant missing from LDlink is assigned to the lowest bin
#'   only when its allele frequency alone caps its r² with the lead below the
#'   first break.
#' * **Minor allele frequency is the shape** of every variant above the
#'   suggestive line: circle (>= 5%), square (1-5%), triangle (0.1-1%) or
#'   star (< 0.1%), drawn with 'ggstar'; a plus marks an unknown frequency.
#'   Each departs further from the plain circle, so the rarer the variant the
#'   more it stands out. A rare variant always has a low
#'   r² with a common lead, so the shape is what shows that a light point is a
#'   rare signal.
#' * **The effect track shows |beta| of every variant above the suggestive
#'   line**, coloured and shaped the same way. The lead, and the strongest
#'   variant of each other frequency class when its signal is too strong to be
#'   an LD shadow of the lead, are drawn with their 95% confidence interval. A
#'   light point well above the lead's |beta| (dotted line) is a second signal.
#' * **The gene track** shows protein-coding genes (Ensembl), the gene at the
#'   lead variant in dark ink.
#'
#' LD is fetched from LDlink by default, which needs a token in `LDLINK_TOKEN`
#' (see [ld_proxy()]); without one the call stops. Without LD
#' (`use_ld_info = FALSE`, or LDlink unreachable) the plot is a zoomed-in
#' Manhattan plot: hits coloured by frequency class.
#'
#' The region is given by `snp`, `gene`, or `chr`, `start` and `end`; with
#' none of them, it is centred on the most significant variant. The lead is
#' the region's most significant variant unless `snp` names another. `snp` can
#' be combined with `gene`, or with `chr`, `start` and `end`, to keep that
#' region and show LD with a variant of your choice: for a locus with a common
#' and a rare signal that are not in LD, one plot for each signal, over the
#' same region. Every call standardises `data`: for several plots of a large
#' GWAS, standardise it once with [standardise_sumstats()] and pass the result.
#'
#' @inheritParams manhattan
#' @param snp The lead variant, whose r² with every other variant is the
#'   colour, by ID (`"rs7412"`, or the data's own IDs) or position
#'   (`"19:44908822"`). On its own it also sets the region, `flank` base pairs
#'   either side; with `gene`, or `chr`, `start` and `end`, it must lie inside
#'   that region.
#' @param gene A gene symbol: the region is the gene, plus `flank` either side.
#' @param chr,start,end The region by position.
#' @param flank Base pairs either side of `gene`, of `snp` when it sets the
#'   region, or of the most significant variant.
#' @param use_ld_info Colour by LD with the lead? `TRUE` (the default) needs LD
#'   from `ld`; `FALSE` draws without LD, ignoring `ld`.
#' @param ld Where r² with the lead comes from: `"ldlink"` (the default; needs a
#'   token, see [ld_proxy()]), a data frame (`snp` or `chr` + `pos`, and `r2`;
#'   or PLINK `--r2` output with `SNP_A`, `CHR_B`, `BP_B`, `SNP_B`, `R2`, of
#'   which the rows for the lead are used), or the name of a column of `data`.
#' @param pop,token The LDlink reference population and access token.
#' @param ld_breaks Boundaries of the r² bins.
#' @param effect_scale How the effect axis reacts to the data, as in
#'   [manhattan()].
#' @param maf_breaks Boundaries of the minor allele frequency classes (at most
#'   four classes).
#' @param genes `TRUE` for the bundled gene table of `build`, a data frame of
#'   your own (`chr`, `start`, `end`, `gene`, optionally `strand`), or `FALSE`
#'   for no gene track.
#' @param max_gene_rows At most this many rows of genes; genes that don't fit
#'   are counted at the right.
#'
#' @return A patchwork object.
#' @export
#' @examples
#' gwas <- simulate_gwas(n_variants = 2e5)
#' # LD as simulated, for the locus at HMGCR:
#' causal <- attr(gwas, "causal")
#' hmgcr <- causal[causal$gene == "HMGCR", ]
#' region_plot(gwas, snp = paste0(hmgcr$chr, ":", hmgcr$pos), ld = attr(gwas, "ld"))
#' # LDLR has a common and a rare signal: LD with the common one, over the gene
#' # (without `snp`, LD is with the most significant variant of the region):
#' ldlr <- causal[causal$gene == "LDLR" & causal$maf >= 0.05, ]
#' region_plot(gwas, gene = "LDLR", snp = paste0(ldlr$chr, ":", ldlr$pos),
#'             ld = attr(gwas, "ld"))
#' \donttest{
#' # LD from LDlink (needs LDLINK_TOKEN):
#' if (nzchar(Sys.getenv("LDLINK_TOKEN"))) region_plot(gwas, gene = "HMGCR")
#' }
#' # No LD:
#' region_plot(gwas, gene = "HMGCR", use_ld_info = FALSE)
region_plot <- function(data, ..., snp = NULL, gene = NULL, chr = NULL, start = NULL,
                        end = NULL, flank = 2.5e5, build = c("GRCh38", "GRCh37"),
                        use_ld_info = TRUE, ld = "ldlink", pop = "EUR",
                        token = Sys.getenv("LDLINK_TOKEN"),
                        threshold = 5e-8, suggestive = 1e-5,
                        ld_breaks = c(0.2, 0.4, 0.6, 0.8),
                        effect_scale = c("auto", "sqrt", "linear"),
                        maf_breaks = c(0.001, 0.01, 0.05), genes = TRUE, max_gene_rows = 6,
                        base_size = 10, point_size = 1) {
  build <- match.arg(build)
  effect_scale <- match.arg(effect_scale)
  if (!is.null(gene) && (!is.null(chr) || !is.null(start) || !is.null(end))) {
    stop("Give the region as `gene`, or as `chr`, `start` and `end`, not both.", call. = FALSE)
  }
  if (use_ld_info && identical(ld, "ldlink") && !nzchar(token)) {
    stop("LDLINK_TOKEN is not set. If you want LD information, get a token here: ",
         "https://ldlink.nih.gov/apiaccess and add LDLINK_TOKEN=<token> to your .Renviron; ",
         "else set `use_ld_info = FALSE` to continue without.", call. = FALSE)
  }
  ld_col <- if (use_ld_info && is.character(ld) && length(ld) == 1L && ld != "ldlink") ld
  sumstats <- .standardise(data, ..., keep = ld_col, ids = FALSE)
  sig_logp <- -log10(threshold)
  if (!is.null(suggestive) && suggestive <= threshold) {
    stop("`suggestive` must be a larger P-value than `threshold`.", call. = FALSE)
  }
  suggestive_logp <- if (!is.null(suggestive)) -log10(suggestive)
  floor_logp <- suggestive_logp %||% sig_logp
  gene_table <- if (is.data.frame(genes)) genes

  region <- .region_window(sumstats, snp, gene, chr, start, end, flank, build, gene_table)
  region_rows <- which(sumstats$chr == region$chr & sumstats$pos >= region$start &
                         sumstats$pos <= region$end)
  if (!length(region_rows)) {
    stop("No variants in ", region$chr, ":", region$start, "-", region$end, ".", call. = FALSE)
  }
  region_variants <- sumstats[region_rows, ]
  lead_row <- if (!is.null(region$lead)) match(region$lead, region_rows) else
    which.max(region_variants$logp)
  lead_id <- .variant_id(region_variants, lead_row)
  has_maf <- isTRUE(attr(sumstats, "has_maf"))

  # LD with the lead, binned; NULL without LD.
  r2 <- if (use_ld_info) {
    .region_ld(ld, ld_col, region_variants, lead_row, lead_id, region, build, pop, token)
  }
  ld_class <- if (!is.null(r2)) {
    .ld_classes(r2, region_variants$maf, region_variants$maf[lead_row], ld_breaks, has_maf)
  }
  if (!is.null(ld_class) && has_maf && isTRUE(region_variants$maf[lead_row] < 0.01)) {
    message("The lead variant is rare (MAF ", signif(100 * region_variants$maf[lead_row], 2),
            "%): r\u00b2 from 1000 Genomes is unreliable at that frequency.")
  }

  region_variants$class <- if (has_maf) .maf_classes(region_variants$maf, maf_breaks) else
    factor(rep("all", nrow(region_variants)))
  if (anyNA(region_variants$class)) {
    region_variants$class <- factor(region_variants$class,
                                    levels = c(levels(region_variants$class), "Unknown"))
    region_variants$class[is.na(region_variants$class)] <- "Unknown"
  }
  region_variants$y_logp <- region_variants$logp
  region_variants$hit <- region_variants$logp >= floor_logp
  region_variants$lead <- seq_len(nrow(region_variants)) == lead_row
  point_scale <- point_size * base_size / 10

  has_effect <- isTRUE(attr(sumstats, "has_effect")) && is.finite(region_variants$beta[lead_row]) &&
    is.finite(region_variants$se[lead_row])
  main_panel <- .region_main(region_variants, ld_class, region, sig_logp, suggestive_logp,
                             floor_logp, lead_id, has_maf, maf_breaks, base_size, point_scale,
                             floor_gap = if (has_effect) 0.03 else 0)
  if (!has_effect) {
    message("No effect size and standard error for the lead variant; ",
            "drawing without the effect track.")
  }
  track_panel <- if (has_effect) {
    .region_track(region_variants, ld_class, region, r2, effect_scale,
                  log_or = identical(attr(sumstats, "effect_scale"), "log_or"),
                  allele = attr(sumstats, "effect_allele"), has_maf, maf_breaks, base_size,
                  point_scale)
  }
  gene_panel <- if (!isFALSE(genes)) {
    .region_genes(region, region_variants$pos[lead_row], build, gene_table, max_gene_rows,
                  base_size)
  }
  panels <- Filter(Negate(is.null), list(main_panel, track_panel, gene_panel$plot))
  heights <- c(1, if (!is.null(track_panel)) 0.35, gene_panel$height)
  # Only the bottom panel carries the position axis; a bold ground line and a
  # little air separate the -log10(P) panel from the effect track.
  for (panel_index in seq_along(panels)) {
    is_last <- panel_index == length(panels)
    top_margin <- if (panel_index == 1) {
      6
    } else if (panel_index == 2 && !is.null(track_panel)) {
      8
    } else {
      2
    }
    panels[[panel_index]] <- panels[[panel_index]] + .region_x_scale(region, axis = is_last) +
      (if (panel_index == 1 && !is.null(track_panel)) .ground_rule()) +
      ggplot2::theme(plot.margin = ggplot2::margin(top_margin, 10, if (is_last) 4 else 0, 6))
  }
  # Titles added with plot_annotation() take the theme's (large, centred) style.
  region_panel <- patchwork::wrap_plots(panels, ncol = 1, heights = heights) +
    patchwork::plot_annotation(theme = theme_maffect(base_size = base_size))
  return(region_panel)
}

# The region, and its lead variant (a row of `sumstats`) when `snp` names it or
# the region is centred on the most significant variant. With `gene` or a
# range, `snp` keeps that region and must lie inside it; without a lead here,
# region_plot() takes the region's most significant variant.
.region_window <- function(sumstats, snp, gene, chr, start, end, flank, build, gene_table) {
  lead_row <- NULL
  if (!is.null(snp)) {
    snp <- as.character(snp)
    parts <- regmatches(snp, regexec("^(chr)?([0-9]{1,2}|X|Y|XY|MT)[:_]([0-9]+)$", snp,
                                     ignore.case = TRUE))[[1]]
    lead_row <- if (length(parts)) {
      at_position <- which(sumstats$chr == .normalise_chr(parts[3]) &
                             sumstats$pos == as.numeric(parts[4]))
      at_position[which.max(sumstats$logp[at_position])]
    } else if ("snp" %in% names(attr(sumstats, "columns"))) {
      match(snp, sumstats$snp)
    }
    if (!length(lead_row) || is.na(lead_row)) {
      stop("Variant ", snp, " is not in the data.", call. = FALSE)
    }
  }
  region <- NULL
  if (!is.null(gene)) {
    genes <- gene_table %||% .gene_table(build)
    genes <- genes[toupper(genes$gene) == toupper(gene), , drop = FALSE]
    if (!nrow(genes)) stop("Gene ", gene, " is not in the ", build, " gene table.", call. = FALSE)
    region <- list(chr = .normalise_chr(genes$chr[1]), start = genes$start[1] - flank,
                   end = genes$end[1] + flank)
  } else if (!is.null(chr) || !is.null(start) || !is.null(end)) {
    if (is.null(chr) || is.null(start) || is.null(end) || start >= end) {
      stop("Give `chr`, `start` and `end` together, with `start` < `end`.", call. = FALSE)
    }
    region <- list(chr = .normalise_chr(chr), start = start, end = end)
  }
  if (is.null(region)) {
    lead_row <- lead_row %||% which.max(sumstats$logp)
    return(list(chr = sumstats$chr[lead_row], start = sumstats$pos[lead_row] - flank,
                end = sumstats$pos[lead_row] + flank, lead = lead_row))
  }
  if (!is.null(lead_row) && (sumstats$chr[lead_row] != region$chr ||
                               sumstats$pos[lead_row] < region$start ||
                               sumstats$pos[lead_row] > region$end)) {
    position <- function(x) format(x, scientific = FALSE, trim = TRUE)
    stop("Variant ", snp, " (", sumstats$chr[lead_row], ":", position(sumstats$pos[lead_row]),
         ") is outside the region ", region$chr, ":", position(region$start), "-",
         position(region$end), ".", call. = FALSE)
  }
  region$lead <- lead_row
  return(region)
}

# r² of every variant of the region `region_variants` with its lead (row
# `lead_row`), or NULL.
.region_ld <- function(ld, ld_col, region_variants, lead_row, lead_id, region, build, pop, token) {
  if (!is.null(ld_col)) {
    r2 <- as.numeric(region_variants[[ld_col]])
    r2[lead_row] <- 1
    return(r2)
  }
  ld_source <- "your table"
  by_id <- FALSE
  if (is.data.frame(ld)) {
    ld_table <- .ld_table(ld, lead_id, region_variants$chr[lead_row], region_variants$pos[lead_row])
    if (is.null(ld_table)) return(NULL)
  } else if (identical(ld, "ldlink")) {
    by_id <- grepl("^rs[0-9]+$", lead_id, ignore.case = TRUE)
    query_variant <- if (by_id) lead_id else
      paste0(region_variants$chr[lead_row], ":", region_variants$pos[lead_row])
    window <- min(1e6, max(region_variants$pos[lead_row] - region$start,
                           region$end - region_variants$pos[lead_row]))
    ld_table <- tryCatch(ld_proxy(query_variant, pop = pop, build = build, window = window,
                                  token = token),
                         error = function(e) {
                           message(conditionMessage(e), " Drawing without LD.")
                           return(NULL)
                         })
    if (is.null(ld_table)) return(NULL)
    ld_source <- paste0("LDlink, ", paste(pop, collapse = "+"))
    # The query's own row says where LDlink thinks the lead is: a different
    # position means the builds differ, and positions can't be trusted.
    query_row <- ld_table[which(ld_table$distance == 0 &
                                  tolower(ld_table$snp) == tolower(lead_id))[1], ]
    if (by_id && nrow(query_row) && !is.na(query_row$pos) &&
          query_row$pos != region_variants$pos[lead_row]) {
      warning("LDlink places ", lead_id, " at ", query_row$chr, ":", query_row$pos, ", not ",
              region_variants$chr[lead_row], ":", region_variants$pos[lead_row],
              " as in the data: is `build` right? Matching LD by rsID only.",
              call. = FALSE)
      ld_table$chr <- NULL
      ld_table$pos <- NULL
    }
  } else {
    stop("`ld` must be \"ldlink\", a data frame or a column name; ",
         "for no LD, set `use_ld_info = FALSE`.", call. = FALSE)
  }
  variant_row <- .match_variants(ld_table, region_variants, unique_pos = TRUE)
  matched <- !is.na(variant_row)
  if (!any(matched)) {
    message("None of the LD (", ld_source, ") matches a variant in the region; drawing without LD.")
    return(NULL)
  }
  if (identical(ld, "ldlink") && !by_id && sum(matched) < 0.1 * nrow(ld_table)) {
    warning("Only ", sum(matched), " of ", nrow(ld_table), " LDlink variants are at positions in ",
            "the data: is `build` right?", call. = FALSE)
  }
  r2 <- rep(NA_real_, nrow(region_variants))
  r2[variant_row[matched]] <- ld_table$r2[matched]
  r2[lead_row] <- 1
  message("LD with ", lead_id, " (", ld_source, "): r\u00b2 for ", sum(!is.na(r2)), " of ",
          nrow(region_variants), " variants in the region.")
  return(r2)
}

# A table of LD in standard columns (snp, chr, pos, r2), from one with columns
# named loosely or from PLINK --r2 output (rows for the lead only).
.ld_table <- function(ld, lead_id, lead_chr, lead_pos) {
  lower_names <- tolower(names(ld))
  find_column <- function(...) {
    column_index <- match(c(...), lower_names)
    column_index <- column_index[!is.na(column_index)]
    return(if (length(column_index)) ld[[column_index[1]]])
  }
  if (!is.null(find_column("snp_a"))) {
    is_lead_row <- as.character(find_column("snp_a")) %in% lead_id
    if (!is.null(find_column("bp_a")) && !is.null(find_column("chr_a"))) {
      is_lead_row <- is_lead_row | (.normalise_chr(find_column("chr_a")) == lead_chr &
                                      as.numeric(find_column("bp_a")) == lead_pos)
    }
    is_lead_row[is.na(is_lead_row)] <- FALSE
    if (!any(is_lead_row)) {
      message("The LD table has no rows for ", lead_id, ", so no LD.")
      return(NULL)
    }
    out <- list(snp = find_column("snp_b")[is_lead_row], chr = find_column("chr_b")[is_lead_row],
                pos = find_column("bp_b")[is_lead_row], r2 = find_column("r2")[is_lead_row])
  } else {
    out <- list(snp = find_column("snp", "rsid", "id", "variant"),
                chr = find_column("chr", "chrom", "chromosome"),
                pos = find_column("pos", "bp", "position"),
                r2 = find_column("r2", "rsq", "r_squared", "r.squared"))
  }
  if (is.null(out$r2)) stop("An LD table needs an `r2` column.", call. = FALSE)
  if (is.null(out$snp) && (is.null(out$chr) || is.null(out$pos))) {
    stop("An LD table needs a `snp` column, or `chr` and `pos` columns.", call. = FALSE)
  }
  out <- as.data.frame(Filter(Negate(is.null), out), stringsAsFactors = FALSE)
  out$r2 <- as.numeric(out$r2)
  return(out)
}

# r² bins: the lowest also takes variants whose allele frequencies alone cap
# their r² with the lead below the first break; other variants with no r² are
# "No LD data" (drawn hollow).
.ld_classes <- function(r2, maf, lead_maf, breaks, has_maf) {
  n_breaks <- length(breaks)
  format_break <- function(value) format(value, drop0trailing = TRUE, trim = TRUE)
  labels <- c(paste0("< ", format_break(breaks[1])),
              paste0(format_break(breaks[-n_breaks]), "-", format_break(breaks[-1])),
              paste0(">= ", format_break(breaks[n_breaks])))
  classes <- cut(r2, c(-Inf, breaks, Inf), labels = labels, right = FALSE)
  if (has_maf && is.finite(lead_maf)) {
    capped <- is.na(r2) & is.finite(maf) & .max_ld_r(maf, lead_maf)^2 < breaks[1]
    classes[capped] <- labels[1]
  }
  classes <- factor(classes, levels = c(labels, "No LD data"))
  classes[is.na(classes)] <- "No LD data"
  return(classes)
}

# Colours for the r² bins, light (no LD) to dark: one hue (violet) with
# lightness falling monotonically, so the order reads under any colour vision.
# Violet is the hue the frequency-class colours don't use: with normal colour
# vision every bin is at least delta-E 13 from all of them, so a colour in a
# regional plot is never mistaken for a frequency class in another plot. (No
# five-step ramp can avoid all four under every colour-vision deficiency.)
.ld_colours <- function(n_colours = 5) {
  ramp <- c("#c1a8f0", "#9974d4", "#7044ac", "#471d77", "#1e043a")
  if (n_colours == length(ramp)) return(ramp)
  return(scales::pal_gradient_n(ramp)(seq(0, 1, length.out = n_colours)))
}

# Shapes (ggstar) for the minor allele frequency classes, most common first:
# circle, square, triangle, star. Each departs further from the plain circle
# of a common variant, so neighbouring classes look alike and the rarest
# stand out most; unknown frequency is a plus, unlike any of them.
.maf_shapes <- function(levels) {
  shapes <- c(15, 13, 11, 1)   # ggstar: circle, square, regular triangle, pentagram
  out <- stats::setNames(rep(15, length(levels)), levels)
  known <- setdiff(levels, "Unknown")
  if (length(known) > length(shapes)) {
    stop("A regional plot shows at most four frequency classes (`maf_breaks` of length 3).",
         call. = FALSE)
  }
  out[known] <- shapes[seq_along(known)]
  if ("Unknown" %in% levels) out["Unknown"] <- 29   # ggstar: plus filled
  return(out)
}

# Size multipliers that make the shapes look equally large: at the same size
# a triangle or a star reads smaller than a circle, a square larger.
.shape_size <- function(shape) {
  return(c(`15` = 1, `13` = 0.92, `11` = 1.25, `1` = 1.15, `29` = 1.05)[as.character(shape)])
}

# Fill (r² bin) and shape (frequency class) scales shared by both panels.
.region_scales <- function(ld_class, region_variants, legend, point_scale = 1) {
  ld_levels <- levels(ld_class)
  fills <- stats::setNames(c(.ld_colours(length(ld_levels) - 1L), "white"), ld_levels)
  shapes <- .maf_shapes(levels(region_variants$class))
  present <- levels(region_variants$class)[levels(region_variants$class) %in%
                                             region_variants$class[region_variants$hit |
                                                                     region_variants$lead]]
  return(list(
    ggplot2::scale_fill_manual(
      values = fills, limits = ld_levels, drop = FALSE, labels = .maf_legend_labels(ld_levels),
      # Just r²: the lead is labelled, and a one-row legend then fits a
      # single-column figure.
      name = quote(italic(r)^2),
      guide = if (legend) {
        ggplot2::guide_legend(order = 1, nrow = 1, override.aes = list(
          shape = 21, starshape = 15, size = 3 * point_scale, starstroke = 0.3,
          colour = c(rep(.ink$secondary, length(ld_levels) - 1L), .ink$muted)
        ))
      } else {
        "none"
      }
    ),
    ggstar::scale_starshape_manual(
      values = shapes, limits = present,
      labels = .maf_legend_labels(present), name = "Minor allele frequency",
      # Shapes need a key only where they differ from the plain circle of a
      # common variant: a key with that circle alone says nothing.
      guide = if (legend && length(present) &&
                    !identical(present, levels(region_variants$class)[1])) {
        ggplot2::guide_legend(order = 2, override.aes = list(
          fill = "white", colour = .ink$secondary, starstroke = 0.5,
          size = 2.8 * point_scale * .shape_size(shapes[present])
        ))
      } else {
        "none"
      }
    )
  ))
}

.region_x_scale <- function(region, axis) {
  return(list(
    ggplot2::scale_x_continuous(limits = c(region$start, region$end),
                                expand = ggplot2::expansion(0),
                                labels = function(breaks) format(breaks / 1e6, trim = TRUE)),
    ggplot2::labs(x = if (axis) paste0("Position on chromosome ", region$chr, " (Mb)")),
    if (!axis) ggplot2::theme(axis.text.x = ggplot2::element_blank())
  ))
}

# Variants drawn in LD colours: the background as small circles, hits in their
# frequency-class shape with a dark edge (hollow where there is no LD data),
# rarest last, and the lead large with a black edge.
.ld_points <- function(region_variants, ld_class, y_values, point_scale) {
  region_variants$y <- y_values
  region_variants$ld <- ld_class
  region_variants$edge <- ifelse(region_variants$ld == "No LD data", .ink$muted, .ink$secondary)
  background <- region_variants[!region_variants$hit & !region_variants$lead, ]
  hits <- region_variants[region_variants$hit & !region_variants$lead, ]
  hits <- hits[order(ifelse(hits$class %in% "Unknown", 0L, as.integer(hits$class))), ]
  lead <- region_variants[region_variants$lead, ]
  shapes <- .maf_shapes(levels(region_variants$class))
  return(list(
    ggplot2::geom_point(data = background,
                        ggplot2::aes(x = .data$pos, y = .data$y, fill = .data$ld),
                        shape = 21,
                        colour = ifelse(background$ld == "No LD data", .ink$muted, "transparent"),
                        stroke = 0.25 * point_scale, size = 0.9 * point_scale),
    ggstar::geom_star(data = hits, ggplot2::aes(x = .data$pos, y = .data$y, fill = .data$ld,
                                                starshape = .data$class),
                      colour = hits$edge, starstroke = 0.3 * point_scale,
                      size = 2 * point_scale * .shape_size(shapes[as.character(hits$class)])),
    # show.legend = TRUE: ggplot2 (>= 3.5) draws a key for an r² bin with no
    # variants in the region only from a layer that asks for one explicitly.
    ggstar::geom_star(data = lead, ggplot2::aes(x = .data$pos, y = .data$y, fill = .data$ld,
                                                starshape = .data$class),
                      colour = .ink$primary, starstroke = 0.6 * point_scale, show.legend = TRUE,
                      size = 3.6 * point_scale * .shape_size(shapes[as.character(lead$class)]))
  ))
}

# Variants drawn without LD, as in manhattan(): a grey floor and hits in
# their frequency-class colour (solid, or rings for suggestive peaks).
.maf_points <- function(region_variants, y_values, sig_logp, suggestive_logp, floor_logp, has_maf,
                        maf_breaks, point_scale, legend) {
  region_variants$y <- y_values
  region_variants$x <- region_variants$pos
  class_palette <- .class_palette(region_variants, has_maf, maf_breaks, NULL, floor_logp)
  region_variants$class <- class_palette$class
  colour_spec <- .colour_spec(region_variants, has_maf, "binned", class_palette$pal, NULL,
                              floor_logp)
  region_variants$col <- colour_spec$values
  region_variants$stack <- colour_spec$stack
  hits <- region_variants[region_variants$hit, ]
  hits$tier <- factor(ifelse(hits$logp >= sig_logp, "gws", "suggestive"),
                      levels = c("gws", "suggestive"))
  return(list(
    ggplot2::geom_point(data = region_variants[!region_variants$hit, ],
                        ggplot2::aes(x = .data$x, y = .data$y),
                        colour = .ink$noise, size = 0.6 * point_scale, stroke = 0),
    .hit_layers(hits, colour_spec, legend = legend && has_maf, sig_logp, suggestive_logp,
                point_scale)
  ))
}

.region_main <- function(region_variants, ld_class, region, sig_logp, suggestive_logp, floor_logp,
                         lead_id, has_maf, maf_breaks, base_size, point_scale, floor_gap = 0) {
  max_logp <- max(region_variants$logp)
  logp_compression <- .logp_compressor(max_logp, sig_logp)
  y_values <- logp_compression$f(region_variants$logp)
  y_max <- max(logp_compression$f(max_logp) * 1.12, sig_logp * 1.05)
  main_plot <- ggplot2::ggplot()
  if (!is.null(logp_compression$at)) {
    main_plot <- main_plot + .axis_break(logp_compression$at, y_max)
  }
  main_plot <- main_plot + .threshold_lines(sig_logp, suggestive_logp) +
    if (is.null(ld_class)) {
      .maf_points(region_variants, y_values, sig_logp, suggestive_logp, floor_logp, has_maf,
                  maf_breaks, point_scale, legend = TRUE)
    } else {
      c(.ld_points(region_variants, ld_class, y_values, point_scale),
        .region_scales(ld_class, region_variants, legend = TRUE, point_scale = point_scale))
    }
  lead_row <- which(region_variants$lead)
  lead_label <- data.frame(x = region_variants$pos[lead_row], y = y_values[lead_row],
                           label = lead_id, fontface = "bold", colour = .ink$primary)
  nearby_points <- data.frame(x = region_variants$pos[region_variants$hit],
                              y = y_values[region_variants$hit])
  main_plot <- main_plot +
    .repel_labels(lead_label, nearby_points, base_size, nudge_y = 0.06 * y_max) +
    .logp_axis(logp_compression, max_logp, y_max, sig_logp, suggestive_logp, below = floor_gap) +
    ggplot2::labs(y = expression(-log[10](italic(P)))) +
    theme_maffect(base_size = base_size) +
    ggplot2::theme(
      panel.grid.major.x = ggplot2::element_line(colour = .ink$grid, linewidth = 0.3),
      axis.text.y.right = ggplot2::element_text(colour = .ink$muted,
                                                size = base_size * .text_size$note,
                                                hjust = 0),
      legend.box = "vertical", legend.box.just = "left"
    )
  return(main_plot)
}

# The effect track: |beta| of every hit. The lead, and the strongest variant
# of each other frequency class when it is too significant to be an LD shadow
# of the lead (its |z| beyond r * |z_lead| + 2, with r measured where known
# and otherwise the most that allele frequencies allow), get their 95% CI.
.region_track <- function(region_variants, ld_class, region, r2, scale, log_or, allele, has_maf,
                          maf_breaks, base_size, point_scale) {
  region_variants$y <- abs(region_variants$beta)
  region_variants$ci_lower <- pmax(region_variants$y - 1.96 * region_variants$se, 0)
  region_variants$ci_upper <- region_variants$y + 1.96 * region_variants$se
  is_shown <- (region_variants$hit | region_variants$lead) & is.finite(region_variants$y) &
    is.finite(region_variants$se)
  lead_row <- which(region_variants$lead)
  ci_rows <- lead_row
  z_score <- .z_from_logp(region_variants$logp)
  for (class_level in setdiff(levels(region_variants$class),
                              c(as.character(region_variants$class[lead_row]), "Unknown"))) {
    candidate <- which(is_shown & region_variants$class == class_level)
    if (!length(candidate)) next
    candidate <- candidate[which.max(region_variants$logp[candidate])]
    bound <- if (!is.null(r2) && is.finite(r2[candidate])) sqrt(r2[candidate]) else
      .max_ld_r(region_variants$maf[candidate], region_variants$maf[lead_row])
    if (isTRUE(z_score[candidate] > bound * z_score[lead_row] + 2)) ci_rows <- c(ci_rows, candidate)
  }
  shown <- region_variants[is_shown, ]
  ci_variants <- region_variants[ci_rows, ]
  y_top <- max(min(max(ci_variants$ci_upper), 1.6 * max(shown$y)), shown$y)
  effect_axis_spec <- .effect_axis(region_variants$y[lead_row], y_top, scale,
                                   max_estimate = max(shown$y))
  breaks <- .track_breaks(effect_axis_spec, y_top, signed = FALSE, log_or = log_or)
  track_plot <- ggplot2::ggplot() +
    .effect_break(effect_axis_spec, y_top, signed = FALSE, axis = "y") +
    ggplot2::geom_hline(yintercept = 0, colour = .ink$axis, linewidth = 0.4) +
    ggplot2::geom_hline(yintercept = region_variants$y[lead_row], colour = .ink$muted,
                        linewidth = 0.3, linetype = "13") +
    ggplot2::geom_segment(data = ci_variants, ggplot2::aes(x = .data$pos, xend = .data$pos, y = 0,
                                                           yend = .data$y),
                          colour = "#cfcec7", linewidth = 0.35) +
    ggplot2::geom_segment(data = ci_variants,
                          ggplot2::aes(x = .data$pos, xend = .data$pos,
                                       y = .data$ci_lower, yend = .data$ci_upper),
                          colour = .ink$secondary, linewidth = 0.8, alpha = 0.45, lineend = "round")
  track_plot <- track_plot + if (is.null(ld_class)) {
    shown$x <- shown$pos
    class_palette <- .class_palette(shown, has_maf, maf_breaks, NULL, -Inf)
    shown$class <- class_palette$class
    colour_spec <- .colour_spec(shown, has_maf, "binned", class_palette$pal, NULL, -Inf)
    list(ggplot2::geom_point(data = shown[order(colour_spec$stack), ],
                             ggplot2::aes(x = .data$pos, y = .data$y, fill = .data$class),
                             shape = 21, colour = "white", stroke = 0.3 * point_scale,
                             size = ifelse(shown$lead[order(colour_spec$stack)], 3.2, 2) *
                               point_scale),
         colour_spec$fill(legend = FALSE))
  } else {
    c(.ld_points(region_variants[is_shown, ], ld_class[is_shown], region_variants$y[is_shown],
                 point_scale),
      .region_scales(ld_class, region_variants, legend = FALSE))
  }
  track_plot <- track_plot +
    ggplot2::scale_y_continuous(
      transform = effect_axis_spec$trans, limits = c(0, y_top), oob = scales::oob_squish,
      breaks = breaks,
      labels = function(break_values) .as_plotmath(.effect_labels(break_values, log_or)),
      expand = ggplot2::expansion(mult = c(0.06, 0.08))
    ) +
    ggplot2::labs(y = .effect_title(signed = FALSE, log_or, allele)) +
    theme_maffect(base_size = base_size) +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())
  return(track_plot)
}

# The gene track, and its height relative to the association panel.
.region_genes <- function(region, lead_pos, build, gene_table, max_rows, base_size) {
  genes <- .genes_in_window(region$chr, region$start, region$end, build, gene_table)
  genes <- .pack_genes(genes, region$start, region$end, lead_pos, base_size, max_rows)
  shown <- genes[!is.na(genes$row), ]
  n_rows <- max(c(1, shown$row))
  shown$arrow_start <- pmax(ifelse(shown$strand == "-", shown$end, shown$start), region$start)
  shown$arrow_end <- pmin(ifelse(shown$strand == "-", shown$start, shown$end), region$end)
  shown$arrow_start <- pmin(shown$arrow_start, region$end)
  shown$arrow_end <- pmax(shown$arrow_end, region$start)
  at_lead <- shown$start <= lead_pos & shown$end >= lead_pos
  ink <- ifelse(at_lead, .ink$primary, .ink$secondary)
  gene_plot <- ggplot2::ggplot() +
    ggplot2::geom_segment(data = shown,
                          ggplot2::aes(x = .data$arrow_start, xend = .data$arrow_end,
                                       y = -.data$row, yend = -.data$row),
                          colour = ink, linewidth = 0.6,
                          arrow = ggplot2::arrow(length = ggplot2::unit(0.05, "inches"),
                                                 type = "closed")) +
    # In a figure narrower than the 7 in the spacing was estimated for, a name
    # that would overlap one drawn before it is left out (names are drawn
    # nearest the lead first, so the lead's gene always keeps its name).
    ggplot2::geom_text(data = shown, ggplot2::aes(x = .data$label_x, y = -.data$row - 0.42,
                                                  label = .data$gene, hjust = .data$hjust),
                       colour = ink, fontface = "italic", check_overlap = TRUE,
                       family = .font_family(),
                       size = base_size * .text_size$note / ggplot2::.pt)
  if (!nrow(genes)) {
    gene_plot <- gene_plot +
      ggplot2::annotate("text", x = (region$start + region$end) / 2, y = -1, colour = .ink$muted,
                        label = "No protein-coding genes", family = .font_family(),
                        size = base_size * .text_size$note / ggplot2::.pt)
  }
  n_hidden <- sum(is.na(genes$row))
  if (n_hidden) {
    gene_plot <- gene_plot +
      ggplot2::annotate("text", x = region$end, y = -n_rows - 0.42, hjust = 1, vjust = 0.5,
                        colour = .ink$muted, label = paste0("+", n_hidden, " genes"),
                        family = .font_family(), size = base_size * .text_size$note / ggplot2::.pt)
  }
  gene_plot <- gene_plot +
    ggplot2::scale_y_continuous(limits = c(-n_rows - 0.75, -0.6), expand = ggplot2::expansion(0)) +
    # In a narrow figure, a name near an edge may run into the margin.
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(y = NULL) +
    theme_maffect(base_size = base_size) +
    ggplot2::theme(axis.text.y = ggplot2::element_blank(),
                   panel.grid.major.y = ggplot2::element_blank())
  return(list(plot = gene_plot, height = 0.05 + 0.07 * n_rows))
}
