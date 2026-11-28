# The artefact check: variants whose reported effects disagree with their own
# case and control allele frequencies.

#' Variants whose effects disagree with their own allele frequencies
#'
#' @description
#' For a binary trait whose summary statistics report the allele frequency
#' among cases and among controls (FinnGen's `af_alt_cases`/`af_alt_controls`,
#' SAIGE's `AF_case`/`AF_ctrl`), the two frequencies imply a crude odds ratio,
#' and a genuine association should roughly agree with the reported estimate:
#' covariate adjustment moves an odds ratio somewhat, but not by an order of
#' magnitude. `find_artifacts()` screens the lead variant of every
#' genome-wide significant locus and returns the comparison for each.
#'
#' A lead is `flagged` when the reported odds ratio and the crude one differ by
#' at least `ratio`-fold and the reported effect (on the log scale) differs
#' from the crude one by at least `z` standard errors, so that a large but
#' noisy disagreement is not flagged. The standard errors alone are not a
#' criterion: at a precise common variant, adjustment that moves an odds ratio
#' by a few per cent is already many standard errors. The two frequencies are
#' first folded to the same orientation as the reported effect (see
#' `effect_allele` in [standardise_sumstats()]), so the comparison is fair.
#' Frequencies of exactly 0, 1 or missing cannot be judged (0 and 1 may only
#' be rounding) and are left out. `direction_disagrees` is reported as well,
#' but a sign flip alone is not flagged: with a handful of carriers the crude
#' odds ratio is noise.
#'
#' This is a screen, not a test. Its typical catch is an ultra-rare variant
#' whose saddlepoint or Firth test produced an estimate its own allele counts
#' don't support; the numbers are all returned for judgment.
#'
#' @param data GWAS summary statistics (anything [standardise_sumstats()]
#'   accepts).
#' @param threshold P-value a lead variant must reach.
#' @param window Half-width, in base pairs, of the region each lead variant
#'   claims (see [find_loci()]).
#' @param annotate Gene annotation for each lead variant: `"nearest_gene"`
#'   (the default) uses the bundled Ensembl protein-coding genes for `build`;
#'   `NULL` or `FALSE` skips annotation.
#' @param build Genome build of the positions, `"GRCh38"` or `"GRCh37"`.
#' @param ratio Flag when the reported odds ratio and the crude one differ by
#'   at least this factor (either direction)...
#' @param z ...and the reported effect differs from the crude one by at least
#'   this many standard errors.
#' @param ... Passed on to [standardise_sumstats()] (e.g. column names).
#'
#' @return A data frame, most significant lead first, one row per lead variant
#'   with frequencies that can be judged: `snp`, `chr`, `pos`, `gene` (when
#'   annotated), `logp`, `beta`, `se`, `af_case`, `af_ctrl`, `crude_or` (the
#'   odds ratio the two frequencies imply), `discrepancy` (beta minus the crude
#'   log odds ratio), `ratio` (the factor between the two odds ratios, either
#'   direction), `z_discrepancy` (`|discrepancy| / se`), `direction_disagrees`
#'   and `flagged`. Empty, with a message, when the data have no case and
#'   control frequency columns.
#' @export
#' @examples
#' gwas <- simulate_gwas(n_variants = 2e5)
#' head(find_artifacts(gwas))   # no case/control frequencies: nothing to check
find_artifacts <- function(data, threshold = 5e-8, window = 5e5,
                           annotate = "nearest_gene",
                           build = c("GRCh38", "GRCh37"),
                           ratio = 10, z = 3, ...) {
  build <- match.arg(build)
  sumstats <- .standardise(data, ..., ccafs = TRUE)
  if (!isTRUE(attr(sumstats, "has_ccaf"))) {
    message("No case and control allele frequency columns found (FinnGen's ",
            "af_alt_cases/af_alt_controls, SAIGE's AF_case/AF_ctrl); nothing to check.")
    return(invisible(.artifact_frame()))
  }
  artifacts <- .artifact_table(sumstats, threshold, window, ratio, z)
  artifacts$row <- NULL
  if (!nrow(artifacts)) return(artifacts)
  if (isTRUE(annotate == "nearest_gene")) {
    nearest <- nearest_gene(artifacts$chr, artifacts$pos, build = build)
    artifacts$gene <- nearest$gene
    artifacts <- artifacts[, c("snp", "chr", "pos", "gene", "logp", "beta", "se",
                               "af_case", "af_ctrl", "crude_or", "discrepancy", "ratio",
                               "z_discrepancy", "direction_disagrees", "flagged")]
  }
  if (any(artifacts$flagged)) {
    .artifact_message(artifacts, build)
  }
  return(artifacts)
}

# The empty artefact table, with all the columns of a full one.
.artifact_frame <- function() {
  return(data.frame(snp = character(0), chr = character(0), pos = numeric(0),
                    logp = numeric(0), beta = numeric(0), se = numeric(0),
                    af_case = numeric(0), af_ctrl = numeric(0), crude_or = numeric(0),
                    discrepancy = numeric(0), ratio = numeric(0),
                    z_discrepancy = numeric(0), direction_disagrees = logical(0),
                    flagged = logical(0), row = integer(0), stringsAsFactors = FALSE))
}

# The artefact comparison for the lead variant of every genome-wide
# significant locus in `sumstats`, with `row` (the row of `sumstats`) kept so
# callers can mark the variant on a plot.
.artifact_table <- function(sumstats, threshold, window, ratio = 10, z = 3) {
  clumps <- .clump_loci(sumstats, -log10(threshold), window)
  lead <- clumps$lead
  af_case <- sumstats$af_case[lead]
  af_ctrl <- sumstats$af_ctrl[lead]
  # A frequency of 0 or 1 may only be rounding: it cannot be judged.
  judgeable <- is.finite(af_case) & is.finite(af_ctrl) &
    af_case > 0 & af_case < 1 & af_ctrl > 0 & af_ctrl < 1
  artifacts <- .artifact_frame()
  if (!any(judgeable)) return(artifacts)
  artifacts <- data.frame(snp = .variant_id(sumstats, lead[judgeable]),
                          chr = sumstats$chr[lead[judgeable]],
                          pos = sumstats$pos[lead[judgeable]],
                          logp = sumstats$logp[lead[judgeable]],
                          beta = sumstats$beta[lead[judgeable]],
                          se = sumstats$se[lead[judgeable]],
                          af_case = af_case[judgeable], af_ctrl = af_ctrl[judgeable],
                          stringsAsFactors = FALSE)
  artifacts$crude_or <- (artifacts$af_case / (1 - artifacts$af_case)) /
    (artifacts$af_ctrl / (1 - artifacts$af_ctrl))
  artifacts$discrepancy <- artifacts$beta - log(artifacts$crude_or)
  artifacts$ratio <- exp(abs(artifacts$discrepancy))
  artifacts$z_discrepancy <- abs(artifacts$discrepancy) / artifacts$se
  artifacts$direction_disagrees <- sign(artifacts$beta) != sign(log(artifacts$crude_or))
  # A sign flip alone is not flagged (see above); an order of magnitude that
  # is also several SEs is.
  artifacts$flagged <- artifacts$ratio >= ratio &
    !is.na(artifacts$z_discrepancy) & artifacts$z_discrepancy >= z
  artifacts$row <- lead[judgeable]
  return(artifacts)
}

# One message about the flagged variants, shared by find_artifacts() and the
# plots: how many, and the worst (the largest factor between the two odds
# ratios), with its nearest gene.
.artifact_message <- function(artifacts, build) {
  worst <- which(artifacts$flagged)[which.max(artifacts$ratio[artifacts$flagged])]
  gene <- nearest_gene(artifacts$chr[worst], artifacts$pos[worst], build = build)$gene
  gene <- if (is.na(gene)) .chr_pos_id(artifacts$chr[worst], artifacts$pos[worst]) else gene
  just_one <- sum(artifacts$flagged) == 1
  message(sum(artifacts$flagged), " lead variant", if (!just_one) "s",
          " disagree", if (just_one) "s with its" else " with their",
          " own case/control allele frequencies (worst: ",
          artifacts$snp[worst], " near ", gene, "); see find_artifacts() for the numbers.")
  return(invisible(NULL))
}

# The rows, in `sumstats`, of the flagged lead variants, for the plots' flag markers.
# Drawn variants only: called on the thinned data, whose leads all survive
# (hits are never thinned). Quiet when there is nothing to flag.
.artifact_flags <- function(sumstats, threshold, window, build, ratio = 10, z = 3) {
  if (!isTRUE(attr(sumstats, "has_ccaf"))) return(integer(0))
  artifacts <- .artifact_table(sumstats, threshold, window, ratio, z)
  if (!any(artifacts$flagged)) return(integer(0))
  .artifact_message(artifacts, build)
  return(artifacts$row[artifacts$flagged])
}
