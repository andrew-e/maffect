#' Find independent loci by distance-based clumping
#'
#' Takes the most significant variant, claims every significant variant within
#' `window` base pairs of it as one locus, and repeats until no significant
#' variants are left. This is the usual quick way of turning a GWAS into a list
#' of "hits" for labelling; it does not use LD, so two independent signals
#' closer than `window` are reported as one locus.
#'
#' @param data GWAS summary statistics (anything [standardise_sumstats()] accepts).
#' @param threshold P-value a lead variant must reach.
#' @param window Half-width, in base pairs, of the region each lead variant
#'   claims.
#' @param annotate Gene annotation for each lead variant: `"nearest_gene"` (the
#'   default) uses the bundled Ensembl protein-coding genes for `build`; `NULL`
#'   or `FALSE` skips annotation.
#' @param build Genome build of the positions, `"GRCh38"` or `"GRCh37"`.
#' @param ... Passed on to [standardise_sumstats()] (e.g. column names).
#'
#' @return A data frame with one row per locus, most significant first: the
#'   lead variant (`chr`, `pos`, `snp`, `logp`, `p`, `beta`, `se`, `maf`), the
#'   span of significant variants it claimed (`start`, `end`, `n_sig`), and,
#'   when annotated, `gene` and `gene_distance` (0 when the lead variant is
#'   inside the gene).
#' @export
#' @examples
#' gwas <- simulate_gwas(n_variants = 2e5)
#' find_loci(gwas)
find_loci <- function(data, threshold = 5e-8, window = 5e5,
                      annotate = "nearest_gene",
                      build = c("GRCh38", "GRCh37"), ...) {
  build <- match.arg(build)
  sumstats <- .standardise(data, ..., ids = FALSE)
  clumps <- .clump_loci(sumstats, -log10(threshold), window)
  lead_columns <- c("chr", "pos", "snp", "logp", "beta", "se", "maf")
  n_loci <- length(clumps$lead)
  out <- data.frame(locus = seq_len(n_loci), sumstats[clumps$lead, lead_columns, drop = FALSE],
                    stringsAsFactors = FALSE)
  out$snp <- .variant_id(sumstats, clumps$lead)
  out$p <- 10^(-out$logp)
  member_pos <- sumstats$pos[clumps$member]
  out$start <- as.numeric(vapply(seq_len(n_loci), function(locus) {
    return(min(member_pos[clumps$locus_of == locus]))
  }, 0))
  out$end <- as.numeric(vapply(seq_len(n_loci), function(locus) {
    return(max(member_pos[clumps$locus_of == locus]))
  }, 0))
  out$n_sig <- tabulate(clumps$locus_of, nbins = n_loci)
  rownames(out) <- NULL
  if (!n_loci) return(out)

  if (isTRUE(annotate == "nearest_gene")) {
    nearest <- nearest_gene(out$chr, out$pos, build = build)
    out$gene <- nearest$gene
    out$gene_distance <- nearest$distance
  }
  return(out)
}
