.chr_lengths <- list(
  GRCh38 = c(`1` = 248956422, `2` = 242193529, `3` = 198295559, `4` = 190214555,
             `5` = 181538259, `6` = 170805979, `7` = 159345973, `8` = 145138636,
             `9` = 138394717, `10` = 133797422, `11` = 135086622, `12` = 133275309,
             `13` = 114364328, `14` = 107043718, `15` = 101991189, `16` = 90338345,
             `17` = 83257441, `18` = 80373285, `19` = 58617616, `20` = 64444167,
             `21` = 46709983, `22` = 50818468, X = 156040895, Y = 57227415),
  GRCh37 = c(`1` = 249250621, `2` = 243199373, `3` = 198022430, `4` = 191154276,
             `5` = 180915260, `6` = 171115067, `7` = 159138663, `8` = 146364022,
             `9` = 141213431, `10` = 135534747, `11` = 135006516, `12` = 133851895,
             `13` = 115169878, `14` = 107349540, `15` = 102531392, `16` = 90354753,
             `17` = 81195210, `18` = 78077248, `19` = 59128983, `20` = 63025520,
             `21` = 48129895, `22` = 51304566, X = 155270560, Y = 59373566)
)

#' Causal loci used by [simulate_gwas()]
#'
#' A mix of common, low-frequency and rare causal variants, each placed inside
#' a real gene so that gene annotation can be demonstrated. The genes are ones
#' with well-known lipid associations, but **the effect sizes and P-values are
#' invented**: they only mimic the shape of a real GWAS (common variants with
#' small effects, rare variants with large ones).
#'
#' @format A data frame with columns `gene`, `maf` (minor allele frequency of
#'   the causal variant) and `z` (its z statistic for the minor allele).
#' @export
sim_loci <- data.frame(
  gene = c(
    # common
    "CELSR2", "APOB", "ABCG8", "HMGCR", "TRIB1", "LDLR", "APOE", "HNF1A",
    "ABO", "FADS2", "MAFB", "TOP1", "LPA", "GCKR", "NPC1L1", "PPP1R3B",
    "TIMD4", "LIPC", "CETP", "ANGPTL3", "ST3GAL4", "MYLIP", "FRK",
    # low frequency
    "PCSK9", "TM6SF2", "LPL",
    # rare
    "LDLR", "APOC3", "ABCA1", "LIPG", "ASGR1", "SCARB1"
  ),
  maf = c(0.22, 0.30, 0.07, 0.38, 0.45, 0.11, 0.08, 0.35, 0.20, 0.33, 0.30,
          0.15, 0.07, 0.40, 0.25, 0.15, 0.30, 0.35, 0.32, 0.32, 0.25, 0.28,
          0.20,
          0.015, 0.035, 0.03,
          0.002, 0.0007, 0.004, 0.006, 0.0008, 0.005),
  z = c(-18, 14, -10, 11, -8.5, -13, -38, 7, 9, 8, 6.2, 5.8, 12, 6.5, 5.9,
        6.8, 7.5, 6, 9.5, 7.2, 5.2, 5.4, 4.9,
        -14, -9, 7,
        12, -9, -7.5, 6.8, -8.2, 6.5),
  stringsAsFactors = FALSE
)

#' Simulate GWAS summary statistics
#'
#' Simulates a genome-wide association study of a quantitative trait with
#' realistic-looking structure: an allele frequency spectrum rich in rare
#' variants, standard errors that grow as variants get rarer, and LD around each
#' causal variant. Because a rare allele cannot be in strong LD with a common
#' one, rare causal variants stand alone while common ones raise a tower of
#' correlated neighbours, as in real data.
#'
#' @param n_variants Number of variants.
#' @param n Sample size (sets the standard errors).
#' @param build Genome build for positions, `"GRCh38"` or `"GRCh37"`.
#' @param loci Causal loci; see [sim_loci].
#' @param n_background Number of weak (sub-threshold) signals to scatter
#'   across the genome.
#' @param inflation Variance of the null z statistics (a little above 1, as in a
#'   real polygenic trait).
#' @param seed Random seed, or `NULL` to use the current RNG state. The global
#'   RNG state is restored afterwards.
#'
#' @return A data frame with the columns of a typical summary statistics file:
#'   `CHR`, `BP`, `SNP`, `A1` (effect allele), `A2`, `EAF` (effect allele
#'   frequency), `BETA`, `SE` and `P`. The causal variants are attached as the
#'   attribute `"causal"`, and the LD each simulated signal was built with as
#'   the attribute `"ld"`: r² between the signal's variant (`SNP_A`) and its
#'   neighbours (`SNP_B`) where r² > 0.01, in the columns of PLINK `--r2`
#'   output, ready for `region_plot(ld = )`. Where two signals overlap, the r²
#'   of each is only approximately the LD in the simulated data.
#' @export
#' @examples
#' gwas <- simulate_gwas(n_variants = 1e5)
#' head(gwas)
simulate_gwas <- function(n_variants = 1e6, n = 150000,
                          build = c("GRCh38", "GRCh37"), loci = sim_loci,
                          n_background = 40, inflation = 1.04, seed = 42) {
  build <- match.arg(build)
  if (!is.null(seed)) {
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      old_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
      on.exit(assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
    } else {
      on.exit(rm(".Random.seed", envir = globalenv()), add = TRUE)
    }
    set.seed(seed)
  }
  chr_lengths <- .chr_lengths[[build]][as.character(1:22)]
  n_per_chr <- as.vector(stats::rmultinom(1, n_variants, chr_lengths))
  chr <- rep(1:22, n_per_chr)
  pos <- unlist(lapply(1:22, function(chrom) {
    return(sort(sample.int(chr_lengths[[chrom]] - 200000L, n_per_chr[chrom]) + 100000L))
  }))

  # Allele frequency spectrum of a well-imputed or sequenced GWAS, down to
  # MAF ~ 0.025% (ultra-rare < 0.1%, rare 0.1-1%, low-frequency 1-5%, common).
  band_draw <- stats::runif(n_variants)
  maf <- ifelse(band_draw < 0.12, 10^stats::runif(n_variants, -3.6, -3),
                ifelse(band_draw < 0.40, 10^stats::runif(n_variants, -3, -2),
                       ifelse(band_draw < 0.55, 10^stats::runif(n_variants, -2, log10(0.05)),
                              stats::runif(n_variants, 0.05, 0.5))))
  z_score <- stats::rnorm(n_variants, sd = sqrt(inflation))

  # add_signal() updates maf, z_score and ld_rows in `simulation`, the
  # environment of this call, which is passed in so those writes are explicit.
  simulation <- environment()
  add_signal <- function(simulation, causal_index, causal_z, ld_scale) {
    same_chr <- which(chr == chr[causal_index])
    neighbours <- same_chr[abs(pos[same_chr] - pos[causal_index]) <= 1e6]
    neighbours <- neighbours[neighbours != causal_index]
    distance <- abs(pos[neighbours] - pos[causal_index])
    # A haplotype block of tight proxies with frequencies close to the causal.
    block <- distance < 1.5 * ld_scale & maf[neighbours] >= 0.05 &
      stats::runif(length(neighbours)) < 0.6
    if (maf[causal_index] >= 0.05) {
      simulation$maf[neighbours[block]] <-
        pmin(0.5, maf[causal_index] * exp(stats::rnorm(sum(block), 0, 0.08)))
    }
    lower_freq <- pmin(maf[neighbours], maf[causal_index])
    upper_freq <- pmax(maf[neighbours], maf[causal_index])
    max_correlation <- sqrt(lower_freq * (1 - upper_freq) / (upper_freq * (1 - lower_freq)))
    correlation <- exp(-distance / ld_scale) * stats::rbeta(length(neighbours), 1.6, 1)
    correlation[block] <- stats::runif(sum(block), 0.6, 1)
    correlation <- correlation * max_correlation *
      ifelse(stats::runif(length(neighbours)) < 0.15, -1, 1)
    simulation$z_score[neighbours] <-
      z_score[neighbours] * sqrt(1 - correlation^2) + correlation * causal_z
    simulation$z_score[causal_index] <- causal_z + stats::rnorm(1, 0, 0.3)
    # The LD this signal was built with, as LDproxy would report it (r2 > 0.01).
    reported <- correlation^2 > 0.01
    simulation$ld_rows[[length(ld_rows) + 1L]] <- list(a = causal_index, b = neighbours[reported],
                                                       r2 = correlation[reported]^2)
    return(invisible(NULL))
  }
  ld_rows <- list()

  # Causal loci, placed inside their genes.
  genes <- .gene_table(build)
  causal <- data.frame(gene = loci$gene, chr = rep(NA_character_, nrow(loci)),
                       pos = rep(NA_real_, nrow(loci)), maf = loci$maf, z = loci$z,
                       stringsAsFactors = FALSE)
  for (locus in seq_len(nrow(loci))) {
    gene_row <- genes[genes$gene == loci$gene[locus], , drop = FALSE][1, ]
    if (is.na(gene_row$chr) || !gene_row$chr %in% as.character(1:22)) next
    same_chr <- which(chr == as.integer(gene_row$chr))
    target_pos <- gene_row$start + stats::runif(1) * (gene_row$end - gene_row$start)
    causal_index <- same_chr[which.min(abs(pos[same_chr] - target_pos))]
    maf[causal_index] <- loci$maf[locus]
    add_signal(simulation, causal_index, loci$z[locus], stats::runif(1, 20e3, 100e3))
    causal$chr[locus] <- gene_row$chr
    causal$pos[locus] <- pos[causal_index]
  }

  # Weak background signals, plus two lone rare variants of the kind that
  # usually turn out to be imputation artefacts.
  for (signal in seq_len(n_background)) {
    causal_index <- sample.int(n_variants, 1)
    maf[causal_index] <- stats::runif(1, 0.05, 0.5)
    add_signal(simulation, causal_index, sample(c(-1, 1), 1) * stats::runif(1, 3.2, 5.0),
               stats::runif(1, 15e3, 60e3))
  }
  for (artefact in 1:2) {
    causal_index <- sample.int(n_variants, 1)
    maf[causal_index] <- c(0.0004, 0.0015)[artefact]
    z_score[causal_index] <- sample(c(-1, 1), 1) * stats::runif(1, 5.6, 6.2)
  }

  se <- 1 / sqrt(2 * n * maf * (1 - maf)) * exp(stats::rnorm(n_variants, 0, 0.03))
  # Report most variants with the minor allele as the effect allele, as most
  # pipelines do (effect allele = ALT, usually the minor allele).
  minor_is_effect <- stats::runif(n_variants) < 0.8
  z_effect_allele <- ifelse(minor_is_effect, z_score, -z_score)
  bases <- c("A", "C", "G", "T")
  effect_allele <- sample(bases, n_variants, replace = TRUE)
  other_allele <- bases[(match(effect_allele, bases) +
                           sample.int(3, n_variants, replace = TRUE) - 1L) %% 4L + 1L]

  out <- data.frame(
    CHR = chr,
    BP = pos,
    SNP = paste(chr, pos, other_allele, effect_allele, sep = ":"),
    A1 = effect_allele,
    A2 = other_allele,
    EAF = signif(ifelse(minor_is_effect, maf, 1 - maf), 4),
    BETA = signif(z_effect_allele * se, 5),
    SE = signif(se, 5),
    P = signif(2 * stats::pnorm(-abs(z_effect_allele)), 4),
    stringsAsFactors = FALSE
  )
  attr(out, "causal") <- causal
  index_a <- as.integer(unlist(lapply(ld_rows, function(signal) rep(signal$a, length(signal$b)))))
  index_b <- as.integer(unlist(lapply(ld_rows, `[[`, "b")))
  # A later locus can change the frequency of a variant that an earlier signal
  # recorded LD with (LDLR's rare variant sits next to its common one), so cap
  # each r² at what the final frequencies allow, and report it only if it is
  # still above LDproxy's floor.
  r2 <- as.numeric(unlist(lapply(ld_rows, `[[`, "r2")))
  r2 <- round(pmin(r2, .max_ld_r(maf[index_a], maf[index_b])^2), 4)
  reported <- r2 > 0.01
  index_a <- index_a[reported]
  index_b <- index_b[reported]
  attr(out, "ld") <- data.frame(CHR_A = chr[index_a], BP_A = pos[index_a], SNP_A = out$SNP[index_a],
                                CHR_B = chr[index_b], BP_B = pos[index_b], SNP_B = out$SNP[index_b],
                                R2 = r2[reported], stringsAsFactors = FALSE)
  return(out)
}
