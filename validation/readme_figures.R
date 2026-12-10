# Figures for README.md.
#
# Usage (from the package root):
#   Rscript validation/readme_figures.R
# The GLGC figure is drawn only when validation/data/jointGwasMc_LDL.txt.gz is
# present (see validation/README.md).
suppressPackageStartupMessages(devtools::load_all(".", quiet = TRUE))
fig <- "man/figures"
# 100 dpi: a 12-inch plot is 1200 px wide, more than GitHub's README column, and
# the figures ship in the CRAN tarball, so higher resolution only adds size.
dpi <- 100
sv <- function(p, n, w = 12, h = 6.5) {
  ggplot2::ggsave(file.path(fig, n), p, width = w, height = h, dpi = dpi, device = ragg::agg_png,
                  bg = "white")
  message("wrote ", n)
  return(invisible(NULL))
}
gwas <- simulate_gwas()

# Hero: simulated GWAS with a suggestive tier.
sv(manhattan(gwas, suggestive = 1e-5), "manhattan_sim.png")

# QQ plot by allele frequency class, with genomic inflation.
sv(qq_plot(gwas), "qq_sim.png", w = 6, h = 6)

# Before: the same data through qqman.
ragg::agg_png(file.path(fig, "qqman_sim.png"), width = 12, height = 5, units = "in", res = dpi)
qq <- data.frame(CHR = gwas$CHR, BP = gwas$BP, P = pmax(gwas$P, 1e-300), SNP = gwas$SNP)
qqman::manhattan(qq)
invisible(dev.off())

# Real data: GLGC 2013 LDL cholesterol (Willer et al. 2013).
glgc <- "validation/data/jointGwasMc_LDL.txt.gz"
if (file.exists(glgc)) {
  ldl <- data.table::fread(glgc, data.table = FALSE, showProgress = FALSE)
  chr_pos <- do.call(rbind, strsplit(ldl$SNP_hg19, ":", fixed = TRUE))   # "chr10:9960129"
  ldl$CHR <- chr_pos[, 1]
  ldl$BP <- as.numeric(chr_pos[, 2])
  glgc_plot <- manhattan(ldl, eaf = "Freq.A1.1000G.EUR", build = "GRCh37") +
    patchwork::plot_annotation(
      caption = "GLGC 2013 LDL cholesterol (Willer et al., Nat Genet 2013), 2.4M variants"
    )
  sv(glgc_plot, "manhattan_glgc_ldl.png")
}

# Custom labels: gene and rsID, novel loci in bold.
loci <- find_loci(gwas)
known <- c("CELSR2", "APOB", "LDLR", "APOE", "PCSK9", "HMGCR", "ABCG8", "LPA", "CETP",
           "TRIB1", "APOC3", "ABO", "FADS2", "TM6SF2")
loci$label <- loci$gene
loci$fontface <- ifelse(loci$gene %in% known, "italic", "bold.italic")
sv(manhattan(gwas, labels = loci) +
     patchwork::plot_annotation(subtitle = "Novel loci in bold"),
   "manhattan_custom_labels.png")

# Two GWAS: the same variants, every signal 25% weaker, with its own noise (as
# in the vignette).
replication <- gwas
set.seed(7)
z <- 0.75 * gwas$BETA / gwas$SE + sqrt(1 - 0.75^2) * rnorm(nrow(gwas))
replication$BETA <- z * gwas$SE
replication$P <- 2 * pnorm(-abs(z))

# Miami: a different cohort, not a noisier copy. Women are a separate
# simulation (own variants, own noise) with a different architecture: some of
# the men's loci are absent or weaker, APOE is weaker, and a few loci are
# women-only (PNPLA3, GPAM, HFE, PLTP, and the rare ANGPTL4 and LCAT variants).
women_loci <- sim_loci
women_loci <- women_loci[!women_loci$gene %in% c("HNF1A", "TOP1", "MAFB", "LIPG", "ASGR1"), ]
women_loci$z <- women_loci$z *
  ifelse(women_loci$gene %in% c("APOE", "LPA"), 0.6,
         ifelse(women_loci$gene %in% c("ABO", "FADS2", "CELSR2"), 1.3, 1))
women_loci <- rbind(
  women_loci,
  data.frame(
    gene = c("PNPLA3", "GPAM", "HFE", "PLTP", "ANGPTL4", "LCAT"),
    maf = c(0.25, 0.30, 0.07, 0.18, 0.004, 0.003),
    z = c(12, 8, 6.5, 6, -9, 8.5)
  )
)
women <- simulate_gwas(n = 120000, loci = women_loci, seed = 7)
sv(miami_plot(gwas, women, names = c("Men", "Women")), "miami_sim.png", w = 12, h = 8)
sv(forest_plot(gwas, compare = replication, names = c("Discovery", "Replication")),
   "forest_compare_sim.png", w = 6.5, h = 10)

# Effect size against allele frequency, with the detection boundary; the
# volcano; and a regional plot (the LDLR locus: a common and a rare signal).
sv(effect_vs_maf(gwas, suggestive = 1e-5), "effect_vs_maf_sim.png", w = 8, h = 6)
sv(volcano_plot(gwas), "volcano_sim.png", w = 8, h = 6)
dense <- simulate_gwas()
sv(region_plot(dense, gene = "LDLR", ld = attr(dense, "ld")), "region_sim.png", w = 8, h = 7)
