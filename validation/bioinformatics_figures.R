# Figures for the Bioinformatics Application Note (article/bioinformatics/):
# Figure 1 (FinnGen R12 pure hypercholesterolaemia: A, manhattan(); B,
# effect_vs_maf()) and Supplementary Figure S1 (the other plots, simulated).
#
# Usage (from the package root):
#   Rscript validation/bioinformatics_figures.R
# Needs validation/data/finngen_R12_E4_HYPERCHOL.gz (see validation/README.md).

suppressPackageStartupMessages(devtools::load_all(".", quiet = TRUE))
out <- "article/bioinformatics"
save <- function(p, file, w, h) {
  ggplot2::ggsave(file.path(out, file), p, width = w, height = h, dpi = 300,
                  device = ragg::agg_png, bg = "white")
  message("wrote ", file)
  return(invisible(NULL))
}
pad <- ggplot2::theme(plot.margin = ggplot2::margin(t = 22, r = 6, b = 4, l = 22))

fg <- data.table::fread("validation/data/finngen_R12_E4_HYPERCHOL.gz", data.table = FALSE,
                        showProgress = FALSE,
                        select = c("#chrom", "pos", "rsids", "mlogp", "beta", "sebeta",
                                   "af_alt", "af_alt_cases", "af_alt_controls"))
fig1 <- suppressMessages({
  a <- manhattan(fg, build = "GRCh38") & pad
  b <- effect_vs_maf(fg) + pad
  # B is centred in a narrower column, which patchwork's automatic tags skip
  # (they number only the top level), so both tags are set by hand.
  tag <- function(p, t) {
    tagged <- p + ggplot2::labs(tag = t) +
      ggplot2::theme(plot.tag = ggplot2::element_text(size = 22, face = "bold"))
    return(tagged)
  }
  tag(patchwork::wrap_elements(full = a), "A") /
    (patchwork::plot_spacer() + tag(patchwork::wrap_elements(full = b), "B") +
       patchwork::plot_spacer() + patchwork::plot_layout(widths = c(0.12, 1, 0.12))) +
    patchwork::plot_layout(heights = c(1, 0.85))
})
save(fig1, "figure1.png", w = 12, h = 12.5)

# Supplementary Figure S1: volcano, regional and Miami plots on simulated data
# (as in the JOSS paper's figure 4).
gwas <- simulate_gwas()
women_loci <- sim_loci[!sim_loci$gene %in% c("HNF1A", "TOP1", "MAFB", "LIPG", "ASGR1"), ]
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
s1 <- suppressMessages({
  a <- volcano_plot(gwas, max_labels = 12) + pad
  b <- region_plot(gwas, gene = "LDLR", ld = attr(gwas, "ld")) & pad
  c <- miami_plot(gwas, women, names = c("Men", "Women"), max_labels = 12) & pad
  (patchwork::wrap_elements(full = a) | patchwork::wrap_elements(full = b)) /
    patchwork::wrap_elements(full = c) +
    patchwork::plot_layout(heights = c(1, 1.5)) +
    patchwork::plot_annotation(tag_levels = "A")
})
save(s1, "figure_s1.png", w = 13, h = 16)
