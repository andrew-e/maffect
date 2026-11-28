# Time a Manhattan plot of the same 21.3 million FinnGen variants in maffect,
# qqman, topr and CMplot, each with its defaults, from a data frame already in
# memory to a 12 x 6.5 in, 150 dpi PNG.
#
# Usage (from the package root), one tool per run so that each starts fresh:
#   Rscript validation/compare_tools.R maffect
#   Rscript validation/compare_tools.R qqman
#   Rscript validation/compare_tools.R topr
#   Rscript validation/compare_tools.R CMplot
#
# Needs validation/data/finngen_R12_E4_HYPERCHOL.gz (see validation/README.md).

suppressPackageStartupMessages(devtools::load_all(".", quiet = TRUE))
tool <- commandArgs(trailingOnly = TRUE)[1]
f <- "validation/data/finngen_R12_E4_HYPERCHOL.gz"
out <- file.path(tempdir(), paste0(tool, ".png"))

x <- data.table::fread(f, data.table = FALSE, showProgress = FALSE,
                       select = c("#chrom", "pos", "rsids", "pval", "mlogp", "beta", "sebeta",
                                  "af_alt"))
fg <- x[, c("#chrom", "pos", "rsids", "mlogp", "beta", "sebeta", "af_alt")]   # for maffect
x$chr <- as.integer(sub("X", "23", x$`#chrom`))
x$id <- paste(x$chr, x$pos, sep = ":")
# pval is stored as a double; the few P-values below double precision are 0,
# which qqman, topr and CMplot cannot take the log of.
x$pval[x$pval == 0] <- .Machine$double.xmin
message(tool, ": ", format(nrow(x), big.mark = ","), " variants (", R.version.string, ")")

png_device <- function() ragg::agg_png(out, width = 12, height = 6.5, units = "in", res = 150)
t <- system.time(switch(tool,
  maffect = {
    p <- manhattan(fg, build = "GRCh38")
    ggplot2::ggsave(out, p, width = 12, height = 6.5, dpi = 150, device = ragg::agg_png,
                    bg = "white")
  },
  qqman = {
    png_device()
    qqman::manhattan(x, chr = "chr", bp = "pos", p = "pval", snp = "id")
    grDevices::dev.off()
  },
  topr = {
    d <- data.frame(CHROM = x$chr, POS = x$pos, P = x$pval)
    p <- topr::manhattan(d)
    ggplot2::ggsave(out, p, width = 12, height = 6.5, dpi = 150, device = ragg::agg_png,
                    bg = "white")
  },
  CMplot = {
    old <- setwd(tempdir())
    CMplot::CMplot(data.frame(SNP = x$id, CHR = x$chr, BP = x$pos, P = x$pval),
                   plot.type = "m", file = "png", file.output = TRUE, dpi = 150,
                   width = 12, height = 6.5, verbose = FALSE)
    setwd(old)
  },
  stop("tool must be one of maffect, qqman, topr, CMplot")
))[["elapsed"]]
message(sprintf("%s: plot to PNG in %.1f s", tool, t))
