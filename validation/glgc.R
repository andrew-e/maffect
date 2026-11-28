# GLGC 2013 LDL cholesterol (Willer et al. 2013, Nat Genet; GRCh37), a meta-
# analysis with P-values far below double precision (rs7412: P = 1.2e-652):
# the loci and the smallest P-value as maffect reads it. The README figure is
# drawn by validation/readme_figures.R.
#
# Usage (from the package root):
#   Rscript validation/glgc.R
# Needs validation/data/jointGwasMc_LDL.txt.gz (see validation/README.md).

suppressPackageStartupMessages(devtools::load_all(".", quiet = TRUE))
f <- "validation/data/jointGwasMc_LDL.txt.gz"
ldl <- data.table::fread(f, data.table = FALSE, showProgress = FALSE)
# Positions are in SNP_hg19 as "chrN:pos".
cp <- do.call(rbind, strsplit(ldl$SNP_hg19, ":", fixed = TRUE))
ldl$CHR <- cp[, 1]
ldl$BP <- as.numeric(cp[, 2])
message(format(nrow(ldl), big.mark = ","), " variants")

d <- standardise_sumstats(ldl, eaf = "Freq.A1.1000G.EUR")
top <- which.max(d$logp)
message("smallest P: ", d$snp[top], ", -log10 P = ", round(d$logp[top], 1))

l <- find_loci(ldl, eaf = "Freq.A1.1000G.EUR", build = "GRCh37")
message(nrow(l), " loci at P < 5e-8")
print(utils::head(l[, c("chr", "pos", "snp", "logp", "beta", "maf", "n_sig", "gene")], 15))

