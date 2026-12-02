# FinnGen release 12 endpoints: the numbers in the paper's research impact
# statement, the artefact screen across several endpoints, and a check of the
# detection boundary's assumption that the standard error scales as
# c / sqrt(2 f (1 - f)) with a single constant c.
#
# Usage (from the package root):
#   Rscript validation/finngen.R [endpoint ...]
# With no arguments, every validation/data/finngen_R12_*.gz present is used
# (see validation/README.md for the downloads). Results go in validation/results/.

suppressPackageStartupMessages(devtools::load_all(".", quiet = TRUE))
args <- commandArgs(trailingOnly = TRUE)
files <- if (length(args)) {
  file.path("validation/data", paste0("finngen_R12_", args, ".gz"))
} else {
  list.files("validation/data", "^finngen_R12_.*[.]gz$", full.names = TRUE)
}
res_dir <- "validation/results"
dir.create(res_dir, showWarnings = FALSE)
cols <- c("#chrom", "pos", "rsids", "nearest_genes", "mlogp", "beta", "sebeta",
          "af_alt", "af_alt_cases", "af_alt_controls")
maf_class <- function(f) {
  return(cut(f, c(0, 0.001, 0.01, 0.05, 0.5 + 1e-9), right = FALSE,
             labels = c("<0.1%", "0.1-1%", "1-5%", ">=5%")))
}

summary_rows <- list()
boundary_rows <- list()
artefact_rows <- list()
for (f in files) {
  endpoint <- sub("^finngen_R12_(.*)[.]gz$", "\\1", basename(f))
  message("== ", endpoint)
  x <- data.table::fread(f, data.table = FALSE, showProgress = FALSE, select = cols)

  # Loci and their lead variants' frequency classes.
  loci <- suppressMessages(find_loci(x, build = "GRCh38"))
  lead_class <- table(maf_class(loci$maf))

  # The artefact screen at the defaults, with every lead's numbers kept.
  art <- suppressMessages(find_artifacts(x, build = "GRCh38"))
  art$endpoint <- endpoint
  art$maf_class <- maf_class(pmin(art$af_ctrl, 1 - art$af_ctrl))
  artefact_rows[[endpoint]] <- art

  # Detection boundary: SE x sqrt(2 f (1 - f)) should be roughly constant in f.
  d <- suppressMessages(standardise_sumstats(x))
  ok <- is.finite(d$se) & is.finite(d$maf) & d$maf > 0
  k <- d$se[ok] * sqrt(2 * d$maf[ok] * (1 - d$maf[ok]))
  c_all <- stats::median(k)
  bins <- cut(d$maf[ok], c(0, 1e-4, 3e-4, 1e-3, 3e-3, 0.01, 0.05, 0.2, 0.5 + 1e-9), right = FALSE)
  qs <- tapply(k, bins, stats::quantile, probs = c(0.25, 0.5, 0.75))
  boundary_rows[[endpoint]] <- data.frame(
    endpoint = endpoint, maf_bin = names(qs), n = as.vector(table(bins)),
    q25 = vapply(qs, `[`, 0, 1), median = vapply(qs, `[`, 0, 2), q75 = vapply(qs, `[`, 0, 3),
    median_over_c = vapply(qs, `[`, 0, 2) / c_all, row.names = NULL
  )

  summary_rows[[endpoint]] <- data.frame(
    endpoint = endpoint, variants = nrow(x), c = c_all, loci = nrow(loci),
    leads_lt0.1 = lead_class[["<0.1%"]], leads_0.1to1 = lead_class[["0.1-1%"]],
    leads_screened = nrow(art), flagged = sum(art$flagged)
  )
  rm(x, d, k)
  gc()
}

summ <- do.call(rbind, summary_rows)
bound <- do.call(rbind, boundary_rows)
arts <- do.call(rbind, artefact_rows)
utils::write.csv(summ, file.path(res_dir, "finngen_summary.csv"), row.names = FALSE)
utils::write.csv(bound, file.path(res_dir, "finngen_detection_constant.csv"), row.names = FALSE)
utils::write.csv(arts, file.path(res_dir, "finngen_artefact_screen.csv"), row.names = FALSE)

print(summ, row.names = FALSE)
cat("\nSE x sqrt(2f(1-f)) by MAF, as a multiple of the overall median c:\n")
print(stats::xtabs(round(median_over_c, 2) ~ maf_bin + endpoint, bound))

# How the screen's thresholds behave: leads flagged at other cut-offs, and the
# distribution of the disagreement among leads that were not flagged.
cat("\nLeads screened:", nrow(arts), "\n")
for (r in c(3, 5, 10, 30)) cat(sprintf("  ratio >= %2d: %d leads\n", r, sum(arts$ratio >= r)))
for (zz in c(3, 4, 6, 8)) {
  cat(sprintf("  z >= %d:      %d leads\n", zz, sum(arts$z_discrepancy >= zz, na.rm = TRUE)))
}
cat("\nUnflagged leads, by MAF class: largest ratio and largest z\n")
un <- arts[!arts$flagged, ]
print(do.call(rbind, lapply(split(un, un$maf_class), function(a) {
  return(data.frame(n = nrow(a), max_ratio = if (nrow(a)) max(a$ratio) else NA,
                    max_z = if (nrow(a)) max(a$z_discrepancy, na.rm = TRUE) else NA))
})))
cat("\nFlagged leads:\n")
print(arts[arts$flagged, c("endpoint", "snp", "gene", "logp", "beta", "se", "af_case", "af_ctrl",
                           "crude_or", "ratio", "z_discrepancy")], row.names = FALSE)
