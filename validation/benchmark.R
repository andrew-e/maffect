# Timing benchmark for the README, vignette and paper.
#
# Usage (from the package root), one dataset per run so that peak memory is
# measured per dataset:
#   /usr/bin/time -l Rscript validation/benchmark.R sim             # 10M simulated variants
#   /usr/bin/time -l Rscript validation/benchmark.R sim_noid        # the same, no variant-ID column
#   /usr/bin/time -l Rscript validation/benchmark.R finngen         # FinnGen R12 E4_HYPERCHOL,
#                                                                   # all columns
#   /usr/bin/time -l Rscript validation/benchmark.R finngen_select  # the same, reading only the
#                                                                   # columns used
#
# The FinnGen file is public; save it as validation/data/finngen_R12_E4_HYPERCHOL.gz. It is
# finngen_R12_E4_HYPERCHOL.gz under
#   https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/
# Times are the fastest of `reps` runs, in seconds.

suppressPackageStartupMessages(devtools::load_all(".", quiet = TRUE))
mode <- commandArgs(trailingOnly = TRUE)[1]
finngen <- "validation/data/finngen_R12_E4_HYPERCHOL.gz"
out <- tempdir()

timing <- function(what, expr, reps = 1) {
  e <- substitute(expr)
  env <- parent.frame()
  t <- min(vapply(seq_len(reps), function(i) {
    gc()
    return(system.time(eval(e, env))[["elapsed"]])
  }, 0))
  message(sprintf("%-34s %7.2f s", what, t))
  return(invisible(t))
}
save_png <- function(p) {
  return(ggplot2::ggsave(file.path(out, "b.png"), p, width = 12, height = 6.5,
                         dpi = 150, device = ragg::agg_png, bg = "white"))
}
save_pdf <- function(p) ggplot2::ggsave(file.path(out, "b.pdf"), p, width = 12, height = 6.5)

invisible(manhattan(simulate_gwas(n_variants = 1e4)))   # warm up: lazy data, JIT
message("maffect benchmark: ", mode, " (", R.version.string, ")")

if (mode %in% c("sim", "sim_noid")) {
  x <- simulate_gwas(n_variants = 1e7)
  if (mode == "sim_noid") x$SNP <- NULL
} else if (mode %in% c("finngen", "finngen_select")) {
  if (!file.exists(finngen)) stop("Download the FinnGen file to ", finngen)
  cols <- if (mode == "finngen_select") {
    c("#chrom", "pos", "rsids", "nearest_genes", "mlogp", "beta", "sebeta", "af_alt")
  }
  timing("fread", x <- data.table::fread(finngen, data.table = FALSE, select = cols,
                                         showProgress = FALSE))
} else {
  stop("mode must be one of: sim, sim_noid, finngen, finngen_select")
}
message(format(nrow(x), big.mark = ","), " variants; input table ",
        format(utils::object.size(x), units = "GB", digits = 2))

timing("standardise_sumstats", standardise_sumstats(x), reps = 3)
timing("manhattan() build", p <- manhattan(x), reps = 3)
timing("save PNG (12 x 6.5 in, 150 dpi)", save_png(p), reps = 2)
timing("save PDF", save_pdf(p))
if (startsWith(mode, "finngen")) {
  timing("build, suggestive + gene column",
         p2 <- manhattan(x, suggestive = 1e-5, labels = "nearest_genes"), reps = 3)
  timing("save PNG, suggestive + gene column", save_png(p2), reps = 2)
}
timing("effect_vs_maf() build", ev <- effect_vs_maf(x), reps = 3)
timing("volcano_plot() build", vp <- volcano_plot(x), reps = 3)
if (exists("qq_plot")) {
  timing("qq_plot() build", q <- qq_plot(x), reps = 3)
  timing("save QQ PNG (6 x 6 in, 150 dpi)",
         ggplot2::ggsave(file.path(out, "q.png"), q, width = 6, height = 6, dpi = 150,
                         device = ragg::agg_png, bg = "white"), reps = 2)
}

# Where the time goes in standardise_sumstats() and manhattan().
for (f in c("standardise_sumstats", "manhattan")) {
  prof <- file.path(out, paste0(f, ".prof"))
  utils::Rprof(prof, interval = 0.01)
  invisible(do.call(f, list(x)))
  utils::Rprof(NULL)
  s <- utils::summaryRprof(prof)$by.self
  message("\nProfile of ", f, "() by self time (top 8):")
  print(utils::head(s[, c("self.time", "self.pct")], 8))
}
