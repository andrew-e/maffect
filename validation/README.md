# Validation scripts

These scripts reproduce the real-data results, benchmarks and figures in
`article/paper.md` and `README.md`. They are not part of the R package (they
are excluded from the build) and need the data files below, which are public
but too large to include. Run every script from the package root; results are
written to `validation/results/`.

| Script | What it reproduces | Data |
|---|---|---|
| `finngen.R` | Loci and lead-variant frequency classes; the artefact screen (`find_artifacts()`) across several endpoints, with the leads flagged at other thresholds; and the check that `SE x sqrt(2f(1 - f))` is close to constant across frequencies, which the detection boundary of `effect_vs_maf()` assumes | FinnGen R12 |
| `benchmark.R` | Read, build and save timings and profiles (`/usr/bin/time -l` for peak memory) | FinnGen R12 E4_HYPERCHOL, or simulated |
| `compare_tools.R` | Time to a PNG of the same 21.3 million variants in maffect, qqman, topr and CMplot | FinnGen R12 E4_HYPERCHOL |
| `glgc.R` | Loci and the smallest *P*-value (rs7412, *P* = 1.2 x 10^-652, below double precision) | GLGC 2013 LDL |
| `cvd_check.R` | Colour distances under simulated colour vision deficiency for the maffect palettes and the default LD colours of LocusZoom.js and locuszoomr | none |
| `paper_figures.R` | Figures 1 to 4 of the paper | FinnGen R12 E4_HYPERCHOL (figures 2 and 3) |
| `bioinformatics_figures.R` | Figure 1 and Supplementary Figure S1 of the Bioinformatics Application Note (`article/bioinformatics/`) | FinnGen R12 E4_HYPERCHOL |
| `readme_figures.R` | The README figures | GLGC 2013 LDL (one figure) |

The REGENIE and SAIGE checks are unit tests: `tests/testthat/test-formats.R`
reads the example outputs shipped with each tool and checks that
`standardise_sumstats()` gives their own -log10 *P*.

## Data

Save the files in `validation/data/` (ignored by git):

* FinnGen release 12 summary statistics (Kurki et al. 2023), one file per
  endpoint, from
  `https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_<ENDPOINT>.gz`.
  The paper uses `E4_HYPERCHOL`, and the artefact screen also `T2D`, `I9_CHD`,
  `I9_AF`, `M13_GOUT` and `L12_PSORIASIS`. Each file is about 0.8 GB.
* GLGC 2013 LDL cholesterol (Willer et al. 2013),
  `http://csg.sph.umich.edu/willer/public/lipids2013/jointGwasMc_LDL.txt.gz`.

## Packages

Beyond maffect's own dependencies: devtools, data.table and R.utils (to read
`.gz` files), ragg, colorspace and farver (`cvd_check.R`), and qqman, topr and
CMplot (`compare_tools.R`).

## Reference machine

The timings in the paper and README are from a 10-core Apple M4 laptop with
32 GB of memory, under macOS; each script prints the R version it ran on.
