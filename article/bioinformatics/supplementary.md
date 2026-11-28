---
title: "Supplementary data for: maffect: GWAS plots that show effect size and allele frequency and flag implausible rare-variant estimates"
author:
  - Andrew Elmore
date: ""
bibliography: ../paper.bib
csl: oup-author-date.csl
---

Every result here is produced by a script in the `validation/` directory of https://github.com/andrew-e/maffect, run from the package root; the outputs are saved in `validation/results/`.

# S1 Other plots

![**Supplementary Figure S1.** Other plots, on simulated data (`simulate_gwas()`). (**A**) `volcano_plot()`: signed effect against −log~10~ *P*, coloured by MAF class. (**B**) `region_plot()` of the *LDLR* locus, whose lead is a rare variant (triangle): points coloured by r² with the lead, shaped by MAF class, with the effect track and gene track below. (**C**) `miami_plot()` of two separately simulated cohorts, each with its \|β\| track. Script: `validation/bioinformatics_figures.R`.](figure_s1.png){width="100%"}

# S2 Artefact screen across six FinnGen endpoints

FinnGen release 12 endpoints (REGENIE, 21.3 million variants each) [@kurki2023finngen]: pure hypercholesterolaemia (E4_HYPERCHOL; 42,985 cases, 420,066 controls), atrial fibrillation and flutter (I9_AF; 63,532 / 252,810), major coronary heart disease event (I9_CHD; 56,650 / 443,698), psoriasis (L12_PSORIASIS; 12,760 / 482,181), gout (M13_GOUT; 12,342 / 315,115) and type 2 diabetes (T2D; 82,878 / 403,489). Loci are lead variants at *P* < 5 × 10^−8^ clumped by distance (±500 kb). Script: `validation/finngen.R`.

**Supplementary Table S1.** Lead variants flagged by `find_artifacts()` (reported and crude odds ratios differ at least ten-fold, and by at least three standard errors of β). Of 850 leads, these 7 were flagged; all are below 0.1% MAF (20 leads in all). The crude odds ratio is that implied by the case and control allele frequencies.

| Endpoint | Variant (GRCh38) | Nearest gene | MAF (%) | *P* | β (SE) | Reported OR | Crude OR | Ratio | SEs |
|---|---|---|---|---|---|---|---|---|---|
| E4_HYPERCHOL | 19:12658985 (rs1408111213) | *MAN2B1* | 0.008 | 5.8 × 10^−15^ | 12.59 (1.61) | 2.9 × 10^5^ | 1.75 | 166,819 | 7.5 |
| E4_HYPERCHOL | 1:53090901 (rs760244876) | *PODN* | 0.042 | 7.3 × 10^−9^ | −4.76 (0.82) | 0.0086 | 0.74 | 86 | 5.4 |
| I9_AF | 4:121109706 (rs758673343) | *TNIP3* | 0.014 | 2.2 × 10^−9^ | 7.60 (1.27) | 2.0 × 10^3^ | 1.49 | 1,335 | 5.7 |
| L12_PSORIASIS | 6:36182083 | *BRPF3* | 0.030 | 1.2 × 10^−9^ | 5.51 (0.91) | 2.5 × 10^2^ | 1.80 | 138 | 5.4 |
| T2D | 11:50425001 | *OR4C45* | 0.023 | 9.1 × 10^−9^ | 9.62 (1.67) | 1.5 × 10^4^ | 1.12 | 13,501 | 5.7 |
| T2D | 11:49665831 (rs553200150) | *OR4C13* | 0.023 | 1.2 × 10^−8^ | 9.54 (1.67) | 1.4 × 10^4^ | 1.12 | 12,443 | 5.6 |
| T2D | 11:55084039 | *TRIM48* | 0.022 | 4.8 × 10^−8^ | 8.46 (1.55) | 4.7 × 10^3^ | 1.13 | 4,183 | 5.4 |

The three type 2 diabetes flags lie within 5.5 Mb on chromosome 11 with identical case frequencies and are probably one carrier haplotype.

**Thresholds.** Among the 843 unflagged leads, the largest ratio was 8.9 (a lead below 0.1% MAF, 4.2 SEs); among the flagged ones the smallest was 86. Lowering the ratio threshold to 3 would add one lead; raising it to 30 would remove none. A rule on standard errors alone would have flagged leads that are not artefacts: 83 leads are at least 3 SEs from their crude odds ratio and 3 are at least 6 SEs, including *PITX2* rs1906611 in atrial fibrillation (9.4 SEs, ratio 1.12) and *DUSP9* rs4898364 in type 2 diabetes (7.3 SEs, ratio 1.04), both common, well-established loci whose estimates are simply precise. The default rule therefore requires both a large ratio and a disagreement beyond the noise.

# S3 The detection boundary's standard-error model

`effect_vs_maf()` assumes the standard error of β at minor allele frequency *f* is *c*/√(2*f*(1 − *f*)) with one constant *c* per study, estimated as the median of SE × √(2*f*(1 − *f*)) over all variants.

**Supplementary Table S2.** Median of SE × √(2*f*(1 − *f*)) in each MAF bin, as a multiple of *c*, in the six endpoints. Above MAF 0.03% the model holds within 5%; below 0.01% the standard error is about 20% larger than modelled, so the boundary there is slightly optimistic (it understates the smallest detectable effect).

| MAF bin | E4_HYPERCHOL | I9_AF | I9_CHD | L12_PSORIASIS | M13_GOUT | T2D |
|---|---|---|---|---|---|---|
| < 0.01% | 1.19 | 1.21 | 1.19 | 1.18 | 1.20 | 1.18 |
| 0.01--0.03% | 1.09 | 1.11 | 1.10 | 1.09 | 1.10 | 1.09 |
| 0.03--0.1% | 1.04 | 1.04 | 1.04 | 1.03 | 1.05 | 1.04 |
| 0.1--0.3% | 1.02 | 1.02 | 1.02 | 1.01 | 1.02 | 1.02 |
| 0.3--1% | 1.00 | 1.01 | 1.01 | 1.00 | 1.01 | 1.00 |
| 1--5% | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| 5--20% | 0.99 | 1.00 | 0.99 | 0.99 | 1.00 | 0.99 |
| 20--50% | 0.99 | 0.99 | 0.99 | 0.99 | 0.99 | 0.99 |
| *c* | 0.0053 | 0.0061 | 0.0050 | 0.0091 | 0.0096 | 0.0042 |
| Loci | 72 | 177 | 113 | 68 | 28 | 392 |

In E4_HYPERCHOL, with *c* = 0.0053, the smallest odds ratio detectable with 80% power at *P* < 5 × 10^−8^ is 2.1 at MAF 0.1%, 1.27 at 1% and 1.05 at 50%.

# S4 Speed

**Supplementary Table S3.** Timings on FinnGen E4_HYPERCHOL (21,326,596 variants) on a 10-core Apple M4 laptop with 32 GB of memory, macOS, R 4.6.2. Upper rows: `validation/benchmark.R finngen`, fastest of three runs (two for saving) after a warm-up; the whole run, which reads every column and draws every plot, peaked at 10.9 GB of memory including the 3.15 GB input table. Lower rows: `validation/compare_tools.R`, one cold run per tool in a fresh R session, from a data frame already in memory to a 12 × 6.5 in, 150 dpi PNG with each package's defaults (ragg device).

| Step | Time (s) |
|---|---|
| Read the file (`data.table::fread()`, all columns) | 18.0 |
| `standardise_sumstats()` | 1.8 |
| `manhattan()`, build (includes standardisation) | 3.8 |
| Save as PNG / PDF | 1.1 / 4.0 |
| `qq_plot()` / `volcano_plot()` / `effect_vs_maf()`, build | 3.0 / 4.9 / 8.2 |
| **Data frame to PNG, cold run** | |
| maffect 0.1.0 | 8.1 |
| topr 2.0.4 [@juliusdottir2023topr] | 69.3 |
| CMplot 4.5.1 [@yin2021rmvp] | 85.9 |
| qqman 0.1.9 [@turner2018qqman] | 93.2 |

Much of the difference is probably thinning: maffect draws variants below the lowest threshold at one point per cell of a fine grid, so it renders far fewer points.

# S5 Colour vision deficiency

Colours were transformed to simulate protanopia, deuteranopia and tritanopia at full severity [@machado2009cvd], and pairwise distances measured as ΔE in OKLab × 100. Script: `validation/cvd_check.R`. LocusZoom.js values are its default LD bins (statgen/locuszoom, `esm/layouts/index.js`); locuszoomr values are its default `LD_scheme` (version 1.2.0).

**Supplementary Table S4.** Smallest pairwise ΔE within each colour set.

| Colour set | Normal | Protan | Deutan | Tritan | Lightness ordered |
|---|---|---|---|---|---|
| maffect MAF classes (4) | 24.0 | 12.5 | 9.2 | 9.8 | n/a |
| maffect r² ramp (5 bins) | 14.5 | 13.3 | 14.1 | 14.3 | yes |
| LocusZoom.js r² bins (5) | 19.6 | 11.3 | 5.3 | 13.7 | no |
| LocusZoom.js bins + lead + no data | 12.7 | 6.9 | 5.3 | 13.0 | n/a |
| locuszoomr r² bins (5) | 23.4 | 4.0 | 7.1 | 13.9 | no |
| locuszoomr bins + lead + no data | 15.8 | 4.0 | 2.0 | 13.9 | n/a |

Under deuteranopia, locuszoomr's lead-variant colour is ΔE 2.0 from its lowest-r² bin. maffect's r² ramp and MAF colours are not used together: in `region_plot()` the MAF class is shown by shape.

# S6 Input formats

`tests/testthat/test-formats.R` reads, unchanged, the binary-trait example outputs shipped with REGENIE [@mbatchou2021regenie] (`example/test_bin_out_firth_Y1.regenie`, 1,000 variants) and SAIGE [@zhou2018saige] (`extdata/output/example_binary.SAIGE.vcf.genotype.txt` and its chromosome X counterpart), and checks that `standardise_sumstats()` returns each tool's own −log~10~ *P* for every row (and, for REGENIE, its allele frequencies). On GLGC 2013 LDL cholesterol [@willer2013lipids] (2,437,751 variants, GRCh37; `validation/glgc.R`), rs7412's *P*-value of 1.2 × 10^−652^, below double precision, is read exactly as −log~10~ *P* = 651.9, and 81 loci reach *P* < 5 × 10^−8^.

# S7 Use of large language models

The package code, tests, documentation, validation scripts, figures and drafts of this note were produced with Anthropic's Claude models (Claude Opus 5.5 and Claude Sonnet 5.5), used through the Claude Code command-line tool, at the author's direction. The author set the goals and design, reviewed the figures at each design iteration, chose between alternatives, and reviewed and edited the code and text. Correctness was checked independently of the models' output by: unit tests (testthat) and `R CMD check --as-cran`; comparison with the example outputs of REGENIE and SAIGE (Section S6); runs on public data (FinnGen, GLGC) with inspection of every figure; the colour-vision checks above; and checking every reference against Crossref, DataCite, PubMed or the publisher's record. No model is an author, and the author takes responsibility for all content.

# References
