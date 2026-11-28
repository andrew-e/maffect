---
title: "maffect: GWAS plots that show effect size and allele frequency and flag implausible rare-variant estimates"
author:
  - Andrew Elmore^1,\*^
date: ""
bibliography: ../paper.bib
csl: oup-author-date.csl
link-citations: true
---

^1^University of Bristol, Bristol, United Kingdom. \*To whom correspondence should be addressed: andrew.elmore@bristol.ac.uk

# Abstract

**Motivation:** Sequencing-based genome-wide association studies (GWAS) report tens of millions of variants and hundreds of loci, many led by rare variants. The Manhattan plot shows only *P*-values, which conflate effect size with allele frequency and hide implausible estimates.

**Results:** maffect is an R package of GWAS plots that place each locus's effect size and confidence interval on the genome axis, colour variants by minor allele frequency, name the nearest gene and draw the study's detection limit. It flags lead variants whose effects disagree with their own case and control allele frequencies. Across six FinnGen endpoints it flagged 7 of the 20 genome-wide significant leads below 0.1% frequency: each reported odds ratio was 86- to 167,000-fold from the one its frequencies imply. It plots 21.3 million variants in 8 s, against 69--93 s for three widely used packages.

**Availability and implementation:** R package (R ≥ 4.1), MIT licence: https://github.com/andrew-e/maffect, archived at Zenodo (DOI: [to be added]).

**Contact:** andrew.elmore@bristol.ac.uk

**Supplementary information:** Supplementary data are available at *Bioinformatics* online.

# 1 Introduction

GWAS results are almost always summarised in a Manhattan plot: each variant's −log~10~ *P* against its position, so that associated regions rise as towers. The plot shows where the evidence is, but not what readers ask next: how large the effect is, whether a common or a rare variant carries it, and which gene is nearby. Power depends on effect size and allele frequency together, so rare variants reach significance only with large effects and common ones with small effects [@manolio2009missing]; a *P*-value alone cannot tell them apart. This mattered little when GWAS found a handful of common-variant loci. Biobank-scale and sequencing-based studies now include rare variants and find hundreds of loci: FinnGen release 12 tests 21.3 million variants per endpoint [@kurki2023finngen].

Existing tools leave effect size and frequency off the genome-wide figure. qqman [@turner2018qqman], CMplot [@yin2021rmvp], ggmanh [@lee2021ggmanh] and topr [@juliusdottir2023topr] draw Manhattan plots with styling, axis rescaling, multi-trait views and gene annotation; LocusZoom [@pruim2010locuszoom] is the standard for single regions. Manhattan++ [@grace2019manhattanpp] sets a table of lead-variant odds ratios and frequencies beside a transposed Manhattan heatmap, and trumpet plots [@corte2023trumpet; @he2023gwaslab] show effect against frequency but discard position.

maffect keeps the Manhattan layout and puts effect size, frequency and gene on the same genome axis, with companion plots that share the encoding. Seeing effect size and frequency together also exposes estimates that cannot be right, which a screen then checks against the data's own allele counts.

# 2 Features

**Input.** `standardise_sumstats()` recognises the output of PLINK, REGENIE [@mbatchou2021regenie], BOLT-LMM, SAIGE [@zhou2018saige], METAL and the GWAS-SSF standard; any column can also be named. *P*-values below double precision are converted exactly on the log scale (rs7412 in GLGC LDL cholesterol: *P* = 1.2 × 10^−652^ [@willer2013lipids]), and those stored as zero are recovered from β/SE. Unit tests check −log~10~ *P* against the example outputs shipped with REGENIE and SAIGE.

**The Manhattan plot** (Fig. 1A). Significant variants are coloured in four minor allele frequency (MAF) classes (< 0.1%, 0.1--1%, 1--5%, ≥ 5%), chosen to stay distinguishable under simulated protanopia, deuteranopia and tritanopia [@machado2009cvd] (Supplementary Table S4). Beneath the chromosome axis, an aligned track shows the effect of each locus's lead variant with its 95% confidence interval, as \|β\| per copy of the trait-increasing allele, since the sign only reflects which allele was reported; signed effects are optional. Loci are clumped by distance (±500 kb) and labelled with the nearest protein-coding gene from bundled Ensembl annotations [@dyer2025ensembl], or the user's labels. When labels must be rationed, they alternate between the most significant remaining locus and the one with the largest remaining effect, so elevated rare variants are named. Within a locus, allele frequencies bound linkage disequilibrium (LD): for MAFs *f*~1~ ≤ *f*~2~, *r* ≤ √(*f*~1~(1 − *f*~2~)/(*f*~2~(1 − *f*~1~))) [@vanliere2008r2]. The track uses this to add, without an LD panel, the strongest variant of another frequency class when LD with the lead cannot explain its signal. The −log~10~ *P* axis is log-compressed above 2.5 times the significance line only when the data go well beyond it, and the effect axis breaks likewise for outlying effects.

**Effect against frequency** (Fig. 1B). `effect_vs_maf()` plots \|β\| against MAF with the study's detection limit: the smallest effect detectable with a chosen power (80% by default) at the significance threshold α, (*z*~1−α/2~ + *z*~power~) × SE [@sham2014power]. The typical standard error at frequency *f* is taken as *c*/√(2*f*(1 − *f*)), where *c* absorbs sample size, case--control balance and test calibration and is estimated as the median of SE × √(2*f*(1 − *f*)), so no sample size is needed. In six FinnGen endpoints this quantity stays within 5% of *c* above MAF 0.03% and rises to 1.2*c* below 0.01%, where the curve is slightly optimistic (Supplementary Table S2). An empty region under the curve means "too small to detect", not "absent".

**Artefact screen.** For case--control statistics that report allele frequencies in cases and controls (FinnGen, SAIGE), the two frequencies imply a crude odds ratio. Covariate adjustment moves an odds ratio, but not by orders of magnitude. `find_artifacts()` compares the reported and crude odds ratios at each locus's lead variant and flags a disagreement that is at least ten-fold and at least three standard errors of β. Standard errors alone are not a criterion: at a precise common variant, adjustment that moves the odds ratio by a few per cent is already many standard errors. Every plot rings flagged variants. The screen is a prompt to check the estimate, not a test.

**Other plots** (Supplementary Fig. S1). `region_plot()` colours variants by r² with the lead, from LDlink [@machiela2015ldlink] or the user's table, using a single-hue ramp that stays distinguishable under simulated colour vision deficiency where the default palettes of LocusZoom.js and locuszoomr do not (Supplementary Table S4), and shapes them by MAF class: a rare variant cannot be in strong LD with a common lead, so a pale rare-variant shape standing high is a signal of its own. `volcano_plot()`, `miami_plot()` and `forest_plot()` compare effects within and between studies, and `qq_plot()` draws one curve and genomic inflation factor per MAF class, because rare-variant tests are often calibrated differently.

**Implementation.** maffect is written in R on ggplot2, patchwork and ggrepel [@wickham2016ggplot2; @pedersen_patchwork; @slowikowski_ggrepel] and returns editable plot objects. Variants below the lowest threshold are thinned to one point per cell of a fine grid, invisible at print sizes, so that tens of millions of variants plot in seconds. The package passes `R CMD check`, and GitHub Actions runs it on Linux, macOS and Windows.

# 3 Application

**Pure hypercholesterolaemia.** FinnGen release 12 E4_HYPERCHOL (42,985 cases, 420,066 controls; REGENIE) has 72 loci at *P* < 5 × 10^−8^, 14 of them led by variants below 1% MAF (Fig. 1A). The QQ plot by frequency class shows the inflation is not uniform: λ = 1.25 for common variants and 1.05 below 0.1% MAF. In Fig. 1B two rare leads stand far above the detection curve, near *MAN2B1* and *PODN*, and `find_artifacts()` flags exactly these. The *MAN2B1* variant (MAF 0.008%, *P* = 5.8 × 10^−15^) has β = 12.6 (SE 1.61), an odds ratio of about 2.9 × 10^5^, while its case and control frequencies imply 1.75; the *PODN* variant (MAF 0.04%, *P* = 7.3 × 10^−9^) has β = −4.76 against a crude log odds ratio of −0.30. In a conventional Manhattan plot both are unremarkable towers of moderate height.

**Six endpoints.** The screen was run on five more FinnGen endpoints, chosen to span sample sizes and architectures: type 2 diabetes, coronary heart disease, atrial fibrillation, gout and psoriasis. Of 850 lead variants, 7 were flagged, all among the 20 leads below 0.1% MAF (Supplementary Table S1). For every flagged lead the case and control frequencies imply an odds ratio between 0.74 and 1.80, against reported odds ratios 86- to 167,000-fold away; the largest disagreement among unflagged leads was 8.9-fold, so the result does not hinge on the threshold. Three of the flags, in type 2 diabetes, lie within 5.5 Mb of each other on chromosome 11 with identical case frequencies and are probably one carrier haplotype. A rule based on standard errors alone would also have flagged two well-established common-variant leads, *PITX2* in atrial fibrillation and *DUSP9* in type 2 diabetes, whose odds ratios differ from the crude ones by 12% and 4%. Why these rare-variant estimates are inflated was not examined; the screen identifies estimates that the data's own allele counts do not support, and a third of the ultra-rare leads in these endpoints are among them.

**Speed.** On a 10-core Apple M4 laptop with 32 GB of memory, `manhattan()` built the 21.3-million-variant plot in 3.8 s and saved it as a PNG in 1.1 s. In a single cold run from a data frame in memory to a PNG, maffect took 8 s, and topr, CMplot and qqman with their defaults took 69, 86 and 93 s (Supplementary Table S3).

# 4 Discussion

maffect shows, on the figure readers already look at, the two quantities that decide how a GWAS signal should be read, and makes estimates that cannot be right visible. The nearest gene is not necessarily the causal gene, loci are defined by distance rather than conditional analysis, and lead-variant effects are not corrected for winner's curse [@kraft2008curses], which inflates rare variants near the detection limit most; the detection curve marks where that bias is largest. The artefact screen needs case and control allele frequencies, which many summary statistics do not report. maffect is likely to be most useful for reporting sequencing-based GWAS and for checking summary statistics before they are interpreted. All results in this note are reproduced by the scripts in the repository's `validation/` directory.

![FinnGen release 12 pure hypercholesterolaemia (21.3 million variants), default settings. (**A**) `manhattan()`. Top: −log~10~ *P*, log-compressed above 20; coloured points reach *P* < 5 × 10^−8^, by MAF class. Bottom: \|β\| (log odds ratio) of each locus's lead variant with its 95% confidence interval; the axis breaks at 0.5. (**B**) `effect_vs_maf()`. The curve is the smallest effect detectable with 80% power at *P* < 5 × 10^−8^. In both panels, black rings mark the two leads whose effects disagree with their own case and control allele frequencies (near *MAN2B1* and *PODN*).](figure1.png){width="100%"}

# Acknowledgements

The author thanks the participants and investigators of the FinnGen study and the Global Lipids Genetics Consortium for making their summary statistics public. The software, tests and documentation were developed with the assistance of large language models (Anthropic Claude Opus 5.5 and Sonnet 5.5, through Claude Code) at the author's direction; their use is documented in Supplementary Section S6. The author reviewed and edited all code and text and takes responsibility for the content.

# Funding

[Funding information needed.]

*Conflict of interest:* none declared.

# Data availability

The FinnGen release 12 summary statistics are public at https://www.finngen.fi/en/access_results, and the GLGC 2013 summary statistics at http://csg.sph.umich.edu/willer/public/lipids2013/. The scripts and their outputs are in the `validation/` directory of https://github.com/andrew-e/maffect.

# References
