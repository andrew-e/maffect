# Column detection and standardisation of GWAS summary statistics.
#
# Every user-facing function accepts summary statistics as they come out of the
# common GWAS tools (PLINK, REGENIE, BOLT-LMM, SAIGE, GWAS-SSF, METAL, ...) and
# guesses the columns. Any guess can be overridden by naming the column.

.aliases <- list(
  chr = c("chr", "chrom", "chromosome", "#chrom", "#chr", "chr_name",
          "chromosome_name", "hg19chrc", "chrom_b37", "chrom_b38"),
  pos = c("pos", "bp", "position", "base_pair_location", "genpos", "bp_hg19",
          "bp_hg38", "pos_b37", "pos_b38", "pos_hg19", "pos_hg38", "basepair",
          "physical_position", "start"),
  p = c("p", "pval", "p_value", "pvalue", "p.value", "p-value", "p_bolt_lmm",
        "p_bolt_lmm_inf", "p_wald", "p_lrt", "frequentist_add_pvalue",
        "all_inv_var_meta_p", "pval_nominal", "gc_pvalue"),
  log10p = c("log10p", "log10_p", "mlogp", "neglog10p", "neglog10_p", "neg_log10_p",
             "mlog10p", "minus_log10_p", "neg_log_10_p_value", "-log10p",
             "-log10(p)", "log10_pval", "lp"),
  beta = c("beta", "b", "effect", "beta_hat", "effect_size", "est", "estimate",
           "frequentist_add_beta_1", "all_inv_var_meta_beta", "log_or", "logor",
           "lnor", "beta_1"),
  or = c("or", "odds_ratio", "oddsratio"),
  se = c("se", "standard_error", "sebeta", "se_beta", "stderr", "std_err",
         "std_error", "frequentist_add_se_1", "all_inv_var_meta_sebeta", "se_1",
         "log_or_se", "se_log_or"),
  maf = c("maf", "minor_allele_frequency", "minor_af"),
  eaf = c("eaf", "effect_allele_frequency", "a1freq", "a1_freq", "freq1",
          "freq", "af", "af_alt", "alt_af", "alt_freq", "af_allele2", "a1_af",
          "freq_tested_allele", "freq_a1", "effect_allele_freq", "frq", "af1",
          "all_meta_af", "frequency"),
  snp = c("rsid", "snp", "rs", "rs_id", "rsids", "markername", "snpid",
          "snp_id", "variant_id", "id", "markerid", "marker", "variant",
          "marker_name"),
  # Alleles are read only where they are needed (forest_plot(compare = )).
  # ALLELE2 is the other allele in METAL output but the effect allele in
  # SAIGE's, so SAIGE output (recognised by its AF_Allele2 column) is left
  # alone unless the columns are named.
  ea = c("ea", "effect_allele", "a1", "allele1", "tested_allele", "alt", "alt_allele"),
  oa = c("oa", "nea", "other_allele", "non_effect_allele", "a2", "allele0", "allele2",
         "ax", "ref", "ref_allele"),
  # Case and control allele frequencies are read only where the artefact
  # check needs them (find_artifacts() and the plots' flag layers).
  af_case = c("af_case", "af_cases", "af_alt_cases", "case_af", "freq_case"),
  af_ctrl = c("af_ctrl", "af_control", "af_alt_controls", "ctrl_af", "freq_ctrl")
)

.chr_levels <- c(as.character(1:22), "X", "Y", "XY", "MT")

# Return the column of `data` to use for `field`: the user's choice if given,
# otherwise the first alias that matches (case-insensitively), otherwise NULL.
.find_column <- function(data, field, user_column = NULL) {
  column_names <- names(data)
  if (!is.null(user_column)) {
    if (!is.character(user_column) || length(user_column) != 1L ||
          !user_column %in% column_names) {
      stop(sprintf("Column '%s' (given for `%s`) is not in the data.",
                   paste(user_column, collapse = ", "), field), call. = FALSE)
    }
    return(user_column)
  }
  lower_names <- tolower(column_names)
  for (alias in .aliases[[field]]) {
    matching <- which(lower_names == alias)
    if (length(matching)) return(column_names[matching[1L]])
  }
  return(NULL)
}

.normalise_chr <- function(chromosomes) {
  # Work on the distinct values only: tens of millions of rows, ~25 values.
  chr_factor <- factor(chromosomes)
  chr_names <- toupper(sub("^chr", "", trimws(levels(chr_factor)), ignore.case = TRUE))
  chr_names[chr_names == "23"] <- "X"
  chr_names[chr_names == "24"] <- "Y"
  chr_names[chr_names == "25"] <- "XY"
  chr_names[chr_names %in% c("26", "M")] <- "MT"
  return(chr_names[as.integer(chr_factor)])
}

.chr_pos_id <- function(chr, pos) {
  return(paste(chr, format(pos, scientific = FALSE, trim = TRUE), sep = ":"))
}

# Variant IDs for rows `rows` of standardised data: the data's own IDs, or,
# when there was no ID column, "chr:pos" built for these rows only.
.variant_id <- function(sumstats, rows = seq_len(nrow(sumstats))) {
  if ("snp" %in% names(attr(sumstats, "columns"))) return(sumstats$snp[rows])
  return(.chr_pos_id(sumstats$chr[rows], sumstats$pos[rows]))
}

# The row of standardised data `sumstats` for each row of a table naming
# variants by `snp` and/or `chr` + `pos` (NA where none). Variant IDs are
# matched first; rows still unmatched are matched by position, compared as
# numbers, and only among rows at a listed position, so that millions of
# positions are never pasted into text. With `unique_pos = TRUE`, a position
# held by more than one variant (in `sumstats` or in the table) is ambiguous
# without alleles and stays NA.
.match_variants <- function(variant_table, sumstats, unique_pos = FALSE) {
  matched_rows <- rep(NA_integer_, nrow(variant_table))
  if ("snp" %in% names(variant_table)) {
    table_ids <- as.character(variant_table$snp)
    table_ids[table_ids %in% c(".", "")] <- NA
    matched_rows <- match(table_ids, .variant_id(sumstats), incomparables = NA)
  }
  unmatched <- which(is.na(matched_rows))
  if (length(unmatched) && all(c("chr", "pos") %in% names(variant_table))) {
    pos <- as.numeric(variant_table$pos[unmatched])
    table_keys <- paste(.normalise_chr(variant_table$chr[unmatched]), pos)
    candidates <- which(sumstats$pos %in% pos)
    candidate_keys <- paste(sumstats$chr[candidates], sumstats$pos[candidates])
    position_matches <- candidates[match(table_keys, candidate_keys)]
    if (unique_pos) {
      all_table_keys <- paste(.normalise_chr(variant_table$chr), as.numeric(variant_table$pos))
      position_matches[table_keys %in% candidate_keys[duplicated(candidate_keys)] |
                         table_keys %in% all_table_keys[duplicated(all_table_keys)]] <- NA
    }
    matched_rows[unmatched] <- position_matches
  }
  return(matched_rows)
}

# -log10(P) from a z statistic, computed on the log scale so that it never
# underflows (a z of 40 is P ~ 1e-350, below the smallest double).
.logp_from_z <- function(z_score) {
  return(-(stats::pnorm(-abs(z_score), log.p = TRUE) + log(2)) / log(10))
}

# -log10(P) from P-values written as text in scientific notation, exact even
# below the smallest double ("1.24e-652" -> 651.9). NA where not parseable.
.logp_from_text <- function(p_text) {
  p_text <- trimws(as.character(p_text))
  parseable <- grepl("^[0-9]*\\.?[0-9]+[eE][-+]?[0-9]+$", p_text)
  out <- rep(NA_real_, length(p_text))
  mantissa <- as.numeric(sub("[eE].*$", "", p_text[parseable]))
  exponent <- as.numeric(sub("^.*[eE]", "", p_text[parseable]))
  out[parseable] <- ifelse(mantissa > 0, -(log10(mantissa) + exponent), NA_real_)
  return(out)
}

#' Standardise GWAS summary statistics
#'
#' Finds the chromosome, position, P-value, effect size, standard error, allele
#' frequency and variant ID columns in a table of summary statistics, and returns
#' them under fixed names. Column names from PLINK, REGENIE, BOLT-LMM, SAIGE,
#' METAL and the GWAS-SSF standard are recognised automatically; any column can
#' be named explicitly instead.
#'
#' @param data A data frame of GWAS summary statistics, one row per variant.
#' @param chr,pos,p,beta,se,snp Optional column names (strings) overriding the
#'   automatic detection. `p` may also be a column of -log10(P) values if it is
#'   named like one (e.g. `LOG10P`); use `log10p` to say so explicitly.
#' @param log10p Optional name of a column holding -log10(P).
#' @param or Optional name of an odds-ratio column, used (on the log scale) when
#'   there is no beta column.
#' @param maf Optional name of a minor allele frequency column.
#' @param eaf Optional name of an effect (tested) allele frequency column.
#' @param effect_allele How to orient effects. `"minor"` (the default) flips the
#'   sign of beta wherever the effect allele is the major allele, so every effect
#'   reads "per copy of the minor allele" and has the same meaning across the
#'   plot. This needs an effect allele frequency column; without one effects are
#'   used as given. `"as_is"` never flips.
#' @param ea,oa Optional names of the effect (tested) and other allele columns.
#'   When both are given, the output gains `allele` and `other_allele` columns:
#'   the allele each effect is per (after any flip to the minor allele) and the
#'   other allele. `forest_plot(compare = )` uses them to align two GWAS.
#' @param keep Names of any other columns to carry through unchanged (e.g. a
#'   column of gene names to label hits with).
#' @param ccafs If `TRUE`, also look for case and control allele frequency
#'   columns (FinnGen's `af_alt_cases`/`af_alt_controls`, SAIGE's
#'   `AF_case`/`AF_ctrl`) and, when both are found, carry them as `af_case`
#'   and `af_ctrl`, folded to the same orientation as beta. [find_artifacts()]
#'   and the plots' artefact flags use them; standardising a large file once
#'   with `ccafs = TRUE` avoids reading it again for each plot.
#' @param quiet If `TRUE`, don't report which columns were used.
#'
#' @return A data frame with columns `chr` (character: 1-22, X, Y, XY, MT),
#'   `pos`, `snp`, `logp` (-log10 P), `beta`, `se`, `maf`, any `keep`
#'   columns, and (with `ccafs = TRUE`) `af_case` and `af_ctrl` when the input
#'   has both, plus the attribute `"columns"` recording which input columns were
#'   used. `beta`, `se` and `maf` are `NA` when the input has no such column.
#' @export
#' @examples
#' gwas <- simulate_gwas(n_variants = 2e4)
#' head(standardise_sumstats(gwas))
standardise_sumstats <- function(data, chr = NULL, pos = NULL, p = NULL,
                                 beta = NULL, se = NULL, snp = NULL,
                                 log10p = NULL, or = NULL, maf = NULL,
                                 eaf = NULL, ea = NULL, oa = NULL,
                                 effect_allele = c("minor", "as_is"),
                                 keep = NULL, ccafs = FALSE, quiet = TRUE) {
  return(.standardise(data, chr = chr, pos = pos, p = p, beta = beta, se = se, snp = snp,
                      log10p = log10p, or = or, maf = maf, eaf = eaf, ea = ea, oa = oa,
                      effect_allele = effect_allele, keep = keep, ccafs = ccafs, quiet = quiet))
}

# The work of standardise_sumstats(). With `ids = FALSE`, variants are not
# named "chr:pos" when the data have no ID column: building those names for
# millions of rows is slow, and only labelled loci need them (.variant_id()).
# With `alleles = TRUE`, allele columns are looked for (and, when both are
# found, carried as `allele` and `other_allele`); otherwise only when named.
# With `ccafs = TRUE`, case and control allele frequency columns are looked
# for too, and carried (folded to the same orientation as beta) when both are
# found; the plots' artefact flags and find_artifacts() use them.
.standardise <- function(data, chr = NULL, pos = NULL, p = NULL,
                         beta = NULL, se = NULL, snp = NULL,
                         log10p = NULL, or = NULL, maf = NULL,
                         eaf = NULL, ea = NULL, oa = NULL,
                         effect_allele = c("minor", "as_is"),
                         keep = NULL, quiet = TRUE, ids = TRUE, alleles = FALSE,
                         ccafs = FALSE) {
  if (inherits(data, "maffect_sumstats") && all(keep %in% names(data))) return(data)
  if (!is.data.frame(data)) stop("`data` must be a data frame.", call. = FALSE)
  effect_allele <- match.arg(effect_allele)
  missing_keep <- setdiff(keep, names(data))
  if (length(missing_keep)) {
    stop("Column(s) not in the data: ", paste(missing_keep, collapse = ", "), call. = FALSE)
  }

  columns <- list(
    chr = .find_column(data, "chr", chr),
    pos = .find_column(data, "pos", pos),
    p = .find_column(data, "p", p),
    log10p = .find_column(data, "log10p", log10p),
    beta = .find_column(data, "beta", beta),
    or = .find_column(data, "or", or),
    se = .find_column(data, "se", se),
    maf = .find_column(data, "maf", maf),
    eaf = .find_column(data, "eaf", eaf),
    snp = .find_column(data, "snp", snp)
  )
  if (alleles || !is.null(ea) || !is.null(oa)) {
    is_saige <- "af_allele2" %in% tolower(names(data))
    find_allele <- function(field, user_column) {
      return(if (is.null(user_column) && is_saige) NULL else .find_column(data, field, user_column))
    }
    columns$ea <- find_allele("ea", ea)
    columns$oa <- find_allele("oa", oa)
  }
  if (ccafs) {
    columns$af_case <- .find_column(data, "af_case", NULL)
    columns$af_ctrl <- .find_column(data, "af_ctrl", NULL)
    # Both or neither: one frequency alone cannot be checked against anything.
    if (is.null(columns$af_case) || is.null(columns$af_ctrl)) {
      columns$af_case <- columns$af_ctrl <- NULL
    }
  }
  if (is.null(columns$chr) || is.null(columns$pos)) {
    stop("Could not find chromosome and position columns; name them with ",
         "`chr =` and `pos =`.", call. = FALSE)
  }
  if (is.null(columns$p) && is.null(columns$log10p)) {
    stop("Could not find a P-value column; name it with `p =` (or `log10p =`).",
         call. = FALSE)
  }
  # REGENIE writes one row per test (ADD, DOM, REC, ...) when asked for more
  # than the additive model; mixing them would plot each variant several times.
  test_column <- names(data)[tolower(names(data)) == "test"]
  if (length(test_column) == 1L) {
    tests <- unique(data[[test_column]])
    if (length(tests) > 1L && "ADD" %in% tests) {
      if (!quiet) {
        message("Keeping the additive (TEST == \"ADD\") rows of ", length(tests), " tests.")
      }
      data <- data[data[[test_column]] %in% "ADD", , drop = FALSE]
    }
  }
  n_rows <- nrow(data)
  numeric_column <- function(column_name) {
    return(if (is.null(column_name)) rep(NA_real_, n_rows) else as.numeric(data[[column_name]]))
  }

  out <- data.frame(
    chr = .normalise_chr(data[[columns$chr]]),
    pos = numeric_column(columns$pos),
    stringsAsFactors = FALSE
  )
  out$snp <- if (!is.null(columns$snp)) {
    as.character(data[[columns$snp]])
  } else if (ids) {
    .chr_pos_id(out$chr, out$pos)
  } else {
    rep(NA_character_, nrow(out))
  }

  # Effect size: beta, or log(OR).
  out$beta <- if (!is.null(columns$beta)) numeric_column(columns$beta) else
    if (!is.null(columns$or)) log(numeric_column(columns$or)) else NA_real_
  out$se <- numeric_column(columns$se)

  # Allele frequency: MAF directly, or folded from the effect allele frequency.
  eaf_values <- numeric_column(columns$eaf)
  out$maf <- if (!is.null(columns$maf)) numeric_column(columns$maf) else eaf_values
  out$maf <- pmin(out$maf, 1 - out$maf)
  flip <- if (effect_allele == "minor" && !is.null(columns$eaf)) {
    !is.na(eaf_values) & eaf_values > 0.5
  }
  if (!is.null(flip)) out$beta[flip] <- -out$beta[flip]
  if (!is.null(columns$af_case)) {
    # Frequencies of the effect (tested) allele among cases and among
    # controls, folded to the same orientation as beta (the minor allele where
    # the effect allele frequency says it is), so that the crude odds ratio
    # computed from them is comparable with the reported estimate.
    fold <- function(freq) if (is.null(flip)) freq else ifelse(flip, 1 - freq, freq)
    out$af_case <- fold(numeric_column(columns$af_case))
    out$af_ctrl <- fold(numeric_column(columns$af_ctrl))
  }
  if (!is.null(columns$ea) && !is.null(columns$oa)) {
    effect_alleles <- toupper(as.character(data[[columns$ea]]))
    other_alleles <- toupper(as.character(data[[columns$oa]]))
    # A PLINK 2 A1 column can equal REF: then the other allele is unknown.
    same_allele <- !is.na(effect_alleles) & effect_alleles == other_alleles
    effect_alleles[same_allele] <- NA
    other_alleles[same_allele] <- NA
    if (!is.null(flip)) {
      flipped_effect_alleles <- effect_alleles[flip]
      effect_alleles[flip] <- other_alleles[flip]
      other_alleles[flip] <- flipped_effect_alleles
    }
    out$allele <- effect_alleles
    out$other_allele <- other_alleles
  }

  # -log10(P). Prefer an explicit -log10 column; otherwise transform P. P-values
  # too small for a double (they read as zero) are recovered exactly from their
  # text if the column was read as text, and otherwise from beta / se.
  if (!is.null(columns$log10p)) {
    out$logp <- numeric_column(columns$log10p)
    # A column of log10(P) (mostly negative) rather than -log10(P). Counting
    # is much faster than a median on millions of rows.
    if (mean(out$logp < 0, na.rm = TRUE) > 0.5) {
      out$logp <- -out$logp
      if (!quiet) message("Column '", columns$log10p, "' holds log10(P); using its negative.")
    }
  } else {
    raw_p <- data[[columns$p]]
    p_values <- if (is.numeric(raw_p)) raw_p else suppressWarnings(as.numeric(as.character(raw_p)))
    if (any(p_values < 0 | p_values > 1, na.rm = TRUE)) {
      stop(sprintf(paste0("Column '%s' has values outside [0, 1]; ",
                          "if it holds -log10(P), pass it as `log10p =`."), columns$p),
           call. = FALSE)
    }
    out$logp <- -log10(p_values)
    zero_rows <- which(p_values == 0)
    if (length(zero_rows) && (is.character(raw_p) || is.factor(raw_p))) {
      out$logp[zero_rows] <- .logp_from_text(raw_p[zero_rows])
      zero_rows <- zero_rows[is.na(out$logp[zero_rows])]
    }
    if (length(zero_rows)) {
      z_score <- out$beta[zero_rows] / out$se[zero_rows]
      recoverable <- is.finite(z_score)
      out$logp[zero_rows[recoverable]] <- .logp_from_z(z_score[recoverable])
      if (!all(recoverable)) {
        out$logp[zero_rows[!recoverable]] <- -log10(.Machine$double.xmin)
        warning(sum(!recoverable), " P-values of exactly 0 could not be recovered from ",
                "beta/se and were set to 1e-308.", call. = FALSE)
      }
    }
  }

  for (keep_column in keep) out[[keep_column]] <- data[[keep_column]]

  is_valid <- out$chr %in% .chr_levels & is.finite(out$pos) & is.finite(out$logp)
  if (any(!is_valid)) {
    if (!quiet) {
      message("Dropped ", sum(!is_valid),
              " variants with missing or non-standard chromosome, position or P-value.")
    }
    out <- out[is_valid, , drop = FALSE]
  }
  rownames(out) <- NULL
  used_columns <- unlist(columns[!vapply(columns, is.null, logical(1))])
  if (!quiet) {
    message("Using columns: ", paste(sprintf("%s = %s", names(used_columns), used_columns),
                                     collapse = ", "))
  }
  attr(out, "columns") <- used_columns
  attr(out, "has_effect") <- any(is.finite(out$beta)) && any(is.finite(out$se))
  attr(out, "has_maf") <- any(is.finite(out$maf))
  attr(out, "has_ccaf") <- !is.null(columns$af_case)
  attr(out, "effect_scale") <- if (is.null(columns$beta) && !is.null(columns$or)) {
    "log_or"
  } else {
    "beta"
  }
  attr(out, "effect_allele") <- if (effect_allele == "minor" && !is.null(columns$eaf)) {
    "minor"
  } else {
    "as_is"
  }
  class(out) <- c("maffect_sumstats", class(out))
  return(out)
}
