#' Protein-coding gene coordinates
#'
#' Named protein-coding genes from Ensembl, used to label loci with their
#' nearest gene. Built by `data-raw/genes.R`.
#'
#' @format A data frame with columns `chr`, `start`, `end` (1-based, inclusive),
#'   `strand`, `gene` (HGNC symbol) and `gene_id` (Ensembl ID).
#' @source `genes_grch37`: Ensembl GRCh37 release 87.
#'   `genes_grch38`: Ensembl release 116.
#'   <https://ftp.ensembl.org/pub/>
#' @name genes
"genes_grch37"

#' @rdname genes
"genes_grch38"

.gene_table <- function(build) {
  return(switch(build,
                GRCh38 = maffect::genes_grch38,
                GRCh37 = maffect::genes_grch37,
                stop("Unknown build '", build, "'.", call. = FALSE)))
}

# Genes overlapping chr:start-end, from the bundled table for `build` or a
# custom table (columns chr, start, end, gene and optionally strand).
.genes_in_window <- function(chr, start, end, build, genes = NULL) {
  window_genes <- genes %||% .gene_table(build)
  window_genes <- window_genes[.normalise_chr(window_genes$chr) == chr & window_genes$end >= start &
                                 window_genes$start <= end, , drop = FALSE]
  return(data.frame(gene = as.character(window_genes$gene), start = as.numeric(window_genes$start),
                    end = as.numeric(window_genes$end),
                    strand = if (is.null(window_genes$strand)) rep("+", nrow(window_genes)) else
                      as.character(window_genes$strand),
                    stringsAsFactors = FALSE))
}

# Rows for a gene track: first fit, the gene at the lead variant first, then
# by distance from it, so the genes nearest the signal always get a place.
# Each gene takes the span of its body and of its name below it; the name's
# width is estimated (in base pairs) for a panel `width_in` inches wide, as
# text can't be measured before drawing. Genes beyond `max_rows` rows get
# row NA. Returned in that order (nearest first), with each name's position
# and alignment.
.pack_genes <- function(genes, start, end, lead_pos, base_size = 10, max_rows = 6, width_in = 7) {
  if (!nrow(genes)) {
    genes$hjust <- genes$label_x <- numeric(0)
    genes$row <- integer(0)
    return(genes)
  }
  bp_per_in <- (end - start) / width_in
  half_label_width <- nchar(genes$gene) * 0.55 * (.text_size$note * base_size / 72) * bp_per_in *
    1.2 / 2
  midpoint <- (pmax(genes$start, start) + pmin(genes$end, end)) / 2
  # A name that would cross an edge is aligned to it; the rest are centred on
  # their gene.
  genes$hjust <- ifelse(midpoint < start + half_label_width, 0,
                        ifelse(midpoint > end - half_label_width, 1, 0.5))
  genes$label_x <- ifelse(genes$hjust == 0, start, ifelse(genes$hjust == 1, end, midpoint))
  span_start <- pmin(genes$start, genes$label_x - 2 * half_label_width * genes$hjust)
  span_end <- pmax(genes$end, genes$label_x + 2 * half_label_width * (1 - genes$hjust))
  padding <- 0.02 * (end - start)
  distance <- pmax(genes$start - lead_pos, lead_pos - genes$end, 0)
  genes$row <- NA_integer_
  row_spans <- list()   # the occupied spans of each row
  nearest_first <- order(distance, genes$start)
  for (gene_index in nearest_first) {
    fits <- vapply(row_spans, function(spans) {
      return(all(span_start[gene_index] > spans[, 2] + padding |
                   span_end[gene_index] < spans[, 1] - padding))
    }, logical(1))
    row <- which(fits)[1]
    if (is.na(row)) {
      if (length(row_spans) >= max_rows) next
      row_spans[[length(row_spans) + 1L]] <- matrix(c(span_start[gene_index], span_end[gene_index]),
                                                    ncol = 2)
      row <- length(row_spans)
    } else {
      row_spans[[row]] <- rbind(row_spans[[row]], c(span_start[gene_index], span_end[gene_index]))
    }
    genes$row[gene_index] <- row
  }
  return(genes[nearest_first, ])
}

#' Nearest gene to each position
#'
#' For each position, returns the gene whose body contains it, or failing that
#' the gene with the closest end. When a position lies inside several genes, the
#' one whose transcription start site is closest wins.
#'
#' @param chr,pos Chromosomes and base-pair positions (recycled together).
#' @param build Genome build of the positions, `"GRCh38"` or `"GRCh37"`.
#' @param genes Optional custom gene table with columns `chr`, `start`, `end`,
#'   `gene` and (optionally) `strand`, overriding `build`.
#' @param max_distance Positions further than this from every gene get `NA`.
#'
#' @return A data frame with columns `gene` and `distance` (base pairs; 0 inside
#'   a gene).
#' @export
#' @examples
#' nearest_gene(c("1", "19"), c(55050000, 44905000))
nearest_gene <- function(chr, pos, build = c("GRCh38", "GRCh37"), genes = NULL,
                         max_distance = Inf) {
  build <- match.arg(build)
  if (is.null(genes)) genes <- .gene_table(build)
  chr <- .normalise_chr(chr)
  gene_chr <- .normalise_chr(genes$chr)
  strand <- if (is.null(genes$strand)) rep("+", nrow(genes)) else genes$strand
  tss <- ifelse(strand == "-", genes$end, genes$start)
  n_positions <- max(length(chr), length(pos))
  chr <- rep_len(chr, n_positions)
  pos <- rep_len(pos, n_positions)
  gene <- rep(NA_character_, n_positions)
  distance <- rep(NA_real_, n_positions)
  for (position in seq_len(n_positions)) {
    on_chr <- which(gene_chr == chr[position])
    if (!length(on_chr) || !is.finite(pos[position])) next
    gene_distance <- pmax(genes$start[on_chr] - pos[position], pos[position] - genes$end[on_chr], 0)
    best <- on_chr[gene_distance == min(gene_distance)]
    if (length(best) > 1L) best <- best[which.min(abs(tss[best] - pos[position]))]
    if (min(gene_distance) <= max_distance) {
      gene[position] <- genes$gene[best]
      distance[position] <- min(gene_distance)
    }
  }
  return(data.frame(gene = gene, distance = distance, stringsAsFactors = FALSE))
}
