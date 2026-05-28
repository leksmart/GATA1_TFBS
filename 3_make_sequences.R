# ============================================================
# 3_make_sequences.R  ---- Generate ref/alt sequences per SNP
# One SNP at a time; no haplotypes. Returns a DNAStringSet with
# names like: "<peak_id>|REF" and "<peak_id>|<rsid>|ALT:<A>"
# ============================================================

make_peak_id <- function(gr) {
  paste0(as.character(GenomicRanges::seqnames(gr)), ":", GenomicRanges::start(gr), "-", GenomicRanges::end(gr))
}

extract_ref_sequences <- function(peaks_gr, genome_masked) {
  if (!requireNamespace("Biostrings", quietly = TRUE)) stop("Need Biostrings")
  if (!requireNamespace("BSgenome", quietly = TRUE)) stop("Need BSgenome")

  ids <- make_peak_id(peaks_gr)
  seqs <- BSgenome::getSeq(genome_masked, peaks_gr)
  names(seqs) <- ids
  seqs
}

# Build per-SNP ALT sequence for a single peak, without combining SNPs.
# Only supports SNVs by default; set allow_indels=TRUE to attempt (not recommended with replaceLetterAt).
make_ref_alt_for_peak <- function(
    peak_gr_1,
    snps_df,
    genome_masked,
    allow_indels = FALSE
) {
  if (length(peak_gr_1) != 1) stop("peak_gr_1 must be length 1 GRanges")
  if (!requireNamespace("Biostrings", quietly = TRUE)) stop("Need Biostrings")
  if (!requireNamespace("BSgenome", quietly = TRUE)) stop("Need BSgenome")
  if (!requireNamespace("dplyr", quietly = TRUE)) stop("Need dplyr")

  peak_id <- make_peak_id(peak_gr_1)
  chr <- as.character(GenomicRanges::seqnames(peak_gr_1))
  st  <- GenomicRanges::start(peak_gr_1)
  en  <- GenomicRanges::end(peak_gr_1)

  ref_seq <- BSgenome::getSeq(genome_masked, peak_gr_1)
  names(ref_seq) <- paste0(peak_id, "|REF")

  # SNPs inside this peak
  inside <- snps_df |>
    dplyr::filter(chr == !!chr, pos >= !!st, pos <= !!en)

  if (nrow(inside) == 0) {
    return(ref_seq) # only reference
  }

  out <- Biostrings::DNAStringSet(ref_seq)

  for (k in seq_len(nrow(inside))) {
    rsid <- inside$rsid[k]
    pos  <- inside$pos[k]
    ref  <- inside$ref[k]
    alts <- inside$alt[[k]]

    # relative index in the extracted sequence (1-based)
    rel <- (pos - st) + 1L

    ref_base <- as.character(Biostrings::subseq(ref_seq[[1]], rel, rel))
    if (!identical(ref_base, ref)) {
      # Skip mismatched reference
      next
    }

    for (a in alts) {
      if (is.na(a) || a == "") next

      if (!allow_indels) {
        if (nchar(ref) != 1 || nchar(a) != 1) next
        alt_seq <- Biostrings::replaceLetterAt(ref_seq[[1]], rel, a)
      } else {
        # Indels: you'd need IRanges-based edits; placeholder: skip by default
        if (nchar(ref) != 1 || nchar(a) != 1) next
        alt_seq <- Biostrings::replaceLetterAt(ref_seq[[1]], rel, a)
      }

      nm <- paste0(peak_id, "|", rsid, "|ALT:", a)
      out <- append(out, Biostrings::DNAStringSet(alt_seq))
      names(out)[length(out)] <- nm
    }
  }

  out
}

make_all_ref_alt_sequences <- function(peaks_gr, snps_df, genome_masked) {
  if (!requireNamespace("Biostrings", quietly = TRUE)) stop("Need Biostrings")

  all_sets <- vector("list", length(peaks_gr))
  for (i in seq_along(peaks_gr)) {
    all_sets[[i]] <- make_ref_alt_for_peak(peaks_gr[i], snps_df, genome_masked)
    if (i %% 100 == 0) message("Built ref/alt sequences for ", i, " / ", length(peaks_gr), " peaks")
  }
  do.call(c, all_sets)
}
