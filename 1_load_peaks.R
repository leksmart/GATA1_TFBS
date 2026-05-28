# ============================================================
# 1_load_peaks.R  ---- Load & standardize BED -> GRanges
# ============================================================

load_gata1_peaks_bed <- function(
    bed_path,
    genome = "hg38",
    restrict_chr = NULL,
    restrict_start = NULL,
    restrict_end = NULL
) {
  stopifnot(file.exists(bed_path))
  if (!requireNamespace("data.table", quietly = TRUE)) stop("Need data.table")
  if (!requireNamespace("GenomicRanges", quietly = TRUE)) stop("Need GenomicRanges")
  if (!requireNamespace("IRanges", quietly = TRUE)) stop("Need IRanges")
  if (!requireNamespace("GenomeInfoDb", quietly = TRUE)) stop("Need GenomeInfoDb")

  # BED: typically 0-based start, 1-based end. We'll convert to 1-based inclusive.
  dt <- data.table::fread(bed_path)
  if (ncol(dt) < 3) stop("BED must have at least 3 columns: chrom, start, end")

  # Keep first 6 if present; otherwise fill
  chrom  <- as.character(dt[[1]])
  start0 <- as.integer(dt[[2]])
  end1   <- as.integer(dt[[3]])
  score  <- if (ncol(dt) >= 5) dt[[5]] else NA
  strand <- if (ncol(dt) >= 6) as.character(dt[[6]]) else "*"

  # Standardize to UCSC chr style
  chrom <- ifelse(grepl("^chr", chrom), chrom, paste0("chr", chrom))
  strand[strand %in% c(".", NA)] <- "*"

  # Convert BED start (0-based) -> 1-based start for IRanges
  start1 <- start0 + 1L

  gr <- GenomicRanges::GRanges(
    seqnames = chrom,
    ranges   = IRanges::IRanges(start = start1, end = end1),
    strand   = strand,
    score    = score
  )

  # Optional restriction
  if (!is.null(restrict_chr)) {
    rchr <- ifelse(grepl("^chr", restrict_chr), restrict_chr, paste0("chr", restrict_chr))
    gr <- gr[GenomicRanges::seqnames(gr) == rchr]
  }
  if (!is.null(restrict_start)) {
    gr <- gr[GenomicRanges::start(gr) >= restrict_start]
  }
  if (!is.null(restrict_end)) {
    gr <- gr[GenomicRanges::end(gr) <= restrict_end]
  }

  # Drop weird ranges
  gr <- gr[GenomicRanges::width(gr) > 0]
  GenomeInfoDb::seqlevelsStyle(gr) <- "UCSC"

  gr
}
