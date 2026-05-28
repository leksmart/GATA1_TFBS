# ============================================================
# 2_get_snps.R  ---- Get SNPs from dbSNP overlaps or Excel
# Returns one clean schema:
# chr (UCSC chr*), pos (1-based), rsid, ref, alt (character vector per row OR list-col), source
# ============================================================

# Clean, consistent SNP schema constructor
standardize_snp_df <- function(df, source_label) {
  if (!requireNamespace("dplyr", quietly = TRUE)) stop("Need dplyr")
  if (!requireNamespace("stringr", quietly = TRUE)) stop("Need stringr")

  # Expected columns present in df (flexible mapping handled upstream)
  req <- c("chr","pos","rsid","ref","alt")
  missing <- setdiff(req, colnames(df))
  if (length(missing) > 0) stop("Missing required columns: ", paste(missing, collapse=", "))

  out <- df |>
    dplyr::mutate(
      chr  = ifelse(stringr::str_detect(chr, "^chr"), chr, paste0("chr", chr)),
      pos  = as.integer(pos),
      rsid = as.character(rsid),
      ref  = as.character(ref),
      # store alt as list-column of character vector
      alt  = lapply(alt, function(x) {
        if (is.null(x) || length(x) == 0) return(character(0))
        if (is.list(x)) return(as.character(unlist(x)))
        # if comma-separated string
        v <- unlist(strsplit(as.character(x), ",\\s*"))
        v <- v[v != "" & !is.na(v)]
        as.character(v)
      }),
      source = source_label
    ) |>
    dplyr::filter(!is.na(pos), !is.na(ref), ref != "")

  out
}

get_snps_from_dbsnp_overlaps <- function(
    peaks_gr,
    snplocs = SNPlocs.Hsapiens.dbSNP155.GRCh38::SNPlocs.Hsapiens.dbSNP155.GRCh38,
    genome  = BSgenome.Hsapiens.UCSC.hg38::BSgenome.Hsapiens.UCSC.hg38
) {
  stopifnot(inherits(peaks_gr, "GRanges"))
  if (!requireNamespace("VariantAnnotation", quietly = TRUE)) stop("Need VariantAnnotation")
  if (!requireNamespace("GenomeInfoDb", quietly = TRUE)) stop("Need GenomeInfoDb")

  # Make sure styles match
  GenomeInfoDb::seqlevelsStyle(peaks_gr) <- "UCSC"

  gr_snps <- VariantAnnotation::snpsByOverlaps(snplocs, peaks_gr, genome = genome)
  if (length(gr_snps) == 0) {
    return(standardize_snp_df(
      data.frame(chr=character(0), pos=integer(0), rsid=character(0), ref=character(0), alt=I(list())),
      "dbSNP155"
    ))
  }

  # Convert to data.frame with ref/alt fields
  df <- as.data.frame(gr_snps)

  # Typical columns include: seqnames, pos, RefSNP_id, ref_allele, alt_alleles
  if (!all(c("seqnames","pos","RefSNP_id","ref_allele","alt_alleles") %in% colnames(df))) {
    stop("Unexpected snpsByOverlaps output columns; inspect df to map fields.")
  }

  raw <- data.frame(
    chr  = as.character(df$seqnames),
    pos  = as.integer(df$pos),
    rsid = as.character(df$RefSNP_id),
    ref  = as.character(df$ref_allele),
    alt  = df$alt_alleles,  # often list-like
    stringsAsFactors = FALSE
  )

  standardize_snp_df(raw, "dbSNP155")
}

get_snps_from_excel <- function(
    xlsx_path,
    sheet = 1,
    colmap = list(chr="chr_name", pos="chrom_end", rsid="snip_id", ref="ref", alt="alt")
) {
  stopifnot(file.exists(xlsx_path))
  if (!requireNamespace("readxl", quietly = TRUE)) stop("Need readxl")

  df <- readxl::read_excel(xlsx_path, sheet = sheet)
  df <- as.data.frame(df)

  # map columns -> standard names
  needed <- unlist(colmap)
  miss <- setdiff(needed, colnames(df))
  if (length(miss) > 0) stop("Excel missing columns: ", paste(miss, collapse=", "))

  raw <- data.frame(
    chr  = df[[ colmap$chr ]],
    pos  = df[[ colmap$pos ]],
    rsid = df[[ colmap$rsid ]],
    ref  = df[[ colmap$ref ]],
    alt  = df[[ colmap$alt ]],
    stringsAsFactors = FALSE
  )

  standardize_snp_df(raw, "excel")
}
