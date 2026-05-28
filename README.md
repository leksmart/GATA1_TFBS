# GATA1 Binding Variant Effect Pipeline

## Authors

- **Stephan Menzel** — project lead
- **Oyesola Ojewunmi** — genetic analysis (Part 2)
- **David Adeleke** — pipeline development
- 
Predict how human genetic variants alter **GATA1** transcription-factor binding, by
combining experimental ChIP-seq binding regions, known SNPs, the reference genome,
and JASPAR binding motifs. For every variant that falls inside a GATA1 binding
region, the pipeline computes a motif score for the reference and alternate alleles
and reports the **direction and magnitude of the predicted binding change
(ALT − REF)**.

This repository implements **Part 1** of the broader *GATA1 Binding Genetics*
project: turning binding regions + variants into a ranked list of "effective
variants" (those that change the predicted binding score). The downstream genetic
association analysis (Part 2 — summary scores and regression against erythroid
traits) is out of scope here.

---

## What it does

```
ChIP-seq peaks (BED)  ─┐
                       ├─► SNPs inside peaks ─► REF / ALT sequences ─► JASPAR motif scan ─► Δscore (ALT−REF) ─► CSV + plot
SNPs (dbSNP or Excel) ─┘
```

1. **Load peaks** — read a GATA1 ChIP-seq peak file (BED), standardize to UCSC
   coordinates, optionally restrict to a genomic window.
2. **Get SNPs** — collect variants that overlap the peaks, either from the dbSNP155
   annotation package or from a user-provided Excel sheet.
3. **Build sequences** — for each peak, extract the reference sequence from the
   genome and generate one alternate sequence per single-nucleotide variant.
4. **Scan & score** — scan reference and alternate sequences with JASPAR GATA1 PWMs,
   take the best score per peak for REF and ALT, and report the delta.
5. **Summarize & plot** — write a per-variant effect table and a density plot of the
   score deltas.

---

## Requirements

- **R** (≥ 4.2 recommended)
- **CRAN packages:** `data.table`, `dplyr`, `stringr`, `tibble`, `readr`, `readxl`,
  `ggplot2`
- **Bioconductor packages:**
  - `GenomicRanges`, `IRanges`, `GenomeInfoDb`, `Biostrings`, `BSgenome`
  - `VariantAnnotation`
  - `TFBSTools`
  - `JASPAR2022`
  - `BSgenome.Hsapiens.UCSC.hg38`
  - `BSgenome.Hsapiens.UCSC.hg38.masked`
  - `SNPlocs.Hsapiens.dbSNP155.GRCh38` (only needed for the dbSNP route)

Install Bioconductor dependencies:

```r
install.packages("BiocManager")
BiocManager::install(c(
  "GenomicRanges", "IRanges", "GenomeInfoDb", "Biostrings", "BSgenome",
  "VariantAnnotation", "TFBSTools", "JASPAR2022",
  "BSgenome.Hsapiens.UCSC.hg38", "BSgenome.Hsapiens.UCSC.hg38.masked",
  "SNPlocs.Hsapiens.dbSNP155.GRCh38"
))
```

> **Note:** the genome and dbSNP packages are large (several GB) and download on
> first install.

---

## Input data

All inputs assume the **hg38 / GRCh38** assembly.

| Input | Format | Required | Notes |
|-------|--------|----------|-------|
| GATA1 ChIP-seq peaks | gzipped/plain BED (≥3 cols) | Yes | e.g. ENCODE `ENCFF853VZF.bed.gz`. Cols: chrom, start (0-based), end; optional score (col 5), strand (col 6). |
| SNP list (Excel route) | `.xlsx` | One of the two | Default columns: `chr_name`, `chrom_end` (1-based pos), `snip_id`, `ref`, `alts`. |
| SNP list (dbSNP route) | annotation package | One of the two | Pulled automatically from `SNPlocs.Hsapiens.dbSNP155.GRCh38`. |
| Reference genome | annotation package | Yes | `BSgenome.Hsapiens.UCSC.hg38(.masked)`. |
| Motifs | annotation package | Yes | `JASPAR2022`; PFMs `MA0035.4` (GATA1) and `MA0140.2` (GATA1::TAL1). |

You provide **the BED file**, and **either** an Excel SNP sheet **or** rely on the
dbSNP package. Everything else is supplied by the Bioconductor data packages.

---

## Usage

Edit the paths at the top of `main.R`, then run the whole pipeline:

```r
source("main.R")
```

`main.R` orchestrates the four step scripts. The key choices you make there:

```r
# 1) Load peaks, optionally restricted to a window (default: chr2 ~ BCL11A locus)
peaks <- load_gata1_peaks_bed(
  "path/to/ENCFF853VZF.bed.gz",
  restrict_chr = 2, restrict_start = 60372866, restrict_end = 60572865
)

# 2) Choose ONE SNP source:
snps <- get_snps_from_dbsnp_overlaps(peaks_gr = peaks)          # dbSNP route
# --- or ---
snps <- get_snps_from_excel("path/to/snips.xlsx", sheet = 1,    # Excel route
  colmap = list(chr="chr_name", pos="chrom_end", rsid="snip_id", ref="ref", alt="alts"))
```

> ⚠️ As shipped, `main.R` defines `snps` twice (dbSNP first, then Excel). The **last
> assignment wins**, so the Excel sheet is the active source. Comment out the route
> you are not using to avoid confusion.

The motifs scanned and the score threshold are also set in `main.R`:

```r
pfm <- TFBSTools::getMatrixByID(JASPAR2022, ID = c("MA0035.4", "MA0140.2"))
pwm <- TFBSTools::toPWM(pfm)
hits <- scan_pwms_on_sequences(pwm, seqs, min_score = "80%")
```

---

## Output

- **`motif_delta_summary.csv`** — one row per (motif, peak, rsid, alt allele) with:
  - `ref_max_score` — best motif score across the reference peak sequence
  - `alt_max_score` — best motif score across the alternate sequence
  - `delta` = `alt_max_score − ref_max_score` (positive = stronger predicted binding,
    negative = weaker)
- A **density plot** of the delta distribution, faceted by motif.

"Effective variants" — the project's term for variants that change binding — are
those with a non-zero `delta`.

---

## Repository layout

```
.
├── main.R               # Orchestration: paths, SNP-source choice, motifs, run
├── 1_load_peaks.R       # BED -> standardized GRanges (UCSC, 1-based)
├── 2_get_snps.R         # SNPs from dbSNP overlap OR Excel -> clean schema
├── 3_make_sequences.R   # Per-SNP REF/ALT DNAStringSet (SNVs only by default)
├── 4_scan_and_plot.R    # JASPAR PWM scan, REF-vs-ALT delta, summary + plot
└── README.md
```

---

## Assumptions & limitations

- **SNVs only.** Indels are skipped by default (`replaceLetterAt` is single-base).
- **Coordinate conventions.** BED start is treated as 0-based; the Excel `pos`
  column is treated as 1-based. A REF-base sanity check in `3_make_sequences.R`
  silently skips any variant whose stated reference allele does not match the genome
  — usually a sign of a build or coordinate mismatch.
- **One variant at a time.** No haplotype/combinatorial effects; each alternate
  sequence carries a single variant.
- **Best-score summary.** Effect is the change in the *maximum* motif score over the
  peak, not a position-matched comparison.

---

## Project context

Part of the *GATA1 Binding Genetics* collaboration (Menzel, Ojewunmi, Adeleke;
prototype pipeline by David Adeleke). The long-term scientific question is whether an
individual's genetically determined GATA1 binding influences erythroid traits
(RBC, MCV, MCH, Hb, PCV, HbF%, etc.). This repository produces the variant-effect
list that feeds the downstream weighted summary-score and regression analysis.
