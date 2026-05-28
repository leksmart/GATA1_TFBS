# Methods

This document describes the computational methods implemented in the GATA1 binding
variant-effect pipeline. The pipeline is written in R and depends on the
Bioconductor genomics stack (`GenomicRanges`, `Biostrings`, `BSgenome`,
`VariantAnnotation`, `TFBSTools`) together with the `JASPAR2022` motif database and
hg38 genome/dbSNP annotation packages. All coordinates are in the **hg38 / GRCh38**
assembly.

The workflow proceeds in four stages, each implemented as a separate script and
orchestrated by `main.R`.

## 1. Loading and standardizing binding regions

GATA1 binding regions are supplied as a BED file derived from a public ChIP-seq
track (for example, an ENCODE CD34+ dataset). The loader (`1_load_peaks.R`,
`load_gata1_peaks_bed`) reads the file with `data.table::fread`, taking the first
three columns as chromosome, start, and end, and using the score (column 5) and
strand (column 6) when present.

Coordinates are normalized for consistency with downstream Bioconductor tools.
Chromosome names are forced to UCSC style (`chr` prefix), missing or `.` strands are
set to `*`, and the BED 0-based start is converted to a 1-based inclusive start for
`IRanges`. The result is a `GRanges` object. The user may optionally restrict the
regions to a genomic window by chromosome, start, and end; the default configuration
in `main.R` restricts to a window on chromosome 2 (around the *BCL11A* locus).
Zero-width ranges are dropped and the sequence-level style is set to UCSC.

## 2. Collecting variants within binding regions

Variants are obtained through one of two interchangeable routes
(`2_get_snps.R`), both producing a single standardized schema with columns
`chr` (UCSC), `pos` (1-based), `rsid`, `ref`, `alt` (a list-column of one or more
alternate alleles per row), and `source`.

**dbSNP overlap route** (`get_snps_from_dbsnp_overlaps`). Using
`VariantAnnotation::snpsByOverlaps`, variants from `SNPlocs.Hsapiens.dbSNP155.GRCh38`
that overlap the binding regions are retrieved against the hg38 genome. The returned
fields (`seqnames`, `pos`, `RefSNP_id`, `ref_allele`, `alt_alleles`) are mapped into
the standard schema. Sequence styles are harmonized to UCSC before overlap so that
peak and SNP coordinates are comparable.

**Excel route** (`get_snps_from_excel`). A user-provided `.xlsx` SNP list is read
with `readxl`. A configurable column map translates the sheet's column names into the
standard schema (by default `chr_name → chr`, `chrom_end → pos`, `snip_id → rsid`,
`ref → ref`, `alts → alt`).

In both routes, `standardize_snp_df` enforces types, ensures the `chr` prefix,
parses comma-separated alternate alleles into a character vector per variant, tags
the data `source`, and removes rows lacking a position or reference allele. As
configured in `main.R`, the Excel assignment is evaluated last and therefore is the
active SNP source unless edited.

## 3. Constructing reference and alternate sequences

For each binding region, `3_make_sequences.R` extracts the underlying genomic
sequence and generates one alternate sequence per overlapping single-nucleotide
variant. Sequences are pulled from the **masked** hg38 genome
(`BSgenome.Hsapiens.UCSC.hg38.masked`) with `BSgenome::getSeq`.

Each region is processed independently (`make_ref_alt_for_peak`). A stable peak
identifier of the form `chr:start-end` is created. The reference sequence is named
`<peak_id>|REF`. Variants whose 1-based position falls within the region are
selected, and for each one the position relative to the region start is computed. As
a safeguard, the genome base at that relative position is compared with the variant's
stated reference allele; if they disagree, the variant is skipped — this guards
against build or coordinate mismatches but does so silently.

For each valid alternate allele, the single base is substituted with
`Biostrings::replaceLetterAt`, producing an alternate sequence named
`<peak_id>|<rsid>|ALT:<allele>`. Only single-nucleotide variants are handled; indels
are skipped by default because single-base substitution cannot represent length
changes. Variants are applied one at a time, so no haplotype or combinatorial effects
are modeled. `make_all_ref_alt_sequences` iterates over all regions and concatenates
the results into a single `DNAStringSet`.

## 4. Motif scanning, effect scoring, and visualization

Motif models are retrieved from `JASPAR2022` as position-frequency matrices for the
GATA1 motifs `MA0035.4` and `MA0140.2` (GATA1::TAL1) and converted to
position-weight matrices with `TFBSTools::toPWM`.

`scan_pwms_on_sequences` (`4_scan_and_plot.R`) scans every sequence with every PWM
using `TFBSTools::searchSeq` at a configurable minimum score (default `"80%"` of the
maximum) on both strands. Hits are exported via `writeGFF3`, annotated with the motif
ID and sequence name, and collected into a tidy table.

Sequence names are parsed (`parse_seq_labels`) to recover the peak identifier,
whether the sequence is reference or alternate, and, for alternates, the variant rsID
and allele. The effect summary (`summarize_ref_alt_delta`) takes, for each motif and
peak, the maximum score over the reference sequence and the maximum score over each
alternate sequence, then computes:

```
delta = alt_max_score − ref_max_score
```

A positive delta indicates predicted strengthening of GATA1 binding by the alternate
allele; a negative delta indicates predicted weakening. The resulting table is the
list of *effective variants* with the magnitude and direction of their effects, and
is written to `motif_delta_summary.csv`. Finally, `plot_delta_distribution` renders a
density plot of the deltas faceted by motif (`ggplot2`) for a quick overview of the
distribution of predicted effects.

## Outputs

The pipeline produces a per-variant effect table (`motif_delta_summary.csv`) with
reference and alternate maximum motif scores and their difference, and a faceted
density plot of the score deltas. This effect table is the input to the downstream
genetic association stage, in which variant effects are aggregated into a weighted
per-individual GATA1-binding summary score and regressed against erythroid traits.

## Key assumptions and limitations

The method assumes consistent hg38 coordinates across all inputs and the specified
BED (0-based start) and Excel (1-based position) conventions. It evaluates only
single-nucleotide variants and only one variant per sequence, so indels and
haplotype interactions are not captured. Effects are summarized as the change in the
best motif score across a region rather than a position-matched comparison, and the
reference-allele check discards mismatched variants without warning. The minimum
score threshold, the choice of motifs, and the restriction window are user
parameters set in `main.R` and will influence both sensitivity and the number of
reported effective variants.
