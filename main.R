# main.R
setwd("~/SSPro/pipeline")
library(SNPlocs.Hsapiens.dbSNP155.GRCh38)
library(BSgenome.Hsapiens.UCSC.hg38)
library(BSgenome.Hsapiens.UCSC.hg38.masked)
library(TFBSTools)
library(JASPAR2022)

source("1_load_peaks.R")
source("2_get_snps.R")
source("3_make_sequences.R")
source("4_scan_and_plot.R")

# 1) Load peaks
peaks <- load_gata1_peaks_bed(
  "~/SSPro/SS project/ENCFF853VZF.bed.gz",
  restrict_chr = 2,
  restrict_start = 60372866,
  restrict_end = 60572865
)

# 2) Get SNPs: choose ONE

snps <- get_snps_from_dbsnp_overlaps(peaks_gr = peaks)
# OR:
# snps <- get_snps_from_excel("snips.xlsx", sheet=1,
#   colmap=list(chr="chr_name", pos="chrom_end", rsid="snip_id", ref="ref", alt="alts"))

# OR:
 snps <- get_snps_from_excel("~/SSPro/SS project/snips.xlsx", sheet=1,
   colmap=list(chr="chr_name", pos="chrom_end", rsid="snip_id", ref="ref", alt="alts"))

# 3) Build ref/alt sequences per SNP
genome_masked <- BSgenome.Hsapiens.UCSC.hg38.masked::BSgenome.Hsapiens.UCSC.hg38.masked
seqs <- make_all_ref_alt_sequences(peaks, snps, genome_masked)

# 4) Motif scan + summary + plots
pfm <- TFBSTools::getMatrixByID(JASPAR2022, ID=c("MA0035.4","MA0140.2"))
pwm <- TFBSTools::toPWM(pfm)

hits <- scan_pwms_on_sequences(pwm, seqs, min_score="80%")
delta <- summarize_ref_alt_delta(hits)

p <- plot_delta_distribution(delta, facet_by="motif_id")
print(p)

# Save outputs
if (nrow(delta) > 0) {
  readr::write_csv(delta, "motif_delta_summary.csv")
}
