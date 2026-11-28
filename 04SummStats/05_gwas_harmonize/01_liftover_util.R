# hg19 -> hg38 liftover helper (rtracklayer; the liftOver binary is
# broken on RHEL9, same as noted in 03UKB/00_liftover). Chain seqnames are chr1..chr22.
# The chain is staged automatically by slurm_05.sh; manual staging:
#   wget -O 05_gwas_harmonize/hg19ToHg38.over.chain.gz \
#     https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz
#   gunzip 05_gwas_harmonize/hg19ToHg38.over.chain.gz
suppressMessages({ library(data.table); library(rtracklayer); library(GenomicRanges) })

lift_hg19_to_hg38 <- function(dt, chr_col = "CHROM", pos_col = "POS",
                              chain = "<PROJECT_DIR>/04SummStats/05_gwas_harmonize/hg19ToHg38.over.chain") {
  stopifnot(file.exists(chain))
  ch <- import.chain(chain)
  gr <- GRanges(paste0("chr", dt[[chr_col]]),
                IRanges(start = dt[[pos_col]], width = 1L))
  gr$row <- seq_len(nrow(dt))
  lifted <- liftOver(gr, ch)
  lifted <- unlist(lifted[lengths(lifted) == 1L])   # drop unmapped + multi-mapping
  out <- dt[lifted$row]
  out[, hg38_chr := sub("^chr", "", as.character(seqnames(lifted)))]
  out[, hg38_pos := start(lifted)]
  out[hg38_chr == as.character(get(chr_col))]       # drop cross-chromosome lifts
}
