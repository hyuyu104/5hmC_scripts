#!/usr/bin/env Rscript
# 01_peak_features.R — per-peak properties for all autosomal 5hmC peaks
#   predictable flag (2,059), CV R2, local h2, width, GC, CpG density/obs-exp,
#   mean and SD of normalized 5hmC across 871 samples, number of cis-SNPs (±1 Mb)
# Output: results/peak_features.tsv
suppressPackageStartupMessages({
  library(data.table); library(GenomicRanges)
  library(Biostrings); library(BSgenome.Hsapiens.UCSC.hg38)
})

BASE <- "<PROJECT_DIR>"
TASK <- file.path(BASE, "01ENModel/05_peak_annotation")
OUT  <- file.path(TASK, "results")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
HMC  <- "<ROSMAP_DATA_DIR>/hmc_data_871.bed.gz"
BIM  <- paste0("<ROSMAP_DATA_DIR>/",
               "GRCh38_CrossMap_sort_miss01_uniq_871_id_nodup_hwe10_maf05_remove_33_duplicated_variants.bim")

cat("== 01_peak_features ==\n")

# ── 1. Peaks (hg38, BED 0-based start) + model results ───────────────────────
anno <- fread(file.path(BASE, "data/ROSMAP/hmc_gene_annotation.txt"))
pk <- anno[peak_chr %in% paste0("chr", 1:22),
           .(peak_id, peak_chr, peak_start, peak_end, gene_id, gene_name)]
stopifnot(!anyDuplicated(pk$peak_id))
cat(sprintf("autosomal peaks: %d\n", nrow(pk)))

cv  <- fread(file.path(BASE, "01ENModel/02b_EN_ROSMAP/results/summary/all_peaks_cv_r2.tsv"))
sel <- fread(file.path(BASE, "01ENModel/02b_EN_ROSMAP/results/summary/selected_peaks.tsv"))
h2  <- fread(file.path(BASE, "01ENModel/01_heritability/results/summary/heritability_all_results.tsv"))

pk <- merge(pk, cv[, .(peak_id, cv_r2 = mean_cv_R2, n_nonzero_coef)], by = "peak_id", all.x = TRUE)
pk <- merge(pk, h2[, .(peak_id, h2_local = h2_local_all, h2_local_se = se_local_all)],
            by = "peak_id", all.x = TRUE)
pk[, tested := !is.na(cv_r2)]
pk[, predictable := peak_id %in% sel$peak_id]
cat(sprintf("tested (CV R2 available): %d; predictable: %d\n", sum(pk$tested), sum(pk$predictable)))
stopifnot(sum(pk$predictable) == 2059, all(pk[predictable == TRUE, tested]))

pk[, width := peak_end - peak_start]
pk[, chr_num := as.integer(sub("^chr", "", peak_chr))]

# ── 2. Sequence composition (GC, CpG density, CpG obs/exp) ───────────────────
cat("Sequence composition...\n")
gc_list <- vector("list", 22)
for (ch in 1:22) {
  sub <- pk[chr_num == ch]
  gr  <- GRanges(sub$peak_chr, IRanges(sub$peak_start + 1L, sub$peak_end))
  s   <- getSeq(BSgenome.Hsapiens.UCSC.hg38, gr)
  lf  <- letterFrequency(s, c("C", "G", "N"))
  ncg <- vcountPattern("CG", s)
  L   <- width(s) - lf[, "N"]
  gc_list[[ch]] <- data.table(
    peak_id     = sub$peak_id,
    gc          = (lf[, "C"] + lf[, "G"]) / L,
    cpg_density = 100 * ncg / L,                               # CpGs per 100 bp
    cpg_oe      = as.numeric(ncg) * L / pmax(as.numeric(lf[, "C"]) * lf[, "G"], 1))    # Gardiner-Garden obs/exp
  rm(s); gc(verbose = FALSE)
}
pk <- merge(pk, rbindlist(gc_list), by = "peak_id", all.x = TRUE)

# ── 3. 5hmC level / variability across the 871 samples ───────────────────────
cat("5hmC mean/SD per peak (normalized values in hmc_data_871.bed.gz)...\n")
hmc <- fread(HMC, showProgress = FALSE)
stopifnot(names(hmc)[4] == "peakID")
hmc <- hmc[peakID %in% pk$peak_id]
m   <- as.matrix(hmc[, -(1:6)])
n   <- rowSums(!is.na(m))
mu  <- rowMeans(m, na.rm = TRUE)
v   <- (rowSums(m^2, na.rm = TRUE) - n * mu^2) / (n - 1)
st  <- data.table(peak_id = hmc$peakID, hmc_mean = mu, hmc_sd = sqrt(pmax(v, 0)))
rm(hmc, m); gc(verbose = FALSE)
pk <- merge(pk, st, by = "peak_id", all.x = TRUE)
cat(sprintf("  peaks with 5hmC stats: %d\n", sum(!is.na(pk$hmc_mean))))

# ── 4. Number of cis-SNPs (training bim, [start-1Mb, end+1Mb] as in 02_fit_en.R)
cat("cis-SNP counts...\n")
bim <- fread(BIM, header = FALSE, select = c(1, 4), col.names = c("chr", "pos"))
bim[, chr := sub("^chr", "", as.character(chr))]
pk[, n_cis_snp := NA_integer_]
for (ch in 1:22) {
  p  <- sort(bim[chr == as.character(ch), pos])
  pk[chr_num == ch, n_cis_snp := as.integer(
    findInterval(peak_end + 1e6, p) - findInterval(peak_start - 1e6 - 1, p))]
}

setorder(pk, chr_num, peak_start)
fwrite(pk, file.path(OUT, "peak_features.tsv"), sep = "\t")
cat(sprintf("Wrote %s (%d peaks)\n", file.path(OUT, "peak_features.tsv"), nrow(pk)))
print(summary(pk[, .(width, gc, cpg_density, hmc_mean, hmc_sd, n_cis_snp)]))
