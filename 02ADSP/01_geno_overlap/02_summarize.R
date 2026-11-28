library(data.table)

WKDIR   <- "<PROJECT_DIR>"
OUT_DIR <- file.path(WKDIR, "02ADSP/01_geno_overlap/results")

cat("=== 02_summarize: per-peak missing proportion and histogram ===\n")

per_peak <- fread(file.path(OUT_DIR, "model_snps_per_peak.tsv"))
snp_ov   <- fread(file.path(OUT_DIR, "snp_overlap.tsv"))

# Join per-peak SNP list with overlap info
merged <- merge(per_peak[, .(peak_id, feature)],
                snp_ov[, .(feature, in_vcf)],
                by = "feature", all.x = TRUE)
merged[is.na(in_vcf), in_vcf := FALSE]

# Per-peak counts
summary_dt <- merged[, .(
  n_in_model = .N,
  n_in_vcf   = sum(in_vcf)
), by = peak_id]
summary_dt[, prop_missing := (n_in_model - n_in_vcf) / n_in_model]
setorder(summary_dt, prop_missing)

fwrite(summary_dt, file.path(OUT_DIR, "peak_overlap_summary.tsv"), sep = "\t")
cat(sprintf("peak_overlap_summary.tsv written: %d peaks\n", nrow(summary_dt)))

# Overall statistics
pm <- summary_dt$prop_missing
stats_lines <- c(
  sprintf("Total peaks:                    %d",    nrow(summary_dt)),
  sprintf("Mean prop_missing:              %.4f",  mean(pm)),
  sprintf("Median prop_missing:            %.4f",  median(pm)),
  sprintf("Min prop_missing:               %.4f",  min(pm)),
  sprintf("Max prop_missing:               %.4f",  max(pm)),
  sprintf("Peaks with 0 SNPs in VCF:       %d",    sum(summary_dt$n_in_vcf == 0L)),
  sprintf("Peaks with prop_missing > 0.5:  %d",    sum(pm > 0.5))
)
writeLines(stats_lines, file.path(OUT_DIR, "overlap_summary.txt"))
cat(paste(stats_lines, collapse = "\n"), "\n")

# Histogram
pdf(file.path(OUT_DIR, "missing_prop_hist.pdf"), width = 7, height = 5)
hist(pm, breaks = 40,
     main = "Missing proportion of model SNPs in ADSP VCF",
     xlab = "Proportion missing", ylab = "Number of peaks",
     col = "steelblue", border = "white")
abline(v = median(pm), lty = 2, col = "red", lwd = 2)
legend("topright",
       legend = sprintf("Median = %.3f", median(pm)),
       lty = 2, col = "red", lwd = 2, bty = "n")
dev.off()
cat("missing_prop_hist.pdf written.\nDone.\n")
