library(data.table)

WKDIR   <- "<PROJECT_DIR>"
OUT_DIR <- file.path(WKDIR, "02ADSP/01_geno_overlap/results")

cat("=== 01b_combine_overlap: merge per-chromosome overlap results ===\n")

rds_files <- sort(list.files(OUT_DIR, pattern = "^chr[0-9]+_snp_raw\\.rds$",
                             full.names = TRUE))
cat(sprintf("Per-chromosome RDS files found: %d\n", length(rds_files)))
if (length(rds_files) == 0L) stop("No chr*_snp_raw.rds files found in ", OUT_DIR)

per_peak_list <- vector("list", length(rds_files))
overlap_list  <- vector("list", length(rds_files))

for (i in seq_along(rds_files)) {
  res <- readRDS(rds_files[i])
  per_peak_list[[i]] <- res$per_peak
  overlap_list[[i]]  <- res$overlap
}

per_peak <- rbindlist(per_peak_list, fill = TRUE)
overlap  <- rbindlist(overlap_list,  fill = TRUE)

setorder(per_peak, CHROM_int, POS)
setorder(overlap,  CHROM_int, POS)

fwrite(per_peak, file.path(OUT_DIR, "model_snps_per_peak.tsv"), sep = "\t")
fwrite(overlap,  file.path(OUT_DIR, "snp_overlap.tsv"),         sep = "\t")

n_found <- sum(overlap$in_vcf)
n_total <- nrow(overlap)
cat(sprintf("model_snps_per_peak.tsv: %d rows\n", nrow(per_peak)))
cat(sprintf("snp_overlap.tsv: %d unique SNPs; %d / %d found in ADSP VCF (%.1f%%)\n",
            n_total, n_found, n_total, 100 * n_found / n_total))
cat("Done.\n")
