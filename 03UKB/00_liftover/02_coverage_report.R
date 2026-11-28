library(data.table)

WKDIR     <- "<PROJECT_DIR>"
LIFT_DIR  <- file.path(WKDIR, "03UKB/00_liftover/results")
PRED_DIR  <- file.path(WKDIR, "03UKB/02_bmi_assoc/results")
MODEL_DIR <- file.path(WKDIR, "data/01_en_peaks/models")
OUT_TSV   <- file.path(LIFT_DIR, "peak_coverage.tsv")
dir.create(LIFT_DIR, recursive = TRUE, showWarnings = FALSE)

cat("=== 02_coverage_report: per-peak liftover/UKB coverage ===\n")

# Model SNP coefficients per peak
mf <- list.files(MODEL_DIR, pattern = "_elastic_net_model\\.tsv$", full.names = TRUE)
ma <- rbindlist(lapply(mf, fread))
snp <- ma[model_component == "snp", .(peak_id, feature, w = abs(coefficient))]

lifted <- readRDS(file.path(LIFT_DIR, "model_snps_hg19.rds"))$feature

used_files <- list.files(PRED_DIR, pattern = "^chr[0-9]+_snps_used\\.txt$", full.names = TRUE)
used <- unique(unlist(lapply(used_files, readLines)))
cat(sprintf("Lifted SNPs: %d | used-in-UKB SNPs: %d (from %d chr files)\n",
            length(lifted), length(used), length(used_files)))

snp[, is_lifted := feature %in% lifted]
snp[, is_used   := feature %in% used]

cov <- snp[, .(
  n_model_snps = .N,
  n_lifted     = sum(is_lifted),
  n_used       = sum(is_used),
  w_total      = sum(w),
  w_used       = sum(w[is_used])
), by = peak_id]
cov[, frac_snps_used    := n_used / n_model_snps]
cov[, frac_weight_used  := fifelse(w_total > 0, w_used / w_total, NA_real_)]
cov[, flag_low_coverage := frac_weight_used < 0.5]

setorder(cov, frac_weight_used)
fwrite(cov, OUT_TSV, sep = "\t")
cat(sprintf("Peaks: %d | flagged low-coverage (<50%% weight): %d (%.1f%%)\n",
            nrow(cov), sum(cov$flag_low_coverage, na.rm = TRUE),
            100 * mean(cov$flag_low_coverage, na.rm = TRUE)))
cat(sprintf("Median frac_weight_used: %.3f\n", median(cov$frac_weight_used, na.rm = TRUE)))
cat(sprintf("Saved: %s\n", OUT_TSV))
