library(data.table)

# Predict 5hmC for NON-EUROPEAN UKB individuals, per chromosome (array 1-22).
# Verbatim copy of 03UKB/02_bmi_assoc/02_predict_chr.R with two changes:
#   (1) COV_F points at the all-ancestry table and the sample list is restricted
#       to anc_group != "European" (the ~80k people never predicted in 02).
#   (2) output name is chrNN_pred_nonwhite.rds.
# Reuses the SAME hg19 SNP map and models_norms.rds from 02_bmi_assoc — the
# prediction is a pure genotype x EN-coefficient score, so European predictions
# are reused from 02 rather than recomputed here.

CHR <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))
stopifnot(!is.na(CHR), CHR >= 1L, CHR <= 22L)

WKDIR      <- "<PROJECT_DIR>"
OUT_DIR    <- file.path(WKDIR, "03UKB/03_ancestry/results")
MODEL_DIR  <- file.path(WKDIR, "03UKB/02_bmi_assoc/results")  # reuse models_norms.rds
MAP_F      <- file.path(WKDIR, "03UKB/00_liftover/results/model_snps_hg19.rds")
BGENIX     <- "bgenix"
BGEN_DIR   <- "<UKB_IMPUTED_DIR>"
SAMPLE_DIR <- "<UKB_SAMPLE_DIR>"
COV_F      <- file.path(WKDIR, "03UKB/03_ancestry/results/ancestry_covariates.txt")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

out_rds  <- file.path(OUT_DIR, sprintf("chr%02d_pred_nonwhite.rds", CHR))
used_out <- file.path(OUT_DIR, sprintf("chr%02d_snps_used.txt", CHR))
if (file.exists(out_rds)) {
  cat(sprintf("chr%d: output already exists — skipping.\n", CHR))
  quit(status = 0)
}
cat(sprintf("=== 02_predict_nonwhite_chr (hg19): chromosome %d ===\n", CHR))

bgen_file  <- file.path(BGEN_DIR, sprintf("ukb_imp_chr%d_v3.bgen", CHR))
bgi_file   <- paste0(bgen_file, ".bgi")
samp_file  <- file.path(SAMPLE_DIR, sprintf("ukb<UKB_APP_ID>_imp_chr%d_v3_s<UKB_SAMPLE_N>.sample", CHR))
chr_prefix <- sprintf("C%02dP", CHR)
chr_label  <- sprintf("%02d", CHR)

save_empty <- function() { saveRDS(matrix(numeric(0), 0L, 0L), out_rds); quit(status = 0) }

# -- 1. Model/norm lookup (chr-filtered) --------------------------------------
mn        <- readRDS(file.path(MODEL_DIR, "models_norms.rds"))
model_chr <- mn$models[startsWith(peak_id, chr_prefix)]
norm_chr  <- mn$norm[startsWith(peak_id, chr_prefix)]
rm(mn); gc()
chr_peaks <- unique(model_chr$peak_id)
cat(sprintf("Peaks on chr%d: %d\n", CHR, length(chr_peaks)))
snp_rows  <- model_chr[model_component == "snp"]
if (length(chr_peaks) == 0L || nrow(snp_rows) == 0L) { cat("No peaks/SNPs.\n"); save_empty() }

# -- 2. hg19 SNP map: feature -> pos_hg19 + both alleles (built by 00_liftover) -
stopifnot(file.exists(MAP_F))
snp_map   <- readRDS(MAP_F)[chr == CHR]
uniq_snps <- snp_map[feature %in% unique(snp_rows$feature)]
setkey(uniq_snps, pos_hg19)
cat(sprintf("Model SNPs on chr%d: %d | with hg19 mapping: %d\n",
            CHR, uniqueN(snp_rows$feature), nrow(uniq_snps)))
if (nrow(uniq_snps) == 0L) { cat("No mapped SNPs.\n"); save_empty() }

# -- 3. Sample list: NON-EUROPEAN covariate rows intersect bgen sample file ----
cov       <- fread(COV_F, select = c("eid", "anc_group"))
cov       <- cov[anc_group != "European"]
bgen_samp <- fread(samp_file, skip = 2L, select = 1L, col.names = "eid")
keep_eids <- intersect(cov$eid, bgen_samp$eid)
cat(sprintf("Samples: non-European cov %d | bgen %d | overlap %d\n",
            nrow(cov), nrow(bgen_samp), length(keep_eids)))
if (length(keep_eids) == 0L) { cat("No overlapping samples.\n"); save_empty() }

# -- 4. Temp files ------------------------------------------------------------
tmp_keep  <- file.path(OUT_DIR, sprintf("tmp_chr%02d_keep.txt",    CHR))
tmp_bgen  <- file.path(OUT_DIR, sprintf("tmp_chr%02d_subset.bgen", CHR))
tmp_plink <- file.path(OUT_DIR, sprintf("tmp_chr%02d", CHR))
tmp_traw  <- paste0(tmp_plink, ".traw")
fwrite(data.table(FID = keep_eids, IID = keep_eids), tmp_keep, sep = " ", col.names = FALSE)

# -- 5. bgenix extract by hg19 position ---------------------------------------
cat("Running bgenix (hg19 ranges)...\n")
tmp_sh     <- file.path(OUT_DIR, sprintf("tmp_chr%02d_bgenix.sh", CHR))
range_args <- paste(sprintf("-incl-range %s:%d-%d", chr_label, uniq_snps$pos_hg19, uniq_snps$pos_hg19),
                    collapse = " \\\n  ")
writeLines(c("#!/bin/bash",
             sprintf("%s -g %s -i %s \\\n  %s \\\n  > %s",
                     BGENIX, bgen_file, bgi_file, range_args, tmp_bgen)), tmp_sh)
ret <- system(sprintf("bash %s", tmp_sh)); unlink(tmp_sh)
if (ret != 0L || !file.exists(tmp_bgen) || file.size(tmp_bgen) == 0L) {
  cat("bgenix failed/empty.\n"); unlink(c(tmp_keep, tmp_bgen)); save_empty()
}
cat(sprintf("Subset BGEN size: %.1f MB\n", file.size(tmp_bgen) / 1e6))

# -- 6. plink2 export A-transpose ---------------------------------------------
cat("Running plink2...\n")
ret <- system(sprintf(
  "plink2 --bgen %s ref-first --sample %s --keep %s --export A-transpose --out %s --silent",
  tmp_bgen, samp_file, tmp_keep, tmp_plink))
unlink(c(tmp_keep, tmp_bgen, paste0(tmp_plink, ".log"), paste0(tmp_plink, ".nosex")))
if (ret != 0L || !file.exists(tmp_traw)) { cat("plink2 failed.\n"); unlink(tmp_traw); save_empty() }

# -- 7. Parse .traw (CHR SNP CM POS COUNTED ALT eid1 ...) ----------------------
traw <- fread(tmp_traw, colClasses = "character"); unlink(tmp_traw)
fixed_cols   <- c("CHR","SNP","CM","POS","COUNTED","ALT")
samp_cols    <- setdiff(names(traw), fixed_cols)
traw_eids    <- as.integer(sub("^(\\d+)_\\d+$", "\\1", samp_cols))
keep_idx     <- traw_eids %in% keep_eids
traw_eids_ok <- traw_eids[keep_idx]
samp_cols_ok <- samp_cols[keep_idx]
traw[, POS     := as.integer(POS)]
traw[, COUNTED := toupper(COUNTED)]
traw[, ALT     := toupper(ALT)]

# -- 8. Match by hg19 position, then two-allele harmonization -----------------
snp_idx <- match(traw$POS, uniq_snps$pos_hg19)
valid   <- !is.na(snp_idx)
traw    <- traw[valid]
snp_v   <- uniq_snps[snp_idx[valid]]

comp <- c(A = "T", T = "A", C = "G", G = "C")
ea <- snp_v$effect_allele; oa <- snp_v$other_allele
u1 <- traw$COUNTED;        u2 <- traw$ALT          # dosage counts COUNTED (u1)

# Unordered allele-set match (handles which is REF/ALT), direct or strand-flipped
set_model   <- paste(pmin(ea, oa),               pmax(ea, oa))
set_ukb     <- paste(pmin(u1, u2),               pmax(u1, u2))
set_model_c <- paste(pmin(comp[ea], comp[oa]),   pmax(comp[ea], comp[oa]))
direct  <- !is.na(oa) & (set_model   == set_ukb)
flipped <- !is.na(oa) & !direct & (set_model_c == set_ukb)
usable  <- direct | flipped

# Effect allele expressed on the UKB strand; dosage-flip when it equals ALT (u2)
ea_ukb          <- ea
ea_ukb[flipped] <- comp[ea[flipped]]
usable          <- usable & (ea_ukb == u1 | ea_ukb == u2)   # effect must be one UKB allele
flip_dose       <- usable & (ea_ukb == u2)

palin <- snp_v$palindromic
cat(sprintf("Harmonize: %d direct, %d strand-flip, %d unusable(dropped); %d palindromic kept (direct-strand assumption)\n",
            sum(direct & usable), sum(flipped & usable), sum(!usable), sum(palin & usable, na.rm = TRUE)))

traw <- traw[usable]; snp_v <- snp_v[usable]; flip_dose <- flip_dose[usable]
# Drop duplicate features (multiallelic / collisions); keep first usable record
dedup <- !duplicated(snp_v$feature)
traw <- traw[dedup]; snp_v <- snp_v[dedup]; flip_dose <- flip_dose[dedup]
if (nrow(traw) == 0L) { cat("No usable SNPs after harmonization.\n"); save_empty() }

# -- 9. Dosage matrix [SNP x sample], apply dosage flips ----------------------
dose_mat <- matrix(as.numeric(as.matrix(traw[, ..samp_cols_ok])),
                   nrow = nrow(traw), ncol = length(samp_cols_ok),
                   dimnames = list(snp_v$feature, as.character(traw_eids_ok)))
fr <- which(flip_dose)
if (length(fr) > 0L) {
  blk <- dose_mat[fr, , drop = FALSE]
  blk[!is.na(blk)] <- 2 - blk[!is.na(blk)]
  dose_mat[fr, ] <- blk
}
cat(sprintf("Dosage matrix: %d SNPs x %d samples; %d dosage-flipped\n",
            nrow(dose_mat), ncol(dose_mat), length(fr)))
writeLines(rownames(dose_mat), used_out)   # for coverage report (00_liftover/02)
rm(traw); gc()

# -- 10. Predict per peak (standardize with MAP col_mean/col_sd) --------------
pred_mat <- matrix(NA_real_, nrow = length(chr_peaks), ncol = ncol(dose_mat),
                   dimnames = list(chr_peaks, colnames(dose_mat)))
n_predicted <- 0L; n_skipped <- 0L
for (pid in chr_peaks) {
  m           <- model_chr[.(pid)]
  intercept_r <- m[model_component == "intercept"]
  snp_m       <- m[model_component == "snp"]
  if (nrow(intercept_r) == 0L || nrow(snp_m) == 0L) { n_skipped <- n_skipped + 1L; next }
  intercept_v <- intercept_r$coefficient[1L]

  n_peak <- norm_chr[.(pid)]
  avail  <- intersect(snp_m$feature, rownames(dose_mat))
  avail  <- intersect(avail, n_peak$feature)
  if (length(avail) <= 1L) { n_skipped <- n_skipped + 1L; next }

  n_sub    <- n_peak[match(avail, n_peak$feature)]
  col_mean <- n_sub$col_mean
  col_sd   <- n_sub$col_sd
  col_mean[is.na(col_mean)]                <- 0
  col_sd[!is.finite(col_sd) | col_sd == 0] <- 1

  X     <- dose_mat[avail, , drop = FALSE]
  X_std <- sweep(sweep(X, 1, col_mean, "-"), 1, col_sd, "/")
  X_std[is.na(X_std)] <- 0

  coeff_vec       <- snp_m$coefficient[match(avail, snp_m$feature)]
  pred_mat[pid, ] <- intercept_v + colSums(coeff_vec * X_std)
  n_predicted     <- n_predicted + 1L
}
cat(sprintf("Peaks predicted: %d | Skipped: %d\n", n_predicted, n_skipped))

# -- 11. Save -----------------------------------------------------------------
saveRDS(pred_mat, out_rds)
cat(sprintf("Saved: %s  [%d peaks x %d samples]\n", out_rds, nrow(pred_mat), ncol(pred_mat)))
cat("Done.\n")
