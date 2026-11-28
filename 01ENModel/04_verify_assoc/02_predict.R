library(data.table)

WKDIR     <- "<PROJECT_DIR>"
PEAKS_DIR <- file.path(WKDIR, "data/01_en_peaks")
BASE_DIR  <- file.path(WKDIR, "01ENModel/04_verify_assoc")
RES_DIR   <- file.path(BASE_DIR, "results")
PRED_DIR  <- file.path(RES_DIR, "predict")
dir.create(PRED_DIR, recursive = TRUE, showWarnings = FALSE)

BFILE <- paste0(
  "<ROSMAP_DATA_DIR>/",
  "GRCh38_CrossMap_sort_miss01_uniq_871_id_nodup_hwe10_maf05_remove_33_duplicated_variants")

CHR <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))
stopifnot(!is.na(CHR), CHR >= 1L, CHR <= 22L)

out_file <- file.path(PRED_DIR, sprintf("chr%02d.rds", CHR))
if (file.exists(out_file)) {
  cat(sprintf("chr%02d already done — skipping.\n", CHR)); quit(status = 0)
}
cat(sprintf("=== 02_predict: chromosome %d ===\n", CHR))

# ── Load cached inputs from step 01 ──────────────────────────────────────────────
norm_sel  <- readRDS(file.path(RES_DIR, "norm_selected.rds"))
coefs_sel <- readRDS(file.path(RES_DIR, "coefs_selected.rds"))
peaks_all <- fread(file.path(PEAKS_DIR, "selected_peaks.tsv"))

peaks_chr <- peaks_all[chr_num == CHR]
cat(sprintf("Selected peaks on chr%d: %d\n", CHR, nrow(peaks_chr)))
if (nrow(peaks_chr) == 0L) {
  cat("No peaks on this chromosome — nothing to do.\n"); quit(status = 0)
}

pids_chr   <- peaks_chr$peak_id
coefs_chr  <- coefs_sel[peak_id %in% pids_chr]
norm_chr   <- norm_sel[peak_id  %in% pids_chr]

# ── Build SNP extract list (bim IDs, no allele suffix) ───────────────────────────
# Feature names in model TSVs match plink raw column names: "{bim_id}_{allele}"
# --extract takes the bim variant ID (column 2), which is the prefix before the last "_"
snp_features   <- coefs_chr[model_component == "snp"]$feature
bim_ids_needed <- unique(sub("_[^_]+$", "", snp_features))
cat(sprintf("Unique SNPs needed: %d\n", length(bim_ids_needed)))

if (length(bim_ids_needed) == 0L) {
  cat("No SNP features on this chromosome — saving intercept-only predictions.\n")
  # For intercept-only peaks: prediction = intercept for every sample
  # Need sample IDs; derive from any chr that exists or from pheno_residuals
  paths <- readRDS(file.path(RES_DIR, "paths.rds"))
  ss    <- fread(paths$sample_study)
  samp_ids <- ss$SpecimenID
  pred_mat <- matrix(NA_real_, nrow = length(samp_ids), ncol = length(pids_chr),
                     dimnames = list(samp_ids, pids_chr))
  int_dt <- coefs_chr[model_component == "intercept",
                      .(peak_id, coefficient)]
  for (pid in pids_chr) {
    ic <- int_dt[peak_id == pid, coefficient]
    pred_mat[, pid] <- if (length(ic) > 0L) ic[1L] else 0
  }
  saveRDS(pred_mat, out_file)
  cat("Done.\n"); quit(status = 0)
}

snp_list_file <- file.path(PRED_DIR, sprintf("snps_chr%02d.txt", CHR))
writeLines(bim_ids_needed, snp_list_file)

# ── plink: extract needed SNPs ────────────────────────────────────────────────────
tmp_prefix <- file.path(PRED_DIR, sprintf("tmp_chr%02d", CHR))
cmd <- sprintf(
  "plink --bfile %s --chr %d --extract %s --recode A --out %s --silent",
  BFILE, CHR, snp_list_file, tmp_prefix)
ret <- system(cmd)
raw_file <- paste0(tmp_prefix, ".raw")
if (ret != 0 || !file.exists(raw_file))
  stop(sprintf("plink failed (exit %d) for chr%d", ret, CHR))

raw      <- fread(raw_file)
unlink(Sys.glob(paste0(tmp_prefix, ".*")))
unlink(snp_list_file)

samp_ids <- raw$IID          # FID == IID in this dataset
snp_cols <- names(raw)[-(1:6)]
cat(sprintf("plink: %d SNPs x %d samples\n", length(snp_cols), length(samp_ids)))

dose_mat <- as.matrix(raw[, -(1:6), with = FALSE])
rownames(dose_mat) <- samp_ids
mode(dose_mat) <- "numeric"
rm(raw); gc()

# ── Predict for each peak ─────────────────────────────────────────────────────────
pred_list <- vector("list", nrow(peaks_chr))
names(pred_list) <- pids_chr

for (i in seq_len(nrow(peaks_chr))) {
  pid <- pids_chr[i]

  pk_coef  <- coefs_chr[peak_id == pid]
  int_row  <- pk_coef[model_component == "intercept"]
  snp_rows <- pk_coef[model_component == "snp"]
  intercept <- if (nrow(int_row) > 0L) int_row$coefficient[1L] else 0

  if (nrow(snp_rows) == 0L) {
    pred_list[[i]] <- setNames(rep(intercept, length(samp_ids)), samp_ids)
    next
  }

  # Intersect model SNPs with available columns in dose_mat
  snp_use <- intersect(snp_rows$feature, snp_cols)
  if (length(snp_use) == 0L) {
    # All model SNPs absent from genotype file → imputed to mean → contribution 0
    pred_list[[i]] <- setNames(rep(intercept, length(samp_ids)), samp_ids)
    next
  }

  # Align norm and coef to snp_use
  pk_norm  <- norm_chr[peak_id == pid & feature %in% snp_use]
  pk_coef2 <- snp_rows[feature %in% snp_use]

  feat_ord <- intersect(snp_use, pk_norm$feature)   # SNPs with norm params
  if (length(feat_ord) == 0L) {
    pred_list[[i]] <- setNames(rep(intercept, length(samp_ids)), samp_ids)
    next
  }
  pk_norm  <- pk_norm[match(feat_ord, pk_norm$feature)]
  pk_coef2 <- pk_coef2[match(feat_ord, pk_coef2$feature)]

  X <- dose_mat[, feat_ord, drop = FALSE]   # (n_samples × n_snps)

  # Standardize: NA imputed to col_mean before scaling → contributes 0 in std space
  X_std <- sweep(X, 2L, pk_norm$col_mean, "-")
  X_std[is.na(X_std)] <- 0
  X_std <- sweep(X_std, 2L, pk_norm$col_sd, "/")

  pred_vals <- drop(X_std %*% pk_coef2$coefficient) + intercept
  pred_list[[i]] <- setNames(pred_vals, samp_ids)
}

# Assemble into matrix (samples × peaks)
pred_mat <- do.call(cbind, pred_list)
colnames(pred_mat) <- pids_chr
cat(sprintf("Predicted matrix: %d samples × %d peaks\n", nrow(pred_mat), ncol(pred_mat)))

saveRDS(pred_mat, out_file)
cat("Done.\n")
