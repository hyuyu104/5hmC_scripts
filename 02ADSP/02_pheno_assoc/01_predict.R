library(data.table)

WKDIR     <- "<PROJECT_DIR>"
STEP1_DIR <- file.path(WKDIR, "02ADSP/01_geno_overlap/results")
OUT_DIR   <- file.path(WKDIR, "02ADSP/02_pheno_assoc/results")
MODEL_DIR <- file.path(WKDIR, "data/01_en_peaks/models")
BATCH_DIR <- file.path(WKDIR, "data/01_en_peaks/batches")
DOSE_DIR  <- file.path(STEP1_DIR, "dosage")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

out_file <- file.path(OUT_DIR, "predicted_5hmc.rds")
if (file.exists(out_file)) {
  cat("Output already exists — skipping.\n")
  quit(status = 0)
}

cat("=== 01_predict: predict 5hmC levels in ADSP ===\n")

# ── 1. Load batch norm RDS files → norm_all (peak_id, feature, col_mean, col_sd) ──
cat("Loading batch norm files...\n")
norm_files <- sort(list.files(BATCH_DIR, pattern = "^batch.*_norm\\.rds$", full.names = TRUE))
if (length(norm_files) == 0L) stop("No batch norm files found in ", BATCH_DIR)
norm_all <- rbindlist(lapply(norm_files, function(f) rbindlist(readRDS(f))))
setkey(norm_all, peak_id)
cat(sprintf("Loaded norm stats: %d peak-SNP pairs across %d batch files\n",
            nrow(norm_all), length(norm_files)))

# ── 2. Load model TSV files → model_all (peak_id, feature, coefficient, model_component) ──
cat("Loading model TSV files...\n")
model_files <- sort(list.files(MODEL_DIR, pattern = "_elastic_net_model\\.tsv$", full.names = TRUE))
if (length(model_files) == 0L) stop("No model files found in ", MODEL_DIR)
model_all <- rbindlist(lapply(model_files, fread))
setkey(model_all, peak_id)
peak_ids_all <- unique(model_all$peak_id)
cat(sprintf("Loaded models: %d peaks\n", length(peak_ids_all)))

# ── 3. Discover sample IDs from first non-empty dosage file ──────────────────
cat("Discovering sample IDs...\n")
all_samp_ids <- NULL
for (chr in 1:22) {
  f <- file.path(DOSE_DIR, sprintf("chr%02d_dosage.rds", chr))
  if (!file.exists(f)) next
  obj <- readRDS(f)
  if (!is.null(obj$dosage) && ncol(obj$dosage) > 0L) {
    all_samp_ids <- colnames(obj$dosage)
    rm(obj)
    break
  }
  rm(obj)
}
if (is.null(all_samp_ids)) stop("No non-empty dosage files found in ", DOSE_DIR)
cat(sprintf("Samples in dosage matrices: %d\n", length(all_samp_ids)))

# ── 4. Initialise prediction matrix [n_peaks × n_samples] ────────────────────
pred_mat <- matrix(NA_real_, nrow = length(peak_ids_all), ncol = length(all_samp_ids),
                   dimnames = list(peak_ids_all, all_samp_ids))
n_predicted <- 0L
n_skipped   <- 0L

# ── 5. Predict chromosome by chromosome ──────────────────────────────────────
for (chr in 1:22) {
  f <- file.path(DOSE_DIR, sprintf("chr%02d_dosage.rds", chr))
  if (!file.exists(f)) {
    cat(sprintf("chr%02d: file not found, skipping\n", chr))
    next
  }

  dose_obj <- readRDS(f)
  dose_mat <- dose_obj$dosage
  rm(dose_obj)

  if (is.null(dose_mat) || nrow(dose_mat) == 0L) {
    cat(sprintf("chr%02d: empty dosage matrix, skipping\n", chr))
    next
  }
  storage.mode(dose_mat) <- "numeric"
  samp_ids_chr <- colnames(dose_mat)

  chr_prefix <- sprintf("C%02dP", chr)
  chr_peaks  <- unique(model_all[startsWith(peak_id, chr_prefix), peak_id])
  cat(sprintf("chr%02d: %d SNPs in dosage, %d peaks to predict\n",
              chr, nrow(dose_mat), length(chr_peaks)))

  for (pid in chr_peaks) {
    m           <- model_all[.(pid)]
    intercept_r <- m[model_component == "intercept"]
    snp_m       <- m[model_component == "snp"]

    if (nrow(intercept_r) == 0L || nrow(snp_m) == 0L) {
      n_skipped <- n_skipped + 1L
      next
    }
    intercept_v <- intercept_r$coefficient[1L]

    # SNPs available in ADSP dosage and with norm stats
    n_peak <- norm_all[.(pid)]
    avail  <- intersect(snp_m$feature, rownames(dose_mat))
    avail  <- intersect(avail, n_peak$feature)
    if (length(avail) <= 1L) {
      n_skipped <- n_skipped + 1L
      next
    }

    # Norm stats (ordered to match avail)
    n_sub    <- n_peak[match(avail, n_peak$feature)]
    col_mean <- n_sub$col_mean
    col_sd   <- n_sub$col_sd
    col_mean[is.na(col_mean)]                <- 0
    col_sd[!is.finite(col_sd) | col_sd == 0] <- 1

    # Standardise: (dosage - col_mean) / col_sd; missing → 0
    X     <- dose_mat[avail, , drop = FALSE]
    X_std <- sweep(sweep(X, 1, col_mean, "-"), 1, col_sd, "/")
    X_std[is.na(X_std)] <- 0

    # Coefficients in matching order
    coeff_vec <- snp_m$coefficient[match(avail, snp_m$feature)]

    pred_mat[pid, samp_ids_chr] <- intercept_v + colSums(coeff_vec * X_std)
    n_predicted <- n_predicted + 1L
  }

  rm(dose_mat); gc()
}

cat(sprintf("\nPeaks predicted: %d | Skipped (<=1 SNP or no intercept): %d\n",
            n_predicted, n_skipped))

# ── 6. Save ───────────────────────────────────────────────────────────────────
saveRDS(list(pred = pred_mat, peak_ids = rownames(pred_mat), sample_ids = colnames(pred_mat)),
        out_file)
cat(sprintf("Saved: %s  [%d peaks × %d samples]\n",
            out_file, nrow(pred_mat), ncol(pred_mat)))
cat("Done.\n")
