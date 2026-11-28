library(data.table)
library(glmnet)

BATCH_SIZE <- 100L   # peaks per array job

ARRAY_ID <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))
stopifnot(!is.na(ARRAY_ID))

base_dir    <- "<PROJECT_DIR>/01ENModel/02b_EN_ROSMAP"
results_dir <- file.path(base_dir, "results")
batch_dir   <- file.path(results_dir, "batches")
dir.create(batch_dir, recursive = TRUE, showWarnings = FALSE)

out_base <- file.path(batch_dir, sprintf("batch%04d", ARRAY_ID))
if (file.exists(paste0(out_base, "_summary.tsv"))) {
  cat("Output already exists — skipping.\n")
  quit(status = 0)
}

bfile <- paste0(
  "<ROSMAP_DATA_DIR>/",
  "GRCh38_CrossMap_sort_miss01_uniq_871_id_nodup_hwe10_maf05_remove_33_duplicated_variants")

# ── 1. Assign this job's peaks ────────────────────────────────────────────────
peak_list <- fread(file.path(results_dir, "peak_list.tsv"))
n_peaks   <- nrow(peak_list)
n_batches <- ceiling(n_peaks / BATCH_SIZE)
cat(sprintf("=== 02_fit_en: job %d / %d  (%d peaks total, %d per batch) ===\n",
            ARRAY_ID, n_batches, n_peaks, BATCH_SIZE))

if (ARRAY_ID > n_batches) {
  cat("Array ID exceeds batch count — nothing to do.\n")
  quit(status = 0)
}

i_start     <- (ARRAY_ID - 1L) * BATCH_SIZE + 1L
i_end       <- min(ARRAY_ID * BATCH_SIZE, n_peaks)
peaks_batch <- peak_list[i_start:i_end]
cat(sprintf("Peaks %d-%d (n=%d)\n", i_start, i_end, nrow(peaks_batch)))

# ── 2. Load residuals and all sample IDs ──────────────────────────────────────
resid_full   <- readRDS(file.path(results_dir, "pheno_residuals.rds"))
sample_study <- fread(file.path(results_dir, "sample_study.tsv"))

all_ids <- intersect(sample_study$SpecimenID, rownames(resid_full))
cat(sprintf("All samples: %d\n", length(all_ids)))

batch_pids <- intersect(peaks_batch$peak_id, colnames(resid_full))
resid_mat  <- resid_full[, batch_pids, drop = FALSE]
rm(resid_full); gc()

# ── 3. Fit EN per peak, grouped by chromosome ─────────────────────────────────
set.seed(42L)
results_list <- setNames(vector("list", nrow(peaks_batch)), peaks_batch$peak_id)

empty_row <- function(pid, chr)
  data.table(peak_id = pid, mean_cv_R2 = NA_real_, n_nonzero_coef = 0L,
             alpha = 0.5, lambda = NA_real_, chr_num = chr)

for (chr in sort(unique(peaks_batch$chr_num))) {
  peaks_chr <- peaks_batch[chr_num == chr]
  cat(sprintf("  chr%d: %d peaks\n", chr, nrow(peaks_chr)))

  # Bounding window for the entire chromosome batch
  lo_min <- max(1L, as.integer(min(peaks_chr$peak_start) - 1e6))
  hi_max <- as.integer(max(peaks_chr$peak_end) + 1e6)
  cat(sprintf("    plink window: %d–%d bp\n", lo_min, hi_max))

  # Run plink to extract dosage for the bounding window
  temp_prefix <- file.path(batch_dir, sprintf("tmp_%d_%d", ARRAY_ID, chr))
  cmd <- sprintf(
    "plink --bfile %s --chr %d --from-bp %d --to-bp %d --recode A --out %s --silent",
    bfile, chr, lo_min, hi_max, temp_prefix)

  ret <- system(cmd)
  raw_file <- paste0(temp_prefix, ".raw")

  if (ret != 0 || !file.exists(raw_file)) {
    cat(sprintf("    plink failed (exit %d) or no .raw produced — skipping chr%d\n", ret, chr))
    for (pid in peaks_chr$peak_id)
      results_list[[pid]] <- list(summary = empty_row(pid, chr), coefs = NULL)
    unlink(Sys.glob(paste0(temp_prefix, ".*")))
    next
  }

  raw      <- fread(raw_file)
  unlink(Sys.glob(paste0(temp_prefix, ".*")))   # clean up immediately

  samp_ids <- raw$IID   # column 2 = SpecimenID (FID == IID in this dataset)
  snp_cols <- names(raw)[-(1:6)]

  if (length(snp_cols) == 0L) {
    cat(sprintf("    no SNPs in plink output — skipping chr%d\n", chr))
    for (pid in peaks_chr$peak_id)
      results_list[[pid]] <- list(summary = empty_row(pid, chr), coefs = NULL)
    next
  }

  # Parse BP position from column names: "1:10492_T" → 10492
  snp_pos_chr <- as.integer(sub("^[^:]+:([0-9]+)_.*", "\\1", snp_cols))

  dose_mat <- as.matrix(raw[, -(1:6), with = FALSE])
  rownames(dose_mat) <- samp_ids
  mode(dose_mat) <- "numeric"
  rm(raw); gc()

  cat(sprintf("    loaded %d SNPs x %d samples\n", ncol(dose_mat), nrow(dose_mat)))

  common_all <- intersect(all_ids, samp_ids)

  for (i in seq_len(nrow(peaks_chr))) {
    pid    <- peaks_chr$peak_id[i]
    pstart <- peaks_chr$peak_start[i]
    pend   <- peaks_chr$peak_end[i]

    empty <- empty_row(pid, chr)

    if (!pid %in% colnames(resid_mat)) {
      results_list[[pid]] <- list(summary = empty, coefs = NULL)
      next
    }

    # SNPs within ±1 Mb of this peak
    snp_idx <- which(snp_pos_chr >= pstart - 1e6 & snp_pos_chr <= pend + 1e6)
    if (length(snp_idx) < 2L) {
      results_list[[pid]] <- list(summary = empty, coefs = NULL)
      next
    }

    X_raw  <- dose_mat[common_all, snp_idx, drop = FALSE]
    y_full <- resid_mat[common_all, pid]

    # Drop samples with NA residuals
    valid <- !is.na(y_full)
    y     <- y_full[valid]
    X     <- X_raw[valid, , drop = FALSE]

    if (length(y) < 20L) {
      results_list[[pid]] <- list(summary = empty, coefs = NULL)
      next
    }

    # NA imputation: SNP NAs → column mean of all samples
    col_means <- colMeans(X, na.rm = TRUE)
    col_means[!is.finite(col_means)] <- 0
    na_mask <- is.na(X)
    if (any(na_mask)) {
      for (j in which(colSums(na_mask) > 0L))
        X[na_mask[, j], j] <- col_means[j]
    }

    # Standardize using all-sample statistics; drop zero-variance SNPs
    col_sd <- apply(X, 2L, sd)
    col_sd[col_sd == 0 | !is.finite(col_sd)] <- 1
    keep <- col_sd > 0
    if (sum(keep) < 2L) {
      results_list[[pid]] <- list(
        summary = data.table(peak_id = pid, mean_cv_R2 = 0,
                             n_nonzero_coef = 0L, alpha = 0.5,
                             lambda = NA_real_, chr_num = chr),
        coefs = NULL
      )
      next
    }
    X_s <- sweep(sweep(X[, keep, drop = FALSE], 2L, col_means[keep], "-"),
                 2L, col_sd[keep], "/")

    nfolds_eff <- min(5L, length(y))
    fold_ids   <- sample(rep(seq_len(nfolds_eff), length.out = length(y)))

    fit <- tryCatch(
      cv.glmnet(X_s, y, alpha = 0.5, foldid = fold_ids, keep = TRUE,
                standardize = FALSE, type.measure = "mse"),
      error = function(e) { warning(sprintf("%s: %s", pid, conditionMessage(e))); NULL }
    )
    if (is.null(fit)) {
      results_list[[pid]] <- list(summary = empty, coefs = NULL)
      next
    }

    # CV-R² from out-of-fold predictions
    min_idx <- which.min(abs(fit$lambda - fit$lambda.min))
    oof     <- fit$fit.preval[, min_idx]
    ok      <- is.finite(y) & is.finite(oof)
    mean_cv_R2 <- if (sum(ok) < 3L) 0 else {
      r <- suppressWarnings(cor(y[ok], oof[ok]))
      if (is.na(r)) 0 else r^2
    }

    coef_mat       <- coef(fit, s = "lambda.min")
    all_feat_names <- rownames(coef_mat)
    coef_vals      <- as.numeric(coef_mat[, 1])
    nz_mask        <- coef_vals != 0
    n_snp_nz <- as.integer(sum(nz_mask) -
                  any(nz_mask & all_feat_names == "(Intercept)"))

    snp_feat_mask <- nz_mask & all_feat_names != "(Intercept)"
    norm_dt <- if (sum(snp_feat_mask) > 0L)
      data.table(peak_id  = pid,
                 feature  = all_feat_names[snp_feat_mask],
                 col_mean = col_means[all_feat_names[snp_feat_mask]],
                 col_sd   = col_sd[all_feat_names[snp_feat_mask]])
    else NULL

    results_list[[pid]] <- list(
      summary = data.table(peak_id = pid, mean_cv_R2 = mean_cv_R2,
                           n_nonzero_coef = n_snp_nz, alpha = 0.5,
                           lambda = fit$lambda.min, chr_num = chr),
      coefs = data.table(
        peak_id         = pid,
        feature         = all_feat_names[nz_mask],
        coefficient     = coef_vals[nz_mask],
        alpha           = 0.5,
        lambda          = fit$lambda.min,
        mean_cv_R2      = mean_cv_R2,
        n_selected      = n_snp_nz,
        cv_folds        = nfolds_eff,
        model_component = ifelse(all_feat_names[nz_mask] == "(Intercept)", "intercept", "snp")
      ),
      norm = norm_dt
    )
  }

  rm(dose_mat); gc()
}

# ── 4. Save ────────────────────────────────────────────────────────────────────
summary_dt <- rbindlist(lapply(results_list, "[[", "summary"))
coef_list  <- Filter(Negate(is.null), lapply(results_list, "[[", "coefs"))
norm_list  <- Filter(Negate(is.null), lapply(results_list, "[[", "norm"))

fwrite(summary_dt, paste0(out_base, "_summary.tsv"), sep = "\t")
saveRDS(coef_list,  paste0(out_base, "_models.rds"))
saveRDS(norm_list,  paste0(out_base, "_norm.rds"))

n_pos <- sum(summary_dt$mean_cv_R2 >= 0.1, na.rm = TRUE)
cat(sprintf("Done: %d peaks, %d with CV-R2 >= 0.10 (%.1f%%)\n",
            nrow(summary_dt), n_pos, 100 * n_pos / nrow(summary_dt)))
