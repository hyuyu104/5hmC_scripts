library(data.table)
library(glmnet)

BATCH_SIZE <- 100L

ARRAY_ID <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))
stopifnot(!is.na(ARRAY_ID))

base_dir    <- "<PROJECT_DIR>/01ENModel/02a_EN_MAP"
results_dir <- file.path(base_dir, "results")
batch_dir   <- file.path(results_dir, "batches")
dir.create(batch_dir, recursive = TRUE, showWarnings = FALSE)

bfile <- paste0(
  "<ROSMAP_DATA_DIR>/",
  "GRCh38_CrossMap_sort_miss01_uniq_871_id_nodup_hwe10_maf05_remove_33_duplicated_variants")

# ── 1. Assign this job's peaks ────────────────────────────────────────────────
peak_list <- fread(file.path(results_dir, "peak_list.tsv"))
n_peaks   <- nrow(peak_list)
n_batches <- ceiling(n_peaks / BATCH_SIZE)
cat(sprintf("=== 02_fit_en (cross-study): job %d / %d  (%d peaks total, %d per batch) ===\n",
            ARRAY_ID, n_batches, n_peaks, BATCH_SIZE))

if (ARRAY_ID > n_batches) {
  cat("Array ID exceeds batch count — nothing to do.\n")
  quit(status = 0)
}

i_start     <- (ARRAY_ID - 1L) * BATCH_SIZE + 1L
i_end       <- min(ARRAY_ID * BATCH_SIZE, n_peaks)
peaks_batch <- peak_list[i_start:i_end]
cat(sprintf("Peaks %d-%d (n=%d)\n", i_start, i_end, nrow(peaks_batch)))

# ── 2. Load residuals and study membership ────────────────────────────────────
resid_full   <- readRDS(file.path(results_dir, "pheno_residuals.rds"))
sample_study <- fread(file.path(results_dir, "sample_study.tsv"))

map_ids <- intersect(sample_study[Study == "MAP", SpecimenID], rownames(resid_full))
ros_ids <- intersect(sample_study[Study == "ROS", SpecimenID], rownames(resid_full))
cat(sprintf("MAP train: %d samples | ROS test: %d samples\n", length(map_ids), length(ros_ids)))

batch_pids <- intersect(peaks_batch$peak_id, colnames(resid_full))
resid_mat  <- resid_full[, batch_pids, drop = FALSE]
rm(resid_full); gc()

# ── 3. Load bim file for SNP coordinates (entire genome, metadata only) ───────
cat("Loading bim file...\n")
bim <- fread(paste0(bfile, ".bim"), header = FALSE,
             col.names = c("chr_num", "snp_id", "cM", "bp", "A1", "A2"))
cat(sprintf("bim: %d SNPs\n", nrow(bim)))

# ── 4. Fit EN per peak, grouped by chromosome ─────────────────────────────────
set.seed(2024L)
results_list <- setNames(vector("list", nrow(peaks_batch)), peaks_batch$peak_id)

empty_row <- function(pid, chr) {
  data.table(peak_id = pid, mean_cv_R2 = NA_real_, test_R2 = NA_real_,
             n_nonzero_coef = 0L, alpha = 0.5, lambda = NA_real_,
             n_train = NA_integer_, n_test = NA_integer_, chr_num = chr)
}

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

  # Split to MAP and ROS
  common_map <- intersect(map_ids, samp_ids)
  common_ros <- intersect(ros_ids, samp_ids)

  dose_map <- dose_mat[common_map, , drop = FALSE]
  dose_ros <- dose_mat[common_ros, , drop = FALSE]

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

    X_map_raw <- dose_map[, snp_idx, drop = FALSE]
    X_ros_raw <- dose_ros[, snp_idx, drop = FALSE]

    y_map_full <- resid_mat[common_map, pid]
    y_ros_full <- resid_mat[common_ros, pid]

    # Drop MAP samples with NA residuals
    valid_map <- !is.na(y_map_full)
    y_map <- y_map_full[valid_map]
    X_map <- X_map_raw[valid_map, , drop = FALSE]

    if (length(y_map) < 20L) {
      results_list[[pid]] <- list(summary = empty, coefs = NULL)
      next
    }

    # Drop ROS samples with NA residuals
    valid_ros <- !is.na(y_ros_full)
    y_ros <- y_ros_full[valid_ros]
    X_ros <- X_ros_raw[valid_ros, , drop = FALSE]

    # NA imputation: MAP SNP NAs → MAP column mean
    na_mask_map <- is.na(X_map)
    col_means_map <- colMeans(X_map, na.rm = TRUE)
    col_means_map[!is.finite(col_means_map)] <- 0
    if (any(na_mask_map)) {
      for (j in which(colSums(na_mask_map) > 0L))
        X_map[na_mask_map[, j], j] <- col_means_map[j]
    }

    # ROS SNP NAs → MAP column mean (never use ROS statistics)
    na_mask_ros <- is.na(X_ros)
    if (any(na_mask_ros)) {
      for (j in which(colSums(na_mask_ros) > 0L))
        X_ros[na_mask_ros[, j], j] <- col_means_map[j]
    }

    # Standardize using MAP statistics only
    col_sd_map <- apply(X_map, 2L, sd)
    col_sd_map[col_sd_map == 0 | !is.finite(col_sd_map)] <- 1
    X_map_s <- sweep(sweep(X_map, 2L, col_means_map, "-"), 2L, col_sd_map, "/")
    X_ros_s <- sweep(sweep(X_ros, 2L, col_means_map, "-"), 2L, col_sd_map, "/")

    if (ncol(X_map_s) < 2L) {
      results_list[[pid]] <- list(summary = empty, coefs = NULL)
      next
    }

    nfolds_eff <- min(5L, length(y_map))
    fold_ids   <- sample(rep(seq_len(nfolds_eff), length.out = length(y_map)))

    fit <- tryCatch(
      cv.glmnet(X_map_s, y_map, alpha = 0.5, foldid = fold_ids, keep = TRUE,
                standardize = FALSE, type.measure = "mse"),
      error = function(e) { warning(sprintf("%s: %s", pid, conditionMessage(e))); NULL }
    )
    if (is.null(fit)) {
      results_list[[pid]] <- list(summary = empty, coefs = NULL)
      next
    }

    # CV-R² from MAP out-of-fold predictions
    min_idx <- which.min(abs(fit$lambda - fit$lambda.min))
    oof     <- fit$fit.preval[, min_idx]
    ok_map  <- is.finite(y_map) & is.finite(oof)
    mean_cv_R2 <- if (sum(ok_map) < 3L) 0 else {
      r <- suppressWarnings(cor(y_map[ok_map], oof[ok_map]))
      if (is.na(r)) 0 else r^2
    }

    # Test R² on held-out ROS
    test_R2 <- NA_real_
    if (length(y_ros) >= 3L) {
      y_pred <- as.numeric(predict(fit, X_ros_s, s = "lambda.min"))
      ok_ros <- is.finite(y_ros) & is.finite(y_pred)
      test_R2 <- if (sum(ok_ros) < 3L) 0 else {
        r <- suppressWarnings(cor(y_ros[ok_ros], y_pred[ok_ros]))
        if (is.na(r)) 0 else r^2
      }
    }

    coef_mat       <- coef(fit, s = "lambda.min")
    all_feat_names <- rownames(coef_mat)          # plain character vector, never NULL
    coef_vals      <- as.numeric(coef_mat[, 1])   # extract before any subsetting
    nz_mask        <- coef_vals != 0
    n_snp_nz <- as.integer(sum(nz_mask) -
                  any(nz_mask & all_feat_names == "(Intercept)"))

    snp_feat_mask <- nz_mask & all_feat_names != "(Intercept)"
    norm_dt <- if (sum(snp_feat_mask) > 0L)
      data.table(peak_id  = pid,
                 feature  = all_feat_names[snp_feat_mask],
                 col_mean = col_means_map[all_feat_names[snp_feat_mask]],
                 col_sd   = col_sd_map[all_feat_names[snp_feat_mask]])
    else NULL

    results_list[[pid]] <- list(
      summary = data.table(peak_id = pid, mean_cv_R2 = mean_cv_R2,
                           test_R2 = test_R2, n_nonzero_coef = n_snp_nz,
                           alpha = 0.5, lambda = fit$lambda.min,
                           n_train = length(y_map), n_test = length(y_ros),
                           chr_num = chr),
      coefs = data.table(
        peak_id         = pid,
        feature         = all_feat_names[nz_mask],
        coefficient     = coef_vals[nz_mask],
        alpha           = 0.5,
        lambda          = fit$lambda.min,
        mean_cv_R2      = mean_cv_R2,
        test_R2         = test_R2,
        n_selected      = n_snp_nz,
        cv_folds        = nfolds_eff,
        model_component = ifelse(all_feat_names[nz_mask] == "(Intercept)", "intercept", "snp")
      ),
      norm = norm_dt
    )
  }

  rm(dose_mat, dose_map, dose_ros); gc()
}

# ── 5. Save ────────────────────────────────────────────────────────────────────
summary_dt <- rbindlist(lapply(results_list, "[[", "summary"))
coef_list  <- Filter(Negate(is.null), lapply(results_list, "[[", "coefs"))
norm_list  <- Filter(Negate(is.null), lapply(results_list, "[[", "norm"))

out_base <- file.path(batch_dir, sprintf("batch%04d", ARRAY_ID))
fwrite(summary_dt, paste0(out_base, "_summary.tsv"), sep = "\t")
saveRDS(coef_list,  paste0(out_base, "_models.rds"))
saveRDS(norm_list,  paste0(out_base, "_norm.rds"))

n_cv  <- sum(summary_dt$mean_cv_R2 >= 0.1, na.rm = TRUE)
n_tst <- sum(summary_dt$test_R2    >= 0.1, na.rm = TRUE)
n_both <- sum(summary_dt$mean_cv_R2 >= 0.1 & summary_dt$test_R2 >= 0.1, na.rm = TRUE)
cat(sprintf("Done: %d peaks | mean_cv_R2>=0.1: %d | test_R2>=0.1: %d | both>=0.1: %d\n",
            nrow(summary_dt), n_cv, n_tst, n_both))
