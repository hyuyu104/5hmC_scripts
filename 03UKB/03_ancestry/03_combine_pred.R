library(data.table)

# Assemble the ancestry-analysis prediction matrix:
#   (a) non-European predictions from chr01..22_pred_nonwhite.rds (this folder)
#   (b) a reproducible random ~50k European subsample reused from
#       02_bmi_assoc/results/predicted_5hmc.rds (predictions are a pure genotype
#       score, so European values are identical to those computed in 02).
# Output: predicted_5hmc_anc.rds = list(pred = <peaks x ~130k eid>, peak_ids, sample_ids)

WKDIR    <- "<PROJECT_DIR>"
OUT_DIR  <- file.path(WKDIR, "03UKB/03_ancestry/results")
WHITE_F  <- file.path(WKDIR, "03UKB/02_bmi_assoc/results/predicted_5hmc.rds")
COV_F    <- file.path(OUT_DIR, "ancestry_covariates.txt")

N_EUR_SUBSAMPLE <- 50000L
SEED            <- 1L

out_file <- file.path(OUT_DIR, "predicted_5hmc_anc.rds")
if (file.exists(out_file)) {
  cat("Output already exists — skipping.\n")
  quit(status = 0)
}

cat("=== 03_combine_pred: assemble ancestry analysis matrix ===\n")

# ── 1. Non-European: discover peak/sample IDs, assemble ───────────────────────
nonwhite_files <- file.path(OUT_DIR, sprintf("chr%02d_pred_nonwhite.rds", 1:22))

all_samp_ids <- NULL
for (f in nonwhite_files) {
  if (!file.exists(f)) next
  m <- readRDS(f)
  if (is.matrix(m) && nrow(m) > 0L && ncol(m) > 0L) { all_samp_ids <- colnames(m); rm(m); break }
  rm(m)
}
if (is.null(all_samp_ids)) stop("No non-empty non-white chr pred files found in ", OUT_DIR)
cat(sprintf("Non-European samples: %d\n", length(all_samp_ids)))

all_peak_ids <- character(0)
for (f in nonwhite_files) {
  if (!file.exists(f)) next
  m <- readRDS(f)
  if (is.matrix(m) && nrow(m) > 0L) all_peak_ids <- c(all_peak_ids, rownames(m))
  rm(m)
}
all_peak_ids <- unique(all_peak_ids)
cat(sprintf("Total peaks (non-European): %d\n", length(all_peak_ids)))

nw_mat <- matrix(NA_real_, nrow = length(all_peak_ids), ncol = length(all_samp_ids),
                 dimnames = list(all_peak_ids, all_samp_ids))
for (f in nonwhite_files) {
  if (!file.exists(f)) next
  m <- readRDS(f)
  if (is.matrix(m) && nrow(m) > 0L) {
    nw_mat[rownames(m), ] <- m
    cat(sprintf("  %s: %d peaks merged\n", basename(f), nrow(m)))
  }
  rm(m)
}

# ── 2. European: reuse 02 predictions, random 50k subsample ───────────────────
cat("Loading European predictions from 02_bmi_assoc...\n")
white_obj <- readRDS(WHITE_F)
white_mat <- white_obj$pred          # peaks x European eid
cat(sprintf("European predictions: %d peaks x %d samples\n",
            nrow(white_mat), ncol(white_mat)))

# Restrict European columns to those present in the all-ancestry covariate table
# (anc_group == "European") so cluster labelling downstream is consistent.
cov      <- fread(COV_F, select = c("eid", "anc_group"))
eur_eids <- as.character(cov[anc_group == "European", eid])
white_cols <- intersect(colnames(white_mat), eur_eids)
cat(sprintf("European columns in covariate table: %d\n", length(white_cols)))

set.seed(SEED)
if (length(white_cols) > N_EUR_SUBSAMPLE)
  white_cols <- sample(white_cols, N_EUR_SUBSAMPLE)
white_mat <- white_mat[, white_cols, drop = FALSE]
cat(sprintf("European subsample kept: %d samples (seed=%d)\n", ncol(white_mat), SEED))

# ── 3. Align peaks and cbind ──────────────────────────────────────────────────
common_peaks <- intersect(rownames(white_mat), rownames(nw_mat))
cat(sprintf("Peaks shared European/non-European: %d\n", length(common_peaks)))
stopifnot(length(common_peaks) > 0L)

# Guard against duplicate EIDs across the two blocks (shouldn't happen: disjoint groups)
dup_eids <- intersect(colnames(white_mat), colnames(nw_mat))
if (length(dup_eids) > 0L) {
  cat(sprintf("WARNING: %d EIDs in both blocks — dropping from non-European block\n",
              length(dup_eids)))
  nw_mat <- nw_mat[, setdiff(colnames(nw_mat), dup_eids), drop = FALSE]
}

pred_mat <- cbind(white_mat[common_peaks, , drop = FALSE],
                  nw_mat[common_peaks, , drop = FALSE])
cat(sprintf("Combined matrix: %d peaks x %d samples\n", nrow(pred_mat), ncol(pred_mat)))

# ── 4. Save ───────────────────────────────────────────────────────────────────
saveRDS(list(pred = pred_mat, peak_ids = rownames(pred_mat), sample_ids = colnames(pred_mat)),
        out_file)
cat(sprintf("Saved: %s\n", out_file))
cat("Done.\n")
