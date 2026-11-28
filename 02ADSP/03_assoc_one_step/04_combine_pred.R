library(data.table)

WKDIR   <- "<PROJECT_DIR>"
OUT_DIR <- file.path(WKDIR, "02ADSP/03_assoc_one_step/results")

out_file <- file.path(OUT_DIR, "predicted_5hmc.rds")
if (file.exists(out_file)) {
  cat("Output already exists — skipping.\n")
  quit(status = 0)
}

cat("=== 04_combine_pred: assemble full prediction matrix ===\n")

# ── 1. Discover sample IDs from first non-empty chr RDS ──────────────────────
all_samp_ids <- NULL
for (chr in 1:22) {
  f <- file.path(OUT_DIR, sprintf("chr%02d_pred.rds", chr))
  if (!file.exists(f)) next
  m <- readRDS(f)
  if (is.matrix(m) && nrow(m) > 0L && ncol(m) > 0L) {
    all_samp_ids <- colnames(m)
    rm(m)
    break
  }
  rm(m)
}
if (is.null(all_samp_ids)) stop("No non-empty chr pred files found in ", OUT_DIR)
cat(sprintf("Samples: %d\n", length(all_samp_ids)))

# ── 2. Collect all peak IDs ───────────────────────────────────────────────────
all_peak_ids <- character(0)
for (chr in 1:22) {
  f <- file.path(OUT_DIR, sprintf("chr%02d_pred.rds", chr))
  if (!file.exists(f)) next
  m <- readRDS(f)
  if (is.matrix(m) && nrow(m) > 0L) all_peak_ids <- c(all_peak_ids, rownames(m))
  rm(m)
}
cat(sprintf("Total peaks: %d\n", length(all_peak_ids)))

# ── 3. Assemble full matrix ───────────────────────────────────────────────────
pred_mat <- matrix(NA_real_, nrow = length(all_peak_ids), ncol = length(all_samp_ids),
                   dimnames = list(all_peak_ids, all_samp_ids))

for (chr in 1:22) {
  f <- file.path(OUT_DIR, sprintf("chr%02d_pred.rds", chr))
  if (!file.exists(f)) next
  m <- readRDS(f)
  if (is.matrix(m) && nrow(m) > 0L) {
    pred_mat[rownames(m), ] <- m
    cat(sprintf("chr%02d: %d peaks merged\n", chr, nrow(m)))
  }
  rm(m)
}

# ── 4. Save ───────────────────────────────────────────────────────────────────
saveRDS(list(pred = pred_mat, peak_ids = rownames(pred_mat), sample_ids = colnames(pred_mat)),
        out_file)
cat(sprintf("Saved: %s  [%d peaks × %d samples]\n",
            out_file, nrow(pred_mat), ncol(pred_mat)))
cat("Done.\n")
