library(data.table)

base_dir    <- "<PROJECT_DIR>/01ENModel/02a_EN_MAP"
results_dir <- file.path(base_dir, "results")
batch_dir   <- file.path(results_dir, "batches")
models_dir  <- file.path(results_dir, "models")
summary_dir <- file.path(results_dir, "summary")
dir.create(models_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)

# Matching the earlier pipeline's selection criterion: both metrics must pass
CV_R2_THRESHOLD  <- 0.1
TEST_R2_THRESHOLD <- 0.1

cat("=== 03_combine: aggregate batch results and write model TSVs ===\n")

# ── 1. Combine per-batch summaries ────────────────────────────────────────────
summary_files <- sort(list.files(batch_dir, pattern = "^batch[0-9]+_summary\\.tsv$",
                                 full.names = TRUE))
cat(sprintf("Batch summary files found: %d\n", length(summary_files)))
if (length(summary_files) == 0L) stop("No batch summary files found in ", batch_dir)

all_summary <- rbindlist(lapply(summary_files, fread))
fwrite(all_summary, file.path(summary_dir, "all_peaks_cv_r2.tsv"), sep = "\t")
cat(sprintf("Total peaks: %d\n", nrow(all_summary)))

# Report distributions at multiple thresholds
for (thr in c(0.01, 0.05, 0.10)) {
  n_cv  <- sum(all_summary$mean_cv_R2 >= thr, na.rm = TRUE)
  n_tst <- sum(all_summary$test_R2    >= thr, na.rm = TRUE)
  n_both <- sum(all_summary$mean_cv_R2 >= thr & all_summary$test_R2 >= thr, na.rm = TRUE)
  cat(sprintf("  >= %.2f: mean_cv_R2=%d | test_R2=%d | both=%d\n",
              thr, n_cv, n_tst, n_both))
}

# ── 2. Select peaks by threshold (both metrics) ───────────────────────────────
selected <- all_summary[!is.na(mean_cv_R2) & !is.na(test_R2) &
                          mean_cv_R2 >= CV_R2_THRESHOLD &
                          test_R2    >= TEST_R2_THRESHOLD]
setorder(selected, -test_R2)
fwrite(selected, file.path(summary_dir, "selected_peaks.tsv"), sep = "\t")
cat(sprintf("Selected peaks (mean_cv_R2>=%.2f AND test_R2>=%.2f): %d\n",
            CV_R2_THRESHOLD, TEST_R2_THRESHOLD, nrow(selected)))

# ── 3. Write per-peak model TSVs for selected peaks ───────────────────────────
selected_pids <- selected$peak_id
n_written     <- 0L

rds_files <- sort(list.files(batch_dir, pattern = "^batch[0-9]+_models\\.rds$",
                              full.names = TRUE))
cat(sprintf("Loading %d batch model files...\n", length(rds_files)))

for (rds_file in rds_files) {
  coef_list <- readRDS(rds_file)
  if (length(coef_list) == 0L) next

  coef_all  <- rbindlist(coef_list)
  batch_hits <- intersect(coef_all$peak_id, selected_pids)
  if (length(batch_hits) == 0L) next

  for (pid in batch_hits) {
    peak_coefs <- coef_all[peak_id == pid]
    if (nrow(peak_coefs) == 0L) next
    fwrite(peak_coefs,
           file.path(models_dir, paste0(pid, "_elastic_net_model.tsv")),
           sep = "\t")
    n_written <- n_written + 1L
  }
}

cat(sprintf("Done. %d model TSVs written to: %s\n", n_written, models_dir))
