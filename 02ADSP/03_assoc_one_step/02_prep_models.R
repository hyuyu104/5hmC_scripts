library(data.table)

WKDIR     <- "<PROJECT_DIR>"
OUT_DIR   <- file.path(WKDIR, "02ADSP/03_assoc_one_step/results")
MODEL_DIR <- file.path(WKDIR, "data/01_en_peaks/models")
BATCH_DIR <- file.path(WKDIR, "data/01_en_peaks/batches")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

out_file <- file.path(OUT_DIR, "models_norms.rds")
if (file.exists(out_file)) {
  cat("Output already exists — skipping.\n")
  quit(status = 0)
}

cat("=== 02_prep_models: consolidate model coefficients and norm stats ===\n")

# ── 1. Batch norm stats ───────────────────────────────────────────────────────
cat("Loading batch norm files...\n")
norm_files <- sort(list.files(BATCH_DIR, pattern = "^batch.*_norm\\.rds$", full.names = TRUE))
if (length(norm_files) == 0L) stop("No batch norm files found in ", BATCH_DIR)
norm_all <- rbindlist(lapply(norm_files, function(f) rbindlist(readRDS(f))))
setkey(norm_all, peak_id, feature)
cat(sprintf("Norm stats: %d peak-SNP pairs from %d files\n", nrow(norm_all), length(norm_files)))

# ── 2. Model TSV files ────────────────────────────────────────────────────────
cat("Loading model TSV files...\n")
model_files <- sort(list.files(MODEL_DIR, pattern = "_elastic_net_model\\.tsv$", full.names = TRUE))
if (length(model_files) == 0L) stop("No model files found in ", MODEL_DIR)
model_all <- rbindlist(lapply(model_files, fread))
setkey(model_all, peak_id, feature)
cat(sprintf("Models: %d peaks\n", uniqueN(model_all$peak_id)))

# ── 3. Save consolidated lookup ───────────────────────────────────────────────
saveRDS(list(norm = norm_all, models = model_all), out_file)
cat(sprintf("Saved: %s\n", out_file))
cat("Done.\n")
