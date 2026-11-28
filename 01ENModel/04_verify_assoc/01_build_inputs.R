library(data.table)

WKDIR     <- "<PROJECT_DIR>"
PEAKS_DIR <- file.path(WKDIR, "data/01_en_peaks")
BASE_DIR  <- file.path(WKDIR, "01ENModel/04_verify_assoc")
RES_DIR   <- file.path(BASE_DIR, "results")
dir.create(RES_DIR, recursive = TRUE, showWarnings = FALSE)

cat("=== 01_build_inputs: build norm and coef lookups for selected peaks ===\n")

# Derive upstream source directory from the symlink tag written by 03_decide_peaks.sh
source_type <- trimws(readLines(file.path(PEAKS_DIR, "source.txt")))
cat(sprintf("EN model source: %s\n", source_type))
src_results <- file.path(WKDIR, "01ENModel",
                         switch(source_type, "02a" = "02a_EN_MAP", "02b" = "02b_EN_ROSMAP",
                                stop("Unknown source: ", source_type)),
                         "results")

# ── Selected peaks ────────────────────────────────────────────────────────────────
peaks <- fread(file.path(PEAKS_DIR, "selected_peaks.tsv"))
cat(sprintf("Selected peaks: %d\n", nrow(peaks)))
selected_pids <- peaks$peak_id

# ── 1. Build norm lookup from batch*_norm.rds ─────────────────────────────────────
# Each norm.rds is a named list: peak_id -> data.table(peak_id, feature, col_mean, col_sd)
# Only non-zero-coefficient SNPs are stored, so missing peaks → intercept-only model.
batch_dir  <- file.path(PEAKS_DIR, "batches")
norm_files <- sort(list.files(batch_dir, pattern = "^batch[0-9]+_norm\\.rds$", full.names = TRUE))
cat(sprintf("Scanning %d norm files...\n", length(norm_files)))

norm_parts <- vector("list", length(norm_files))
for (i in seq_along(norm_files)) {
  nrm  <- readRDS(norm_files[i])
  hits <- intersect(names(nrm), selected_pids)
  if (length(hits) > 0L)
    norm_parts[[i]] <- rbindlist(nrm[hits])
  if (i %% 200L == 0L)
    cat(sprintf("  %d / %d norm files scanned\n", i, length(norm_files)))
}
norm_selected <- rbindlist(Filter(Negate(is.null), norm_parts))
cat(sprintf("Norm entries for selected peaks: %d rows covering %d peaks\n",
            nrow(norm_selected), length(unique(norm_selected$peak_id))))
saveRDS(norm_selected, file.path(RES_DIR, "norm_selected.rds"))

# ── 2. Load model coefficient TSVs for all selected peaks ────────────────────────
models_dir <- file.path(PEAKS_DIR, "models")
coef_parts <- vector("list", length(selected_pids))
n_missing  <- 0L
for (i in seq_along(selected_pids)) {
  pid   <- selected_pids[i]
  fpath <- file.path(models_dir, paste0(pid, "_elastic_net_model.tsv"))
  if (!file.exists(fpath)) { n_missing <- n_missing + 1L; next }
  coef_parts[[i]] <- fread(fpath)
}
coefs_selected <- rbindlist(Filter(Negate(is.null), coef_parts))
cat(sprintf("Model TSVs loaded: %d peaks (%d missing)\n",
            length(unique(coefs_selected$peak_id)), n_missing))
saveRDS(coefs_selected, file.path(RES_DIR, "coefs_selected.rds"))

# ── 3. Save path manifest ─────────────────────────────────────────────────────────
paths <- list(
  pheno_residuals = file.path(src_results, "pheno_residuals.rds"),
  sample_study    = file.path(src_results, "sample_study.tsv"),
  source_type     = source_type
)
saveRDS(paths, file.path(RES_DIR, "paths.rds"))
cat(sprintf("pheno_residuals path: %s\n", paths$pheno_residuals))
cat("Done.\n")
