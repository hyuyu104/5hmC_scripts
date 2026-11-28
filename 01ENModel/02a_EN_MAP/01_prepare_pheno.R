require(data.table); require(dplyr)

COVAR <- c("msex", "educ", "age_death", "pmi")   # per-study; Study is implicit

base_dir    <- "<PROJECT_DIR>/01ENModel/02a_EN_MAP"
results_dir <- file.path(base_dir, "results")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

hmc_file    <- "<ROSMAP_DATA_DIR>/hmc_data_871.bed.gz"
clin_file   <- "<ROSMAP_DATA_DIR>/ROSMAP_871_clinical_pathological_vars.txt"
id_map_file <- "<ROSMAP_DATA_DIR>/end_sample_871_ID_info.txt"

cat("=== 01_prepare_pheno: residualize 5hmC for all 189,308 peaks (per-study QR) ===\n")

# ── 1. Load 5hmC BED (all peaks) ─────────────────────────────────────────────
cat("Loading 5hmC BED...\n")
hmc_raw <- fread(hmc_file, showProgress = TRUE)
cat(sprintf("5hmC BED: %d peaks x %d cols\n", nrow(hmc_raw), ncol(hmc_raw)))

sample_cols <- names(hmc_raw)[-(1:6)]   # SpecimenIDs start at column 7

# ── 2. Load clinical covariates and ID map ────────────────────────────────────
clin   <- fread(clin_file) %>% rename(Projid = projid)
id_map <- fread(id_map_file)

stopifnot(length(unique(clin$Projid)) == nrow(clin))
stopifnot(length(unique(id_map$Projid)) == nrow(id_map))
stopifnot(length(setdiff(clin$Projid, id_map$Projid)) == 0)
stopifnot(length(setdiff(id_map$Projid, clin$Projid)) == 0)

# Merge: Study comes from clin
pheno <- merge(clin, id_map %>% select(-Study), by = "Projid")
stopifnot(length(setdiff(sample_cols, pheno$SpecimenID)) == 0)

# Handle 90+ age: convert to numeric 90 (no event variable)
age_cols <- grep("^age_", names(pheno), value = TRUE)
pheno <- pheno %>%
  mutate(across(all_of(age_cols), ~ readr::parse_number(as.character(.x))))

# ── 3. Build HMC matrix: rows = SpecimenID, cols = peakID ────────────────────
cat("Transposing HMC matrix...\n")
hmc_vals <- t(as.matrix(hmc_raw[, ..sample_cols]))
colnames(hmc_vals) <- hmc_raw$peakID
rownames(hmc_vals) <- sample_cols
mode(hmc_vals) <- "numeric"
cat(sprintf("HMC matrix: %d samples x %d peaks\n", nrow(hmc_vals), ncol(hmc_vals)))

# ── 4. Per-study QR residualization ──────────────────────────────────────────
cat("Residualizing 5hmC per study (QR)...\n")
resid_mat <- matrix(NA_real_, nrow = nrow(hmc_vals), ncol = ncol(hmc_vals),
                    dimnames = dimnames(hmc_vals))

pheno_dt <- as.data.table(pheno)

for (st in sort(unique(pheno_dt$Study))) {
  block <- pheno_dt[Study == st]
  ids   <- intersect(block$SpecimenID, rownames(hmc_vals))
  cat(sprintf("  Study %s: %d samples\n", st, length(ids)))

  cov_sub <- as.data.frame(block[match(ids, block$SpecimenID), ..COVAR])
  rownames(cov_sub) <- ids

  avail <- ids[complete.cases(cov_sub)]   # samples with complete covariates
  if (length(avail) < length(ids))
    cat(sprintf("    %d samples with incomplete covariates will be mean-centred\n",
                length(ids) - length(avail)))

  design <- model.matrix(~ msex + educ + age_death + pmi,
                         data = cov_sub[avail, , drop = FALSE])

  if (length(avail) >= ncol(design)) {
    fit_qr <- qr(design)
    resid_mat[avail, ] <- qr.resid(fit_qr, hmc_vals[avail, , drop = FALSE])

    missing_ids <- setdiff(ids, avail)
    if (length(missing_ids) > 0) {
      col_means <- colMeans(hmc_vals[avail, , drop = FALSE], na.rm = TRUE)
      resid_mat[missing_ids, ] <-
        sweep(hmc_vals[missing_ids, , drop = FALSE], 2, col_means, "-")
    }
  } else {
    cat(sprintf("    WARNING: too few samples (%d) for QR — falling back to mean-centering\n",
                length(avail)))
    col_means <- colMeans(hmc_vals[ids, , drop = FALSE], na.rm = TRUE)
    resid_mat[ids, ] <- sweep(hmc_vals[ids, , drop = FALSE], 2, col_means, "-")
  }
}

n_resid <- sum(rowSums(!is.na(resid_mat)) > 0)
cat(sprintf("Residualized %d samples x %d peaks\n", n_resid, ncol(resid_mat)))

# ── 5. Build peak coordinate list ─────────────────────────────────────────────
chr_col   <- names(hmc_raw)[1]
start_col <- names(hmc_raw)[2]
end_col   <- names(hmc_raw)[3]

peak_list <- hmc_raw[, .(
  peak_id    = peakID,
  chr_str    = get(chr_col),
  chr_num    = suppressWarnings(as.integer(sub("chr", "", get(chr_col)))),
  peak_start = get(start_col),
  peak_end   = get(end_col)
)]
peak_list <- peak_list[!is.na(chr_num)]   # keep autosomes only
setorder(peak_list, chr_num, peak_start)

# ── 6. Save residuals and peak list ───────────────────────────────────────────
cat("Saving pheno_residuals.rds...\n")
saveRDS(resid_mat, file.path(results_dir, "pheno_residuals.rds"))
fwrite(peak_list, file.path(results_dir, "peak_list.tsv"), sep = "\t")
cat(sprintf("pheno_residuals.rds: %d samples x %d peaks\n", nrow(resid_mat), ncol(resid_mat)))
cat(sprintf("peak_list.tsv: %d peaks\n", nrow(peak_list)))

# ── 7. Save study membership for train/test split in step 2 ──────────────────
study_dt <- pheno_dt[, .(SpecimenID, Study)]
study_dt <- study_dt[SpecimenID %in% rownames(resid_mat)]
fwrite(study_dt, file.path(results_dir, "sample_study.tsv"), sep = "\t")
cat(sprintf("sample_study.tsv: %d samples (MAP=%d, ROS=%d)\n",
            nrow(study_dt),
            sum(study_dt$Study == "MAP"),
            sum(study_dt$Study == "ROS")))
cat("Done.\n")
