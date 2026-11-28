library(data.table)
library(parallel)

base_dir    <- "<PROJECT_DIR>/01ENModel/03_heritability"
results_dir <- file.path(base_dir, "results")
pheno_dir   <- file.path(results_dir, "pheno_all")
dir.create(pheno_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(results_dir, "grm"),              recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(results_dir, "herit", "genome_all"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(results_dir, "herit", "chr_all"),    recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(results_dir, "herit", "local_all"),  recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(results_dir, "summary"),          recursive = TRUE, showWarnings = FALSE)

hmc_file    <- "<ROSMAP_DATA_DIR>/hmc_data_871.bed.gz"
clin_file   <- "<ROSMAP_DATA_DIR>/ROSMAP_871_clinical_pathological_vars.txt"
id_map_file <- "<ROSMAP_DATA_DIR>/end_sample_871_ID_info.txt"
annot_file  <- "<PROJECT_DIR>/data/ROSMAP/hmc_gene_annotation.txt"

cat("=== 01_prepare_pheno_all: residualize all 189,308 5hmC peaks ===\n")

# ── 1. All peak coordinates from annotation ───────────────────────────────────
annot <- fread(annot_file)
setnames(annot, c("peak_chr", "peak_start", "peak_end", "peak_id", "gene_id", "gene_name"))
annot <- annot[, .(peak_id, chr_str = peak_chr,
                   chr_num = as.integer(sub("chr", "", peak_chr)),
                   peak_start, peak_end)]
cat(sprintf("All peaks in annotation: %d\n", nrow(annot)))

# ── 2. Load 5hmC BED ──────────────────────────────────────────────────────────
cat("Loading 5hmC BED (may take a few minutes)...\n")
hmc_raw <- fread(hmc_file, showProgress = TRUE)

col_names <- names(hmc_raw)
if ("peak_id" %in% col_names) {
  setnames(hmc_raw, "peak_id", "peak_id")
} else if ("name" %in% col_names) {
  setnames(hmc_raw, "name", "peak_id")
} else {
  setnames(hmc_raw, col_names[4], "peak_id")
}

cat(sprintf("5hmC BED: %d rows x %d cols\n", nrow(hmc_raw), ncol(hmc_raw)))

# Keep only peaks present in annotation
peak_ids    <- annot$peak_id
hmc_raw     <- hmc_raw[peak_id %in% peak_ids]
cat(sprintf("After filtering to annotation peaks: %d rows\n", nrow(hmc_raw)))

meta_cols   <- c(names(hmc_raw)[1:3], "peak_id")
sample_cols <- setdiff(names(hmc_raw), meta_cols)
cat(sprintf("Sample columns: %d\n", length(sample_cols)))

# ── 3. Load clinical covariates and ID map ────────────────────────────────────
clin   <- fread(clin_file)
id_map <- fread(id_map_file)
cat(sprintf("Clinical rows: %d; ID map rows: %d\n", nrow(clin), nrow(id_map)))

id_map_cols <- tolower(names(id_map))
spec_col <- names(id_map)[which(id_map_cols %in% c("specimenid", "wgaid", "specimen_id"))[1]]
proj_col <- names(id_map)[which(id_map_cols %in% c("projid", "projid", "proj_id"))[1]]
if (is.na(spec_col) || is.na(proj_col)) {
  cat("ID map columns:", paste(names(id_map), collapse = ", "), "\n")
  stop("Cannot find SpecimenID or projid column in ID map.")
}
cat(sprintf("ID map: SpecimenID col='%s', projid col='%s'\n", spec_col, proj_col))
setnames(id_map, c(spec_col, proj_col), c("SpecimenID", "projid"))

clin_cols <- tolower(names(clin))
proj_clin <- names(clin)[which(clin_cols == "projid")[1]]
if (is.na(proj_clin)) {
  cat("Clinical columns:", paste(names(clin)[1:20], collapse = ", "), "\n")
  stop("Cannot find projid column in clinical file.")
}
setnames(clin, proj_clin, "projid")

find_col <- function(dt, candidates) {
  lc <- tolower(names(dt))
  for (cand in candidates) {
    idx <- which(lc == tolower(cand))
    if (length(idx) > 0) return(names(dt)[idx[1]])
  }
  return(NA_character_)
}
msex_col  <- find_col(clin, c("msex", "sex"))
educ_col  <- find_col(clin, c("educ", "education"))
age_col   <- find_col(clin, c("age_death", "age_at_death", "agedeath"))
pmi_col   <- find_col(clin, c("pmi", "post_mortem_interval"))
study_col <- find_col(clin, c("study", "cohort"))

missing_cols <- is.na(c(msex_col, educ_col, age_col, pmi_col))
if (any(missing_cols)) {
  cat("Clinical columns:", paste(names(clin)[1:30], collapse = ", "), "\n")
  stop(sprintf("Missing covariate columns: %s",
               paste(c("msex","educ","age_death","pmi")[missing_cols], collapse=", ")))
}

clin_sub <- clin[, c("projid", msex_col, educ_col, age_col, pmi_col,
                      if (!is.na(study_col)) study_col else NULL), with = FALSE]
setnames(clin_sub, c(msex_col, educ_col, age_col, pmi_col),
                   c("msex", "educ", "age_death", "pmi"))
if (!is.na(study_col)) setnames(clin_sub, study_col, "study")

if (is.character(clin_sub$age_death)) {
  n_90plus <- sum(clin_sub$age_death == "90+", na.rm = TRUE)
  if (n_90plus > 0) {
    cat(sprintf("Recoding %d '90+' age_death values to 90\n", n_90plus))
    clin_sub[age_death == "90+", age_death := "90"]
  }
}

clin_sub[, `:=`(msex = as.numeric(msex), educ = as.numeric(educ),
                age_death = as.numeric(age_death), pmi = as.numeric(pmi))]

id_clin <- merge(id_map[, .(SpecimenID, projid)], clin_sub, by = "projid")
cat(sprintf("Samples with covariates: %d\n", nrow(id_clin)))

if ("study" %in% names(id_clin)) {
  n_before <- nrow(id_clin)
  id_clin  <- id_clin[!is.na(study) & study != ""]
  cat(sprintf("Dropped %d samples with NA/empty study; retaining %d\n",
              n_before - nrow(id_clin), nrow(id_clin)))
}

n_before <- nrow(id_clin)
id_clin  <- id_clin[!is.na(msex) & !is.na(educ) & !is.na(age_death) & !is.na(pmi)]
cat(sprintf("Dropped %d samples with NA covariates; retaining %d\n",
            n_before - nrow(id_clin), nrow(id_clin)))

common_samples <- intersect(sample_cols, id_clin$SpecimenID)
cat(sprintf("Common samples (5hmC ∩ covariates ∩ known study): %d\n", length(common_samples)))
if (length(common_samples) < 100) stop("Too few common samples — check ID matching.")
id_clin <- id_clin[SpecimenID %in% common_samples]

# ── 4. Residualize 5hmC within study ─────────────────────────────────────────
cat("Residualizing 5hmC within study...\n")

if ("study" %in% names(id_clin)) {
  studies <- sort(unique(id_clin$study))
  cat(sprintf("Studies: %s\n", paste(studies, collapse = ", ")))
} else {
  cat("No study column found; residualizing all samples together.\n")
  id_clin[, study := "all"]
  studies <- "all"
}

hmc_mat <- as.matrix(hmc_raw[, ..common_samples])
rownames(hmc_mat) <- hmc_raw$peak_id  # peaks × samples
hmc_mat <- t(hmc_mat)                  # samples × peaks
rownames(hmc_mat) <- common_samples

cov_dt <- id_clin[match(common_samples, SpecimenID)]
stopifnot(all(cov_dt$SpecimenID == common_samples))

resid_mat <- matrix(NA_real_, nrow = length(common_samples), ncol = nrow(hmc_raw),
                    dimnames = list(common_samples, hmc_raw$peak_id))

for (s in studies) {
  idx   <- which(!is.na(cov_dt$study) & cov_dt$study == s)
  cov_s <- cov_dt[idx]
  hmc_s <- hmc_mat[idx, , drop = FALSE]
  n_params <- 5L
  if (nrow(cov_s) <= n_params) {
    cat(sprintf("  Study '%s': only %d samples — skipping.\n", s, nrow(cov_s)))
    next
  }
  X     <- model.matrix(~ msex + educ + age_death + pmi, data = as.data.frame(cov_s))
  qr_X  <- qr(X)
  resid_mat[idx, ] <- qr.resid(qr_X, hmc_s)
  cat(sprintf("  Study '%s': %d samples residualized.\n", s, length(idx)))
}
cat("Residualization complete.\n")

# ── 5. Load PLINK FAM ─────────────────────────────────────────────────────────
geno_prefix <- paste0(
  "<ROSMAP_DATA_DIR>/",
  "GRCh38_CrossMap_sort_miss01_uniq_871_id_nodup_hwe10_maf05_remove_33_duplicated_variants"
)
fam <- fread(paste0(geno_prefix, ".fam"), header = FALSE,
             col.names = c("FID","IID","PAT","MAT","SEX","PHENO"))
cat(sprintf("PLINK FAM samples: %d\n", nrow(fam)))

common_final <- intersect(fam$IID, common_samples)
cat(sprintf("Samples in FAM ∩ 5hmC ∩ covariates: %d\n", length(common_final)))
if (length(common_final) < 100) stop("Too few samples after FAM intersection.")
fam_sub <- fam[IID %in% common_final]

# ── 6. Write GCTA phenotype files ─────────────────────────────────────────────
# Filter annotation to peaks that were actually in the BED and residualized
annot <- annot[peak_id %in% colnames(resid_mat)]
cat(sprintf("Writing %d phenotype files to %s...\n", nrow(annot), pheno_dir))

n_cores <- min(4L, detectCores())
invisible(mclapply(annot$peak_id, function(pid) {
  vals <- resid_mat[fam_sub$IID, pid]
  phe  <- data.table(FID = fam_sub$FID, IID = fam_sub$IID, phe = vals)
  phe[is.na(phe), phe := -9]
  fwrite(phe, file.path(pheno_dir, paste0(pid, ".phe")),
         sep = " ", col.names = FALSE)
}, mc.cores = n_cores))

n_written <- length(list.files(pheno_dir, pattern = "\\.phe$"))
cat(sprintf("Phenotype files written: %d\n", n_written))

# ── 7. Write peak list ────────────────────────────────────────────────────────
setcolorder(annot, c("peak_id", "chr_str", "chr_num", "peak_start", "peak_end"))
setorder(annot, chr_num, peak_start)

out_list <- file.path(results_dir, "peak_list_all.tsv")
fwrite(annot, out_list, sep = "\t")
cat(sprintf("Peak list saved: %s  (%d peaks)\n", out_list, nrow(annot)))
cat(sprintf("Batches needed (BATCH=1000): %d\n", ceiling(nrow(annot) / 1000)))
