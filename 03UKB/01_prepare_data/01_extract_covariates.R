library(data.table)

WKDIR      <- "<PROJECT_DIR>"
UKB_DIR    <- "<UKB_PHENO_DIR>"
SAMPLE_F   <- file.path(UKB_DIR, "sample_files_new/ukb<UKB_APP_ID>_imp_chr1_v3_s<UKB_SAMPLE_N>.sample")
OUT_DIR    <- file.path(WKDIR, "03UKB/01_prepare_data/results")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

out_file <- file.path(OUT_DIR, "covariates.txt")
if (file.exists(out_file)) {
  cat("Output already exists — skipping.\n")
  quit(status = 0)
}

cat("=== 01_extract_covariates: prepare UKB covariate table ===\n")

# ── 1. <UKB_BASKET_BASELINE>: sex, age, education, ethnicity ──────────────────────────────
cat("Reading <UKB_BASKET_BASELINE>...\n")
f1 <- fread(
  file.path(UKB_DIR, "<UKB_BASKET_BASELINE>.tab"),
  select = c("f.eid",
             "f.31.0.0",    # sex (0=F, 1=M)
             "f.21022.0.0", # age at recruitment (years)
             "f.845.0.0",   # age completed full-time education
             "f.21000.0.0") # ethnic background
)
setnames(f1, c("eid", "sex", "age", "age_edu", "ethnicity"))
cat(sprintf("  Loaded %d samples\n", nrow(f1)))

# ── 2. <UKB_BASKET_GENETIC>: BMI, assessment centre, genetic sex, genetic PCs 1-10 ────────
cat("Reading <UKB_BASKET_GENETIC>...\n")
pc_fields <- paste0("f.22009.0.", 1:10)
f2 <- fread(
  file.path(UKB_DIR, "<UKB_BASKET_GENETIC>.tab"),
  select = c("f.eid",
             "f.21001.0.0", # BMI (outcome)
             "f.54.0.0",    # assessment centre
             "f.22001.0.0", # genetic sex (0=F, 1=M)
             pc_fields)
)
pc_names <- paste0("PC", 1:10)
setnames(f2, c("eid", "bmi", "centre", "sex_genetic", pc_names))
cat(sprintf("  Loaded %d samples\n", nrow(f2)))

# ── 3. Merge phenotype tables ─────────────────────────────────────────────────
cat("Merging phenotype tables...\n")
dt <- merge(f1, f2, by = "eid", all = FALSE)
cat(sprintf("  %d samples after inner join\n", nrow(dt)))

# ── 4. Filter: self-reported white ancestry ───────────────────────────────────
# UKB coding: 1=White, 1001=British, 1002=Irish, 1003=Any other white
n_before <- nrow(dt)
dt <- dt[ethnicity %in% c(1L, 1001L, 1002L, 1003L)]
cat(sprintf("  %d → %d samples after white-ancestry filter\n", n_before, nrow(dt)))

# ── 5. Filter: sex concordance (self-reported vs genetic) ─────────────────────
n_before <- nrow(dt)
dt <- dt[!is.na(sex) & !is.na(sex_genetic) & sex == sex_genetic]
cat(sprintf("  %d → %d samples after sex-concordance filter\n", n_before, nrow(dt)))

# ── 6. Recode education: years = age_completed_edu - 5 ───────────────────────
# Age 5 is the typical school start age in the UK; clamp to [0, 30].
dt[, educ := pmin(pmax(age_edu - 5L, 0L), 30L)]

# ── 7. Drop samples missing any key covariate or BMI ─────────────────────────
key_vars <- c("bmi", "sex", "age", "educ", pc_names, "centre")
n_before <- nrow(dt)
dt <- dt[complete.cases(dt[, ..key_vars])]
cat(sprintf("  %d → %d samples after dropping NA in covariates/BMI\n", n_before, nrow(dt)))

# ── 8. Select and order final columns ─────────────────────────────────────────
final_cols <- c("eid", "bmi", "sex", "age", "educ", pc_names, "centre")
dt <- dt[, ..final_cols]
setorder(dt, eid)

# ── 9. Overlap with genotype sample file ──────────────────────────────────────
cat("\nChecking overlap with genotype sample file...\n")
# Skip first two rows (header + type row) in the .sample file
samp <- fread(SAMPLE_F, skip = 2L, select = 1L, col.names = "eid")
n_geno   <- nrow(samp)
n_overlap <- sum(dt$eid %in% samp$eid)
cat(sprintf("  Genotype file: %d samples\n", n_geno))
cat(sprintf("  Covariate file: %d samples\n", nrow(dt)))
cat(sprintf("  Overlap: %d samples (%.1f%% of covariate set)\n",
            n_overlap, 100 * n_overlap / nrow(dt)))

# ── 10. Write output ──────────────────────────────────────────────────────────
fwrite(dt, out_file, sep = "\t")
cat(sprintf("\nSaved %d samples × %d variables to %s\n",
            nrow(dt), ncol(dt) - 1L, out_file))
cat("Done.\n")
