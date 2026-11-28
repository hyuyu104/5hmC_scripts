library(data.table)

# Prepare an ALL-ANCESTRY UKB covariate table for the ancestry analysis.
# Clone of 03UKB/01_prepare_data/01_extract_covariates.R but WITHOUT the
# white-ancestry filter: instead we derive a broad ancestry group (anc_group)
# from self-reported ethnicity (field 21000) and keep all clusters.

WKDIR      <- "<PROJECT_DIR>"
UKB_DIR    <- "<UKB_PHENO_DIR>"
SAMPLE_F   <- file.path(UKB_DIR, "sample_files_new/ukb<UKB_APP_ID>_imp_chr1_v3_s<UKB_SAMPLE_N>.sample")
OUT_DIR    <- file.path(WKDIR, "03UKB/03_ancestry/results")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

out_file <- file.path(OUT_DIR, "ancestry_covariates.txt")
if (file.exists(out_file)) {
  cat("Output already exists — skipping.\n")
  quit(status = 0)
}

cat("=== 01_prepare_ancestry: all-ancestry UKB covariate table ===\n")

# ── 1. <UKB_BASKET_BASELINE>: sex, age, education, ethnicity ──────────────────────────────
cat("Reading <UKB_BASKET_BASELINE>...\n")
f1 <- fread(
  file.path(UKB_DIR, "<UKB_BASKET_BASELINE>.tab"),
  select = c("f.eid",
             "f.31.0.0",    # sex (0=F, 1=M)
             "f.21022.0.0", # age at recruitment (years)
             "f.845.0.0",   # age completed full-time education
             "f.21000.0.0") # ethnic background (self-reported)
)
setnames(f1, c("eid", "sex", "age", "age_edu", "ethnicity"))
cat(sprintf("  Loaded %d samples\n", nrow(f1)))

# ── 2. <UKB_BASKET_GENETIC>: BMI, assessment centre, genetic sex, genetic PCs 1-10 ────────
cat("Reading <UKB_BASKET_GENETIC>...\n")
pc_fields <- paste0("f.22009.0.", 1:10)
f2 <- fread(
  file.path(UKB_DIR, "<UKB_BASKET_GENETIC>.tab"),
  select = c("f.eid",
             "f.21001.0.0", # BMI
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

# ── 4. Assign broad ancestry group from self-reported ethnicity (field 21000) ─
# UKB coding (broad groups): 1=White (1001 British, 1002 Irish, 1003 other white)
# 3=South Asian (3001 Indian, 3002 Pakistani, 3003 Bangladeshi)
# 4=Black/African (4001 Caribbean, 4002 African, 4003 other black)
# 5=Chinese/East Asian. 2xxx=Mixed, 6=Other, -1/-3=prefer not/unknown.
dt[, anc_group := fcase(
  ethnicity %in% c(1L, 1001L, 1002L, 1003L), "European",
  ethnicity %in% c(3L, 3001L, 3002L, 3003L), "SouthAsian",
  ethnicity %in% c(4L, 4001L, 4002L, 4003L), "African",
  ethnicity == 5L,                            "EastAsian",
  default = NA_character_
)]
n_before <- nrow(dt)
dt <- dt[!is.na(anc_group)]
cat(sprintf("  %d → %d samples after assigning broad ancestry group\n", n_before, nrow(dt)))
cat("  Ethnicity-group counts (pre-QC):\n")
print(dt[, .N, by = anc_group][order(-N)])

# ── 5. Filter: sex concordance (self-reported vs genetic) ─────────────────────
n_before <- nrow(dt)
dt <- dt[!is.na(sex) & !is.na(sex_genetic) & sex == sex_genetic]
cat(sprintf("  %d → %d samples after sex-concordance filter\n", n_before, nrow(dt)))

# ── 6. Recode education: years = age_completed_edu - 5 (clamp [0,30]) ─────────
dt[, educ := pmin(pmax(age_edu - 5L, 0L), 30L)]

# ── 7. Drop samples missing any CORE covariate (BMI kept even if missing) ─────
# BMI is dropped per-factor in 04, so BMI-missing individuals still contribute
# to the age analyses and to the continuous-ancestry analysis.
core_vars <- c("sex", "age", "educ", pc_names, "centre")
n_before  <- nrow(dt)
dt <- dt[complete.cases(dt[, ..core_vars])]
cat(sprintf("  %d → %d samples after dropping NA in core covariates\n", n_before, nrow(dt)))

# ── 8. Select and order final columns ─────────────────────────────────────────
final_cols <- c("eid", "anc_group", "bmi", "sex", "age", "educ", pc_names, "centre")
dt <- dt[, ..final_cols]
setorder(dt, eid)

# ── 9. Overlap with genotype sample file ──────────────────────────────────────
cat("\nChecking overlap with genotype sample file...\n")
samp <- fread(SAMPLE_F, skip = 2L, select = 1L, col.names = "eid")
n_overlap <- sum(dt$eid %in% samp$eid)
cat(sprintf("  Genotype file: %d samples\n", nrow(samp)))
cat(sprintf("  Covariate file: %d samples\n", nrow(dt)))
cat(sprintf("  Overlap: %d samples (%.1f%% of covariate set)\n",
            n_overlap, 100 * n_overlap / nrow(dt)))

cat("\nFinal per-group sample sizes:\n")
print(dt[, .(N = .N, N_with_bmi = sum(!is.na(bmi))), by = anc_group][order(-N)])

# ── 10. Write output ──────────────────────────────────────────────────────────
fwrite(dt, out_file, sep = "\t")
cat(sprintf("\nSaved %d samples × %d variables to %s\n",
            nrow(dt), ncol(dt) - 1L, out_file))
cat("Done.\n")
