library(data.table)

WKDIR   <- "<PROJECT_DIR>"
PRED_F  <- file.path(WKDIR, "02ADSP/03_assoc_one_step/results/predicted_5hmc.rds")
OUT_DIR <- file.path(WKDIR, "02ADSP/04_assoc_together/results")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

PHENO_DIR     <- "<ADSP_PHENO_DIR>"
BIOMARKER_F   <- file.path(PHENO_DIR, "ADSP-PHC-FluidBiomarker_DS_2024.12.16.v2_ALL.csv")
CASECONTROL_F <- file.path(PHENO_DIR, "ADSPCaseControlPhenotypes_DS_2022.08.18.v4_ALL.csv")
COGNITION_F   <- file.path(PHENO_DIR, "ADSP-PHC-Cognition_DS_2024.12.16_ALL.csv")

MIN_N_TOTAL <- 10L

cat("=== 01_assoc: pooled association between predicted 5hmC and phenotypes (study as covariate) ===\n")

# ── 1. Load predictions ───────────────────────────────────────────────────────
pred_obj <- readRDS(PRED_F)
pred_mat <- pred_obj$pred
peak_ids <- rownames(pred_mat)
samp_ids <- colnames(pred_mat)
cat(sprintf("Predictions: %d peaks × %d samples\n", length(peak_ids), length(samp_ids)))

# ── 2. Load phenotype tables ──────────────────────────────────────────────────
cat("Loading phenotype data...\n")
biom <- fread(BIOMARKER_F)[PHC_Race == 5L,
  .(SUBJID, Study, Tau_RAW, pTau_RAW, PHC_Age_Biomarker, PHC_Sex, PHC_Education)]

cogn <- fread(COGNITION_F)[PHC_Race == 5L,
  .(SUBJID, Study, PHC_Visit, PHC_EXF, PHC_LAN, PHC_MEM,
    PHC_Age_Cognition, PHC_Sex, PHC_Education)]
cogn <- cogn[, .SD[which.max(PHC_Visit)], by = SUBJID]

cc <- fread(CASECONTROL_F)[Race == 5L,
  .(SUBJID, Cohort, AD, Age, Sex)]

cat(sprintf("Biomarker: %d | Cognition: %d | CaseControl: %d white subjects\n",
            nrow(biom), nrow(cogn), nrow(cc)))

# ── 3. Phenotype specifications ───────────────────────────────────────────────
PHENO_SPECS <- list(
  list(name = "Tau_RAW",  data = biom, outcome = "Tau_RAW",
       age = "PHC_Age_Biomarker", sex = "PHC_Sex", edu = "PHC_Education", study = "Study"),
  list(name = "pTau_RAW", data = biom, outcome = "pTau_RAW",
       age = "PHC_Age_Biomarker", sex = "PHC_Sex", edu = "PHC_Education", study = "Study"),
  list(name = "PHC_EXF",  data = cogn, outcome = "PHC_EXF",
       age = "PHC_Age_Cognition", sex = "PHC_Sex", edu = "PHC_Education", study = "Study"),
  list(name = "PHC_LAN",  data = cogn, outcome = "PHC_LAN",
       age = "PHC_Age_Cognition", sex = "PHC_Sex", edu = "PHC_Education", study = "Study"),
  list(name = "PHC_MEM",  data = cogn, outcome = "PHC_MEM",
       age = "PHC_Age_Cognition", sex = "PHC_Sex", edu = "PHC_Education", study = "Study"),
  list(name = "AD",        data = cc,  outcome = "AD",
       age = "Age", sex = "Sex", edu = NULL, study = "Cohort")
)

# ── 4. Per-phenotype pooled association loop ──────────────────────────────────
for (spec in PHENO_SPECS) {
  cat(sprintf("\n--- Phenotype: %s ---\n", spec$name))

  cols_sel <- c("SUBJID", spec$study, spec$outcome, spec$age, spec$sex)
  if (!is.null(spec$edu)) cols_sel <- c(cols_sel, spec$edu)

  pheno_sub <- spec$data[SUBJID %in% samp_ids, .SD, .SDcols = cols_sel]
  new_names <- c("SUBJID", "study", "outcome", "age", "sex")
  if (!is.null(spec$edu)) new_names <- c(new_names, "edu")
  setnames(pheno_sub, new_names)
  pheno_sub[, age := suppressWarnings(as.numeric(age))]
  pheno_sub[, study := factor(study)]

  if (nrow(pheno_sub) == 0L) { cat("  No overlapping subjects, skipping.\n"); next }
  cat(sprintf("  Subjects with predictions: %d  |  studies: %s\n",
              nrow(pheno_sub), paste(levels(pheno_sub$study), collapse = ", ")))

  subj_ord <- pheno_sub$SUBJID
  pred_sub <- pred_mat[, subj_ord, drop = FALSE]

  has_edu <- !is.null(spec$edu)
  fmla    <- if (has_edu) outcome ~ pred_hmc + age + sex + edu + study
             else         outcome ~ pred_hmc + age + sex + study

  base_df   <- as.data.frame(pheno_sub)
  res_list  <- vector("list", length(peak_ids))

  for (i in seq_along(peak_ids)) {
    pid      <- peak_ids[i]
    pred_vec <- pred_sub[pid, ]
    if (all(is.na(pred_vec))) next

    df          <- base_df
    df$pred_hmc <- pred_vec

    keep <- !is.na(df$pred_hmc) & !is.na(df$outcome) & !is.na(df$age) & !is.na(df$sex)
    if (has_edu) keep <- keep & !is.na(df$edu)
    df <- df[keep, , drop = FALSE]

    if (nrow(df) < MIN_N_TOTAL) next
    if (sd(df$pred_hmc) < 1e-8) next
    if (length(unique(df$outcome)) < 2L) next

    fit <- tryCatch(lm(fmla, data = df), error = function(e) NULL)
    if (is.null(fit)) next
    ct <- summary(fit)$coefficients
    if (!"pred_hmc" %in% rownames(ct)) next

    res_list[[i]] <- data.table(
      peak_id = pid,
      beta    = ct["pred_hmc", "Estimate"],
      se      = ct["pred_hmc", "Std. Error"],
      t_stat  = ct["pred_hmc", "t value"],
      p_value = ct["pred_hmc", "Pr(>|t|)"],
      n       = nrow(df))
  }

  res_dt <- rbindlist(Filter(Negate(is.null), res_list))

  cat(sprintf("  Peaks tested: %d  |  min p: %.2e\n",
              nrow(res_dt),
              if (nrow(res_dt) > 0L) min(res_dt$p_value, na.rm = TRUE) else NA_real_))

  fwrite(res_dt, file.path(OUT_DIR, sprintf("assoc_%s.tsv", spec$name)), sep = "\t")

  rm(pred_sub, base_df, res_list); gc()
}

# ── 5. Combine all results ────────────────────────────────────────────────────
assoc_files <- list.files(OUT_DIR, pattern = "^assoc_[^/]+\\.tsv$", full.names = TRUE)
assoc_files <- assoc_files[!grepl("assoc_all\\.tsv$", assoc_files)]
if (length(assoc_files) > 0L) {
  all_dt <- rbindlist(lapply(assoc_files, function(f) {
    dt <- fread(f)
    dt[, pheno := sub("^assoc_(.*)\\.tsv$", "\\1", basename(f))]
  }), fill = TRUE)
  fwrite(all_dt, file.path(OUT_DIR, "assoc_all.tsv"), sep = "\t")
  cat(sprintf("\nSaved assoc_all.tsv  [%d rows, %d phenotypes]\n",
              nrow(all_dt), length(assoc_files)))
}

cat("Done.\n")
