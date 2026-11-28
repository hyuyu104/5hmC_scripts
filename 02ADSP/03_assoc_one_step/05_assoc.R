library(data.table)

WKDIR   <- "<PROJECT_DIR>"
OUT_DIR <- file.path(WKDIR, "02ADSP/03_assoc_one_step/results")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

PHENO_DIR     <- "<ADSP_PHENO_DIR>"
BIOMARKER_F   <- file.path(PHENO_DIR, "ADSP-PHC-FluidBiomarker_DS_2024.12.16.v2_ALL.csv")
CASECONTROL_F <- file.path(PHENO_DIR, "ADSPCaseControlPhenotypes_DS_2022.08.18.v4_ALL.csv")
COGNITION_F   <- file.path(PHENO_DIR, "ADSP-PHC-Cognition_DS_2024.12.16_ALL.csv")

MIN_N_PER_STUDY <- 5L
# Binary AD: per-cohort LOGISTIC regression (beta = log-OR), and a cohort is used only if it
# has >= MIN_CASE_CTRL cases AND controls. The earlier linear probability model gave
# near-all-control cohorts a huge IVW weight (SE shrinks with p(1-p)): WRAP (2 cases / 561)
# took a median 68% of the weight. See 05Supplementary/02_ad_direction/README.md (Part 2).
MIN_CASE_CTRL   <- 5L

cat("=== 05_assoc: association between predicted 5hmC and phenotypes in ADSP ===\n")

# ── 1. Load predictions ───────────────────────────────────────────────────────
pred_obj <- readRDS(file.path(OUT_DIR, "predicted_5hmc.rds"))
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
       age = "Age", sex = "Sex", edu = NULL, study = "Cohort", binary = TRUE)
)

# ── 4. Fixed-effect IVW meta-analysis helper ──────────────────────────────────
ivw_meta <- function(beta, se) {
  ok <- is.finite(beta) & is.finite(se) & se > 0
  if (sum(ok) == 0L)
    return(list(beta_meta = NA_real_, se_meta = NA_real_,
                z_meta = NA_real_, p_meta = NA_real_, n_studies = 0L))
  b <- beta[ok]; s <- se[ok]
  w  <- 1 / s^2
  bm <- sum(b * w) / sum(w)
  sm <- 1 / sqrt(sum(w))
  zm <- bm / sm
  pm <- 2 * pnorm(-abs(zm))
  list(beta_meta = bm, se_meta = sm, z_meta = zm, p_meta = pm, n_studies = sum(ok))
}

# ── 5. Per-phenotype association loop ─────────────────────────────────────────
for (spec in PHENO_SPECS) {
  cat(sprintf("\n--- Phenotype: %s ---\n", spec$name))

  cols_sel <- c("SUBJID", spec$study, spec$outcome, spec$age, spec$sex)
  if (!is.null(spec$edu)) cols_sel <- c(cols_sel, spec$edu)

  pheno_sub <- spec$data[SUBJID %in% samp_ids, .SD, .SDcols = cols_sel]
  new_names <- c("SUBJID", "study", "outcome", "age", "sex")
  if (!is.null(spec$edu)) new_names <- c(new_names, "edu")
  setnames(pheno_sub, new_names)
  # Age columns are character strings in all ADSP phenotype files; lm() would
  # treat them as factors (one dummy per unique value), saturating the model.
  # Force numeric; "90+" in case-control becomes NA and is dropped by complete-case filter.
  pheno_sub[, age := suppressWarnings(as.numeric(age))]

  if (nrow(pheno_sub) == 0L) { cat("  No overlapping subjects, skipping.\n"); next }
  cat(sprintf("  Subjects with predictions: %d\n", nrow(pheno_sub)))

  subj_ord <- pheno_sub$SUBJID
  pred_sub <- pred_mat[, subj_ord, drop = FALSE]

  has_edu <- !is.null(spec$edu)
  is_bin  <- isTRUE(spec$binary)
  fmla    <- if (has_edu) outcome ~ pred_hmc + age + sex + edu else outcome ~ pred_hmc + age + sex

  base_df      <- as.data.frame(pheno_sub)
  meta_list    <- vector("list", length(peak_ids))
  perstud_list <- vector("list", length(peak_ids))

  for (i in seq_along(peak_ids)) {
    pid      <- peak_ids[i]
    pred_vec <- pred_sub[pid, ]
    if (all(is.na(pred_vec))) next

    df          <- base_df
    df$pred_hmc <- pred_vec

    keep <- !is.na(df$pred_hmc) & !is.na(df$outcome) & !is.na(df$age) & !is.na(df$sex)
    if (has_edu) keep <- keep & !is.na(df$edu)
    df <- df[keep, , drop = FALSE]
    if (nrow(df) == 0L) next

    stud_rows <- lapply(split(df, df$study), function(s_df) {
      if (nrow(s_df) < MIN_N_PER_STUDY) return(NULL)
      if (sd(s_df$pred_hmc) < 1e-8) return(NULL)
      if (length(unique(s_df$outcome)) < 2L) return(NULL)
      if (is_bin && min(sum(s_df$outcome == 1), sum(s_df$outcome == 0)) < MIN_CASE_CTRL) return(NULL)
      fit <- tryCatch(if (is_bin) glm(fmla, family = binomial(), data = s_df) else lm(fmla, data = s_df),
                      error = function(e) NULL)
      if (is.null(fit)) return(NULL)
      ct <- summary(fit)$coefficients
      if (!"pred_hmc" %in% rownames(ct)) return(NULL)
      data.table(                          # glm: col 3 = z value, col 4 = Pr(>|z|)
        peak_id = pid,
        study   = s_df$study[1L],
        beta    = ct["pred_hmc", 1L],
        se      = ct["pred_hmc", 2L],
        t_stat  = ct["pred_hmc", 3L],
        p_value = ct["pred_hmc", 4L],
        n       = nrow(s_df))
    })
    stud_dt <- rbindlist(Filter(Negate(is.null), stud_rows))
    if (nrow(stud_dt) > 0L) perstud_list[[i]] <- stud_dt

    mv <- ivw_meta(stud_dt$beta, stud_dt$se)
    meta_list[[i]] <- data.table(
      peak_id   = pid,
      beta_meta = mv$beta_meta,
      se_meta   = mv$se_meta,
      z_meta    = mv$z_meta,
      p_meta    = mv$p_meta,
      n_studies = mv$n_studies,
      n_total   = if (nrow(stud_dt) > 0L) sum(stud_dt$n) else 0L)
  }

  meta_dt    <- rbindlist(Filter(Negate(is.null), meta_list))
  perstud_dt <- rbindlist(Filter(Negate(is.null), perstud_list))

  cat(sprintf("  Peaks tested: %d  |  studies/peak (median): %.1f  |  min p: %.2e\n",
              nrow(meta_dt),
              if (nrow(meta_dt) > 0L) median(meta_dt$n_studies) else 0,
              if (nrow(meta_dt) > 0L) min(meta_dt$p_meta, na.rm = TRUE) else NA_real_))

  fwrite(meta_dt,    file.path(OUT_DIR, sprintf("assoc_%s.tsv",           spec$name)), sep = "\t")
  fwrite(perstud_dt, file.path(OUT_DIR, sprintf("assoc_%s_per_study.tsv", spec$name)), sep = "\t")

  rm(pred_sub, base_df, meta_list, perstud_list); gc()
}

# ── 6. Combine all meta-analysis results ──────────────────────────────────────
meta_files <- list.files(OUT_DIR, pattern = "^assoc_[^/]+\\.tsv$", full.names = TRUE)
meta_files <- meta_files[!grepl("_per_study\\.tsv$", meta_files) &
                         !grepl("assoc_all\\.tsv$",  meta_files)]
if (length(meta_files) > 0L) {
  all_dt <- rbindlist(lapply(meta_files, function(f) {
    dt <- fread(f)
    dt[, pheno := sub("^assoc_(.*)\\.tsv$", "\\1", basename(f))]
  }), fill = TRUE)
  fwrite(all_dt, file.path(OUT_DIR, "assoc_all.tsv"), sep = "\t")
  cat(sprintf("\nSaved assoc_all.tsv  [%d rows, %d phenotypes]\n",
              nrow(all_dt), length(meta_files)))
}

cat("Done.\n")
