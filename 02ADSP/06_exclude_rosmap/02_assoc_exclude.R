# 02_assoc_exclude.R — re-run the 03_assoc_one_step association (same models, same filters)
# after removing every ADSP participant who is a ROSMAP training participant:
#   (a) any sample whose cohort/study label is ROS or MAP, and
#   (b) any sample matched genetically to a ROSMAP participant in 01_identity_check.R.
# Models are identical to 03_assoc_one_step/05_assoc.R: per-cohort lm (quantitative) or
# logistic (AD; cohorts need >= 5 cases and >= 5 controls), outcome ~ pred + age + sex (+ edu),
# fixed-effect IVW across cohorts, BH FDR within endpoint.
#
# Output (results/): assoc_<pheno>.tsv, assoc_<pheno>_per_study.tsv, assoc_all.tsv,
#                    excluded_samples.tsv
library(data.table)

WKDIR   <- "<PROJECT_DIR>"
OUT_DIR <- file.path(WKDIR, "02ADSP/06_exclude_rosmap/results")
PHENO_DIR <- "<ADSP_PHENO_DIR>"
MIN_N_PER_STUDY <- 5L
MIN_CASE_CTRL   <- 5L
ROSMAP_LABEL <- "^ROS$|^MAP|Religious Orders|Memory and Aging"

pred_mat <- readRDS(file.path(WKDIR, "02ADSP/03_assoc_one_step/results/predicted_5hmc.rds"))$pred
peak_ids <- rownames(pred_mat)

biom <- fread(file.path(PHENO_DIR, "ADSP-PHC-FluidBiomarker_DS_2024.12.16.v2_ALL.csv"))[PHC_Race == 5L,
  .(SUBJID, Study, Tau_RAW, pTau_RAW, PHC_Age_Biomarker, PHC_Sex, PHC_Education)]
cogn <- fread(file.path(PHENO_DIR, "ADSP-PHC-Cognition_DS_2024.12.16_ALL.csv"))[PHC_Race == 5L,
  .(SUBJID, Study, PHC_Visit, PHC_EXF, PHC_LAN, PHC_MEM, PHC_Age_Cognition, PHC_Sex, PHC_Education)]
cogn <- cogn[, .SD[which.max(PHC_Visit)], by = SUBJID]
cc <- fread(file.path(PHENO_DIR, "ADSPCaseControlPhenotypes_DS_2022.08.18.v4_ALL.csv"))[Race == 5L,
  .(SUBJID, Cohort, AD, Age, Sex)]

# ── exclusion list ─────────────────────────────────────────────────────────────
by_label <- unique(c(biom[grepl(ROSMAP_LABEL, Study), SUBJID], cogn[grepl(ROSMAP_LABEL, Study), SUBJID],
                     cc[grepl(ROSMAP_LABEL, Cohort), SUBJID]))
by_gen <- fread(file.path(OUT_DIR, "identity_matches.tsv"))$SUBJID
excl <- union(by_label, by_gen)
fwrite(data.table(SUBJID = excl, by_label = excl %in% by_label, by_genetics = excl %in% by_gen),
       file.path(OUT_DIR, "excluded_samples.tsv"), sep = "\t")
cat(sprintf("Excluding %d samples: %d by ROS/MAP label, %d by genetic match, %d genetic-only\n",
            length(excl), length(by_label), length(by_gen), length(setdiff(by_gen, by_label))))
samp_ids <- setdiff(colnames(pred_mat), excl)

PHENO_SPECS <- list(
  list(name = "Tau_RAW",  data = biom, outcome = "Tau_RAW",  age = "PHC_Age_Biomarker", sex = "PHC_Sex", edu = "PHC_Education", study = "Study"),
  list(name = "pTau_RAW", data = biom, outcome = "pTau_RAW", age = "PHC_Age_Biomarker", sex = "PHC_Sex", edu = "PHC_Education", study = "Study"),
  list(name = "PHC_EXF",  data = cogn, outcome = "PHC_EXF",  age = "PHC_Age_Cognition", sex = "PHC_Sex", edu = "PHC_Education", study = "Study"),
  list(name = "PHC_LAN",  data = cogn, outcome = "PHC_LAN",  age = "PHC_Age_Cognition", sex = "PHC_Sex", edu = "PHC_Education", study = "Study"),
  list(name = "PHC_MEM",  data = cogn, outcome = "PHC_MEM",  age = "PHC_Age_Cognition", sex = "PHC_Sex", edu = "PHC_Education", study = "Study"),
  list(name = "AD",       data = cc,   outcome = "AD",       age = "Age", sex = "Sex", edu = NULL, study = "Cohort", binary = TRUE)
)

ivw <- function(b, s) {
  ok <- is.finite(b) & is.finite(s) & s > 0
  if (!any(ok)) return(list(NA_real_, NA_real_, NA_real_, NA_real_, 0L))
  w <- 1 / s[ok]^2; bm <- sum(b[ok] * w) / sum(w); sm <- 1 / sqrt(sum(w)); z <- bm / sm
  list(bm, sm, z, 2 * pnorm(-abs(z)), sum(ok))
}

all_meta <- list()
for (spec in PHENO_SPECS) {
  cols <- c("SUBJID", spec$study, spec$outcome, spec$age, spec$sex, spec$edu)
  ph <- spec$data[SUBJID %in% samp_ids, .SD, .SDcols = cols]
  setnames(ph, c("SUBJID", "study", "outcome", "age", "sex", if (!is.null(spec$edu)) "edu"))
  ph[, age := suppressWarnings(as.numeric(age))]
  has_edu <- !is.null(spec$edu); is_bin <- isTRUE(spec$binary)
  fmla <- if (has_edu) outcome ~ pred_hmc + age + sex + edu else outcome ~ pred_hmc + age + sex
  P <- pred_mat[, ph$SUBJID, drop = FALSE]
  base <- as.data.frame(ph)
  cat(sprintf("\n--- %s: %d subjects with predictions ---\n", spec$name, nrow(ph)))

  per <- vector("list", length(peak_ids)); met <- vector("list", length(peak_ids))
  for (i in seq_along(peak_ids)) {
    df <- base; df$pred_hmc <- P[peak_ids[i], ]
    keep <- !is.na(df$pred_hmc) & !is.na(df$outcome) & !is.na(df$age) & !is.na(df$sex)
    if (has_edu) keep <- keep & !is.na(df$edu)
    df <- df[keep, , drop = FALSE]
    if (!nrow(df)) next
    st <- rbindlist(lapply(split(df, df$study), function(s) {
      if (nrow(s) < MIN_N_PER_STUDY || sd(s$pred_hmc) < 1e-8 || length(unique(s$outcome)) < 2L) return(NULL)
      if (is_bin && min(sum(s$outcome == 1), sum(s$outcome == 0)) < MIN_CASE_CTRL) return(NULL)
      fit <- tryCatch(if (is_bin) glm(fmla, family = binomial(), data = s) else lm(fmla, data = s),
                      error = function(e) NULL)
      if (is.null(fit)) return(NULL)
      ct <- summary(fit)$coefficients
      if (!"pred_hmc" %in% rownames(ct)) return(NULL)
      data.table(peak_id = peak_ids[i], study = s$study[1L], beta = ct["pred_hmc", 1L],
                 se = ct["pred_hmc", 2L], t_stat = ct["pred_hmc", 3L], p_value = ct["pred_hmc", 4L],
                 n = nrow(s))
    }))
    if (!nrow(st)) next
    per[[i]] <- st
    m <- ivw(st$beta, st$se)
    met[[i]] <- data.table(peak_id = peak_ids[i], beta_meta = m[[1]], se_meta = m[[2]], z_meta = m[[3]],
                           p_meta = m[[4]], n_studies = m[[5]], n_total = sum(st$n))
  }
  md <- rbindlist(met); pd <- rbindlist(per)
  md[, fdr := p.adjust(p_meta, "BH")]
  cat(sprintf("  peaks %d | studies: %s | n_total max %d | min p %.2e | FDR<0.05: %d\n",
              nrow(md), paste(sort(unique(pd$study)), collapse = "; "), max(md$n_total),
              min(md$p_meta, na.rm = TRUE), sum(md$fdr < 0.05, na.rm = TRUE)))
  fwrite(md, file.path(OUT_DIR, sprintf("assoc_%s.tsv", spec$name)), sep = "\t")
  fwrite(pd, file.path(OUT_DIR, sprintf("assoc_%s_per_study.tsv", spec$name)), sep = "\t")
  all_meta[[spec$name]] <- md[, pheno := spec$name]
}
fwrite(rbindlist(all_meta), file.path(OUT_DIR, "assoc_all.tsv"), sep = "\t")
cat("Done.\n")
