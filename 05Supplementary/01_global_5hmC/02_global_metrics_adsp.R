library(data.table)
WKDIR <- "<PROJECT_DIR>"
BASE  <- file.path(WKDIR, "05Supplementary/01_global_5hmC")
RES   <- file.path(BASE, "results"); dir.create(RES, showWarnings = FALSE, recursive = TRUE)
source(file.path(BASE, "lib_global.R"))

ADSP_PRED <- file.path(WKDIR, "02ADSP/02_pheno_assoc/results/predicted_5hmc.rds")
CC  <- "<ADSP_PHENO_DIR>/ADSPCaseControlPhenotypes_DS_2022.08.18.v4_ALL.csv"
BIO <- "<ADSP_PHENO_DIR>/ADSP-PHC-FluidBiomarker_DS_2024.12.16.v2_ALL.csv"

# --- 1. predicted: peaks x samples -> samples x peaks ---
P <- readRDS(ADSP_PRED)$pred
X <- t(P)                                   # samples x peaks
subj <- rownames(X)
cat(sprintf("ADSP predicted: %d samples x %d peaks\n", nrow(X), ncol(X)))

# --- 2. phenotype tables (white subjects) ---
cc <- fread(CC)[Race == 5L, .(SUBJID, Cohort, AD, Age, Sex)]
stopifnot(!anyDuplicated(cc$SUBJID))
cc[, Age := suppressWarnings(as.numeric(Age))]
cc[, AD  := as.integer(AD)]
if (min(cc$AD, na.rm = TRUE) == 1L && max(cc$AD, na.rm = TRUE) == 2L)
  cc[, AD := AD - 1L]                       # guard: recode 1/2 -> 0/1 if needed
bio <- fread(BIO)[PHC_Race == 5L, .(SUBJID, Study, pTau_RAW,
                                    age = PHC_Age_Biomarker, sex = PHC_Sex,
                                    edu = PHC_Education)]
bio[, age := suppressWarnings(as.numeric(age))]

# --- 3. binarize pTau by median over subjects with predictions + non-NA pTau ---
bio_p <- bio[SUBJID %in% subj & is.finite(pTau_RAW)]
stopifnot(!anyDuplicated(bio_p$SUBJID))
med   <- median(bio_p$pTau_RAW, na.rm = TRUE)
bio_p[, pTau_bin := as.integer(pTau_RAW > med)]
cat(sprintf("pTau median=%.3f over %d biomarker subjects with predictions\n", med, nrow(bio_p)))

# --- 4. stratum-independent metrics (once) ---
metrics <- data.table(SUBJID = subj,
                      pred_mean   = rowMeans(X, na.rm = TRUE),
                      pred_median = apply(X, 1L, median, na.rm = TRUE))

# --- 5. within-stratum meanz: Cohort (AD test) and Study (pTau test) ---
cohort_of <- setNames(cc$Cohort, cc$SUBJID)[subj]
study_of  <- setNames(bio_p$Study, bio_p$SUBJID)[subj]
mz <- function(strat_vec) {
  out <- setNames(rep(NA_real_, length(subj)), subj)
  ok  <- !is.na(strat_vec)
  if (sum(ok) > 0L) out[ok] <- global_metrics(X[ok, , drop = FALSE], strat_vec[ok])$meanz
  out
}
metrics[, pred_meanz_cohort := mz(cohort_of)]
metrics[, pred_meanz_study  := mz(study_of)]

# --- 6. join phenotypes (long: per subject, NA where pheno absent) ---
out <- merge(metrics, cc[, .(SUBJID, Cohort, AD, Age, Sex)], by = "SUBJID", all.x = TRUE)
out <- merge(out, bio_p[, .(SUBJID, Study, pTau_RAW, pTau_bin, age, sex, edu)],
             by = "SUBJID", all.x = TRUE)
fwrite(out, file.path(RES, "adsp_global.tsv"), sep = "\t")
cat(sprintf("Wrote adsp_global.tsv: %d rows x %d cols  (AD non-NA=%d, pTau non-NA=%d)\n",
            nrow(out), ncol(out), sum(!is.na(out$AD)), sum(!is.na(out$pTau_bin))))
