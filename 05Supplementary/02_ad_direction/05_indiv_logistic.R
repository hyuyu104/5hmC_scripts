# Individual-level EN predicted 5hmC vs AD in ADSP, re-analysed on the same footing as the
# SNP-level summary statistics of 04_adsp_sumstats_chr.R:
#   ind_logit : per-cohort logistic AD ~ pred + age + sex, cohorts with >= 5 cases and controls,
#               IVW on log-OR (matches the SNP-level GWAS)
#   ind_lpm5  : the 05_assoc.R linear probability model, restricted to the same cohorts
#   (05_assoc.R itself = LPM over all 18 cohorts -> 02ADSP/03_assoc_one_step/results/assoc_AD.tsv)
# Also reports each cohort's median IVW weight share under 05_assoc.R vs logistic.
suppressMessages(library(data.table))
base <- "<PROJECT_DIR>"
out  <- file.path(base, "05Supplementary/02_ad_direction/results")
MIN_CASE_CTRL <- 5L

pred <- readRDS(file.path(base, "02ADSP/03_assoc_one_step/results/predicted_5hmc.rds"))$pred
cc <- fread("<ADSP_PHENO_DIR>/ADSPCaseControlPhenotypes_DS_2022.08.18.v4_ALL.csv")[Race == 5L,
        .(SUBJID, study = Cohort, AD, age = suppressWarnings(as.numeric(Age)), sex = Sex)]
cc <- cc[SUBJID %in% colnames(pred) & !is.na(AD) & !is.na(age) & !is.na(sex)]
ok <- cc[, .(ncase = sum(AD == 1), nctrl = sum(AD == 0)), by = study][pmin(ncase, nctrl) >= MIN_CASE_CTRL, study]
cc <- cc[study %in% ok]
cat(sprintf("Sample: %d subjects, %d cohorts (>= %d cases and controls)\n", nrow(cc), length(ok), MIN_CASE_CTRL))
P  <- pred[, cc$SUBJID, drop = FALSE]
by_study <- split(seq_len(nrow(cc)), cc$study)

ivw <- function(b, s) { k <- is.finite(b) & is.finite(s) & s > 0
  if (!any(k)) return(c(NA_real_, NA_real_)); w <- 1 / s[k]^2
  c(sum(w * b[k]) / sum(w), sum(w * b[k]) / sqrt(sum(w))) }

res <- vector("list", nrow(P)); per <- vector("list", nrow(P))
for (i in seq_len(nrow(P))) {
  x <- P[i, ]
  st <- rbindlist(lapply(names(by_study), function(s) {
    j <- by_study[[s]]; d <- data.frame(y = cc$AD[j], x = x[j], age = cc$age[j], sex = cc$sex[j])
    d <- d[is.finite(d$x), ]
    if (nrow(d) < 5 || sd(d$x) < 1e-8) return(NULL)
    fl <- tryCatch(summary(glm(y ~ x + age + sex, binomial, data = d))$coefficients, error = function(e) NULL)
    fp <- summary(lm(y ~ x + age + sex, data = d))$coefficients
    if (is.null(fl) || !"x" %in% rownames(fl)) return(NULL)
    data.table(study = s, n = nrow(d), b_logit = fl["x", 1], se_logit = fl["x", 2],
               b_lpm = fp["x", 1], se_lpm = fp["x", 2])
  }))
  if (!nrow(st)) next
  l <- ivw(st$b_logit, st$se_logit); m <- ivw(st$b_lpm, st$se_lpm)
  res[[i]] <- data.table(TargetID = rownames(P)[i], Z_ind_logit = l[2], Z_ind_lpm5 = m[2], n_cohorts = nrow(st))
  per[[i]] <- st[, .(TargetID = rownames(P)[i], study, share_logit = (1 / se_logit^2) / sum(1 / se_logit^2))]
}
res <- rbindlist(res)
fwrite(res, file.path(out, "indiv_EN_AD_logistic.tsv"), sep = "\t")

## weight shares: 05_assoc.R (LPM, all cohorts) vs logistic (>= 5 cases/controls)
old <- fread(file.path(base, "02ADSP/03_assoc_one_step/results/assoc_AD_per_study.tsv"))
old[, share_05assoc := (1 / se^2) / sum(1 / se^2), by = peak_id]
ws <- merge(old[, .(n = median(n), share_05assoc = median(share_05assoc)), by = study],
            rbindlist(per)[, .(share_logit = median(share_logit)), by = study], by = "study", all.x = TRUE)
fwrite(ws[order(-share_05assoc)], file.path(out, "indiv_weight_shares.tsv"), sep = "\t")
cat("\nMedian IVW weight share per cohort:\n"); print(ws[order(-share_05assoc)][, study := substr(study, 1, 40)], digits = 3)

ind <- fread(file.path(base, "02ADSP/03_assoc_one_step/results/assoc_AD.tsv"))[, .(TargetID = peak_id, Z_05assoc = z_meta)]
r <- merge(res, ind, by = "TargetID")
cat(sprintf("\nZ correlation: logistic vs 05_assoc = %.3f; LPM(same cohorts) vs 05_assoc = %.3f; logistic vs LPM(same cohorts) = %.3f\n",
            cor(r$Z_ind_logit, r$Z_05assoc, use = "c"), cor(r$Z_ind_lpm5, r$Z_05assoc, use = "c"),
            cor(r$Z_ind_logit, r$Z_ind_lpm5, use = "c")))
