# APOE sanity check in the exact ADSP AD sample used by 02ADSP/03_assoc_one_step/05_assoc.R:
#   does APOE e4 dosage associate with AD in the expected (+) direction, and how does the
#   APOE-region 5hmC peak (C19P083154) predictor relate to e4?  Same model (lm AD ~ x + age + sex,
#   per cohort, IVW) as 05_assoc.R.
suppressMessages(library(data.table))
base <- "<PROJECT_DIR>"
out  <- file.path(base, "05Supplementary/02_ad_direction/results")
PEAK <- "C19P083154"

pred <- readRDS(file.path(base, "02ADSP/03_assoc_one_step/results/predicted_5hmc.rds"))$pred
cc <- fread("<ADSP_PHENO_DIR>/ADSPCaseControlPhenotypes_DS_2022.08.18.v4_ALL.csv")[Race == 5L,
        .(SUBJID, study = Cohort, outcome = AD, age = suppressWarnings(as.numeric(Age)), sex = Sex, APOE_WGS)]
cc <- cc[SUBJID %in% colnames(pred)]
cc[, e4 := fifelse(APOE_WGS %in% c(22, 23, 33), 0, fifelse(APOE_WGS %in% c(24, 34), 1,
            fifelse(APOE_WGS == 44, 2, NA_real_)))]
cc[, pred_hmc := pred[PEAK, SUBJID]]
cc <- cc[!is.na(outcome) & !is.na(age) & !is.na(sex) & !is.na(pred_hmc)]
cat(sprintf("AD sample: %d (cases %d); e4 known: %d; age 90+ dropped as in 05_assoc\n",
            nrow(cc), sum(cc$outcome == 1), sum(!is.na(cc$e4))))

fit <- function(x, d) rbindlist(lapply(split(d, d$study), function(s) {
  s <- s[!is.na(get(x))]
  if (nrow(s) < 5 || length(unique(s$outcome)) < 2 || sd(s[[x]]) < 1e-8) return(NULL)
  ct <- summary(lm(as.formula(sprintf("outcome ~ %s + age + sex", x)), data = s))$coefficients
  data.table(study = s$study[1], n = nrow(s), case_frac = mean(s$outcome), e4_freq = mean(s$e4, na.rm = TRUE) / 2,
             r_pred_e4 = suppressWarnings(cor(s$pred_hmc, s$e4, use = "complete.obs")),
             beta = ct[x, 1], se = ct[x, 2], z = ct[x, 3])
}))
ivw <- function(b, s) { w <- 1 / s^2; c(beta = sum(w * b) / sum(w), z = sum(w * b) / sum(w) / sqrt(1 / sum(w))) }

r <- rbindlist(list(fit("e4", cc)[, x := "APOE_e4"], fit("pred_hmc", cc)[, x := PEAK]))
fwrite(r, file.path(out, "apoe_check_per_study.tsv"), sep = "\t")
print(r[order(x, -n)], digits = 3)
for (v in unique(r$x)) { m <- ivw(r[x == v, beta], r[x == v, se]); cat(sprintf("%s IVW: beta=%.4f z=%.2f\n", v, m[1], m[2])) }
cat(sprintf("\nOverall cor(pred %s, e4) in ADSP = %.3f\n", PEAK, cor(cc$pred_hmc, cc$e4, use = "complete.obs")))
cat(sprintf("Crude e4 carrier rate: cases %.3f, controls %.3f\n",
            cc[outcome == 1, mean(e4 > 0, na.rm = TRUE)], cc[outcome == 0, mean(e4 > 0, na.rm = TRUE)]))
