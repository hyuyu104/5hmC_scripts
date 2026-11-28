# 01_identity_check.R — find ADSP participants who are ROSMAP training participants.
#
# Cohort labels ("ROS", "MAP - Rush", "Religious Orders Study (ROS)", ...) catch most of them,
# but a ROSMAP participant could also be filed under another ADSP cohort (e.g. an ADC/NACC
# record). Predicted 5hmC is a deterministic function of genotype, so the same person has
# nearly the same 2,059-peak prediction vector in ROSMAP (array-imputed dosages) and in ADSP
# (WGS). Unrelated people correlate ~0. For every ADSP sample we take the maximum Pearson r
# (across peaks, after standardizing each peak) against all 871 ROSMAP participants.
#
# Output (results/):
#   identity_max_r.tsv     every ADSP sample: max r, best ROSMAP match, cohort labels
#   identity_matches.tsv   samples with max r >= R_DUP (treated as ROSMAP training participants)
#   identity_max_r.png     histogram of max r (log count) with the threshold
library(data.table)

WKDIR   <- "<PROJECT_DIR>"
OUT_DIR <- file.path(WKDIR, "02ADSP/06_exclude_rosmap/results")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
PHENO_DIR <- "<ADSP_PHENO_DIR>"
R_DUP <- 0.8   # duplicate threshold; checked against the histogram (gap between ~0 and ~1)

# ── ADSP predictions (peaks x samples) ────────────────────────────────────────
adsp <- readRDS(file.path(WKDIR, "02ADSP/03_assoc_one_step/results/predicted_5hmc.rds"))$pred
# ── ROSMAP in-sample predictions (samples x peaks, per chromosome) ────────────
ros <- do.call(cbind, lapply(sprintf("%s/01ENModel/04_verify_assoc/results/predict/chr%02d.rds",
                                     WKDIR, 1:22), readRDS))
pk <- intersect(rownames(adsp), colnames(ros))
cat(sprintf("ADSP %d samples, ROSMAP %d samples, %d shared peaks\n", ncol(adsp), nrow(ros), length(pk)))

A <- t(adsp[pk, ]); R <- ros[, pk]
# standardize each peak with ADSP statistics (same scale for both), drop constant peaks
mu <- colMeans(A, na.rm = TRUE); sdv <- apply(A, 2, sd, na.rm = TRUE)
ok <- is.finite(sdv) & sdv > 1e-8 & colSums(is.na(R)) == 0 & colSums(is.na(A)) == 0
A <- sweep(sweep(A[, ok], 2, mu[ok]), 2, sdv[ok], "/")
R <- sweep(sweep(R[, ok], 2, mu[ok]), 2, sdv[ok], "/")
# per-person standardization across peaks -> correlation = crossprod / (p - 1)
rs <- function(M) t(scale(t(M)))
A <- rs(A); R <- rs(R); p <- ncol(A)
cat(sprintf("Using %d peaks\n", p))
C <- tcrossprod(A, R) / (p - 1)                     # ADSP x ROSMAP
best <- max.col(C, ties.method = "first")
res <- data.table(SUBJID = rownames(A), max_r = C[cbind(seq_len(nrow(C)), best)],
                  rosmap_id = colnames(C)[best])
# 2nd-best r as a sanity check (a true duplicate has one high match, not many)
C[cbind(seq_len(nrow(C)), best)] <- -Inf
res[, second_r := apply(C, 1, max)]

# ── cohort labels from the three ADSP phenotype files ─────────────────────────
cc   <- fread(file.path(PHENO_DIR, "ADSPCaseControlPhenotypes_DS_2022.08.18.v4_ALL.csv"))[, .(SUBJID, cc_cohort = Cohort)]
biom <- unique(fread(file.path(PHENO_DIR, "ADSP-PHC-FluidBiomarker_DS_2024.12.16.v2_ALL.csv"))[, .(SUBJID, biom_study = Study)], by = "SUBJID")
cogn <- unique(fread(file.path(PHENO_DIR, "ADSP-PHC-Cognition_DS_2024.12.16_ALL.csv"))[, .(SUBJID, cogn_study = Study)], by = "SUBJID")
res <- Reduce(function(x, y) merge(x, y, by = "SUBJID", all.x = TRUE), list(res, cc, biom, cogn))
res[, rosmap_label := grepl("ROS|MAP|Religious|Memory and Aging", paste(cc_cohort, biom_study, cogn_study))]

fwrite(res[order(-max_r)], file.path(OUT_DIR, "identity_max_r.tsv"), sep = "\t")
m <- res[max_r >= R_DUP]
fwrite(m[order(-max_r)], file.path(OUT_DIR, "identity_matches.tsv"), sep = "\t")

cat("\nmax r quantiles (all ADSP):\n"); print(quantile(res$max_r, c(0, .5, .99, .999, 1)))
cat(sprintf("\nCounts: r>=0.3 %d | r>=0.5 %d | r>=%.1f %d | r>=0.9 %d\n",
            res[max_r >= .3, .N], res[max_r >= .5, .N], R_DUP, nrow(m), res[max_r >= .9, .N]))
cat(sprintf("Matches with a ROS/MAP label: %d | without: %d | distinct ROSMAP ids matched: %d\n",
            m[rosmap_label == TRUE, .N], m[rosmap_label == FALSE, .N], uniqueN(m$rosmap_id)))
cat(sprintf("ROS/MAP-labelled ADSP samples with predictions: %d (of which r>=%.1f: %d)\n",
            res[rosmap_label == TRUE, .N], R_DUP, res[rosmap_label == TRUE & max_r >= R_DUP, .N]))
cat("\nMatches without a ROS/MAP label (cohort labels):\n")
print(m[rosmap_label == FALSE, .N, by = .(cc_cohort, biom_study, cogn_study)])

png(file.path(OUT_DIR, "identity_max_r.png"), width = 1600, height = 1000, res = 200)
h <- hist(res$max_r, breaks = 100, plot = FALSE)
plot(h$mids, log10(pmax(h$counts, 0.5)), type = "h", lwd = 3,
     xlab = "max Pearson r of predicted 5hmC vs any ROSMAP participant",
     ylab = "log10(ADSP samples)", main = "ADSP vs ROSMAP genetic identity (2,059 peaks)")
abline(v = R_DUP, col = "red", lty = 2)
dev.off()
cat("Done.\n")
