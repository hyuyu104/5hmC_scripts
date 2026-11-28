# 03_compare.R — what changes once ROSMAP training participants are out of the ADSP analyses,
# and where the binary-AD direction agreement in the manuscript (Table 2 / Fig 4A) comes from.
#
# Output (results/):
#   endpoint_comparison.tsv   per endpoint: N, cohorts, lambda, FDR hits, original vs excluded
#   ad_versions_summary.tsv   AD at the 35 5WAS hits under five versions of the analysis
#   ad_versions_35hits.tsv    per-peak z for each version + 5WAS direction
#   ad_adsp_only_volcano.png  ADSP-only (ROSMAP excluded) binary-AD volcano, 35 hits marked
library(data.table)

WKDIR <- "<PROJECT_DIR>"
OUT   <- file.path(WKDIR, "02ADSP/06_exclude_rosmap/results")
ORIG  <- file.path(WKDIR, "02ADSP/03_assoc_one_step/results")
lam <- function(z) median(z^2, na.rm = TRUE) / qchisq(0.5, 1)

# ── 1. endpoint comparison ─────────────────────────────────────────────────────
ep <- rbindlist(lapply(c("AD", "Tau_RAW", "pTau_RAW", "PHC_MEM", "PHC_EXF", "PHC_LAN"), function(p) {
  o <- fread(file.path(ORIG, sprintf("assoc_%s.tsv", p))); n <- fread(file.path(OUT, sprintf("assoc_%s.tsv", p)))
  os <- fread(file.path(ORIG, sprintf("assoc_%s_per_study.tsv", p))); ns <- fread(file.path(OUT, sprintf("assoc_%s_per_study.tsv", p)))
  o[, fdr := p.adjust(p_meta, "BH")]
  mm <- merge(o[, .(peak_id, zo = z_meta)], n[, .(peak_id, zn = z_meta)], by = "peak_id")
  data.table(endpoint = p,
             n_orig = max(o$n_total), n_excl = max(n$n_total),
             cohorts_orig = uniqueN(os$study), cohorts_excl = uniqueN(ns$study),
             removed_cohorts = paste(setdiff(unique(os$study), unique(ns$study)), collapse = "; "),
             lambda_orig = round(lam(o$z_meta), 3), lambda_excl = round(lam(n$z_meta), 3),
             fdr05_orig = sum(o$fdr < 0.05), fdr05_excl = sum(n$fdr < 0.05),
             top_peak_excl = n[which.min(p_meta), peak_id], min_p_excl = signif(min(n$p_meta), 3),
             r_z_orig_vs_excl = round(cor(mm$zo, mm$zn), 3))
}))
fwrite(ep, file.path(OUT, "endpoint_comparison.tsv"), sep = "\t")
cat("=== Endpoints: original (03_assoc_one_step) vs ROSMAP participants excluded ===\n")
print(ep[, !"removed_cohorts"]); cat("\nRemoved cohorts:\n"); print(ep[, .(endpoint, removed_cohorts)])

# ── 2. binary AD at the 35 5WAS hits, five versions ───────────────────────────
t1 <- fread(file.path(WKDIR, "docs/manuscript/261105/table_parts/table1.tsv"))
hits <- t1[, .(peak_id, locus = fifelse(ad_locus_name == "" | is.na(ad_locus_name), nearest_gene, ad_locus_name),
               dir5was = fifelse(direction == "+", 1, -1), bonf5was = bonferroni < 0.05)]
ivw_tab <- function(dt) dt[is.finite(beta) & is.finite(se) & se > 0, {
  w <- 1 / se^2; b <- sum(beta * w) / sum(w); s <- 1 / sqrt(sum(w))
  .(z = b / s, p = 2 * pnorm(-abs(b / s)), w_tot = sum(w))
}, by = peak_id]
ros_obs  <- fread(file.path(WKDIR, "01ENModel/04_verify_assoc/results/assoc/observed_ad_nia_aa.tsv"))
ros_pred <- fread(file.path(WKDIR, "01ENModel/04_verify_assoc/results/assoc/predicted_ad_nia_aa.tsv"))
adsp_ex  <- fread(file.path(OUT, "assoc_AD_per_study.tsv"))
cur      <- fread(file.path(WKDIR, "02ADSP/05_meta_analysis/results/assoc_meta.tsv"))

V <- list(
  "1_manuscript: ROSMAP measured + ADSP predicted (Table 2)" = cur[, .(peak_id, z = z_meta, p = p_meta)],
  "2_ADSP predicted only, ROSMAP participants excluded"     = ivw_tab(adsp_ex),
  "3_ROSMAP measured 5hmC only (ROS+MAP)"                  = ivw_tab(ros_obs),
  "4_ROSMAP predicted 5hmC only (in-sample, training)"     = ivw_tab(ros_pred),
  "5_ROSMAP predicted + ADSP predicted (excluded)"         = ivw_tab(rbind(ros_pred[, .(peak_id, beta, se)], adsp_ex[, .(peak_id, beta, se)])))
summ <- rbindlist(lapply(names(V), function(v) {
  d <- copy(V[[v]])[is.finite(p)]; d[, fdr := p.adjust(p, "BH")]
  h <- merge(hits, d, by = "peak_id")
  agree <- sum(sign(h$z) == h$dir5was)
  data.table(version = v, n_peaks_tested = nrow(d), lambda = round(lam(d$z), 3), fdr05_genomewide = sum(d$fdr < 0.05),
             hits_tested = nrow(h), same_direction = agree,
             sign_test_p = signif(binom.test(agree, nrow(h), 0.5, "greater")$p.value, 3),
             same_dir_bonf15 = sum(sign(h$z[h$bonf5was]) == h$dir5was[h$bonf5was]),
             nominal_p05 = sum(h$p < 0.05), nominal_p05_same_dir = sum(h$p < 0.05 & sign(h$z) == h$dir5was),
             min_fdr_hits = signif(min(h$fdr), 3))
}))
fwrite(summ, file.path(OUT, "ad_versions_summary.tsv"), sep = "\t")
cat("\n=== Binary AD at the 35 ADRD2026 5WAS hits ===\n"); print(summ)

# ROSMAP share of IVW weight in the manuscript version
wr <- merge(ivw_tab(ros_obs)[, .(peak_id, w_ros = w_tot)], ivw_tab(adsp_ex)[, .(peak_id, w_adsp = w_tot)], by = "peak_id")
wr <- wr[peak_id %in% hits$peak_id]
cat(sprintf("\nROSMAP-measured share of IVW weight at the 35 hits (version 1): median %.2f, range %.2f-%.2f\n",
            median(wr$w_ros / (wr$w_ros + wr$w_adsp)), min(wr$w_ros / (wr$w_ros + wr$w_adsp)),
            max(wr$w_ros / (wr$w_ros + wr$w_adsp))))

per <- copy(hits)
for (k in seq_along(V)) per <- merge(per, setnames(copy(V[[k]])[, .(peak_id, z)], "z", paste0("z_v", k)), by = "peak_id", all.x = TRUE)
per <- per[match(t1$peak_id, peak_id)]
fwrite(per, file.path(OUT, "ad_versions_35hits.tsv"), sep = "\t")
cat("\nPer-hit z (v1 manuscript, v2 ADSP-only, v3 ROSMAP measured, v4 ROSMAP predicted, v5 v4+v2):\n")
print(per[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 2) else x)])

# ── 3. pTau hits before/after ──────────────────────────────────────────────────
pt_o <- fread(file.path(ORIG, "assoc_pTau_RAW.tsv")); pt_n <- fread(file.path(OUT, "assoc_pTau_RAW.tsv"))
pt_o[, fdr := p.adjust(p_meta, "BH")]
cat("\n=== pTau FDR hits: original vs excluded ===\n")
print(merge(pt_o[fdr < 0.05, .(peak_id, beta_o = beta_meta, p_o = p_meta, n_o = n_total)],
            pt_n[, .(peak_id, beta_n = beta_meta, p_n = p_meta, fdr_n = fdr, n_n = n_total)], by = "peak_id"))

# ── 4. ADSP-only AD volcano ────────────────────────────────────────────────────
ad <- fread(file.path(OUT, "assoc_AD.tsv"))
ad <- merge(ad, hits, by = "peak_id", all.x = TRUE)
png(file.path(OUT, "ad_adsp_only_volcano.png"), width = 1400, height = 1200, res = 220)
plot(ad$beta_meta, -log10(ad$p_meta), pch = 16, cex = .5, col = "grey70",
     xlab = "Meta log-OR (ADSP only, ROSMAP participants excluded)", ylab = "-log10 p",
     main = "Binary AD in ADSP (ROSMAP excluded)")
h <- ad[!is.na(dir5was)]
same <- sign(h$beta_meta) == h$dir5was
points(h$beta_meta, -log10(h$p_meta), pch = ifelse(same, 16, 1), col = "red", cex = 1)
abline(h = -log10(0.05), lty = 2)
legend("topleft", bty = "n", pch = c(16, 1), col = "red",
       legend = sprintf(c("5WAS hit, same direction (%d)", "5WAS hit, opposite (%d)"), c(sum(same), sum(!same))))
dev.off()
cat("Done.\n")
