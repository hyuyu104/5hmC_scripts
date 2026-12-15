## 07_summary.R
## Collect REGENIE step-2 results, convert to per-SD-of-predicted-5hmC effects,
## significance (BH-FDR, Bonferroni) and genomic control, plus:
##   * OLS sensitivity for quantitative traits (INT residual ~ predicted 5hmC
##     residualised on the same covariates; relatives kept, no LOCO): shows how
##     much of the inflation REGENIE's relatedness/polygenic LOCO adjustment removes
##   * effect-direction check of the pseudo-dosage encoding (REGENIE vs OLS)
##   * comparison with the previous run (04_multi_trait; N = 308,884,
##     self-reported White, education from field 845, centre-stratified IVW)
##   * model-SNP imputation-quality summary (INFO / MAF)
## Outputs (results/):
##   assoc/assoc_<trait>.tsv   per-peak: beta_meta, se_meta, z_meta, p_meta, n_total
##                             (column names kept from 04_multi_trait for the plot
##                             scripts; here they are REGENIE estimates, not a meta),
##                             a1freq, ols_beta, ols_z, ols_p
##   assoc_all_traits.tsv, summary_traits.tsv, old_vs_new.tsv
##   snp_qc_summary.tsv, snp_info_quantiles.tsv
##   plots/qq_traits.pdf, plots/old_vs_new_z.pdf

suppressMessages({library(data.table); library(ggplot2)})

WKDIR <- "<PROJECT_DIR>"
TASK  <- file.path(WKDIR, "03UKB/05_ukb400k")
RES   <- file.path(TASK, "results")
OLD   <- file.path(WKDIR, "03UKB/04_multi_trait/results")
PLOT  <- file.path(RES, "plots")
dir.create(file.path(RES, "assoc"), showWarnings = FALSE)
dir.create(PLOT, showWarnings = FALSE)

traits <- fread(file.path(TASK, "traits.tsv"))
phs    <- fread(file.path(RES, "pheno_summary.tsv"))
sc     <- fread(file.path(RES, "pgen/dosage_scale.tsv"))

## ── 1. OLS sensitivity (quantitative traits) ────────────────────────────────
cat("OLS sensitivity...\n")
po   <- readRDS(file.path(RES, "predicted_5hmc.rds"))
cv   <- fread(file.path(RES, "regenie_covar.tsv"))
pq   <- fread(file.path(RES, "regenie_pheno_qt.tsv"))
stopifnot(identical(pq$IID, cv$IID), all(as.character(cv$IID) %in% colnames(po$pred)))
P    <- po$pred[sc$peak_id, as.character(cv$IID), drop = FALSE]; rm(po); invisible(gc())
C    <- cbind(1, as.matrix(cv[, -(1:2)]))
ols  <- list()
for (tr in traits[type == "quant", trait]) {
  y  <- pq[[tr]]; ok <- !is.na(y)
  qc <- qr(C[ok, , drop = FALSE]); Q <- qr.Q(qc)[, seq_len(qc$rank), drop = FALSE]
  Pk <- P[, ok, drop = FALSE]
  R  <- Pk - (Pk %*% Q) %*% t(Q); rm(Pk)
  yk <- y[ok] - drop(Q %*% crossprod(Q, y[ok]))
  sxx <- rowSums(R^2); sxy <- drop(R %*% yk); rm(R); invisible(gc())
  b  <- sxy / sxx; dfr <- sum(ok) - qc$rank - 1
  se <- sqrt((sum(yk^2) - b * sxy) / dfr / sxx)
  ols[[tr]] <- data.table(peak_id = rownames(P), ols_beta = b * sc$sd_pred, ols_z = b / se,
                          ols_p = 2 * pt(-abs(b / se), dfr))
  cat(sprintf("  %s: n = %d\n", tr, sum(ok)))
}
rm(P); invisible(gc())

## ── 2. REGENIE results ──────────────────────────────────────────────────────
read_reg <- function(tr, type) {
  f <- file.path(RES, "regenie", sprintf("step2_%s_%s.regenie", if (type == "binary") "bt" else "qt", tr))
  if (!file.exists(f)) f <- paste0(f, ".gz")
  d <- fread(f)
  d <- merge(d[, .(peak_id = ID, a1freq = A1FREQ, n_total = N, BETA, SE, LOG10P)],
             sc[, .(peak_id, sd_dosage)], by = "peak_id")
  d[, .(peak_id, a1freq, n_total, beta_raw = BETA, se_raw = SE, LOG10P, sd_dosage)]
}
have <- vapply(traits$trait, function(tr) {
  f <- file.path(RES, "regenie", sprintf("step2_%s_%s.regenie",
                 if (traits[trait == tr, type] == "binary") "bt" else "qt", tr))
  file.exists(f) || file.exists(paste0(f, ".gz"))
}, logical(1))
if (!all(have)) {
  warning("missing REGENIE results (interim summary): ", paste(traits$trait[!have], collapse = ", "))
  traits <- traits[have]
}
reg <- lapply(setNames(nm = traits$trait), function(tr) read_reg(tr, traits[trait == tr, type]))

## direction of the pseudo-dosage (dosage counted for ALLELE1 or ALLELE0?)
chk <- rbindlist(lapply(names(ols), function(tr)
  merge(reg[[tr]][, .(peak_id, beta_raw)], ols[[tr]][, .(peak_id, ols_z)], by = "peak_id")))
chk <- chk[abs(ols_z) > 3]
agree <- mean(sign(chk$beta_raw) == sign(chk$ols_z))
cat(sprintf("Sign agreement REGENIE vs OLS (|z_OLS| > 3, n = %d): %.3f\n", nrow(chk), agree))
if (agree > 0.9) flip <- 1 else if (agree < 0.1) flip <- -1 else stop("ambiguous dosage direction")

all <- rbindlist(lapply(traits$trait, function(tr) {
  d <- reg[[tr]]
  d[, `:=`(beta_meta = flip * beta_raw * sd_dosage, se_meta = se_raw * sd_dosage,
           p_meta = pmax(10^(-LOG10P), 1e-300), log10p = LOG10P)]
  ## z from the (Firth-corrected for binary) p-value, on the log scale (no underflow)
  d[, z_meta := sign(beta_meta) * qnorm(-LOG10P * log(10) - log(2), lower.tail = FALSE, log.p = TRUE)]
  d[!is.finite(z_meta), z_meta := beta_meta / se_meta]
  if (tr %in% names(ols)) d <- merge(d, ols[[tr]], by = "peak_id", all.x = TRUE)
  out <- d[, intersect(c("peak_id", "beta_meta", "se_meta", "z_meta", "p_meta", "n_total",
                         "log10p", "a1freq", "ols_beta", "ols_z", "ols_p"), names(d)), with = FALSE]
  fwrite(out, file.path(RES, "assoc", sprintf("assoc_%s.tsv", tr)), sep = "\t")
  lam <- median(out$z_meta^2) / qchisq(0.5, 1)
  out[, `:=`(trait = tr, lambda = lam,
             fdr_p = p.adjust(p_meta, "BH"), bonf_p = p.adjust(p_meta, "bonferroni"),
             p_gc  = pchisq(z_meta^2 / max(lam, 1), 1, lower.tail = FALSE))]
  out[, `:=`(fdr_p_gc = p.adjust(p_gc, "BH"), bonf_p_gc = p.adjust(p_gc, "bonferroni"))]
  out[, sig_cat := fcase(bonf_p < 0.05, "Bonferroni", fdr_p < 0.05, "FDR", default = "NS")]
  out
}), fill = TRUE)
annot <- fread(file.path(WKDIR, "data/ROSMAP/hmc_gene_annotation.txt"))[
  , .(peak_id, peak_chr, peak_start, peak_end, gene_name)]
all <- merge(all, annot, by = "peak_id", all.x = TRUE)
all[, trait := factor(trait, levels = traits$trait)]
setorder(all, trait, p_meta)
fwrite(all, file.path(RES, "assoc_all_traits.tsv"), sep = "\t")

summ <- all[, .(n_tested = .N, lambda_gc = round(lambda[1], 3),
                lambda_ols = if (all(is.na(ols_z))) NA_real_ else
                  round(median(ols_z^2, na.rm = TRUE) / qchisq(0.5, 1), 3),
                n_fdr05 = sum(fdr_p < 0.05), n_bonf05 = sum(bonf_p < 0.05),
                n_fdr05_gc = sum(fdr_p_gc < 0.05), n_bonf05_gc = sum(bonf_p_gc < 0.05),
                n_bonf05_ols = if (all(is.na(ols_p))) NA_integer_ else
                  sum(p.adjust(ols_p, "bonferroni") < 0.05, na.rm = TRUE),
                min_p = signif(min(p_meta), 3), n_analysed = max(n_total)), by = trait]
summ <- merge(phs[, .(trait, n, n_case)], summ, by = "trait")
summ[, n_case_analysed := n_case]
summ <- summ[match(traits$trait, trait)][!is.na(trait)]
fwrite(summ, file.path(RES, "summary_traits.tsv"), sep = "\t")
cat("\nPer-trait summary:\n"); print(summ)

## ── 3. comparison with the previous run ─────────────────────────────────────
of <- file.path(OLD, "assoc_all_traits.tsv")
if (file.exists(of)) {
  o <- fread(of)[, .(trait, peak_id, z_old = z_meta, bonf_old = bonf_p < 0.05)]
  cmp <- merge(all[, .(trait = as.character(trait), peak_id, z_new = z_meta, bonf_new = bonf_p < 0.05)],
               o, by = c("trait", "peak_id"))
  ovn <- cmp[, .(n_common = .N, cor_z = round(cor(z_new, z_old), 3),
                 sign_agree_bonf_old = round(mean(sign(z_new[bonf_old]) == sign(z_old[bonf_old])), 3),
                 n_bonf_old = sum(bonf_old), n_bonf_new = sum(bonf_new),
                 n_bonf_both = sum(bonf_old & bonf_new)), by = trait]
  fwrite(ovn, file.path(RES, "old_vs_new.tsv"), sep = "\t")
  cat("\nOld (N=308,884) vs new:\n"); print(ovn)
  lab <- setNames(traits$label, traits$trait)
  cmp[, tlab := factor(lab[trait], levels = traits$label)]
  p <- ggplot(cmp, aes(z_old, z_new)) + geom_abline(colour = "grey50", linetype = "dashed") +
    geom_point(size = 0.4, alpha = 0.5, colour = "#2166AC") + facet_wrap(~tlab, scales = "free") +
    labs(x = "z, previous run (N = 308,884; IVW over centres)", y = "z, this run (REGENIE)") +
    theme_bw(base_size = 10)
  ggsave(file.path(PLOT, "old_vs_new_z.pdf"), p, width = 9, height = 8)
}

## ── 4. model-SNP imputation quality ─────────────────────────────────────────
qcs <- rbindlist(lapply(1:22, function(k) fread(file.path(RES, "pred", sprintf("chr%02d_snp_qc.tsv", k)))))
tot <- qcs[, lapply(.SD, sum), .SDcols = setdiff(names(qcs), c("chr", "info_median"))]
fwrite(rbind(qcs, cbind(chr = "total", tot, info_median = NA), fill = TRUE),
       file.path(RES, "snp_qc_summary.tsv"), sep = "\t")
inf <- rbindlist(lapply(1:22, function(k) fread(file.path(RES, "pred", sprintf("chr%02d_snp_info.tsv", k)))))
iq  <- data.table(stat = c("n_in_ukb", "min", "p01", "p05", "p10", "median", "mean",
                           "frac_info_le_0.8", "frac_info_le_0.3", "n_pass_info_maf"),
                  value = c(sum(!is.na(inf$info)), quantile(inf$info, c(0, .01, .05, .1, .5), na.rm = TRUE),
                            mean(inf$info, na.rm = TRUE), mean(inf$info <= 0.8, na.rm = TRUE),
                            mean(inf$info <= 0.3, na.rm = TRUE), sum(inf$pass)))
fwrite(iq, file.path(RES, "snp_info_quantiles.tsv"), sep = "\t")
cat("\nModel-SNP QC:\n"); print(tot); print(iq)

## ── 5. QQ per trait ─────────────────────────────────────────────────────────
lab <- setNames(traits$label, traits$trait)
all[, tlab := factor(lab[as.character(trait)], levels = traits$label)]
qq <- all[order(p_meta), .(obs = -log10(p_meta), exp = -log10(seq_len(.N) / (.N + 1))), by = tlab]
lt <- summ[, .(tlab = factor(lab[trait], levels = traits$label),
               txt = sprintf("lambda = %.2f\nBonf = %d", lambda_gc, n_bonf05))]
p <- ggplot(qq, aes(exp, pmin(obs, 50))) +
  geom_abline(linetype = "dashed", colour = "grey50") +
  geom_point(size = 0.5, colour = "#2166AC") +
  geom_text(data = lt, aes(x = 0, y = Inf, label = txt), hjust = 0, vjust = 1.3, size = 3) +
  facet_wrap(~tlab, scales = "free_y") +
  labs(x = expression(Expected ~ -log[10](p)), y = expression(Observed ~ -log[10](p) ~ "(capped at 50)")) +
  theme_bw(base_size = 11)
ggsave(file.path(PLOT, "qq_traits.pdf"), p, width = 10, height = 8.5)
cat("Done.\n")
