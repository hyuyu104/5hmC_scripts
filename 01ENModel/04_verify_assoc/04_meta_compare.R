library(data.table)
library(ggplot2)

WKDIR     <- "<PROJECT_DIR>"
BASE_DIR  <- file.path(WKDIR, "01ENModel/04_verify_assoc")
RES_DIR   <- file.path(BASE_DIR, "results")
ASSOC_DIR <- file.path(RES_DIR, "assoc")
PLOT_DIR  <- file.path(RES_DIR, "plots")
dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)

cat("=== 04_meta_compare: IVW meta-analysis and p-value correlation ===\n")

PHENOS_ALL <- c("gpath", "amyloid", "amylsqrt", "tangles", "cts_mmse30_lv",
                "braaksc", "ceradsc", "cogdx", "dcfdx_lv", "ad_nia_aa")
HMC_TYPES  <- c("predicted", "observed")

# ── Fixed-effect IVW meta-analysis ───────────────────────────────────────────────
# Works for both linear (beta/SE) and logistic (log-OR/SE) since the scale is unified.
meta_ivw <- function(dt) {
  dt <- dt[is.finite(beta) & is.finite(se) & se > 0]
  dt[, w := 1 / se^2]
  meta <- dt[, .(
    beta_meta = sum(beta * w) / sum(w),
    se_meta   = 1 / sqrt(sum(w)),
    n_studies = .N
  ), by = peak_id]
  meta[, z_meta := beta_meta / se_meta]
  meta[, p_meta  := 2 * pnorm(-abs(z_meta))]
  meta
}

# ── Load, meta-analyze, and collect ──────────────────────────────────────────────
meta_list <- list()
for (hmc_type in HMC_TYPES) {
  for (pheno in PHENOS_ALL) {
    fpath <- file.path(ASSOC_DIR, sprintf("%s_%s.tsv", hmc_type, pheno))
    if (!file.exists(fpath)) {
      cat(sprintf("Missing: %s\n", basename(fpath))); next
    }
    dt <- fread(fpath)
    m  <- meta_ivw(dt)
    m[, hmc_type := hmc_type][, phenotype := pheno]
    meta_list[[paste(hmc_type, pheno, sep = "_")]] <- m
  }
}
meta_all <- rbindlist(meta_list)
fwrite(meta_all, file.path(RES_DIR, "meta_results.tsv"), sep = "\t")
cat(sprintf("meta_results.tsv: %d rows\n", nrow(meta_all)))

# ── Spearman correlation: predicted vs observed log10(p) ─────────────────────────
corr_list <- vector("list", length(PHENOS_ALL))
for (i in seq_along(PHENOS_ALL)) {
  pheno  <- PHENOS_ALL[i]
  pred_m <- meta_all[hmc_type == "predicted" & phenotype == pheno,
                     .(peak_id, p_pred = p_meta)]
  obs_m  <- meta_all[hmc_type == "observed"  & phenotype == pheno,
                     .(peak_id, p_obs  = p_meta)]
  merged <- merge(pred_m, obs_m, by = "peak_id")
  merged <- merged[is.finite(p_pred) & p_pred > 0 & is.finite(p_obs) & p_obs > 0]
  if (nrow(merged) < 3L) next
  ct <- cor.test(log10(merged$p_pred), log10(merged$p_obs), method = "spearman")
  corr_list[[i]] <- data.table(
    phenotype    = pheno,
    spearman_rho = as.numeric(ct$estimate),
    p_value      = ct$p.value,
    n_peaks      = nrow(merged))
}
corr_dt <- rbindlist(Filter(Negate(is.null), corr_list))
fwrite(corr_dt, file.path(RES_DIR, "correlation_summary.tsv"), sep = "\t")
cat("\nCorrelation summary (predicted vs observed 5hmC):\n")
print(corr_dt)

# ── Scatter plots: one per phenotype ─────────────────────────────────────────────
for (pheno in PHENOS_ALL) {
  pred_m <- meta_all[hmc_type == "predicted" & phenotype == pheno,
                     .(peak_id, p_pred = p_meta)]
  obs_m  <- meta_all[hmc_type == "observed"  & phenotype == pheno,
                     .(peak_id, p_obs  = p_meta)]
  merged <- merge(pred_m, obs_m, by = "peak_id")
  merged <- merged[is.finite(p_pred) & p_pred > 0 & is.finite(p_obs) & p_obs > 0]
  if (nrow(merged) < 3L) next

  rho_row <- corr_dt[phenotype == pheno]
  subtitle <- if (nrow(rho_row) > 0L)
    sprintf("Spearman rho = %.3f  (p = %.2e, n = %d peaks)",
            rho_row$spearman_rho, rho_row$p_value, rho_row$n_peaks)
  else ""

  p <- ggplot(merged, aes(-log10(p_obs), -log10(p_pred))) +
    geom_point(alpha = 0.4, size = 0.7, color = "#336699") +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red", linewidth = 0.6) +
    labs(title    = sprintf("Phenotype: %s", pheno),
         subtitle = subtitle,
         x = "-log10(p)  observed 5hmC",
         y = "-log10(p)  predicted 5hmC") +
    theme_bw(base_size = 12)
  ggsave(file.path(PLOT_DIR, sprintf("scatter_%s.pdf", pheno)), p, width = 5, height = 5)
}

# ── Correlation bar chart ─────────────────────────────────────────────────────────
if (nrow(corr_dt) > 0L) {
  corr_dt[, phenotype := factor(phenotype, levels = PHENOS_ALL)]
  p <- ggplot(corr_dt, aes(phenotype, spearman_rho, fill = spearman_rho > 0)) +
    geom_col(width = 0.7) +
    geom_hline(yintercept = 0, linewidth = 0.4) +
    scale_fill_manual(values = c("TRUE" = "#2166AC", "FALSE" = "#D6604D"), guide = "none") +
    labs(title = "Predicted vs Observed 5hmC: Spearman rho by Phenotype",
         subtitle = "Meta-analysis p-values (IVW fixed-effect, MAP + ROS)",
         x = NULL, y = "Spearman rho (log10 p-values)") +
    theme_bw(base_size = 12) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
  ggsave(file.path(PLOT_DIR, "correlation_barplot.pdf"), p, width = 8, height = 5)
}

cat("Done.\n")
