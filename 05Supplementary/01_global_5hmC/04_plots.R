suppressMessages({ library(data.table); library(ggplot2) })
WKDIR <- "<PROJECT_DIR>"
BASE  <- file.path(WKDIR, "05Supplementary/01_global_5hmC")
RES   <- file.path(BASE, "results")
PLOT  <- file.path(RES, "plots"); dir.create(PLOT, showWarnings = FALSE, recursive = TRUE)

ros  <- as.data.frame(fread(file.path(RES, "rosmap_global.tsv")))
adsp <- as.data.frame(fread(file.path(RES, "adsp_global.tsv")))

# Violin+box of one metric column by binary group, faceted by stratum + POOLED.
plot_box <- function(df, metric_col, pheno_col, strata_col, title, file) {
  d <- df[, c(metric_col, pheno_col, strata_col)]
  names(d) <- c("metric", "group", "stratum")
  d <- d[is.finite(d$metric) & !is.na(d$group), ]
  if (nrow(d) == 0L) { cat("skip (empty):", file, "\n"); return(invisible()) }
  d$group <- factor(d$group)
  dd <- rbind(d, transform(d, stratum = "POOLED"))
  p <- ggplot(dd, aes(group, metric, fill = group)) +
    geom_violin(alpha = 0.4, scale = "width") +
    geom_boxplot(width = 0.2, outlier.size = 0.4) +
    facet_wrap(~ stratum, scales = "free_y") +
    labs(title = title, x = pheno_col, y = metric_col) +
    theme_bw() + theme(legend.position = "none")
  ggsave(file, p, width = 8, height = 5, dpi = 150)
  cat("wrote", file, "\n")
}

# ROSMAP (observed full/modeled + predicted), grouped by ad_nia_aa, faceted by study
for (mc in c("obs_full_meanz","obs_full_mean","obs_full_median",
             "obs_modeled_meanz","obs_modeled_mean","obs_modeled_median",
             "pred_meanz","pred_mean","pred_median"))
  plot_box(ros, mc, "ad_nia_aa", "study",
           sprintf("ROSMAP %s by AD status", mc),
           file.path(PLOT, sprintf("box_rosmap_%s.png", mc)))

# ADSP AD (by Cohort) and pTau (by Study)
for (mc in c("pred_meanz_cohort","pred_mean","pred_median"))
  plot_box(adsp, mc, "AD", "Cohort",
           sprintf("ADSP %s by AD case/control", mc),
           file.path(PLOT, sprintf("box_adsp_AD_%s.png", mc)))
for (mc in c("pred_meanz_study","pred_mean","pred_median"))
  plot_box(adsp, mc, "pTau_bin", "Study",
           sprintf("ADSP %s by pTau>median", mc),
           file.path(PLOT, sprintf("box_adsp_pTau_%s.png", mc)))

# Forest of meta effects: adjusted vs unadjusted
res <- fread(file.path(RES, "comparison_results.tsv"))
res[, lab := paste(test_id, peakset, sep = " | ")]   # metric now shown as facet
res[, `:=`(ci_lo = beta_meta - 1.96 * se_meta, ci_hi = beta_meta + 1.96 * se_meta)]
pf <- ggplot(res, aes(beta_meta, lab, color = model)) +
  geom_vline(xintercept = 0, linetype = 2) +
  geom_point(position = position_dodge(width = 0.6)) +
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0.25,
                 position = position_dodge(width = 0.6)) +
  facet_wrap(~ metric, scales = "free_x", ncol = 1) +
  labs(x = "meta effect on global metric (group1 - group0)", y = NULL,
       title = "Global 5hmC group difference (per-study + IVW meta)") +
  theme_bw()
ggsave(file.path(PLOT, "forest_all.png"), pf, width = 9, height = 10, dpi = 150)
cat("wrote forest_all.png\n")
