library(data.table)
library(ggplot2)
library(patchwork)

# Visualise the ancestry analysis:
#   Q1 (04): per-peak effect-size scatter European vs each cluster (per factor);
#            cross-cluster concordance bar.
#   Q2 (05): histogram of per-peak R^2(PCs); ranked ancestry-association -log10 p;
#            boxplot of the top ancestry-associated peak's imputed 5hmC by cluster.

WKDIR    <- "<PROJECT_DIR>"
OUT_DIR  <- file.path(WKDIR, "03UKB/03_ancestry/results")
COV_F    <- file.path(OUT_DIR, "ancestry_covariates.txt")
PRED_F   <- file.path(OUT_DIR, "predicted_5hmc_anc.rds")
ANNOT_F  <- file.path(WKDIR, "data/ROSMAP/hmc_gene_annotation.txt")
PLOT_DIR <- file.path(OUT_DIR, "plots")
dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)

cat("=== 06_plots: visualise ancestry analysis ===\n")

CLUSTER_COLS <- c(European = "#4393C3", SouthAsian = "#E41A1C",
                  African = "#4DAF4A", EastAsian = "#984EA3")
DISCOVERY <- "European"

# ── 1. Q1: per-peak effect-size scatter + concordance bar ─────────────────────
assoc <- fread(file.path(OUT_DIR, "assoc_by_cluster.tsv"))
conc  <- fread(file.path(OUT_DIR, "cluster_concordance.tsv"))
factors <- unique(assoc$factor)

scatter_panels <- list()
for (fac in factors) {
  disc <- assoc[factor == fac & anc_group == DISCOVERY, .(peak_id, beta_d = beta)]
  for (cl in setdiff(names(CLUSTER_COLS), DISCOVERY)) {
    rep <- assoc[factor == fac & anc_group == cl, .(peak_id, beta_r = beta)]
    m   <- merge(disc, rep, by = "peak_id")
    if (nrow(m) < 3L) next
    rr  <- cor(m$beta_d, m$beta_r)
    scatter_panels[[paste(fac, cl)]] <- ggplot(m, aes(beta_d, beta_r)) +
      geom_hline(yintercept = 0, colour = "grey80") +
      geom_vline(xintercept = 0, colour = "grey80") +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
      geom_point(size = 0.7, alpha = 0.5, colour = CLUSTER_COLS[cl]) +
      annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.3,
               label = sprintf("r = %.2f (n=%d)", rr, nrow(m)), size = 3.2) +
      labs(x = sprintf("%s: %s beta", fac, DISCOVERY),
           y = sprintf("%s beta", cl), title = sprintf("%s — %s vs %s", fac, DISCOVERY, cl)) +
      theme_bw(base_size = 11)
  }
}
if (length(scatter_panels) > 0L) {
  p_scatter <- wrap_plots(scatter_panels, ncol = length(setdiff(names(CLUSTER_COLS), DISCOVERY)))
  ggsave(file.path(PLOT_DIR, "effect_size_scatter.pdf"), p_scatter,
         width = 4 * length(setdiff(names(CLUSTER_COLS), DISCOVERY)),
         height = 4 * length(factors), limitsize = FALSE)
  cat("Saved effect_size_scatter.pdf\n")
}

# Concordance bar (Pearson r of effect sizes per factor x replication cluster)
if (nrow(conc) > 0L) {
  cb <- melt(conc, id.vars = c("factor", "replication"),
             measure.vars = c("pearson_r", "spearman_r", "sign_concordance"),
             variable.name = "metric", value.name = "value")
  p_conc <- ggplot(cb, aes(x = replication, y = value, fill = replication)) +
    geom_col() +
    geom_hline(yintercept = 0, colour = "grey60") +
    scale_fill_manual(values = CLUSTER_COLS, guide = "none") +
    facet_grid(metric ~ factor) +
    labs(x = NULL, y = "Concordance with European discovery",
         title = "Cross-ancestry concordance of 5hmC-factor effect sizes") +
    theme_bw(base_size = 11) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
  ggsave(file.path(PLOT_DIR, "concordance_bar.pdf"), p_conc, width = 8, height = 7)
  cat("Saved concordance_bar.pdf\n")
}

# ── 2. Q2: R^2 histogram + ranked ancestry-association plot ────────────────────
anc <- fread(file.path(OUT_DIR, "ancestry_continuous.tsv"))
n_test <- nrow(anc)
bonf   <- 0.05 / n_test

p_hist <- ggplot(anc, aes(r2_pc)) +
  geom_histogram(bins = 50, fill = "#4393C3", colour = "white") +
  labs(x = expression(R^2 ~ "(PC1-10) of imputed 5hmC"), y = "Peaks",
       title = "Variance of imputed 5hmC explained by genetic ancestry",
       subtitle = sprintf("median R2 = %.3f, max = %.3f", median(anc$r2_pc), max(anc$r2_pc))) +
  theme_bw(base_size = 12)
ggsave(file.path(PLOT_DIR, "ancestry_r2_hist.pdf"), p_hist, width = 6, height = 5)
cat("Saved ancestry_r2_hist.pdf\n")

anc_ord <- anc[order(f_p)]
anc_ord[, rank := .I]
anc_ord[, logp := -log10(pmax(f_p, .Machine$double.xmin))]
p_rank <- ggplot(anc_ord, aes(rank, logp)) +
  geom_point(size = 0.6, alpha = 0.6, colour = "#4393C3") +
  geom_hline(yintercept = -log10(bonf), linetype = "dashed", colour = "#E41A1C") +
  annotate("text", x = n_test, y = -log10(bonf), label = "Bonferroni",
           colour = "#E41A1C", hjust = 1, vjust = -0.5, size = 3) +
  labs(x = "Peak rank (by ancestry-association p)",
       y = expression(-log[10](F-test ~ p)),
       title = "Ancestry association across peaks",
       subtitle = sprintf("%d / %d peaks p < Bonferroni",
                          sum(anc$f_p < bonf, na.rm = TRUE), n_test)) +
  theme_bw(base_size = 12)
ggsave(file.path(PLOT_DIR, "ancestry_assoc_rank.pdf"), p_rank, width = 7, height = 5)
cat("Saved ancestry_assoc_rank.pdf\n")

# ── 3. Q2 illustration: top ancestry-associated peak by cluster ───────────────
top_peak <- anc[order(f_p)][1L, peak_id]
pred_obj <- readRDS(PRED_F)
pred_mat <- pred_obj$pred
cov <- fread(COV_F); cov[, eid := as.character(eid)]
cov <- cov[eid %in% colnames(pred_mat)]
cov[, pred := pred_mat[top_peak, eid]]
cov[, anc_group := factor(anc_group, levels = names(CLUSTER_COLS))]

p_box <- ggplot(cov[is.finite(pred)], aes(anc_group, pred, fill = anc_group)) +
  geom_boxplot(outlier.size = 0.3, alpha = 0.8) +
  scale_fill_manual(values = CLUSTER_COLS, guide = "none") +
  labs(x = NULL, y = "Imputed 5hmC (predicted)",
       title = sprintf("Top ancestry-associated peak: %s", top_peak)) +
  theme_bw(base_size = 12)
ggsave(file.path(PLOT_DIR, "top_peak_by_cluster.pdf"), p_box, width = 6, height = 5)
cat("Saved top_peak_by_cluster.pdf\n")

cat(sprintf("\nAll plots saved to: %s\n", PLOT_DIR))
cat("Done.\n")
