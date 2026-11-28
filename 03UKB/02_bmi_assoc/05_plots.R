library(data.table)
library(ggplot2)
library(patchwork)
library(ggrepel)

WKDIR    <- "<PROJECT_DIR>"
OUT_DIR  <- file.path(WKDIR, "03UKB/02_bmi_assoc/results")
ANNOT_F  <- file.path(WKDIR, "data/ROSMAP/hmc_gene_annotation.txt")
PLOT_DIR <- file.path(OUT_DIR, "plots")
dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)

cat("=== 05_plots: visualise 5hmC-BMI association results ===\n")

# ── 1. Load annotation ────────────────────────────────────────────────────────
annot <- fread(ANNOT_F, header = TRUE)
annot[, chr_num := as.integer(sub("chr", "", peak_chr))]
# Use doubles for genomic coordinates: the cumulative genome position exceeds
# the 32-bit integer limit (2^31-1 ~ 2.15e9 < ~3.1e9 bp genome), which would
# overflow to NA from chr14 on and silently drop those peaks from the Manhattan plot.
annot[, pos     := (as.numeric(peak_start) + as.numeric(peak_end)) / 2]

chr_order <- annot[, .(chr_len = as.numeric(max(peak_end))), by = chr_num][order(chr_num)]
chr_order[, chr_offset := cumsum(shift(chr_len, type = "lag", fill = 0))]
annot <- merge(annot, chr_order[, .(chr_num, chr_offset)], by = "chr_num", all.x = TRUE)
annot[, pos_cum := pos + chr_offset]

chr_mids <- annot[, .(mid_cum = (min(pos_cum) + max(pos_cum)) / 2), by = chr_num][order(chr_num)]

# ── 2. Load association results ───────────────────────────────────────────────
dt <- fread(file.path(OUT_DIR, "assoc_bmi.tsv"))
cat(sprintf("Loaded %d peaks\n", nrow(dt)))

dt <- merge(dt, annot[, .(peak_id, chr_num, pos_cum, gene_name)],
            by = "peak_id", all.x = TRUE)

# ── 3. Multiple testing correction ───────────────────────────────────────────
dt[!is.na(p_meta), fdr_p  := p.adjust(p_meta, method = "BH")]
dt[!is.na(p_meta), bonf_p := p.adjust(p_meta, method = "bonferroni")]

SIG_FDR  <- 0.05
SIG_BONF <- 0.05

dt[, sig_cat := fcase(
  !is.na(bonf_p) & bonf_p < SIG_BONF, "Bonferroni",
  !is.na(fdr_p)  & fdr_p  < SIG_FDR,  "FDR",
  default = "NS"
)]
dt[, sig_cat := factor(sig_cat, levels = c("Bonferroni", "FDR", "NS"))]

# ── 4. Significance summary ───────────────────────────────────────────────────
sig_sum <- data.table(
  pheno    = "bmi",
  n_tested = sum(!is.na(dt$p_meta)),
  n_fdr05  = sum(dt$fdr_p  < SIG_FDR,  na.rm = TRUE),
  n_bonf05 = sum(dt$bonf_p < SIG_BONF, na.rm = TRUE)
)
fwrite(sig_sum, file.path(OUT_DIR, "significance_summary.tsv"), sep = "\t")
cat("Significance summary:\n"); print(sig_sum)

SIG_COLS <- c(Bonferroni = "#E41A1C", FDR = "#FF7F00", NS = "grey70")

# ── 5. QQ plot with genomic inflation factor λ ────────────────────────────────
sub_qq <- dt[!is.na(p_meta)][order(p_meta)]
n_test <- nrow(sub_qq)
sub_qq[, expected := -log10(seq_len(n_test) / (n_test + 1L))]
sub_qq[, observed := -log10(p_meta)]

lambda <- round(median(qchisq(sub_qq$p_meta, df = 1L, lower.tail = FALSE), na.rm = TRUE) /
                qchisq(0.5, df = 1L, lower.tail = FALSE), 3)

p_qq <- ggplot(sub_qq, aes(x = expected, y = observed)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey50", linetype = "dashed") +
  geom_point(aes(colour = sig_cat), size = 0.7, alpha = 0.7) +
  scale_colour_manual(values = SIG_COLS, guide = "none") +
  annotate("text", x = min(sub_qq$expected), y = max(sub_qq$observed),
           label = sprintf("λ = %.3f", lambda), hjust = 0, vjust = 1, size = 4) +
  labs(x = expression("Expected" ~ -log[10](p)),
       y = expression("Observed" ~ -log[10](p)),
       title = "QQ plot — BMI") +
  theme_bw(base_size = 13)

ggsave(file.path(PLOT_DIR, "qq_bmi.pdf"), p_qq, width = 5, height = 5)
cat("Saved qq_bmi.pdf\n")

# ── 6. Manhattan plot ─────────────────────────────────────────────────────────
CHR_COLS <- rep(c("#4393C3", "#92C5DE"), 11L)

sub_man <- dt[!is.na(p_meta) & !is.na(pos_cum) & !is.na(chr_num)]
sub_man[, logp    := -log10(p_meta)]
sub_man[, chr_col := CHR_COLS[chr_num]]

n_man     <- nrow(sub_man)
bonf_thr  <- -log10(SIG_BONF / n_man)
fdr_sig_p <- sub_man[!is.na(fdr_p) & fdr_p < SIG_FDR, p_meta]
fdr_thr   <- if (length(fdr_sig_p) > 0L) -log10(max(fdr_sig_p)) else NA_real_

top_lbl <- sub_man[sig_cat != "NS"][order(p_meta)][seq_len(min(.N, 20L))]
top_lbl[, lbl := ifelse(!is.na(gene_name) & gene_name != "", gene_name, peak_id)]

present_chrs <- sort(unique(sub_man$chr_num))
x_breaks <- chr_mids[chr_num %in% present_chrs, mid_cum]
x_labels <- as.character(chr_mids[chr_num %in% present_chrs, chr_num])

p_man <- ggplot(sub_man, aes(x = pos_cum, y = logp)) +
  geom_point(aes(colour = chr_col), size = 0.7, alpha = 0.7) +
  scale_colour_identity() +
  scale_x_continuous(breaks = x_breaks, labels = x_labels, expand = c(0.01, 0)) +
  geom_hline(yintercept = bonf_thr, linetype = "dashed",
             colour = "#E41A1C", linewidth = 0.5) +
  annotate("text", x = max(sub_man$pos_cum), y = bonf_thr + 0.05,
           label = "Bonferroni", colour = "#E41A1C", hjust = 1, size = 3) +
  labs(x = "Chromosome", y = expression(-log[10](p)), title = "Manhattan — BMI") +
  theme_bw(base_size = 12) +
  theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank())

if (!is.na(fdr_thr)) {
  p_man <- p_man +
    geom_hline(yintercept = fdr_thr, linetype = "dotted",
               colour = "#FF7F00", linewidth = 0.5) +
    annotate("text", x = max(sub_man$pos_cum), y = fdr_thr + 0.05,
             label = "FDR 5%", colour = "#FF7F00", hjust = 1, size = 3)
}
if (nrow(top_lbl) > 0L) {
  p_man <- p_man + geom_text_repel(
    data = top_lbl, aes(x = pos_cum, y = logp, label = lbl),
    size = 2.5, max.overlaps = 30, colour = "black", min.segment.length = 0.1)
}

ggsave(file.path(PLOT_DIR, "manhattan_bmi.pdf"), p_man, width = 14, height = 5)
cat("Saved manhattan_bmi.pdf\n")

# ── 7. Volcano plot ───────────────────────────────────────────────────────────
sub_vol <- dt[!is.na(p_meta) & !is.na(beta_meta)]
sub_vol[, logp := -log10(p_meta)]

top_vol <- sub_vol[sig_cat != "NS"][order(p_meta)][seq_len(min(.N, 10L))]
top_vol[, lbl := ifelse(!is.na(gene_name) & gene_name != "", gene_name, peak_id)]

fdr_sig_p_v <- sub_vol[!is.na(fdr_p) & fdr_p < SIG_FDR, p_meta]
fdr_thr_v   <- if (length(fdr_sig_p_v) > 0L) -log10(max(fdr_sig_p_v)) else NA_real_

p_vol <- ggplot(sub_vol, aes(x = beta_meta, y = logp, colour = sig_cat)) +
  geom_point(size = 0.8, alpha = 0.6) +
  scale_colour_manual(values = SIG_COLS, guide = "none") +
  geom_hline(yintercept = bonf_thr, linetype = "dashed",
             colour = "#E41A1C", linewidth = 0.5) +
  labs(x     = expression(beta[meta]),
       y     = expression(-log[10](p)),
       title = "Volcano — BMI",
       subtitle = paste0("Red dashed = Bonferroni; ",
                         if (!is.na(fdr_thr_v)) "orange dotted = FDR 5%" else "no FDR sig. peaks")) +
  theme_bw(base_size = 13)

if (!is.na(fdr_thr_v))
  p_vol <- p_vol + geom_hline(yintercept = fdr_thr_v, linetype = "dotted",
                               colour = "#FF7F00", linewidth = 0.5)
if (nrow(top_vol) > 0L)
  p_vol <- p_vol + geom_text_repel(data = top_vol, aes(label = lbl),
                                    size = 2.5, max.overlaps = 25, colour = "black",
                                    min.segment.length = 0.1)

ggsave(file.path(PLOT_DIR, "volcano_bmi.pdf"), p_vol, width = 6, height = 5)
cat("Saved volcano_bmi.pdf\n")

# ── 8. Forest plot of top significant peaks ───────────────────────────────────
sub_for <- dt[sig_cat != "NS" & !is.na(beta_meta) & !is.na(se_meta)]
if (nrow(sub_for) > 0L) {
  sub_for <- sub_for[order(p_meta)][seq_len(min(.N, 20L))]
  sub_for[, lbl  := ifelse(!is.na(gene_name) & gene_name != "",
                            paste0(gene_name, " (", peak_id, ")"), peak_id)]
  sub_for[, lbl  := factor(lbl, levels = rev(lbl))]
  sub_for[, lo95 := beta_meta - 1.96 * se_meta]
  sub_for[, hi95 := beta_meta + 1.96 * se_meta]

  p_for <- ggplot(sub_for, aes(x = beta_meta, y = lbl, colour = sig_cat)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_errorbarh(aes(xmin = lo95, xmax = hi95), height = 0.35, linewidth = 0.5) +
    geom_point(size = 2.5) +
    scale_colour_manual(values = SIG_COLS) +
    labs(x      = expression(beta[meta] ~ "(95% CI)"),
         y      = NULL,
         title  = "Forest plot — BMI (top significant peaks)",
         colour = "Threshold") +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom")

  ggsave(file.path(PLOT_DIR, "forest_bmi.pdf"), p_for, width = 9, height = 7)
  cat("Saved forest_bmi.pdf\n")
} else {
  cat("No significant peaks — forest plot skipped.\n")
}

cat(sprintf("\nAll plots saved to: %s\n", PLOT_DIR))
cat("Done.\n")
