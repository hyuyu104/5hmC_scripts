library(data.table)
library(ggplot2)
library(patchwork)
library(ggrepel)

WKDIR    <- "<PROJECT_DIR>"
OUT_DIR  <- file.path(WKDIR, "02ADSP/05_meta_analysis/results")
ANNOT_F  <- file.path(WKDIR, "data/ROSMAP/hmc_gene_annotation.txt")
PLOT_DIR <- file.path(OUT_DIR, "plots")
dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)

SIG_FDR  <- 0.05
SIG_BONF <- 0.05
SIG_COLS <- c(Bonferroni = "#E41A1C", FDR = "#FF7F00", NS = "grey70")
MAX_LABEL   <- 10L
MAX_FOREST  <- 20L

cat("=== 02_plots: visualise ROSMAP+ADSP meta-analysis results (AD) ===\n")

# ── 1. Load annotation ────────────────────────────────────────────────────────
annot <- fread(ANNOT_F, header = TRUE)
annot[, chr_num := as.integer(sub("chr", "", peak_chr))]
annot[, pos     := as.integer((peak_start + peak_end) / 2L)]

chr_order <- annot[, .(chr_len = max(peak_end)), by = chr_num][order(chr_num)]
chr_order[, chr_offset := cumsum(shift(chr_len, type = "lag", fill = 0L))]
annot <- merge(annot, chr_order[, .(chr_num, chr_offset)], by = "chr_num", all.x = TRUE)
annot[, pos_cum := pos + chr_offset]

chr_mids <- annot[, .(mid_cum = (min(pos_cum) + max(pos_cum)) / 2), by = chr_num][order(chr_num)]

# ── 2. Load meta results ──────────────────────────────────────────────────────
dt <- fread(file.path(OUT_DIR, "assoc_meta.tsv"))
cat(sprintf("Loaded %d peaks\n", nrow(dt)))

dt <- merge(dt, annot[, .(peak_id, chr_num, pos_cum, gene_name)],
            by = "peak_id", all.x = TRUE)

# sig_cat from pre-computed fdr_p / bonf_p
dt[, sig_cat := fcase(
  !is.na(bonf_p) & bonf_p < SIG_BONF, "Bonferroni",
  !is.na(fdr_p)  & fdr_p  < SIG_FDR,  "FDR",
  default = "NS"
)]
dt[, sig_cat := factor(sig_cat, levels = c("Bonferroni", "FDR", "NS"))]

cat(sprintf("Significant peaks — Bonferroni: %d, FDR: %d\n",
            sum(dt$sig_cat == "Bonferroni"), sum(dt$sig_cat == "FDR")))

# ── 3. Plot 1: Summary bar chart ──────────────────────────────────────────────
sig_sum <- dt[, .(
  n_bonf05 = sum(sig_cat == "Bonferroni"),
  n_fdr05  = sum(sig_cat %in% c("Bonferroni", "FDR"))
)]
sum_melt <- melt(sig_sum, measure.vars = c("n_bonf05", "n_fdr05"),
                 variable.name = "threshold", value.name = "n_sig")
sum_melt[, threshold := factor(threshold,
                                levels = c("n_bonf05", "n_fdr05"),
                                labels = c("Bonferroni < 0.05", "FDR < 0.05"))]
sum_melt[, pheno := "AD (NIA-AA)"]

p_summary <- ggplot(sum_melt, aes(x = pheno, y = n_sig, fill = threshold)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  geom_text(aes(label = n_sig),
            position = position_dodge(width = 0.7),
            vjust = -0.4, size = 3.5) +
  scale_fill_manual(values = c("Bonferroni < 0.05" = "#E41A1C",
                                "FDR < 0.05"        = "#FF7F00")) +
  labs(x = NULL, y = "Number of significant peaks",
       title = "Significant 5hmC peaks — ROSMAP + ADSP meta-analysis (AD NIA-AA)",
       fill  = "Threshold") +
  theme_bw(base_size = 13) +
  theme(legend.position = "top")

ggsave(file.path(PLOT_DIR, "summary_counts.pdf"), p_summary, width = 6, height = 5)
cat("Saved summary_counts.pdf\n")

# ── 4. Plot 2: Volcano ────────────────────────────────────────────────────────
sub <- dt[!is.na(p_meta) & !is.na(beta_meta)]
sub[, logp := -log10(p_meta)]

n_test   <- nrow(sub)
bonf_thr <- -log10(SIG_BONF / n_test)

fdr_sig_ps <- sub[!is.na(fdr_p) & fdr_p < SIG_FDR, p_meta]
fdr_thr    <- if (length(fdr_sig_ps) > 0L) -log10(max(fdr_sig_ps)) else NA_real_

top_lbl <- sub[sig_cat != "NS"][order(p_meta)][seq_len(min(.N, MAX_LABEL))]
top_lbl[, lbl := ifelse(!is.na(gene_name) & gene_name != "", gene_name, peak_id)]

p_volc <- ggplot(sub, aes(x = beta_meta, y = logp, colour = sig_cat)) +
  geom_point(size = 0.8, alpha = 0.6) +
  scale_colour_manual(values = SIG_COLS, guide = "none") +
  geom_hline(yintercept = bonf_thr, linetype = "dashed",
             colour = "#E41A1C", linewidth = 0.5) +
  labs(x     = expression(beta[meta]),
       y     = expression(-log[10](p)),
       title = "AD NIA-AA — ROSMAP + ADSP meta-analysis",
       subtitle = paste0("Red dashed = Bonferroni; ",
                         if (!is.na(fdr_thr)) "orange dotted = FDR 5%" else "no FDR sig. peaks")) +
  theme_bw(base_size = 12)

if (!is.na(fdr_thr))
  p_volc <- p_volc + geom_hline(yintercept = fdr_thr, linetype = "dotted",
                                 colour = "#FF7F00", linewidth = 0.5)

if (nrow(top_lbl) > 0L)
  p_volc <- p_volc + geom_text_repel(data = top_lbl, aes(label = lbl),
                                      size = 2.5, max.overlaps = 25,
                                      colour = "black", min.segment.length = 0.1)

ggsave(file.path(PLOT_DIR, "volcano.pdf"), p_volc, width = 6, height = 5)
cat("Saved volcano.pdf\n")

# ── 5. Plot 3: Manhattan ──────────────────────────────────────────────────────
CHR_COLS <- rep(c("#4393C3", "#92C5DE"), 11L)

man_sub <- dt[!is.na(p_meta) & !is.na(pos_cum) & !is.na(chr_num)]
man_sub[, logp    := -log10(p_meta)]
man_sub[, chr_col := CHR_COLS[chr_num]]

n_man    <- nrow(man_sub)
bonf_man <- -log10(SIG_BONF / n_man)

fdr_sig_man <- man_sub[!is.na(fdr_p) & fdr_p < SIG_FDR, p_meta]
fdr_man     <- if (length(fdr_sig_man) > 0L) -log10(max(fdr_sig_man)) else NA_real_

top_man <- man_sub[sig_cat != "NS"][order(p_meta)][seq_len(min(.N, 20L))]
top_man[, lbl := ifelse(!is.na(gene_name) & gene_name != "", gene_name, peak_id)]

present_chrs <- sort(unique(man_sub$chr_num))
x_breaks <- chr_mids[chr_num %in% present_chrs, mid_cum]
x_labels <- as.character(chr_mids[chr_num %in% present_chrs, chr_num])

p_man <- ggplot(man_sub, aes(x = pos_cum, y = logp)) +
  geom_point(aes(colour = chr_col), size = 0.8, alpha = 0.7) +
  scale_colour_identity() +
  scale_x_continuous(breaks = x_breaks, labels = x_labels, expand = c(0.01, 0)) +
  geom_hline(yintercept = bonf_man, linetype = "dashed",
             colour = "#E41A1C", linewidth = 0.5) +
  annotate("text", x = max(man_sub$pos_cum), y = bonf_man + 0.05,
           label = "Bonferroni", colour = "#E41A1C", hjust = 1, size = 3) +
  labs(x = "Chromosome", y = expression(-log[10](p)),
       title = "AD NIA-AA — ROSMAP + ADSP meta-analysis") +
  theme_bw(base_size = 12) +
  theme(panel.grid.major.x = element_blank(),
        panel.grid.minor   = element_blank())

if (!is.na(fdr_man))
  p_man <- p_man +
    geom_hline(yintercept = fdr_man, linetype = "dotted",
               colour = "#FF7F00", linewidth = 0.5) +
    annotate("text", x = max(man_sub$pos_cum), y = fdr_man + 0.05,
             label = "FDR 5%", colour = "#FF7F00", hjust = 1, size = 3)

if (nrow(top_man) > 0L)
  p_man <- p_man + geom_text_repel(data = top_man,
                                    aes(x = pos_cum, y = logp, label = lbl),
                                    size = 2.5, max.overlaps = 30,
                                    colour = "black", min.segment.length = 0.1)

ggsave(file.path(PLOT_DIR, "manhattan.pdf"), p_man, width = 14, height = 5)
cat("Saved manhattan.pdf\n")

# ── 6. Plot 4: Forest ─────────────────────────────────────────────────────────
forest_sub <- dt[sig_cat != "NS" & !is.na(beta_meta) & !is.na(se_meta)]
if (nrow(forest_sub) == 0L) {
  cat("No significant peaks — skipping forest.pdf\n")
} else {
  forest_sub <- forest_sub[order(p_meta)][seq_len(min(.N, MAX_FOREST))]
  forest_sub[, lbl  := ifelse(!is.na(gene_name) & gene_name != "",
                               paste0(gene_name, " (", peak_id, ")"), peak_id)]
  forest_sub[, lbl  := factor(lbl, levels = rev(lbl))]
  forest_sub[, lo95 := beta_meta - 1.96 * se_meta]
  forest_sub[, hi95 := beta_meta + 1.96 * se_meta]

  p_forest <- ggplot(forest_sub, aes(x = beta_meta, y = lbl, colour = sig_cat)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_errorbarh(aes(xmin = lo95, xmax = hi95), height = 0.35, linewidth = 0.5) +
    geom_point(size = 2.5) +
    scale_colour_manual(values = SIG_COLS) +
    labs(x      = expression(beta[meta] ~ "(95% CI)"),
         y      = NULL,
         title  = "AD NIA-AA — top significant peaks (ROSMAP + ADSP)",
         colour = "Threshold") +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom")

  ggsave(file.path(PLOT_DIR, "forest.pdf"), p_forest, width = 9, height = 7)
  cat("Saved forest.pdf\n")
}

cat(sprintf("\nAll plots saved to: %s\n", PLOT_DIR))
cat("Done.\n")
