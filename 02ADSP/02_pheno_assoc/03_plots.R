library(data.table)
library(ggplot2)
library(patchwork)
library(ggrepel)

WKDIR    <- "<PROJECT_DIR>"
OUT_DIR  <- file.path(WKDIR, "02ADSP/02_pheno_assoc/results")
ANNOT_F  <- file.path(WKDIR, "data/ROSMAP/hmc_gene_annotation.txt")
PLOT_DIR <- file.path(OUT_DIR, "plots")
dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)

cat("=== 03_plots: visualise 5hmC-phenotype association results ===\n")

# ── 1. Load annotation ────────────────────────────────────────────────────────
annot <- fread(ANNOT_F, header = TRUE)
annot[, chr_num := as.integer(sub("chr", "", peak_chr))]
annot[, pos     := as.integer((peak_start + peak_end) / 2L)]

chr_order <- annot[, .(chr_len = max(peak_end)), by = chr_num][order(chr_num)]
chr_order[, chr_offset := cumsum(shift(chr_len, type = "lag", fill = 0L))]
annot <- merge(annot, chr_order[, .(chr_num, chr_offset)], by = "chr_num", all.x = TRUE)
annot[, pos_cum := pos + chr_offset]

chr_mids <- annot[, .(mid_cum = (min(pos_cum) + max(pos_cum)) / 2), by = chr_num][order(chr_num)]

# ── 2. Load association results ───────────────────────────────────────────────
all_dt <- fread(file.path(OUT_DIR, "assoc_all.tsv"))
cat(sprintf("Loaded %d rows, %d phenotypes\n", nrow(all_dt), length(unique(all_dt$pheno))))

all_dt <- merge(all_dt,
                annot[, .(peak_id, chr_num, pos_cum, gene_name)],
                by = "peak_id", all.x = TRUE)

# ── 3. Multiple testing correction (independently per phenotype) ──────────────
all_dt[!is.na(p_meta), fdr_p  := p.adjust(p_meta, method = "BH"),         by = pheno]
all_dt[!is.na(p_meta), bonf_p := p.adjust(p_meta, method = "bonferroni"), by = pheno]

SIG_FDR  <- 0.05
SIG_BONF <- 0.05

all_dt[, sig_cat := fcase(
  !is.na(bonf_p) & bonf_p < SIG_BONF, "Bonferroni",
  !is.na(fdr_p)  & fdr_p  < SIG_FDR,  "FDR",
  default = "NS"
)]
all_dt[, sig_cat := factor(sig_cat, levels = c("Bonferroni", "FDR", "NS"))]

# ── 4. Significance summary table ────────────────────────────────────────────
sig_sum <- all_dt[, .(
  n_tested = sum(!is.na(p_meta)),
  n_fdr05  = sum(fdr_p  < SIG_FDR,  na.rm = TRUE),
  n_bonf05 = sum(bonf_p < SIG_BONF, na.rm = TRUE)
), by = pheno]
fwrite(sig_sum, file.path(OUT_DIR, "significance_summary.tsv"), sep = "\t")
cat("Significance summary:\n")
print(sig_sum)

# ── 5. Shared colour scheme ───────────────────────────────────────────────────
SIG_COLS <- c(Bonferroni = "#E41A1C", FDR = "#FF7F00", NS = "grey70")
phenos   <- as.character(unique(all_dt$pheno))

# ── 6. Plot 1: Summary bar chart ─────────────────────────────────────────────
sum_melt <- melt(sig_sum,
                 id.vars      = c("pheno", "n_tested"),
                 measure.vars = c("n_bonf05", "n_fdr05"),
                 variable.name = "threshold", value.name = "n_sig")
sum_melt[, threshold := factor(threshold,
                                levels = c("n_bonf05", "n_fdr05"),
                                labels = c("Bonferroni < 0.05", "FDR < 0.05"))]
sum_melt[, pheno := factor(pheno, levels = phenos)]

p_summary <- ggplot(sum_melt, aes(x = pheno, y = n_sig, fill = threshold)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  geom_text(aes(label = n_sig),
            position = position_dodge(width = 0.7),
            vjust = -0.4, size = 3.2) +
  scale_fill_manual(values = c("Bonferroni < 0.05" = "#E41A1C",
                                "FDR < 0.05"        = "#FF7F00")) +
  labs(x = NULL,
       y = "Number of significant peaks",
       title = "Significant peaks per phenotype (corrections applied per phenotype)",
       fill  = "Threshold") +
  theme_bw(base_size = 13) +
  theme(axis.text.x  = element_text(angle = 30, hjust = 1),
        legend.position = "top")

ggsave(file.path(PLOT_DIR, "summary_counts.pdf"), p_summary, width = 8, height = 5)
cat("Saved summary_counts.pdf\n")

# ── 7. Plot 2: Volcano plots (2 × 3 grid) ────────────────────────────────────
MAX_LABEL <- 10L

make_volcano <- function(dt, pheno_name) {
  sub <- dt[pheno == pheno_name & !is.na(p_meta) & !is.na(beta_meta)]
  if (nrow(sub) == 0L) return(NULL)
  sub[, logp := -log10(p_meta)]

  n_test   <- sub[, sum(!is.na(p_meta))]
  bonf_thr <- -log10(SIG_BONF / n_test)

  fdr_sig_ps <- sub[!is.na(fdr_p) & fdr_p < SIG_FDR, p_meta]
  fdr_thr    <- if (length(fdr_sig_ps) > 0L) -log10(max(fdr_sig_ps)) else NA_real_

  top_lbl <- sub[sig_cat != "NS"][order(p_meta)][seq_len(min(.N, MAX_LABEL))]
  top_lbl[, lbl := ifelse(!is.na(gene_name) & gene_name != "", gene_name, peak_id)]

  p <- ggplot(sub, aes(x = beta_meta, y = logp, colour = sig_cat)) +
    geom_point(size = 0.8, alpha = 0.6) +
    scale_colour_manual(values = SIG_COLS, guide = "none") +
    geom_hline(yintercept = bonf_thr, linetype = "dashed",
               colour = "#E41A1C", linewidth = 0.5) +
    labs(x      = expression(beta[meta]),
         y      = expression(-log[10](p)),
         title  = pheno_name,
         subtitle = paste0(
           "Red dashed = Bonferroni; ",
           if (!is.na(fdr_thr)) "orange dotted = FDR 5%" else "no FDR sig. peaks"
         )) +
    theme_bw(base_size = 11)

  if (!is.na(fdr_thr))
    p <- p + geom_hline(yintercept = fdr_thr, linetype = "dotted",
                        colour = "#FF7F00", linewidth = 0.5)

  if (nrow(top_lbl) > 0L) {
    p <- p + geom_text_repel(
      data = top_lbl, aes(label = lbl),
      size = 2.5, max.overlaps = 25, colour = "black",
      min.segment.length = 0.1)
  }
  p
}

volcano_list <- lapply(phenos, make_volcano, dt = all_dt)
names(volcano_list) <- phenos
volcano_list <- Filter(Negate(is.null), volcano_list)

if (length(volcano_list) > 0L) {
  n_col  <- min(3L, length(volcano_list))
  n_row  <- ceiling(length(volcano_list) / n_col)
  p_volc <- Reduce(`+`, volcano_list) + plot_layout(ncol = n_col)
  ggsave(file.path(PLOT_DIR, "volcano_all.pdf"), p_volc,
         width = n_col * 5.5, height = n_row * 5)
}
cat("Saved volcano_all.pdf\n")

# ── 8. Plot 3: Manhattan plots (one page per phenotype) ───────────────────────
CHR_COLS <- rep(c("#4393C3", "#92C5DE"), 11L)  # alternating for chr 1–22

make_manhattan <- function(dt, pheno_name) {
  sub <- dt[pheno == pheno_name & !is.na(p_meta) & !is.na(pos_cum) & !is.na(chr_num)]
  if (nrow(sub) == 0L) return(NULL)
  sub[, logp    := -log10(p_meta)]
  sub[, chr_col := CHR_COLS[chr_num]]

  n_test   <- nrow(sub)
  bonf_thr <- -log10(SIG_BONF / n_test)

  fdr_sig_ps <- sub[!is.na(fdr_p) & fdr_p < SIG_FDR, p_meta]
  fdr_thr    <- if (length(fdr_sig_ps) > 0L) -log10(max(fdr_sig_ps)) else NA_real_

  top_lbl <- sub[sig_cat != "NS"][order(p_meta)][seq_len(min(.N, 20L))]
  top_lbl[, lbl := ifelse(!is.na(gene_name) & gene_name != "", gene_name, peak_id)]

  present_chrs <- sort(unique(sub$chr_num))
  x_breaks <- chr_mids[chr_num %in% present_chrs, mid_cum]
  x_labels <- as.character(chr_mids[chr_num %in% present_chrs, chr_num])

  p <- ggplot(sub, aes(x = pos_cum, y = logp)) +
    geom_point(aes(colour = chr_col), size = 0.8, alpha = 0.7) +
    scale_colour_identity() +
    scale_x_continuous(breaks = x_breaks, labels = x_labels, expand = c(0.01, 0)) +
    geom_hline(yintercept = bonf_thr, linetype = "dashed",
               colour = "#E41A1C", linewidth = 0.5) +
    annotate("text", x = max(sub$pos_cum), y = bonf_thr + 0.05,
             label = "Bonferroni", colour = "#E41A1C", hjust = 1, size = 3) +
    labs(x = "Chromosome", y = expression(-log[10](p)), title = pheno_name) +
    theme_bw(base_size = 12) +
    theme(panel.grid.major.x = element_blank(),
          panel.grid.minor   = element_blank())

  if (!is.na(fdr_thr)) {
    p <- p +
      geom_hline(yintercept = fdr_thr, linetype = "dotted",
                 colour = "#FF7F00", linewidth = 0.5) +
      annotate("text", x = max(sub$pos_cum), y = fdr_thr + 0.05,
               label = "FDR 5%", colour = "#FF7F00", hjust = 1, size = 3)
  }

  if (nrow(top_lbl) > 0L) {
    p <- p + geom_text_repel(
      data = top_lbl, aes(x = pos_cum, y = logp, label = lbl),
      size = 2.5, max.overlaps = 30, colour = "black",
      min.segment.length = 0.1)
  }
  p
}

pdf(file.path(PLOT_DIR, "manhattan_all.pdf"), width = 14, height = 5)
for (ph in phenos) {
  mp <- make_manhattan(all_dt, ph)
  if (!is.null(mp)) print(mp)
}
dev.off()
cat("Saved manhattan_all.pdf\n")

# ── 9. Plot 4: Forest plot of top significant peaks (per phenotype) ───────────
MAX_FOREST <- 20L

make_forest <- function(dt, pheno_name) {
  sub <- dt[pheno == pheno_name & sig_cat != "NS" & !is.na(beta_meta) & !is.na(se_meta)]
  if (nrow(sub) == 0L) return(NULL)
  sub <- sub[order(p_meta)][seq_len(min(.N, MAX_FOREST))]
  sub[, lbl  := ifelse(!is.na(gene_name) & gene_name != "",
                        paste0(gene_name, " (", peak_id, ")"),
                        peak_id)]
  sub[, lbl  := factor(lbl, levels = rev(lbl))]
  sub[, lo95 := beta_meta - 1.96 * se_meta]
  sub[, hi95 := beta_meta + 1.96 * se_meta]

  ggplot(sub, aes(x = beta_meta, y = lbl, colour = sig_cat)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_errorbarh(aes(xmin = lo95, xmax = hi95), height = 0.35, linewidth = 0.5) +
    geom_point(size = 2.5) +
    scale_colour_manual(values = SIG_COLS) +
    labs(x      = expression(beta[meta] ~ "(95% CI)"),
         y      = NULL,
         title  = pheno_name,
         colour = "Threshold") +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom")
}

pdf(file.path(PLOT_DIR, "forest_all.pdf"), width = 9, height = 7)
for (ph in phenos) {
  fp <- make_forest(all_dt, ph)
  if (!is.null(fp)) print(fp)
}
dev.off()
cat("Saved forest_all.pdf\n")

cat(sprintf("\nAll plots saved to: %s\n", PLOT_DIR))
cat("Done.\n")
