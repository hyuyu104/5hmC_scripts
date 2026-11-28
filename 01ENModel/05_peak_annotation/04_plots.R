#!/usr/bin/env Rscript
# 04_plots.R — candidate panels for Fig S1 (annotation of predictable peaks)
#   S1_gene_feature : % of peaks per gene-feature / CpG-context category
#   S1_chromhmm     : brain DLPFC (E073) ChromHMM enrichment, adjusted OR (forest)
#   S1_properties   : peak-property distributions, predictable vs non-predictable
#   S1_cross_tissue : brain-active peaks, # of non-brain tissues where also active
# Outputs: results/plots/*.pdf + *.png
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })

BASE <- "<PROJECT_DIR>"
OUT  <- file.path(BASE, "01ENModel/05_peak_annotation/results")
PLT  <- file.path(OUT, "plots"); dir.create(PLT, showWarnings = FALSE)
COLS <- c(Predictable = "#2166AC", `Non-predictable` = "grey60")
theme_set(theme_classic(base_size = 10))
save2 <- function(p, name, w, h) {
  ggsave(file.path(PLT, paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path(PLT, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
}

d   <- fread(file.path(OUT, "peak_annotation.tsv"))[tested == TRUE]
enr <- fread(file.path(OUT, "enrichment.tsv"))
d[, set := factor(fifelse(predictable, "Predictable", "Non-predictable"),
                  c("Non-predictable", "Predictable"))]

# ── Gene feature + CpG context: grouped bars with adjusted-OR significance ───
lv_gf <- c("Promoter", "5'UTR", "3'UTR", "Exon", "Intron", "Downstream", "Distal intergenic")
lv_cg <- c("Island", "Shore", "Shelf", "Open sea")
bar <- enr[family %in% c("gene_feature", "cgi_context")]
bar <- rbind(bar[, .(family, level, set = "Predictable", pct = pct_pred, fdr = fdr_adj_full)],
             bar[, .(family, level, set = "Non-predictable", pct = pct_nonpred, fdr = NA)])
bar[, family := factor(fifelse(family == "gene_feature", "Gene feature", "CpG-island context"),
                       c("Gene feature", "CpG-island context"))]
bar[, level := factor(level, c(lv_gf, lv_cg))]
bar[, set := factor(set, c("Non-predictable", "Predictable"))]
bar[, star := fifelse(!is.na(fdr) & fdr < 0.05, "*", "")]
p1 <- ggplot(bar, aes(level, pct, fill = set)) +
  geom_col(position = position_dodge(0.8), width = 0.75) +
  geom_text(aes(label = star, y = pct + 1.5), position = position_dodge(0.8), size = 4) +
  facet_grid(. ~ family, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = COLS, name = NULL) +
  labs(x = NULL, y = "% of peaks (peak midpoint)",
       caption = "* FDR < 0.05, logistic OR adjusted for width, GC, CpG density, 5hmC mean/SD, #cis-SNPs") +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "top")
save2(p1, "S1_gene_feature", 7.5, 3.6)

# ── Brain ChromHMM forest ────────────────────────────────────────────────────
ch <- enr[family == "E073_state" & !is.na(OR_adj_full) & level != "Unannotated"]
ch[, level := factor(level, rev(c("1_TssA", "2_TssAFlnk", "3_TxFlnk", "4_Tx", "5_TxWk", "6_EnhG",
                                  "7_Enh", "8_ZNF/Rpts", "9_Het", "10_TssBiv", "11_BivFlnk",
                                  "12_EnhBiv", "13_ReprPC", "14_ReprPCWk", "15_Quies")))]
ch[, sig := fdr_adj_full < 0.05]
p2 <- ggplot(ch, aes(OR_adj_full, level)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
  geom_errorbarh(aes(xmin = lo_adj_full, xmax = hi_adj_full), height = 0.25, colour = "grey40") +
  geom_point(aes(colour = sig, size = n_pred)) +
  scale_x_log10() +
  scale_colour_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "grey50"), name = "FDR < 0.05") +
  scale_size_area(max_size = 4, name = "# predictable") +
  labs(x = "Adjusted OR, predictable vs non-predictable (log scale)",
       y = "Brain DLPFC (E073) ChromHMM state")
save2(p2, "S1_chromhmm", 5.5, 4)

# ── Peak properties ──────────────────────────────────────────────────────────
pl <- melt(d[, .(set, `Peak width (log10 bp)` = log10(width), `GC fraction` = gc,
                 `CpGs per 100 bp` = cpg_density, `Mean 5hmC` = hmc_mean,
                 `SD of 5hmC` = hmc_sd, `# cis-SNPs (log10)` = log10(n_cis_snp + 1))],
           id.vars = "set")
p3 <- ggplot(pl, aes(set, value, fill = set)) +
  geom_violin(scale = "width", colour = NA, alpha = 0.8) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white") +
  facet_wrap(~ variable, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = COLS, guide = "none") +
  labs(x = NULL, y = NULL) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
save2(p3, "S1_properties", 9, 3)

# ── Cross-tissue activity of brain-active peaks ──────────────────────────────
ct <- fread(file.path(OUT, "cross_tissue.tsv"))
ct[, set := factor(fifelse(predictable, "Predictable", "Non-predictable"),
                   c("Non-predictable", "Predictable"))]
p4 <- ggplot(ct, aes(factor(n_other_active), pct, fill = set)) +
  geom_col(position = position_dodge(0.8), width = 0.75) +
  scale_fill_manual(values = COLS, name = NULL) +
  labs(x = "# non-brain tissues (blood, adipose, liver) where the element is also active",
       y = "% of brain-active peaks") + theme(legend.position = "top")
save2(p4, "S1_cross_tissue", 4.5, 3.4)

cat("Plots written to", PLT, "\n")
