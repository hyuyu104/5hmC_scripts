## 04_summary.R
## Per-trait significance + genomic control, BMI reproducibility check, and
## cross-trait plots.
##   results/summary_traits.tsv   N (phenotyped + analysed, cases), λ_GC, #FDR / #Bonferroni (raw, GC)
##   results/assoc_all_traits.tsv long table: all traits, FDR/Bonf/GC columns, gene
##   results/bmi_check.tsv        this pipeline vs 02_bmi_assoc/results/assoc_bmi.tsv
##   results/plots/qq_traits.pdf, manhattan_traits.pdf, zcor_traits.pdf

suppressMessages({library(data.table); library(ggplot2)})

WKDIR    <- "<PROJECT_DIR>"
TASK_DIR <- file.path(WKDIR, "03UKB/04_multi_trait")
RES      <- file.path(TASK_DIR, "results")
PLOT_DIR <- file.path(RES, "plots")
ANNOT_F  <- file.path(WKDIR, "data/ROSMAP/hmc_gene_annotation.txt")
dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)

traits <- fread(file.path(TASK_DIR, "traits.tsv"))
phs    <- fread(file.path(RES, "pheno_summary.tsv"))

## ── 1. per-trait results ─────────────────────────────────────────────────────
all <- rbindlist(lapply(traits$trait, function(tr) {
  f <- file.path(RES, "assoc", sprintf("assoc_%s.tsv", tr))
  if (!file.exists(f)) { warning("missing ", f); return(NULL) }
  d <- fread(f)[is.finite(z_meta)]
  lam <- median(d$z_meta^2) / qchisq(0.5, 1)
  d[, `:=`(trait = tr, lambda = lam,
           fdr_p = p.adjust(p_meta, "BH"), bonf_p = p.adjust(p_meta, "bonferroni"),
           p_gc  = pchisq(z_meta^2 / max(lam, 1), 1, lower.tail = FALSE))]
  d[, `:=`(fdr_p_gc = p.adjust(p_gc, "BH"), bonf_p_gc = p.adjust(p_gc, "bonferroni"))]
  d[, sig_cat := fcase(bonf_p < 0.05, "Bonferroni", fdr_p < 0.05, "FDR", default = "NS")]
  d
}))
annot <- fread(ANNOT_F)[, .(peak_id, peak_chr, peak_start, peak_end, gene_name)]
all <- merge(all, annot, by = "peak_id", all.x = TRUE)
all[, trait := factor(trait, levels = traits$trait)]
setorder(all, trait, p_meta)
fwrite(all, file.path(RES, "assoc_all_traits.tsv"), sep = "\t")

summ <- all[, .(n_tested = .N, lambda_gc = round(lambda[1], 3),
                n_fdr05 = sum(fdr_p < 0.05), n_bonf05 = sum(bonf_p < 0.05),
                n_fdr05_gc = sum(fdr_p_gc < 0.05), n_bonf05_gc = sum(bonf_p_gc < 0.05),
                min_p = signif(min(p_meta), 3)), by = trait]
summ <- merge(phs[, .(trait, n, n_case)], summ, by = "trait")[match(traits$trait, trait)][!is.na(trait)]

## analysed N / cases: phenotype non-missing ∩ has predictions ∩ complete
## covariates ∩ centres that entered the meta (e.g. dementia drops a <10-case centre)
pred_ids  <- as.integer(colnames(readRDS(file.path(WKDIR, "03UKB/02_bmi_assoc/results/chr22_pred.rds"))))
cov_names <- c("sex", "age", "educ", paste0("PC", 1:10))
cv <- fread(file.path(WKDIR, "03UKB/01_prepare_data/results/covariates.txt"))
cv <- cv[eid %in% pred_ids & complete.cases(cv[, ..cov_names]), .(eid, centre)]
ph <- merge(cv, fread(file.path(RES, "phenos.tsv")), by = "eid")
an <- rbindlist(lapply(summ$trait, function(tr) {
  ctr <- unique(fread(file.path(RES, "assoc", sprintf("assoc_%s_per_centre.tsv", tr)),
                      select = "centre")$centre)
  y <- ph[centre %in% ctr, get(tr)]; y <- y[!is.na(y)]
  data.table(trait = tr, n_analysed = length(y),
             n_case_analysed = if (traits[trait == tr, type] == "binary") sum(y == 1L) else NA_integer_)
}))
summ <- merge(summ, an, by = "trait")[match(traits$trait, trait)][!is.na(trait)]
fwrite(summ, file.path(RES, "summary_traits.tsv"), sep = "\t")
cat("Per-trait summary:\n"); print(summ)

## ── 2. BMI reproducibility vs the original 02_bmi_assoc run ──────────────────
orig_f <- file.path(WKDIR, "03UKB/02_bmi_assoc/results/assoc_bmi.tsv")
if (file.exists(orig_f) && "bmi" %in% all$trait) {
  o  <- fread(orig_f)[, .(peak_id, z_orig = z_meta, b_orig = beta_meta)]
  ck <- merge(all[trait == "bmi", .(peak_id, z_new = z_meta, b_new = beta_meta)], o, by = "peak_id")
  chk <- data.table(n_common = nrow(ck), max_abs_dz = max(abs(ck$z_new - ck$z_orig)),
                    max_abs_dbeta = max(abs(ck$b_new - ck$b_orig)), cor_z = cor(ck$z_new, ck$z_orig))
  fwrite(chk, file.path(RES, "bmi_check.tsv"), sep = "\t")
  cat("\nBMI check (new vs 02_bmi_assoc):\n"); print(chk)
}

lab <- setNames(traits$label, traits$trait)
all[, tlab := factor(lab[as.character(trait)], levels = traits$label)]

## ── 3. QQ per trait ──────────────────────────────────────────────────────────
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
ggsave(file.path(PLOT_DIR, "qq_traits.pdf"), p, width = 10, height = 8.5)

## ── 4. Manhattan per trait ───────────────────────────────────────────────────
all[, chr := as.integer(sub("chr", "", peak_chr))]
all[, mid := (as.numeric(peak_start) + as.numeric(peak_end)) / 2]
off <- all[!is.na(chr), .(len = max(mid)), by = chr][order(chr)][, off := cumsum(shift(len, fill = 0))]
all <- merge(all, off[, .(chr, off)], by = "chr", all.x = TRUE)
all[, pos_cum := mid + off]
ticks <- all[!is.na(chr), .(m = mean(range(pos_cum))), by = chr][order(chr)]
p <- ggplot(all[!is.na(chr)], aes(pos_cum, pmin(-log10(p_meta), 50), colour = factor(chr %% 2))) +
  geom_point(size = 0.5) +
  geom_hline(yintercept = -log10(0.05 / max(summ$n_tested)), colour = "red", linetype = "dashed", linewidth = 0.3) +
  scale_colour_manual(values = c("#2166AC", "#92C5DE"), guide = "none") +
  scale_x_continuous(breaks = ticks$m[ticks$chr %% 2 == 1], labels = ticks$chr[ticks$chr %% 2 == 1]) +
  facet_wrap(~tlab, ncol = 1, scales = "free_y", strip.position = "right") +
  labs(x = "Chromosome", y = expression(-log[10](p) ~ "(capped at 50)")) +
  theme_bw(base_size = 9) + theme(panel.grid = element_blank())
ggsave(file.path(PLOT_DIR, "manhattan_traits.pdf"), p, width = 10, height = 12)

## ── 5. cross-trait correlation of peak z-scores ──────────────────────────────
zw <- dcast(all, peak_id ~ tlab, value.var = "z_meta")
zc <- cor(as.matrix(zw[, -1]), use = "pairwise.complete.obs")
zl <- as.data.table(as.table(zc)); setnames(zl, c("a", "b", "r"))
p <- ggplot(zl, aes(a, b, fill = r)) + geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", r)), size = 2.8) +
  scale_fill_gradient2(low = "#2166AC", high = "#B2182B", limits = c(-1, 1)) +
  labs(x = NULL, y = NULL, fill = "cor(z)",
       title = "Correlation of peak-level association z-scores across traits") +
  theme_minimal(base_size = 10) + theme(axis.text.x = element_text(angle = 40, hjust = 1))
ggsave(file.path(PLOT_DIR, "zcor_traits.pdf"), p, width = 7, height = 6)

cat("Saved plots to", PLOT_DIR, "\nDone.\n")
