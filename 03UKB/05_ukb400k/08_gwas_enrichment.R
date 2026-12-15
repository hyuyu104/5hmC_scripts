## 08_gwas_enrichment.R  (copy of 04_multi_trait/05_gwas_enrichment.R for the ~400k REGENIE run;
##   GWAS-Catalog downloads reused from 04_multi_trait/results/gwas)
## Original header:
## 05_gwas_enrichment.R
## Are the significant peaks real signal (not λ-inflation noise)? Generalises
## 02_bmi_assoc/06_relevance.R to every trait: benchmark each trait's significant
## peaks against that trait's GWAS-Catalog loci (GRCh38, same build as the peak
## annotation), then test SPECIFICITY with a cross-trait matrix (trait A's
## significant peaks vs trait B's GWAS loci).
##
## Significance sets: Bonferroni (bonf_p < .05) and FDR (fdr_p < .05, includes
## Bonferroni). Background: that trait's non-significant (NS) tested peaks.
## Enrichment statistic: fraction of peaks whose midpoint is within 100 kb of a
## GWAS SNP; null = NPERM random draws of the same number of NS peaks.
##
## Outputs (results/enrichment/):
##   enrichment_summary.tsv   per trait × set: n, median distance, % within
##                            100 kb (obs / null), fold, p_perm, Wilcoxon p,
##                            % host genes GWAS-reported, # peaks in APOE ±1 Mb
##   cross_trait_matrix.tsv   row trait's FDR peaks × column GWAS set: fold, p
##   sig_peaks_annotated.tsv  every significant peak with gene + nearest-SNP dist
##   plots/ecdf_traits.png, enrichment_traits.png, cross_trait_heatmap.png

suppressMessages({library(data.table); library(ggplot2)})
set.seed(1)

WKDIR    <- "<PROJECT_DIR>"
TASK_DIR <- file.path(WKDIR, "03UKB/05_ukb400k")
GWAS_DIR <- file.path(WKDIR, "03UKB/04_multi_trait/results/gwas")
RES      <- file.path(TASK_DIR, "results")
OUT      <- file.path(RES, "enrichment")
PLOT_DIR <- file.path(OUT, "plots")
dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)

W <- 1e5; NPERM <- 10000L
APOE <- list(chr = 19L, pos = 44905791)   # APOE, GRCh38

traits_all <- fread(file.path(TASK_DIR, "traits.tsv"))
lab    <- setNames(traits_all$label, traits_all$trait)
traits <- traits_all[!is.na(gwas_id) & gwas_id != "NA"]

## ── 1. association results + peak coordinates ───────────────────────────────
all <- fread(file.path(RES, "assoc_all_traits.tsv"))
all[, chr := suppressWarnings(as.integer(sub("chr", "", peak_chr)))]
all[, mid := (as.numeric(peak_start) + as.numeric(peak_end)) / 2]
all <- all[chr %in% 1:22]

## ── 2. GWAS-Catalog SNPs per ontology term ───────────────────────────────────
split_genes <- function(x) {
  g <- toupper(trimws(unlist(strsplit(x, "[,;]| - | x "))))
  unique(g[nchar(g) > 1 & !g %in% c("NR", "INTERGENIC")])
}
gw <- lapply(setNames(nm = unique(traits$gwas_id)), function(id) {
  g <- fread(file.path(GWAS_DIR, sprintf("gwas_%s.tsv", id)), quote = "")
  genes <- split_genes(c(g$MAPPED_GENE, g$`REPORTED GENE(S)`))
  g <- g[, .(chr = suppressWarnings(as.integer(CHR_ID)), pos = suppressWarnings(as.numeric(CHR_POS)))]
  g <- g[chr %in% 1:22 & !is.na(pos)]
  list(snps = lapply(1:22, function(k) sort(unique(g[chr == k, pos]))), genes = genes, n = nrow(g))
})
gw_lab <- setNames(traits$gwas_label, traits$gwas_id)
cat("GWAS SNPs per set:\n"); print(sapply(gw, `[[`, "n"))

nearest <- function(chr, mid, snps) {
  vapply(seq_along(chr), function(i) {
    s <- snps[[chr[i]]]; if (!length(s)) return(Inf)
    j <- findInterval(mid[i], s)
    min(abs(c(if (j >= 1) s[j], if (j < length(s)) s[j + 1]) - mid[i]))
  }, numeric(1))
}
dist_cache <- lapply(gw, function(x) {
  pk <- unique(all[, .(peak_id, chr, mid)])
  setNames(nearest(pk$chr, pk$mid, x$snps), pk$peak_id)
})

perm_test <- function(d_sig, d_ns) {
  obs <- mean(d_sig <= W); nB <- length(d_sig)
  null <- replicate(NPERM, mean(sample(d_ns, nB) <= W))
  list(obs = obs, null_mean = mean(null), null_lo = quantile(null, .025), null_hi = quantile(null, .975),
       fold = obs / mean(null), p_perm = (sum(null >= obs) + 1) / (NPERM + 1))
}

## ── 3. per-trait enrichment against its own GWAS set ─────────────────────────
rows <- list(); ann <- list(); ecdf_dt <- list()
for (i in seq_len(nrow(traits))) {
  tr <- traits$trait[i]; id <- traits$gwas_id[i]
  d <- all[trait == tr]
  if (!nrow(d)) next
  d[, d_gwas := dist_cache[[id]][peak_id]]
  d[, gene_rep := toupper(gene_name) %in% gw[[id]]$genes]
  d[, apoe := chr == APOE$chr & abs(mid - APOE$pos) <= 1e6]
  ecdf_dt[[tr]] <- d[, .(trait = tr, grp = sig_cat, d_gwas)]
  ns <- d[sig_cat == "NS", d_gwas]
  for (set in c("Bonferroni", "FDR")) {
    s <- if (set == "Bonferroni") d[sig_cat == "Bonferroni"] else d[sig_cat != "NS"]
    base <- data.table(trait = tr, gwas_set = gw_lab[[id]], set = set, n_sig = nrow(s),
                       n_apoe_region = sum(s$apoe),
                       pct_gene_reported_sig = round(100 * mean(s$gene_rep), 1),
                       pct_gene_reported_ns  = round(100 * d[sig_cat == "NS", mean(gene_rep)], 1))
    if (nrow(s) < 3L) { rows[[paste(tr, set)]] <- base; next }
    pt <- perm_test(s$d_gwas, ns)
    rows[[paste(tr, set)]] <- cbind(base, data.table(
      median_kb_sig = round(median(s$d_gwas) / 1e3, 1), median_kb_ns = round(median(ns) / 1e3, 1),
      pct_100kb_obs = round(100 * pt$obs, 1), pct_100kb_null = round(100 * pt$null_mean, 1),
      null_lo = 100 * pt$null_lo, null_hi = 100 * pt$null_hi,
      fold = round(pt$fold, 2), p_perm = signif(pt$p_perm, 3),
      p_wilcox = signif(wilcox.test(s$d_gwas, ns, alternative = "less")$p.value, 3)))
  }
  ann[[tr]] <- d[sig_cat != "NS", .(trait, peak_id, gene_name, peak_chr, peak_start, peak_end,
                                    beta_meta, z_meta, p_meta, sig_cat,
                                    dist_to_gwas_kb = round(d_gwas / 1e3, 1), gene_reported = gene_rep,
                                    apoe_region = apoe)]
}
res <- rbindlist(rows, fill = TRUE)
fwrite(res, file.path(OUT, "enrichment_summary.tsv"), sep = "\t")
fwrite(rbindlist(ann), file.path(OUT, "sig_peaks_annotated.tsv"), sep = "\t")
cat("\nOwn-trait enrichment:\n")
print(res[, .(trait, set, n_sig, n_apoe_region, pct_100kb_obs, pct_100kb_null, fold, p_perm, median_kb_sig, median_kb_ns)])

## ── 4. cross-trait specificity: row trait's FDR peaks × each GWAS set ────────
cx <- rbindlist(lapply(unique(all$trait), function(tr) {
  d <- all[trait == tr]; sig <- d[sig_cat != "NS", peak_id]; ns <- d[sig_cat == "NS", peak_id]
  if (length(sig) < 3L) return(NULL)
  rbindlist(lapply(names(gw), function(id) {
    pt <- perm_test(dist_cache[[id]][sig], dist_cache[[id]][ns])
    data.table(trait = tr, gwas_id = id, gwas_set = gw_lab[[id]], n_sig = length(sig),
               pct_obs = 100 * pt$obs, pct_null = 100 * pt$null_mean,
               fold = pt$fold, p_perm = pt$p_perm)
  }))
}))
if (nrow(cx)) {
  cx[, own := mapply(function(t, id) any(traits$trait == t & traits$gwas_id == id), trait, gwas_id)]
  fwrite(cx, file.path(OUT, "cross_trait_matrix.tsv"), sep = "\t")
}

## ── 5. plots ─────────────────────────────────────────────────────────────────
COL <- c(Bonferroni = "#D55E00", FDR = "#E69F00", NS = "grey70")
th  <- theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank(), legend.position = "top")

e <- rbindlist(ecdf_dt)[is.finite(d_gwas)]
e[, grp := factor(grp, levels = names(COL))]
e[, tlab := factor(lab[trait], levels = traits$label)]
p1 <- ggplot(e, aes(pmax(d_gwas, 1e2) / 1e3, colour = grp)) +
  stat_ecdf(linewidth = 0.9, pad = FALSE) +
  geom_vline(xintercept = 100, linetype = "dashed", colour = "grey40") +
  scale_x_log10(breaks = c(0.1, 1, 10, 100, 1000, 1e4), labels = c("0.1", "1", "10", "100", "1k", "10k")) +
  scale_colour_manual(values = COL, name = NULL, drop = FALSE) +
  facet_wrap(~tlab) +
  labs(x = "Distance to nearest GWAS-Catalog SNP for the same trait (kb, log)",
       y = "Cumulative fraction of peaks") + th
ggsave(file.path(PLOT_DIR, "ecdf_traits.png"), p1, width = 10, height = 7.5, dpi = 150)

r <- res[!is.na(fold)]
r[, tlab := factor(lab[trait], levels = rev(traits$label))]
p2 <- ggplot(r, aes(y = tlab)) +
  geom_linerange(aes(xmin = null_lo, xmax = null_hi), colour = "grey60", linewidth = 3, alpha = 0.6) +
  geom_point(aes(x = pct_100kb_null), shape = 3, colour = "grey30") +
  geom_point(aes(x = pct_100kb_obs, colour = set), size = 3) +
  geom_text(aes(x = pct_100kb_obs, label = sprintf("%.1f×, n=%d", fold, n_sig)), hjust = -0.2, size = 3) +
  scale_colour_manual(values = COL[1:2], guide = "none") +
  scale_x_continuous(limits = c(0, 115), breaks = seq(0, 100, 25)) +
  facet_wrap(~set) +
  labs(x = "% of significant peaks within 100 kb of a same-trait GWAS SNP",
       y = NULL, subtitle = "Grey bar: 95% range of random non-significant peak draws") + th
ggsave(file.path(PLOT_DIR, "enrichment_traits.png"), p2, width = 10, height = 4.5, dpi = 150)

if (nrow(cx)) {
  cx[, rlab := factor(lab[trait], levels = rev(traits_all$label))]
  cx[, clab := factor(gwas_set, levels = unique(traits$gwas_label))]
  cx[, txt := sprintf("%.1f%s", fold, fifelse(p_perm < 0.05 / .N, "*", ""))]
  p3 <- ggplot(cx, aes(clab, rlab, fill = log2(pmax(fold, 0.25)))) +
    geom_tile(colour = "white") +
    geom_tile(data = cx[own == TRUE], colour = "black", linewidth = 0.8, fill = NA) +
    geom_text(aes(label = txt), size = 3) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", name = "log2 fold") +
    labs(x = "GWAS-Catalog locus set", y = "FDR-significant peaks for trait",
         subtitle = "Fold enrichment within 100 kb vs random NS peaks; * = Bonferroni-significant permutation p; box = own trait") +
    theme_minimal(base_size = 10) + theme(axis.text.x = element_text(angle = 35, hjust = 1))
  ggsave(file.path(PLOT_DIR, "cross_trait_heatmap.png"), p3, width = 8.5, height = 5.5, dpi = 150)
}
cat("Saved to", OUT, "\nDone.\n")
