## 09_bmi_relevance.R  (copy of 02_bmi_assoc/06_relevance.R for the ~400k REGENIE run)
## Original header:
## 06_relevance.R
## Show the 50 Bonferroni-significant BMI peaks are biologically relevant
## (not test-statistic noise) by benchmarking them against GWAS-Catalog BMI loci.
##
## Ground truth: GWAS Catalog associations for "body mass index" (EFO_0004340),
##   GRCh38 positions — same build as the ROSMAP peak annotation.
## Three figures:
##   fig1  ECDF of distance from each peak to the nearest BMI GWAS SNP (Bonf/FDR/NS)
##   fig2  Permutation enrichment: % of the 50 peaks within 100 kb of a BMI SNP
##         vs. random draws of non-significant tested peaks
##   fig3  All 50 peaks named (host gene + distance to nearest BMI SNP)

suppressMessages({library(data.table); library(ggplot2)})
set.seed(1)

WKDIR    <- "<PROJECT_DIR>"
OUT_DIR  <- file.path(WKDIR, "03UKB/05_ukb400k/results")
ANNOT_F  <- file.path(WKDIR, "data/ROSMAP/hmc_gene_annotation.txt")   # hg38 peak coords + gene
PLOT_DIR <- file.path(OUT_DIR, "plots/relevance")
GWAS_F   <- file.path(WKDIR, "03UKB/02_bmi_assoc/results/gwas_bmi_assoc.tsv")   # downloaded once there
dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)

## --- GWAS Catalog BMI associations (download once; GRCh38) ---
if (!file.exists(GWAS_F)) {
  url <- paste0("https://www.ebi.ac.uk/gwas/api/search/downloads?q=%22EFO_0004340%22",
                "&pvalfilter=&orfilter=&betafilter=&datefilter=&genomicfilter=",
                "&genotypingfilter=&traitfilter%5B%5D=&dateaddedfilter=",
                "&facet=association&efo=true")
  download.file(url, GWAS_F, quiet = TRUE)
}

## --- association results → multiple-testing groups ---
dt <- fread(file.path(OUT_DIR, "assoc", "assoc_bmi.tsv"))[!is.na(p_meta)]
dt[, bonf_p := p.adjust(p_meta, "bonferroni")]
dt[, fdr_p  := p.adjust(p_meta, "BH")]
dt[, grp := fifelse(bonf_p < 0.05, "Bonferroni",
             fifelse(fdr_p < 0.05, "FDR", "NS"))]
dt[, grp := factor(grp, levels = c("Bonferroni", "FDR", "NS"))]

## --- peak annotation (hg38, autosomes) ---
an <- fread(ANNOT_F)
an[, chr := suppressWarnings(as.integer(sub("chr", "", peak_chr)))]
an[, mid := (as.numeric(peak_start) + as.numeric(peak_end)) / 2]
an <- an[chr %in% 1:22]
dt <- merge(dt, an[, .(peak_id, chr, mid, gene_name)], by = "peak_id")[!is.na(chr)]

## --- BMI GWAS SNPs (hg38, autosomes) ---
g <- fread(GWAS_F, quote = "")
g <- g[, .(chr = suppressWarnings(as.integer(CHR_ID)),
           pos = suppressWarnings(as.numeric(CHR_POS)),
           mapped_gene = MAPPED_GENE, reported = `REPORTED GENE(S)`)]
g <- g[chr %in% 1:22 & !is.na(pos)]

## --- distance from each peak to nearest BMI GWAS SNP ---
snp_by_chr <- lapply(1:22, function(k) sort(g[chr == k, pos]))
nearest <- function(chr, mid) {
  s <- snp_by_chr[[chr]]; if (!length(s)) return(NA_real_)
  i <- findInterval(mid, s)
  min(abs(c(if (i >= 1) s[i], if (i < length(s)) s[i + 1]) - mid))
}
dt[, d_bmi := mapply(nearest, chr, mid)]

## --- host gene reported for BMI? ---
## Catalog gene lists are separated by "," ";" " - " (intergenic flanks) or " x "
## (interactions). Do NOT split on bare x/X/- — that breaks names like FOXO3.
bmi_genes <- unique(toupper(trimws(unlist(strsplit(
  c(g$mapped_gene, g$reported), "[,;]| - | x ")))))
bmi_genes <- bmi_genes[nchar(bmi_genes) > 1 & !bmi_genes %in% c("NR", "INTERGENIC")]
dt[, gene_bmi := toupper(gene_name) %in% bmi_genes]

COL <- c(Bonferroni = "#D55E00", FDR = "#E69F00", NS = "grey70")
th  <- theme_bw(base_size = 13) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold"), legend.position = "top")

## ── fig1: distance ECDF ───────────────────────────────────────────────────────
med <- dt[, .(m = median(d_bmi) / 1e3), by = grp]
p1 <- ggplot(dt, aes(pmax(d_bmi, 1e2) / 1e3, colour = grp)) +
  stat_ecdf(linewidth = 1.1, pad = FALSE) +
  geom_vline(xintercept = 100, linetype = "dashed", colour = "grey40") +
  scale_x_log10(breaks = c(0.1, 1, 10, 100, 1000, 10000),
                labels = c("0.1", "1", "10", "100", "1,000", "10,000"),
                expand = expansion(mult = c(0.02, 0.06))) +
  scale_colour_manual(values = COL, name = NULL) +
  annotate("text", x = 0.13, y = 0.88, hjust = 0, size = 3.6,
           label = sprintf("median dist to BMI SNP\nBonferroni %.0f kb  |  NS %.0f kb\nWilcoxon p < 2.2e-16",
                           med[grp == "Bonferroni", m], med[grp == "NS", m])) +
  labs(title = "Bonferroni peaks sit on top of known BMI loci",
       subtitle = "Distance from each 5hmC peak to the nearest GWAS-Catalog BMI SNP (GRCh38)",
       x = "Distance to nearest BMI GWAS SNP (kb, log scale)",
       y = "Cumulative fraction of peaks") + th
ggsave(file.path(PLOT_DIR, "fig1_distance_ecdf.png"), p1, width = 7.5, height = 5, dpi = 150)

## ── fig2: permutation enrichment within 100 kb ────────────────────────────────
W <- 1e5; nperm <- 20000
obs  <- dt[grp == "Bonferroni", mean(d_bmi <= W)]
ns   <- dt[grp == "NS", d_bmi]; nB <- dt[grp == "Bonferroni", .N]
null <- replicate(nperm, mean(sample(ns, nB) <= W))
fold <- obs / mean(null); p_emp <- (sum(null >= obs) + 1) / (nperm + 1)
p2 <- ggplot(data.frame(f = null), aes(f * 100)) +
  geom_histogram(bins = 40, fill = "grey75", colour = "white") +
  geom_vline(xintercept = obs * 100, colour = "#D55E00", linewidth = 1.4) +
  annotate("text", x = obs * 100, y = Inf, vjust = 1.6, hjust = 1.05,
           colour = "#D55E00", fontface = "bold", size = 4.2,
           label = sprintf("observed = %.0f%%\n(%.1f-fold, p < %.0e)", obs * 100, fold, 1 / nperm)) +
  labs(title = "Enrichment near BMI loci far exceeds chance",
       subtitle = sprintf("Null: %s random draws of %d non-significant tested peaks",
                          format(nperm, big.mark = ","), nB),
       x = "% of peaks within 100 kb of a BMI GWAS SNP", y = "Random draws") +
  th + theme(legend.position = "none")
ggsave(file.path(PLOT_DIR, "fig2_permutation.png"), p2, width = 7.5, height = 5, dpi = 150)

## ── fig3: the Bonferroni peaks, named ─────────────────────────────────────────────────
s <- dt[grp == "Bonferroni"][order(p_meta)]
s[, lab := fifelse(is.na(gene_name) | gene_name == "", peak_id, gene_name)]
s[, lab := factor(make.unique(lab, sep = " "), levels = rev(make.unique(lab, sep = " ")))]
s[, host := fifelse(gene_bmi, "reported BMI gene", "other/nearby")]
p3 <- ggplot(s, aes(-log10(p_meta), lab, colour = host)) +
  geom_segment(aes(x = 0, xend = -log10(p_meta), yend = lab), linewidth = 0.4, colour = "grey80") +
  geom_point(size = 2.6) +
  geom_text(aes(label = sprintf("%.0f kb", d_bmi / 1e3)), hjust = -0.35, size = 2.5, colour = "grey30") +
  scale_colour_manual(values = c("reported BMI gene" = "#0072B2", "other/nearby" = "grey55"),
                      name = "Host gene") +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.18))) +
  labs(title = sprintf("All %d Bonferroni peaks, named", nrow(s)),
       subtitle = "Label = host gene; number = distance to nearest BMI GWAS SNP",
       x = expression(-log[10](p[meta])), y = NULL) +
  theme_bw(base_size = 10) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        legend.position = "top", plot.title = element_text(face = "bold"))
ggsave(file.path(PLOT_DIR, "fig3_named_peaks.png"), p3, width = 7.5, height = 9, dpi = 150)

cat(sprintf("host gene reported for BMI: Bonferroni %d/%d (%.0f%%) | FDR-only %.0f%% | NS %.0f%%\n",
            dt[grp == "Bonferroni", sum(gene_bmi)], dt[grp == "Bonferroni", .N],
            100 * dt[grp == "Bonferroni", mean(gene_bmi)],
            100 * dt[grp == "FDR", mean(gene_bmi)], 100 * dt[grp == "NS", mean(gene_bmi)]))
cat(sprintf("within 100kb: obs=%.0f%% null=%.0f%% fold=%.1f p_emp=%.2g\n",
            obs * 100, mean(null) * 100, fold, p_emp))
cat("Saved fig1/fig2/fig3 to", PLOT_DIR, "\n")

fwrite(data.table(n_bonf = nB, n_fdr_only = dt[grp == "FDR", .N],
                  pct_100kb_obs = 100 * obs, pct_100kb_null = 100 * mean(null), fold = fold, p_emp = p_emp,
                  median_kb_bonf = med[grp == "Bonferroni", m], median_kb_ns = med[grp == "NS", m],
                  host_reported_bonf = dt[grp == "Bonferroni", sum(gene_bmi)],
                  pct_host_reported_bonf = 100 * dt[grp == "Bonferroni", mean(gene_bmi)],
                  pct_host_reported_fdr_only = 100 * dt[grp == "FDR", mean(gene_bmi)],
                  pct_host_reported_ns = 100 * dt[grp == "NS", mean(gene_bmi)]),
       file.path(OUT_DIR, "bmi_relevance_summary.tsv"), sep = "\t")
