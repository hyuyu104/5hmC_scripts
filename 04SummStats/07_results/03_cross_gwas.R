# Cross-GWAS comparison of 5hmC-wide association results (per panel).
#   Rscript 03_cross_gwas.R
# Outputs (results/):
#   cross_gwas_summary.tsv   per GWAS x panel: n peaks, lambda_GC, FDR/Bonferroni counts
#   cross_gwas_peaks_<panel>.tsv  wide p_omni per peak (union of FDR<0.05 in any GWAS),
#                                 with n_gwas_fdr05 replication count
#   cross_gwas_logp_cor_<panel>.tsv  Spearman correlation of -log10 p_omni between GWAS
suppressMessages(library(data.table))
root <- "<PROJECT_DIR>/04SummStats/07_results/results"
all  <- fread(file.path(root, "all_twas_results.tsv"))

summ <- all[is.finite(p_omni), .(
  n_peaks   = .N,
  lambda_gc = median(qchisq(1 - p_omni, 1)) / qchisq(0.5, 1),
  n_fdr05   = sum(fdr < 0.05), n_bonf05 = sum(bonferroni < 0.05)), by = .(gwas, panel)]
setorder(summ, panel, gwas)
fwrite(summ, file.path(root, "cross_gwas_summary.tsv"), sep = "\t"); print(summ)

for (pn in unique(all$panel)) {
  d <- all[panel == pn]
  hits <- unique(d[fdr < 0.05]$peak_id)
  w <- dcast(d[peak_id %in% hits], peak_id + chr_num + peak_start + peak_end ~ gwas,
             value.var = "p_omni")
  nfdr <- d[peak_id %in% hits, .(n_gwas_fdr05 = sum(fdr < 0.05, na.rm = TRUE),
                                 min_p = min(p_omni, na.rm = TRUE)), by = peak_id]
  w <- merge(w, nfdr, by = "peak_id")
  setorder(w, chr_num, peak_start)
  fwrite(w, file.path(root, sprintf("cross_gwas_peaks_%s.tsv", pn)), sep = "\t")

  lp <- dcast(d, peak_id ~ gwas, value.var = "p_omni")
  m  <- -log10(as.matrix(lp[, -1]))
  cm <- cor(m, method = "spearman", use = "pairwise.complete.obs")
  fwrite(data.table(gwas = rownames(cm), round(cm, 3)),
         file.path(root, sprintf("cross_gwas_logp_cor_%s.tsv", pn)), sep = "\t")
  cat(sprintf("[%s] union FDR<0.05 peaks=%d; replicated in >=2 GWAS=%d\n",
              pn, nrow(w), sum(w$n_gwas_fdr05 >= 2)))
}
