# Manhattan + QQ per GWAS x panel, and genomic-inflation (lambda_GC) of the TWAS chi-square.
# Integer-overflow-safe cumulative positions (cf. fix in commit 7d26e5c).
#   Rscript 02_plots.R
suppressMessages({ library(data.table); library(ggplot2) })
root <- "<PROJECT_DIR>/04SummStats/07_results"
all  <- fread(file.path(root, "results/all_twas_results.tsv"))

lam <- all[is.finite(p_omni),
           .(lambda_gc = median(qchisq(1 - p_omni, 1)) / qchisq(0.5, 1), n = .N),
           by = .(gwas, panel)]
fwrite(lam, file.path(root, "results/lambda_gc_summary.tsv"), sep = "\t"); print(lam)

for (gp in split(all, by = c("gwas","panel"), drop = TRUE)) {
  d <- gp[is.finite(p_omni)][order(chr_num, peak_start)]
  if (!nrow(d)) next
  g <- d$gwas[1]; p <- d$panel[1]
  d[, cumpos := as.double(seq_len(.N))]                       # double avoids int overflow
  man <- ggplot(d, aes(cumpos, -log10(p_omni), colour = factor(chr_num %% 2))) +
    geom_point(size = .6) + scale_colour_manual(values = c("grey30","steelblue")) +
    geom_hline(yintercept = -log10(0.05 / nrow(d)), linetype = 2, colour = "red") +
    theme_minimal() + guides(colour = "none") +
    labs(title = sprintf("%s / %s", g, p), x = "peak (genome order)", y = expression(-log[10](p[omni])))
  ggsave(file.path(root, "results", sprintf("manhattan_%s_%s.png", g, p)), man, width = 10, height = 4, dpi = 150)

  obs <- -log10(sort(d$p_omni)); ex <- -log10(ppoints(length(obs)))
  qq <- ggplot(data.table(ex, obs), aes(ex, obs)) + geom_point(size = .6) +
    geom_abline(slope = 1, intercept = 0, colour = "red") + theme_minimal() +
    labs(title = sprintf("%s / %s (lambda=%.2f)", g, p, lam[gwas == g & panel == p]$lambda_gc),
         x = "expected -log10 p", y = "observed -log10 p")
  ggsave(file.path(root, "results", sprintf("qq_%s_%s.png", g, p)), qq, width = 5, height = 5, dpi = 150)
}
cat("plots + lambda_gc_summary.tsv written\n")
