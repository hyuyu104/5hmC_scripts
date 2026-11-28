# Direction consistency of the 5hmC-wide association across GWAS (and across methods).
#   Rscript 04_direction.R [panel=rosmap]
# ACAT-O p_omni is unsigned, so the sign comes from the per-method OTTERS FUSION_Z
# (+ = higher genetically predicted 5hmC -> higher AD risk; weights are shared across GWAS
# and OTTERS aligns each GWAS to the weight alleles, so signs are comparable across GWAS).
# Peaks: union of FDR<0.05 in any GWAS (cross_gwas_peaks_<panel>.tsv from 03_cross_gwas.R).
# Per peak x GWAS: z_lead = Z of the min-p method; method_agree = fraction of methods with
# the same sign as z_lead. Per peak: sign agreement across GWAS (all, and nominal p_omni<0.05).
# Outputs (results/): direction_long_<panel>.tsv, direction_peaks_<panel>.tsv,
#                     direction_pairwise_<panel>.tsv
suppressMessages(library(data.table))
PANEL <- commandArgs(trailingOnly = TRUE)[1]; if (is.na(PANEL)) PANEL <- "rosmap"
base <- "<PROJECT_DIR>/04SummStats"
res  <- file.path(base, "07_results/results")
tw   <- file.path(base, "06_twas/results")

peaks <- fread(file.path(res, sprintf("cross_gwas_peaks_%s.tsv", PANEL)))
omni  <- fread(file.path(res, "all_twas_results.tsv"))[panel == PANEL & peak_id %in% peaks$peak_id,
                                                        .(peak_id, gwas, p_omni, fdr)]
gwas_list <- sort(unique(omni$gwas))

z <- rbindlist(lapply(gwas_list, function(g) {
  fs <- list.files(file.path(tw, g, PANEL), "\\.txt$", recursive = TRUE, full.names = TRUE)
  rbindlist(lapply(fs, function(f) {
    d <- fread(f)[TargetID %in% peaks$peak_id, .(peak_id = TargetID, z = FUSION_Z, p = FUSION_PVAL)]
    d[, `:=`(gwas = g, model = sub("\\.txt$", "", basename(f)))]
  }))
}))
z <- z[is.finite(z)]

long <- z[, {
  i <- which.min(p)
  .(z_lead = z[i], lead_model = model[i], p_lead = p[i], n_models = .N,
    method_agree = mean(sign(z) == sign(z[i])))
}, by = .(peak_id, gwas)]
long <- merge(long, omni, by = c("peak_id", "gwas"), all.x = TRUE)
long[, sig := fcase(fdr < 0.05, "fdr", p_omni < 0.05, "nominal", default = "ns")]
setorder(long, peak_id, gwas)
fwrite(long, file.path(res, sprintf("direction_long_%s.tsv", PANEL)), sep = "\t")

# Per peak: reference sign = GWAS with the smallest p_omni.
per <- long[, {
  ref <- sign(z_lead[which.min(p_omni)])
  nom <- p_omni < 0.05
  .(ref_gwas = gwas[which.min(p_omni)], ref_sign = ref,
    n_gwas = .N, n_same = sum(sign(z_lead) == ref),
    n_nominal = sum(nom), n_nominal_same = sum(sign(z_lead[nom]) == ref),
    n_fdr = sum(fdr < 0.05), n_fdr_same = sum(sign(z_lead[fdr < 0.05]) == ref),
    min_method_agree = round(min(method_agree), 2))
}, by = peak_id]
per[, consistent_all := n_same == n_gwas]
per[, consistent_nominal := n_nominal_same == n_nominal]
zw <- dcast(long, peak_id ~ gwas, value.var = "z_lead")
setnames(zw, gwas_list, paste0("z_", gwas_list))
per <- merge(peaks[, .(peak_id, chr_num, peak_start, n_gwas_fdr05, min_p)], per, by = "peak_id")
per <- merge(per, zw, by = "peak_id")
setorder(per, chr_num, peak_start)
fwrite(per, file.path(res, sprintf("direction_peaks_%s.tsv", PANEL)), sep = "\t")

# Pairwise sign concordance between GWAS over the peaks (all; and both nominal).
pw <- rbindlist(combn(gwas_list, 2, simplify = FALSE, FUN = function(gp) {
  a <- long[gwas == gp[1]]; b <- long[gwas == gp[2]]
  m <- merge(a, b, by = "peak_id")
  mn <- m[p_omni.x < 0.05 & p_omni.y < 0.05]
  data.table(gwas1 = gp[1], gwas2 = gp[2], n = nrow(m),
             concord = mean(sign(m$z_lead.x) == sign(m$z_lead.y)),
             spearman_z = cor(m$z_lead.x, m$z_lead.y, method = "spearman"),
             n_both_nominal = nrow(mn),
             concord_both_nominal = if (nrow(mn)) mean(sign(mn$z_lead.x) == sign(mn$z_lead.y)) else NA_real_)
}))
fwrite(pw, file.path(res, sprintf("direction_pairwise_%s.tsv", PANEL)), sep = "\t")

cat(sprintf("[%s] peaks=%d | sign consistent across all %d GWAS: %d | across nominal GWAS: %d/%d | across FDR GWAS: %d\n",
            PANEL, nrow(per), length(gwas_list), sum(per$consistent_all),
            sum(per$consistent_nominal), nrow(per), sum(per$n_fdr_same == per$n_fdr)))
cat(sprintf("peak x GWAS lead-model method agreement: median %.2f; <0.6 in %d / %d\n",
            median(long$method_agree), sum(long$method_agree < 0.6), nrow(long)))
print(pw[, .(gwas1, gwas2, n, concord = round(concord, 2), rho = round(spearman_z, 2),
             n_both_nominal, concord_nom = round(concord_both_nominal, 2))])
