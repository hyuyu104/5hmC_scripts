# Combine per-chr diagnostics with the 5WAS and ADSP AD results.
# Outputs (results/):
#   diag_all.tsv            one row per peak x model (SNP counts, Z's, GReX r vs EN)
#   snp_overlap_summary.tsv per-model median/IQR SNP counts across all peaks
#   sig_peaks_direction.tsv FDR<0.05 5WAS peaks: every Z/direction side by side
#   sig_peaks_snps.tsv      FDR<0.05 5WAS peaks: SNP counts per model
#   concordance.tsv         sign concordance / Spearman between Z sources over peak sets
suppressMessages(library(data.table))
base <- "<PROJECT_DIR>"
out  <- file.path(base, "05Supplementary/02_ad_direction/results")

d <- rbindlist(lapply(list.files(file.path(out, "chr"), "^diag_chr.*\\.tsv$", full.names = TRUE), fread))
fwrite(d, file.path(out, "diag_all.tsv"), sep = "\t")

## Z sources per peak
z <- dcast(d, TargetID ~ model, value.var = "Z_recomp")
setnames(z, setdiff(names(z), "TargetID"), paste0("Zss_", setdiff(names(z), "TargetID")))
zo <- dcast(d[model %in% c("P0.001", "P0.05", "lassosum", "SDPR", "PRScs")],
            TargetID ~ model, value.var = "Z_otters")
setnames(zo, setdiff(names(zo), "TargetID"), paste0("Zotters_", setdiff(names(zo), "TargetID")))
tw <- fread(file.path(base, "04SummStats/07_results/results/all_twas_results.tsv"))
tw <- tw[gwas == "Bellenguez2022" & panel == "rosmap", .(TargetID = peak_id, p_omni, fdr)]
adsp <- fread(file.path(base, "02ADSP/03_assoc_one_step/results/assoc_AD.tsv"))[,
          .(TargetID = peak_id, Z_adsp = z_meta, p_adsp = p_meta)]
meta <- fread(file.path(base, "02ADSP/05_meta_analysis/results/assoc_meta.tsv"))[,
          .(TargetID = peak_id, Z_meta_obsROSMAP_predADSP = z_meta)]
ann  <- fread(file.path(base, "data/ROSMAP/hmc_gene_annotation.txt"))
ann  <- ann[, .(TargetID = peak_id, gene = gene_name)]
Z <- Reduce(function(a, b) merge(a, b, by = "TargetID", all.x = TRUE),
            list(z, zo, tw, adsp, meta, unique(ann, by = "TargetID")))

## validation: our recomputed Z vs OTTERS FUSION_Z
val <- d[!is.na(Z_otters) & !is.na(Z_recomp),
         .(n = .N, pearson = cor(Z_recomp, Z_otters), sign_agree = mean(sign(Z_recomp) == sign(Z_otters))), by = model]
cat("Recomputed vs OTTERS FUSION_Z:\n"); print(val)

## SNP overlap summary across peaks
q <- function(x) sprintf("%g [%g-%g]", median(x, na.rm = TRUE), quantile(x, .25, na.rm = TRUE), quantile(x, .75, na.rm = TRUE))
ov <- d[, .(n_peaks = .N, n_weights = q(n_weights), n_in_gwas = q(n_in_gwas),
            n_twas_otters = q(n_twas_otters), n_shared_EN = q(n_shared_EN),
            n_in_adsp = q(n_in_adsp), pct_in_adsp = q(100 * n_in_adsp / n_weights),
            pct_in_gwas = q(100 * n_in_gwas / n_weights),
            r_grex_EN = q(r_grex_EN)), by = model]
fwrite(ov, file.path(out, "snp_overlap_summary.tsv"), sep = "\t")
cat("\nSNP overlap (median [IQR]) across peaks:\n"); print(ov)

## FDR-significant 5WAS peaks
sig <- Z[fdr < 0.05][order(p_omni)]
fwrite(sig, file.path(out, "sig_peaks_direction.tsv"), sep = "\t")
snp <- dcast(d[TargetID %in% sig$TargetID], TargetID ~ model,
             value.var = c("n_weights", "n_in_gwas", "n_shared_EN", "r_grex_EN"))
snp <- merge(snp, d[model == "EN", .(TargetID, EN_n_in_adsp = n_in_adsp)], by = "TargetID")
fwrite(snp[match(sig$TargetID, TargetID)], file.path(out, "sig_peaks_snps.tsv"), sep = "\t")

## concordance between Z sources
conc <- function(a, b, set, lab) {
  x <- Z[set, get(a)]; y <- Z[set, get(b)]; k <- is.finite(x) & is.finite(y)
  data.table(peak_set = lab, a = a, b = b, n = sum(k),
             sign_agree = mean(sign(x[k]) == sign(y[k])),
             spearman = cor(x[k], y[k], method = "spearman"))
}
sets <- list(all = rep(TRUE, nrow(Z)), `5WAS p<0.05` = (Z$p_omni < 0.05) %in% TRUE,
             `5WAS FDR<0.05` = (Z$fdr < 0.05) %in% TRUE)
pairs <- list(c("Zotters_PRScs", "Zss_EN"),          # same GWAS, different model
              c("Zss_EN", "Z_adsp"),                  # same model, different cohort
              c("Zotters_PRScs", "Z_adsp"),
              c("Zss_EN", "Zss_EN_adsp"),             # EN full vs EN on ADSP-available SNPs
              c("Zotters_PRScs", "Z_meta_obsROSMAP_predADSP"))
cc <- rbindlist(lapply(names(sets), function(s)
  rbindlist(lapply(pairs, function(p) conc(p[1], p[2], sets[[s]], s)))))
fwrite(cc, file.path(out, "concordance.tsv"), sep = "\t")
cat("\nConcordance:\n"); print(cc)
cat("\nFDR peaks:\n")
print(sig[, .(TargetID, gene, Zotters_PRScs, Zss_PRScs, Zss_EN, Zss_EN_adsp, Z_adsp, Z_meta_obsROSMAP_predADSP)])

## power expectation: under a shared true effect, E[Z_adsp] = k * Z_gwas with
## k = sqrt(Neff_ADSP / Neff_GWAS). Neff_ADSP = sum_study 4 n p(1-p) from the AD sample
## (results/apoe_check_per_study.tsv, 03_apoe_check.R); Neff_Bellenguez = 4/(1/85934 + 1/401577)
## (clinical+proxy cases; proxy cases dilute effects, so true k is somewhat larger).
ps <- fread(file.path(out, "apoe_check_per_study.tsv"))[x == "APOE_e4"]
k  <- sqrt(sum(4 * ps$n * ps$case_frac * (1 - ps$case_frac)) / (4 / (1 / 85934 + 1 / 401577)))
pw <- rbindlist(lapply(names(sets), function(s) {
  x <- Z[sets[[s]], Zss_EN]; y <- Z[sets[[s]], Z_adsp]; ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  data.table(peak_set = s, n = length(x), k_expected = k,
             slope_obs = unname(coef(lm(y ~ 0 + x))[1]),
             slope_se  = summary(lm(y ~ 0 + x))$coefficients[1, 2],
             sign_agree_obs = mean(sign(x) == sign(y)),
             sign_agree_expected = mean(pnorm(k * abs(x))))
}))
fwrite(pw, file.path(out, "power_expectation.tsv"), sep = "\t")
cat("\nPower expectation (EN summary-stat Z vs ADSP Z):\n"); print(pw)
