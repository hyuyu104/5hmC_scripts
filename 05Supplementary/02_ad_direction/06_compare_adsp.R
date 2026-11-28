# Compare AD directions within ADSP: summary-stat TWAS on ADSP's own AD summary statistics
# (04_adsp_sumstats_chr.R; EN + 5 OTTERS models; ROSMAP or ADSP LD) vs the individual-level
# EN association -- primary: logistic, same cohorts as the SNP GWAS (05_indiv_logistic.R);
# secondary: the original 05_assoc.R LPM over all cohorts -- and vs the Bellenguez 5WAS.
# Run after 04 (all chr) and 05. Outputs (results/):
#   adsp_ss_twas_all.tsv         peak x model, both LD refs, wide with individual + Bellenguez Z
#   adsp_ss_concordance.tsv      sign agreement / Spearman, by comparison x LD x peak set
#   adsp_ss_sig_peaks.tsv        the 13 Bellenguez FDR<0.05 peaks, every Z side by side
#   adsp_ss_acat.tsv             ACAT-O omnibus over the 5 OTTERS models on ADSP summary stats
suppressMessages(library(data.table))
base <- "<PROJECT_DIR>"
out  <- file.path(base, "05Supplementary/02_ad_direction/results")
MODELS <- c("EN", "P0.001", "P0.05", "lassosum", "SDPR", "PRScs")

tw <- rbindlist(lapply(list.files(file.path(out, "adsp_ss"), "^twas_adsp_chr.*\\.tsv$", full.names = TRUE), fread))
ind <- merge(fread(file.path(out, "indiv_EN_AD_logistic.tsv"))[, .(TargetID, Z_ind_EN = Z_ind_logit)],
             fread(file.path(base, "02ADSP/03_assoc_one_step/results/assoc_AD.tsv"))[,
               .(TargetID = peak_id, Z_ind_05assoc = z_meta)], by = "TargetID", all = TRUE)
ind[, p_ind_EN := 2 * pnorm(-abs(Z_ind_EN))]
bel <- fread(file.path(out, "diag_all.tsv"))[model %in% MODELS, .(TargetID, model, Z_bellenguez = Z_recomp)]
omni <- fread(file.path(base, "04SummStats/07_results/results/all_twas_results.tsv"))[
          gwas == "Bellenguez2022" & panel == "rosmap", .(TargetID = peak_id, fdr_5WAS = fdr)]
ann <- fread(file.path(base, "data/ROSMAP/hmc_gene_annotation.txt"))[, .(TargetID = peak_id, gene = gene_name)]

d <- merge(tw, bel, by = c("TargetID", "model"), all.x = TRUE)
d <- merge(d, ind, by = "TargetID", all.x = TRUE)
d <- merge(d, omni, by = "TargetID", all.x = TRUE)
d <- merge(d, unique(ann, by = "TargetID"), by = "TargetID", all.x = TRUE)
fwrite(d, file.path(out, "adsp_ss_twas_all.tsv"), sep = "\t")

## sanity: EN on ADSP summary stats + ADSP LD should reproduce the individual-level EN Z
en <- d[model == "EN"]
cat(sprintf("EN ss(ADSP LD) vs individual EN: r = %.3f, sign agree = %.3f (n = %d)\n",
            cor(en$Z_ss_adspLD, en$Z_ind_EN, use = "complete.obs"),
            en[is.finite(Z_ss_adspLD) & is.finite(Z_ind_EN), mean(sign(Z_ss_adspLD) == sign(Z_ind_EN))],
            en[is.finite(Z_ss_adspLD) & is.finite(Z_ind_EN), .N]))

## concordance
ref_en <- en[, .(TargetID, EN_rosmapLD = Z_ss_rosmapLD, EN_adspLD = Z_ss_adspLD)]
d <- merge(d, ref_en, by = "TargetID")
sets <- list(all = function(x) rep(TRUE, nrow(x)),
             `individual EN p<0.05` = function(x) (x$p_ind_EN < 0.05) %in% TRUE,
             `5WAS FDR<0.05` = function(x) (x$fdr_5WAS < 0.05) %in% TRUE)
conc <- function(x, y) { k <- is.finite(x) & is.finite(y)
  list(n = sum(k), sign_agree = mean(sign(x[k]) == sign(y[k])),
       spearman = if (sum(k) > 2) cor(x[k], y[k], method = "spearman") else NA_real_) }
cc <- rbindlist(lapply(names(sets), function(s) rbindlist(lapply(MODELS, function(m) {
  x <- d[model == m]; x <- x[sets[[s]](x)]
  rbindlist(list(
    data.table(peak_set = s, model = m, comparison = "ss(ADSP) vs individual EN", LD = "ADSP",   as.data.table(conc(x$Z_ss_adspLD,   x$Z_ind_EN))),
    data.table(peak_set = s, model = m, comparison = "ss(ADSP) vs individual EN", LD = "ROSMAP", as.data.table(conc(x$Z_ss_rosmapLD, x$Z_ind_EN))),
    data.table(peak_set = s, model = m, comparison = "ss(ADSP) vs individual EN (05_assoc LPM)", LD = "ADSP", as.data.table(conc(x$Z_ss_adspLD, x$Z_ind_05assoc))),
    data.table(peak_set = s, model = m, comparison = "ss(ADSP) vs EN ss(ADSP)",   LD = "ADSP",   as.data.table(conc(x$Z_ss_adspLD,   x$EN_adspLD))),
    data.table(peak_set = s, model = m, comparison = "ss(ADSP) vs EN ss(ADSP)",   LD = "ROSMAP", as.data.table(conc(x$Z_ss_rosmapLD, x$EN_rosmapLD))),
    data.table(peak_set = s, model = m, comparison = "ss(ADSP) vs same model Bellenguez", LD = "ROSMAP", as.data.table(conc(x$Z_ss_rosmapLD, x$Z_bellenguez)))))
}))))
fwrite(cc, file.path(out, "adsp_ss_concordance.tsv"), sep = "\t")
cat("\nConcordance:\n"); print(cc, nrows = 200)

## the 13 Bellenguez FDR peaks
sig <- dcast(d[(fdr_5WAS < 0.05) %in% TRUE], TargetID + gene + Z_ind_EN + Z_ind_05assoc ~ model,
             value.var = c("Z_ss_adspLD", "Z_ss_rosmapLD", "Z_bellenguez"))
fwrite(sig, file.path(out, "adsp_ss_sig_peaks.tsv"), sep = "\t")
cat("\n5WAS FDR peaks (ADSP LD):\n")
print(d[(fdr_5WAS < 0.05) %in% TRUE, .(TargetID, gene, model, Z_bel = round(Z_bellenguez, 2),
        Z_ss_adsp = round(Z_ss_adspLD, 2), Z_ind_EN = round(Z_ind_EN, 2), Z_05assoc = round(Z_ind_05assoc, 2))][order(TargetID, model)], nrows = 200)

## ACAT-O over the 5 OTTERS models on ADSP summary stats (as in 04SummStats/06_twas)
acat <- function(p) { p <- p[is.finite(p)]; if (!length(p)) return(NA_real_)
  p <- pmin(pmax(p, 1e-300), 1 - 1e-16); 0.5 - atan(mean(tan((0.5 - p) * pi))) / pi }
om <- d[model != "EN", .(p_omni_adspLD = acat(2 * pnorm(-abs(Z_ss_adspLD))),
                         p_omni_rosmapLD = acat(2 * pnorm(-abs(Z_ss_rosmapLD)))), by = .(TargetID, gene)]
om[, `:=`(fdr_adspLD = p.adjust(p_omni_adspLD, "BH"), fdr_rosmapLD = p.adjust(p_omni_rosmapLD, "BH"))]
fwrite(om[order(p_omni_adspLD)], file.path(out, "adsp_ss_acat.tsv"), sep = "\t")
cat(sprintf("\nADSP-summstat 5WAS (ACAT-O, ADSP LD): %d FDR<0.05, min p = %.2e\n",
            om[fdr_adspLD < 0.05, .N], min(om$p_omni_adspLD, na.rm = TRUE)))
