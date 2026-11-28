# Compare OTTERS imputation R2 to the 02b elastic-net models on the trained (heritable)
# peak set: R2 concordance per model/panel, plus SNP-level weight concordance vs EN.
#   Rscript 02_concordance.R
suppressMessages(library(data.table))
base  <- "<PROJECT_DIR>"
bench <- file.path(base, "04SummStats/04_benchmark/results")
en    <- fread(file.path(base, "01ENModel/02b_EN_ROSMAP/results/summary/all_peaks_cv_r2.tsv"))

imp <- rbindlist(lapply(list.files(bench, "^impute_r2_.*\\.tsv$", full.names = TRUE), fread))
m   <- merge(imp, en[, .(peak_id, mean_cv_R2)], by = "peak_id")

# R2 concordance: per panel/model Spearman of OTTERS impute_r2 vs 02b CV-R2, and how many
# of the heritable peaks OTTERS also predicts (impute_r2 >= 0.10).
agg <- m[, .(spearman_vs_cvR2 = suppressWarnings(cor(impute_r2, mean_cv_R2, method = "spearman", use = "complete.obs")),
             median_impute_r2 = median(impute_r2, na.rm = TRUE),
             ott_pass = sum(impute_r2 >= 0.10, na.rm = TRUE),
             n_peaks  = uniqueN(peak_id)),
        by = .(panel, model)]
fwrite(agg, file.path(bench, "concordance_r2.tsv"), sep = "\t"); print(agg)

# Best-model-per-peak summary (max impute_r2 across the 5 models), per panel.
best <- m[, .SD[which.max(impute_r2)], by = .(panel, peak_id)]
fwrite(best[, .(panel, peak_id, best_model = model, impute_r2, mean_cv_R2)],
       file.path(bench, "concordance_best_per_peak.tsv"), sep = "\t")

# SNP-level weight concordance vs EN (ROSMAP-panel P0.05 vs EN nonzero SNPs), sampled.
mdir <- file.path(base, "01ENModel/02b_EN_ROSMAP/results/models")
wdir <- file.path(base, "04SummStats/03_train_otters/results/rosmap")
peaks <- unique(best[panel == "rosmap"]$peak_id)
jac <- list()
for (pk in peaks) {
  enf <- file.path(mdir, sprintf("%s_elastic_net_model.tsv", pk))
  chr <- en[peak_id == pk]$chr_num
  wf  <- file.path(wdir, sprintf("chr%s", chr), "P0.05.txt")
  if (!file.exists(enf) || !file.exists(wf)) next
  e <- fread(enf); e <- e[model_component == "snp" & coefficient != 0]
  w <- fread(wf); w <- w[TargetID == pk & ES != 0]
  if (!nrow(e) || !nrow(w)) next
  es <- sub("_.*", "", e$feature)                         # "CHR:POS" from EN feature
  ws <- paste0(w$CHROM, ":", w$POS)
  inter <- length(intersect(es, ws)); uni <- length(union(es, ws))
  jac[[length(jac) + 1L]] <- data.table(peak_id = pk, en_snps = length(es), ott_snps = length(ws),
                                         shared = inter, jaccard = ifelse(uni > 0, inter / uni, NA))
}
jt <- rbindlist(jac)
if (nrow(jt)) {
  fwrite(jt, file.path(bench, "weight_concordance_rosmap_P0.05.tsv"), sep = "\t")
  cat(sprintf("weight concordance (rosmap P0.05): peaks=%d median Jaccard=%.3f\n",
              nrow(jt), median(jt$jaccard, na.rm = TRUE)))
}
