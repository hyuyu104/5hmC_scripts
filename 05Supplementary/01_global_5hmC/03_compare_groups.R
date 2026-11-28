library(data.table)
WKDIR <- "<PROJECT_DIR>"
BASE  <- file.path(WKDIR, "05Supplementary/01_global_5hmC")
RES   <- file.path(BASE, "results")
source(file.path(BASE, "lib_global.R"))

ros  <- as.data.frame(fread(file.path(RES, "rosmap_global.tsv")))
adsp <- as.data.frame(fread(file.path(RES, "adsp_global.tsv")))

# Run every metric x peakset x {unadjusted, adjusted} for one test.
#   metric_spec: data.frame(peakset, metric, col)
run_test <- function(df, test_id, data_lbl, pheno, strata, covs, metric_spec) {
  df[[pheno]] <- as.numeric(df[[pheno]])
  out <- list()
  for (i in seq_len(nrow(metric_spec))) {
    for (model in c("unadjusted", "adjusted")) {
      cv <- if (model == "adjusted") covs else character(0)
      r  <- fit_strata_meta(df, metric_spec$col[i], pheno, strata, cv, n_min = 10L)
      out[[length(out) + 1L]] <- cbind(
        data.frame(test_id = test_id, data = data_lbl, phenotype = pheno,
                   peakset = metric_spec$peakset[i], metric = metric_spec$metric[i],
                   model = model),
        r)
    }
  }
  rbindlist(out)
}

three <- function(prefix, peakset)
  data.frame(peakset = peakset, metric = c("meanz", "mean", "median"),
             col = paste0(prefix, c("_meanz", "_mean", "_median")))

res <- rbindlist(list(
  run_test(ros, "1_rosmap_obs", "ROSMAP", "ad_nia_aa", "study",
           c("msex", "educ", "age_death", "pmi"),
           rbind(three("obs_full", "full"), three("obs_modeled", "modeled"))),
  run_test(ros, "2_rosmap_pred", "ROSMAP", "ad_nia_aa", "study",
           c("msex", "educ", "age_death", "pmi"),
           three("pred", "modeled")),
  run_test(adsp, "3a_adsp_AD", "ADSP", "AD", "Cohort",
           c("Age", "Sex"),
           data.frame(peakset = "modeled", metric = c("meanz", "mean", "median"),
                      col = c("pred_meanz_cohort", "pred_mean", "pred_median"))),
  run_test(adsp, "3b_adsp_pTau", "ADSP", "pTau_bin", "Study",
           c("age", "sex", "edu"),
           data.frame(peakset = "modeled", metric = c("meanz", "mean", "median"),
                      col = c("pred_meanz_study", "pred_mean", "pred_median")))
))
fwrite(res, file.path(RES, "comparison_results.tsv"), sep = "\t")
cat(sprintf("Wrote comparison_results.tsv: %d rows\n", nrow(res)))
print(res[, .(test_id, peakset, metric, model, beta_meta = round(beta_meta, 4),
              p_meta = signif(p_meta, 3), n_strata, n_total)])
