library(data.table)

WKDIR     <- "<PROJECT_DIR>"
BASE_DIR  <- file.path(WKDIR, "01ENModel/04_verify_assoc")
RES_DIR   <- file.path(BASE_DIR, "results")
ASSOC_DIR <- file.path(RES_DIR, "assoc")
dir.create(ASSOC_DIR, recursive = TRUE, showWarnings = FALSE)

PHENOS_LM  <- c("gpath", "amyloid", "amylsqrt", "tangles", "cts_mmse30_lv",
                "braaksc", "ceradsc", "cogdx", "dcfdx_lv")
PHENOS_GLM <- "ad_nia_aa"
PHENOS_ALL <- c(PHENOS_LM, PHENOS_GLM)
STUDIES    <- c("MAP", "ROS")
HMC_TYPES  <- c("predicted", "observed")
COVS       <- c("msex", "educ", "age_death", "pmi")

# Select phenotype for this array task (1 = gpath, ..., 10 = ad_nia_aa)
PHE_IDX <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))
stopifnot(!is.na(PHE_IDX), PHE_IDX >= 1L, PHE_IDX <= length(PHENOS_ALL))
PHENO <- PHENOS_ALL[PHE_IDX]
cat(sprintf("=== 03_associate: array task %d — phenotype: %s ===\n", PHE_IDX, PHENO))

# ── 1. Load predicted 5hmC matrix (combine per-chromosome rds files) ──────────────
pred_files <- sort(list.files(file.path(RES_DIR, "predict"),
                              pattern = "^chr[0-9]+\\.rds$", full.names = TRUE))
cat(sprintf("Loading %d predicted chr files...\n", length(pred_files)))
pred_mat <- do.call(cbind, lapply(pred_files, readRDS))
cat(sprintf("pred_mat: %d samples x %d peaks\n", nrow(pred_mat), ncol(pred_mat)))

# ── 2. Load observed 5hmC residuals and subset to selected peaks ──────────────────
paths    <- readRDS(file.path(RES_DIR, "paths.rds"))
obs_full <- readRDS(paths$pheno_residuals)
cat(sprintf("obs_full: %d samples x %d peaks\n", nrow(obs_full), ncol(obs_full)))

peak_ids <- colnames(pred_mat)
obs_mat  <- obs_full[, intersect(peak_ids, colnames(obs_full)), drop = FALSE]
rm(obs_full); gc()
cat(sprintf("obs_mat: %d peaks retained\n", ncol(obs_mat)))

# ── 3. Build phenotype + covariate table ──────────────────────────────────────────
clin <- fread(
  "<ROSMAP_DATA_DIR>/ROSMAP_871_clinical_pathological_vars.txt")
clin[, age_death := as.numeric(sub("90\\+", "90", as.character(age_death)))]

idmap <- fread(
  "<ROSMAP_DATA_DIR>/end_sample_871_ID_info.txt")
# columns: HydroID, Projid, Study, SpecimenID

ad_niaa <- fread(
  file.path(WKDIR, "data/ROSMAP/ROSMAP_ad_nia_aa_tangsqrt_837.txt"))
# Only 837 of 871 individuals; merge will drop 34 samples for ad_nia_aa

pheno_dt <- merge(
  idmap[, .(Projid, Study, SpecimenID)],
  clin[, .(projid, gpath, amyloid, amylsqrt, tangles, cts_mmse30_lv,
           braaksc, ceradsc, cogdx, dcfdx_lv, msex, educ, age_death, pmi)],
  by.x = "Projid", by.y = "projid", all.x = TRUE)
pheno_dt <- merge(pheno_dt,
                  ad_niaa[, .(projid, ad_nia_aa)],
                  by.x = "Projid", by.y = "projid", all.x = TRUE)
setkey(pheno_dt, SpecimenID)
cat(sprintf("pheno_dt: %d samples\n", nrow(pheno_dt)))

# ── FWL-based vectorized linear association ───────────────────────────────────────
# Uses Frisch-Waugh-Lovell to avoid per-peak lm() calls.
# For fixed covariate set Z within a phenotype-study, computes:
#   beta[j] = (ex_j' ey) / (ex_j' ex_j)   where ex = M_Z hmc, ey = M_Z pheno
#   se[j]   = sqrt(RSS[j] / df / (ex_j' ex_j))
#   RSS[j]  = ey'ey - beta[j]^2 * (ex_j' ex_j)    [FWL identity]
# df = n - rank([Z, hmc]) = n - 6 (intercept + 4 covariates + hmc)
run_lm_fwl <- function(y, hmc_mat, covs_mat) {
  n <- length(y)
  Z <- cbind(1, covs_mat)
  # Residualize phenotype and all peaks jointly onto Z
  ey     <- lm.fit(Z, y)$residuals               # (n,)
  ex_mat <- lm.fit(Z, hmc_mat)$residuals          # (n, p)
  ey_sq  <- sum(ey^2)
  ex_sq  <- colSums(ex_mat^2)                     # (p,)
  ey_ex  <- drop(crossprod(ex_mat, ey))           # (p,)
  beta   <- ey_ex / ex_sq
  RSS    <- ey_sq - beta^2 * ex_sq                # FWL identity
  df_res <- n - ncol(Z) - 1L                      # n - 5 (covs+intercept) - 1 (hmc)
  se     <- sqrt(pmax(RSS, 0) / df_res / ex_sq)
  tstat  <- beta / se
  pval   <- 2 * pt(-abs(tstat), df = df_res)
  data.table(peak_id = colnames(hmc_mat),
             beta = beta, se = se, stat = tstat, pval = pval)
}

# Per-peak logistic regression for binary phenotype (only ad_nia_aa)
run_glm_loop <- function(y, hmc_mat, covs_mat) {
  n_peaks <- ncol(hmc_mat)
  out <- vector("list", n_peaks)
  for (j in seq_len(n_peaks)) {
    df_j <- as.data.frame(cbind(y = y, hmc = hmc_mat[, j], covs_mat))
    fit  <- tryCatch(
      glm(y ~ ., data = df_j, family = binomial()),
      error = function(e) NULL, warning = function(w) NULL)
    if (is.null(fit)) {
      out[[j]] <- list(beta = NA_real_, se = NA_real_, stat = NA_real_, pval = NA_real_)
    } else {
      cs <- tryCatch(coef(summary(fit)), error = function(e) NULL)
      if (!is.null(cs) && "hmc" %in% rownames(cs)) {
        r <- cs["hmc", ]
        out[[j]] <- list(beta = r[1], se = r[2], stat = r[3], pval = r[4])
      } else {
        out[[j]] <- list(beta = NA_real_, se = NA_real_, stat = NA_real_, pval = NA_real_)
      }
    }
  }
  rbindlist(lapply(seq_len(n_peaks), function(j)
    data.table(peak_id = colnames(hmc_mat)[j],
               beta  = out[[j]]$beta,  se   = out[[j]]$se,
               stat  = out[[j]]$stat,  pval = out[[j]]$pval)))
}

# ── 4. Association loop ───────────────────────────────────────────────────────────
is_binary <- PHENO %in% PHENOS_GLM
for (hmc_type in HMC_TYPES) {
  hmc_mat_full <- if (hmc_type == "predicted") pred_mat else obs_mat
  out_file     <- file.path(ASSOC_DIR, sprintf("%s_%s.tsv", hmc_type, PHENO))
  if (file.exists(out_file)) {
    cat(sprintf("%s / %s: already done\n", hmc_type, PHENO)); next
  }
  cat(sprintf("%s / %s (%s)\n", hmc_type, PHENO,
              if (is_binary) "logistic" else "linear"))

  study_results <- vector("list", length(STUDIES))
  for (si in seq_along(STUDIES)) {
    study <- STUDIES[si]
    # Samples in this study with non-NA phenotype
    cand    <- pheno_dt[Study == study & !is.na(get(PHENO)), SpecimenID]
    samp_ok <- intersect(cand, rownames(hmc_mat_full))
    cat(sprintf("  %s: %d samples with non-NA %s\n", study, length(samp_ok), PHENO))
    if (length(samp_ok) < 20L) next

    # Align phenotype and covariate data to sample order
    pd_ok    <- pheno_dt[samp_ok]     # keyed lookup preserves samp_ok order
    y        <- pd_ok[[PHENO]]
    covs_mat <- as.matrix(pd_ok[, ..COVS])

    # Require complete covariate rows
    cov_ok   <- complete.cases(covs_mat) & is.finite(y)
    if (sum(cov_ok) < 20L) next
    y        <- y[cov_ok]
    covs_mat <- covs_mat[cov_ok, , drop = FALSE]
    hmc_sub  <- hmc_mat_full[samp_ok[cov_ok], , drop = FALSE]

    # Impute residual NAs in hmc_sub to column mean (rare; guards obs_mat edge cases)
    col_means_hmc <- colMeans(hmc_sub, na.rm = TRUE)
    for (jj in which(colSums(is.na(hmc_sub)) > 0L))
      hmc_sub[is.na(hmc_sub[, jj]), jj] <- col_means_hmc[jj]

    res <- if (!is_binary) {
      run_lm_fwl(y, hmc_sub, covs_mat)
    } else {
      run_glm_loop(y, hmc_sub, covs_mat)
    }
    res[, study := study]
    study_results[[si]] <- res
  }

  out_dt <- rbindlist(Filter(Negate(is.null), study_results))
  fwrite(out_dt, out_file, sep = "\t")
  cat(sprintf("  Saved %d rows to %s\n", nrow(out_dt), basename(out_file)))
}
cat("Done.\n")
