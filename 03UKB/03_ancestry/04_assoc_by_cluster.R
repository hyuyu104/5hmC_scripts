library(data.table)

# Q1: Do 5hmC <-> factor (BMI, age) association patterns replicate across ancestry
# clusters? For each cluster x factor x peak, fit a pooled linear model
#   factor ~ pred_hmc + sex + educ + PC1..PC10 + centre   (+ age when factor != age)
# then compare the per-peak effect-size vectors between European (discovery) and
# each other cluster (Pearson/Spearman correlation, sign concordance, replication).

WKDIR   <- "<PROJECT_DIR>"
OUT_DIR <- file.path(WKDIR, "03UKB/03_ancestry/results")
COV_F   <- file.path(OUT_DIR, "ancestry_covariates.txt")
PRED_F  <- file.path(OUT_DIR, "predicted_5hmc_anc.rds")

MIN_N     <- 200L                       # min cluster N to fit a peak
FACTORS   <- c("bmi", "age")
CLUSTERS  <- c("European", "SouthAsian", "African", "EastAsian")
DISCOVERY <- "European"
pc_names  <- paste0("PC", 1:10)

out_assoc <- file.path(OUT_DIR, "assoc_by_cluster.tsv")
out_conc  <- file.path(OUT_DIR, "cluster_concordance.tsv")
if (file.exists(out_assoc) && file.exists(out_conc)) {
  cat("Outputs already exist — skipping.\n")
  quit(status = 0)
}

cat("=== 04_assoc_by_cluster: per-cluster factor associations ===\n")

# ── 1. Load predictions + covariates ──────────────────────────────────────────
pred_obj <- readRDS(PRED_F)
pred_mat <- pred_obj$pred                 # peaks x eid
peak_ids <- rownames(pred_mat)
samp_ids <- colnames(pred_mat)
cat(sprintf("Predictions: %d peaks x %d samples\n", length(peak_ids), length(samp_ids)))

cov <- fread(COV_F)
cov[, eid := as.character(eid)]
cov <- cov[eid %in% samp_ids]
setkey(cov, eid)
cat(sprintf("Covariate rows with predictions: %d\n", nrow(cov)))
cat("Per-cluster N (in analysis sample):\n")
print(cov[, .N, by = anc_group][order(-N)])

# Align covariate rows to prediction columns once
col_idx <- match(cov$eid, samp_ids)       # cov row -> pred column
stopifnot(all(!is.na(col_idx)))

# ── 2. Per-cluster, per-factor, per-peak regression ───────────────────────────
fit_cluster_factor <- function(cl, fac) {
  sub_cov <- cov[anc_group == cl]
  if (nrow(sub_cov) < MIN_N) {
    cat(sprintf("  %s / %s: N=%d < %d — skipped\n", cl, fac, nrow(sub_cov), MIN_N))
    return(NULL)
  }
  # RHS covariates: sex, educ, PCs, centre, plus age unless age IS the factor
  base_cov <- c("sex", "educ", pc_names)
  if (fac != "age") base_cov <- c(base_cov, "age")
  rhs <- c("pred_hmc", base_cov, "factor(centre)")
  form <- as.formula(paste(fac, "~", paste(rhs, collapse = " + ")))

  cl_col <- col_idx[cov$anc_group == cl]  # pred columns for this cluster
  df0    <- as.data.frame(sub_cov)

  res <- vector("list", length(peak_ids))
  for (i in seq_along(peak_ids)) {
    pid <- peak_ids[i]
    ph  <- pred_mat[pid, cl_col]
    if (all(is.na(ph)) || sd(ph, na.rm = TRUE) < 1e-12) next
    df           <- df0
    df$pred_hmc  <- ph
    keep <- !is.na(df[[fac]]) & !is.na(df$pred_hmc) &
            complete.cases(df[, base_cov, drop = FALSE]) & !is.na(df$centre)
    if (sum(keep) < MIN_N) next
    d <- df[keep, , drop = FALSE]
    if (sd(d$pred_hmc) < 1e-12) next
    fit <- tryCatch(lm(form, data = d), error = function(e) NULL)
    if (is.null(fit)) next
    ct <- summary(fit)$coefficients
    if (!"pred_hmc" %in% rownames(ct)) next
    r <- ct["pred_hmc", ]
    res[[i]] <- data.table(peak_id = pid, anc_group = cl, factor = fac,
                           beta = r[1L], se = r[2L], t = r[3L], p = r[4L], n = nrow(d))
  }
  out <- rbindlist(res)
  cat(sprintf("  %s / %s: %d peaks fit (N=%d)\n", cl, fac, nrow(out), nrow(sub_cov)))
  out
}

assoc_list <- list()
for (fac in FACTORS) for (cl in CLUSTERS)
  assoc_list[[paste(cl, fac)]] <- fit_cluster_factor(cl, fac)
assoc_dt <- rbindlist(Filter(Negate(is.null), assoc_list))
fwrite(assoc_dt, out_assoc, sep = "\t")
cat(sprintf("Saved %s (%d rows)\n", basename(out_assoc), nrow(assoc_dt)))

# ── 3. Cross-cluster concordance vs discovery (European) ──────────────────────
conc_rows <- list()
for (fac in FACTORS) {
  disc <- assoc_dt[factor == fac & anc_group == DISCOVERY,
                   .(peak_id, beta_d = beta, p_d = p)]
  if (nrow(disc) == 0L) next
  for (cl in setdiff(CLUSTERS, DISCOVERY)) {
    rep <- assoc_dt[factor == fac & anc_group == cl, .(peak_id, beta_r = beta, p_r = p)]
    m   <- merge(disc, rep, by = "peak_id")
    if (nrow(m) < 3L) next
    sig_d <- m[p_d < 0.05]
    conc_rows[[paste(fac, cl)]] <- data.table(
      factor            = fac,
      discovery         = DISCOVERY,
      replication       = cl,
      n_peaks           = nrow(m),
      pearson_r         = cor(m$beta_d, m$beta_r, method = "pearson"),
      spearman_r        = cor(m$beta_d, m$beta_r, method = "spearman"),
      sign_concordance  = mean(sign(m$beta_d) == sign(m$beta_r)),
      n_disc_sig        = nrow(sig_d),
      # of European-significant peaks, fraction with same sign in replication cluster
      repl_same_sign    = if (nrow(sig_d) > 0L)
                            mean(sign(sig_d$beta_d) == sign(sig_d$beta_r)) else NA_real_,
      # of European-significant peaks, fraction also nominally sig + same sign
      repl_rate_p05     = if (nrow(sig_d) > 0L)
                            mean(sig_d$p_r < 0.05 & sign(sig_d$beta_d) == sign(sig_d$beta_r))
                          else NA_real_)
  }
}
conc_dt <- rbindlist(conc_rows)
fwrite(conc_dt, out_conc, sep = "\t")
cat(sprintf("Saved %s\n", basename(out_conc)))
cat("Concordance summary:\n"); print(conc_dt)
cat("Done.\n")
