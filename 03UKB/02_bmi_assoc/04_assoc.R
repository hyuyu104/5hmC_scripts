library(data.table)

WKDIR   <- "<PROJECT_DIR>"
OUT_DIR <- file.path(WKDIR, "03UKB/02_bmi_assoc/results")
COV_F   <- file.path(WKDIR, "03UKB/01_prepare_data/results/covariates.txt")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

MIN_N <- 50L

out_meta    <- file.path(OUT_DIR, "assoc_bmi.tsv")
out_per_ctr <- file.path(OUT_DIR, "assoc_bmi_per_centre.tsv")
if (file.exists(out_meta)) {
  cat("Output already exists — skipping.\n")
  quit(status = 0)
}

cat("=== 04_assoc: predicted 5hmC ~ BMI association in UKB ===\n")

# ── 1. Load predictions ───────────────────────────────────────────────────────
pred_obj <- readRDS(file.path(OUT_DIR, "predicted_5hmc.rds"))
pred_mat <- pred_obj$pred          # matrix[peak × eid]
peak_ids <- rownames(pred_mat)
samp_ids <- as.integer(colnames(pred_mat))
cat(sprintf("Predictions: %d peaks × %d samples\n", length(peak_ids), length(samp_ids)))

# ── 2. Load covariates + BMI ──────────────────────────────────────────────────
cat("Loading covariates...\n")
cov <- fread(COV_F)
# Keep only samples with predictions
cov <- cov[eid %in% samp_ids]
cat(sprintf("Covariate samples with predictions: %d\n", nrow(cov)))

pc_names  <- paste0("PC", 1:10)
cov_names <- c("sex", "age", "educ", pc_names)

# ── 3. IVW fixed-effect meta-analysis ────────────────────────────────────────
ivw_meta <- function(beta, se) {
  ok <- is.finite(beta) & is.finite(se) & se > 0
  if (sum(ok) == 0L)
    return(list(beta_meta = NA_real_, se_meta = NA_real_,
                z_meta = NA_real_, p_meta = NA_real_, n_studies = 0L))
  b <- beta[ok]; s <- se[ok]
  w  <- 1 / s^2
  bm <- sum(b * w) / sum(w)
  sm <- 1 / sqrt(sum(w))
  zm <- bm / sm
  pm <- 2 * pnorm(-abs(zm))
  list(beta_meta = bm, se_meta = sm, z_meta = zm, p_meta = pm, n_studies = sum(ok))
}

# ── 4. Association loop ───────────────────────────────────────────────────────
centres <- sort(unique(cov$centre))
cat(sprintf("Assessment centres: %d\n", length(centres)))

# Pre-align sample order to pred_mat columns
eid_to_col <- match(cov$eid, samp_ids)  # cov row → pred_mat column index
stopifnot(all(!is.na(eid_to_col)))

meta_list    <- vector("list", length(peak_ids))
perstud_list <- vector("list", length(peak_ids))

for (i in seq_along(peak_ids)) {
  pid      <- peak_ids[i]
  pred_vec <- pred_mat[pid, eid_to_col]   # aligned to cov rows
  if (all(is.na(pred_vec))) next

  df          <- as.data.frame(cov)
  df$pred_hmc <- pred_vec

  keep <- !is.na(df$pred_hmc) & !is.na(df$bmi) &
          complete.cases(df[, cov_names, drop = FALSE])
  df <- df[keep, , drop = FALSE]
  if (nrow(df) == 0L) next

  ctr_rows <- lapply(split(df, df$centre), function(s_df) {
    if (nrow(s_df) < MIN_N) return(NULL)
    if (sd(s_df$pred_hmc, na.rm = TRUE) < 1e-8) return(NULL)
    fit <- tryCatch(
      lm(bmi ~ pred_hmc + sex + age + educ +
           PC1 + PC2 + PC3 + PC4 + PC5 +
           PC6 + PC7 + PC8 + PC9 + PC10,
         data = s_df),
      error = function(e) NULL)
    if (is.null(fit)) return(NULL)
    ct <- summary(fit)$coefficients
    if (!"pred_hmc" %in% rownames(ct)) return(NULL)
    r <- ct["pred_hmc", ]
    data.table(
      peak_id = pid,
      centre  = s_df$centre[1L],
      beta    = r[1L], se = r[2L],
      t_stat  = r[3L], p_value = r[4L],
      n       = nrow(s_df))
  })
  ctr_dt <- rbindlist(Filter(Negate(is.null), ctr_rows))
  if (nrow(ctr_dt) > 0L) perstud_list[[i]] <- ctr_dt

  mv <- ivw_meta(ctr_dt$beta, ctr_dt$se)
  meta_list[[i]] <- data.table(
    peak_id   = pid,
    beta_meta = mv$beta_meta,
    se_meta   = mv$se_meta,
    z_meta    = mv$z_meta,
    p_meta    = mv$p_meta,
    n_studies = mv$n_studies,
    n_total   = if (nrow(ctr_dt) > 0L) sum(ctr_dt$n) else 0L)

  if (i %% 1000L == 0L)
    cat(sprintf("  Processed %d / %d peaks\n", i, length(peak_ids)))
}

meta_dt    <- rbindlist(Filter(Negate(is.null), meta_list))
perstud_dt <- rbindlist(Filter(Negate(is.null), perstud_list))

cat(sprintf("Peaks in meta output: %d | min p: %.2e\n",
            nrow(meta_dt),
            if (nrow(meta_dt) > 0L) min(meta_dt$p_meta, na.rm = TRUE) else NA_real_))

fwrite(meta_dt,    out_meta,    sep = "\t")
fwrite(perstud_dt, out_per_ctr, sep = "\t")
cat(sprintf("Saved %s\nSaved %s\n", basename(out_meta), basename(out_per_ctr)))
cat("Done.\n")
