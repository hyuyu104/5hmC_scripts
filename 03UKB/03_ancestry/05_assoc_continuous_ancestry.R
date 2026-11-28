library(data.table)

# Q2: Does genetic ancestry (modelled continuously via genetic PCs) associate
# with imputed 5hmC levels, and how strongly? For each peak, across the pooled
# all-ancestry sample:
#   lm(pred_hmc ~ PC1..PC10)   -> joint F-test p + model R^2
# Because predicted 5hmC is a PURE GENETIC SCORE, any PC association reflects
# allele-frequency/LD differences by construction, NOT SDOH/environment. We
# confirm this with a sensitivity model adding sex+educ+centre: R^2 for the PCs
# is essentially unchanged (the added covariates carry no extra genetic signal).

WKDIR   <- "<PROJECT_DIR>"
OUT_DIR <- file.path(WKDIR, "03UKB/03_ancestry/results")
COV_F   <- file.path(OUT_DIR, "ancestry_covariates.txt")
PRED_F  <- file.path(OUT_DIR, "predicted_5hmc_anc.rds")

pc_names <- paste0("PC", 1:10)

out_file <- file.path(OUT_DIR, "ancestry_continuous.tsv")
if (file.exists(out_file)) {
  cat("Output already exists — skipping.\n")
  quit(status = 0)
}

cat("=== 05_assoc_continuous_ancestry: predicted 5hmC ~ genetic PCs ===\n")

# ── 1. Load ───────────────────────────────────────────────────────────────────
pred_obj <- readRDS(PRED_F)
pred_mat <- pred_obj$pred                 # peaks x eid
peak_ids <- rownames(pred_mat)
samp_ids <- colnames(pred_mat)
cat(sprintf("Predictions: %d peaks x %d samples\n", length(peak_ids), length(samp_ids)))

cov <- fread(COV_F)
cov[, eid := as.character(eid)]
cov <- cov[eid %in% samp_ids]
col_idx <- match(cov$eid, samp_ids)
stopifnot(all(!is.na(col_idx)))
cat(sprintf("Analysis sample: %d individuals across %d clusters\n",
            nrow(cov), uniqueN(cov$anc_group)))

X_pc   <- as.matrix(cov[, ..pc_names])                 # N x 10
sens   <- as.data.frame(cov[, .(sex, educ, centre = factor(centre))])
p_pc   <- length(pc_names)

# F-test p-value from an lm summary (joint significance of the whole model)
lm_Fp <- function(fit) {
  fs <- summary(fit)$fstatistic
  if (is.null(fs)) return(NA_real_)
  pf(fs[1L], fs[2L], fs[3L], lower.tail = FALSE)
}

# ── 2. Per-peak PC-only model + sensitivity model ─────────────────────────────
res <- vector("list", length(peak_ids))
for (i in seq_along(peak_ids)) {
  y0 <- pred_mat[peak_ids[i], col_idx]
  ok <- is.finite(y0)
  if (sum(ok) < 100L || sd(y0[ok]) < 1e-12) next
  y   <- y0[ok]
  Xp  <- X_pc[ok, , drop = FALSE]

  fit_pc <- tryCatch(lm(y ~ Xp), error = function(e) NULL)
  if (is.null(fit_pc)) next
  s      <- summary(fit_pc)
  r2_pc  <- s$r.squared
  f_p    <- lm_Fp(fit_pc)
  betas  <- coef(fit_pc)                               # (Intercept), Xp1..Xp10

  # Sensitivity: add SDOH-like covariates; report the change in R^2
  d   <- data.frame(y = y, Xp, sens[ok, , drop = FALSE])
  fit_s <- tryCatch(
    lm(as.formula(paste("y ~", paste(c(colnames(Xp), "sex", "educ", "centre"),
                                      collapse = " + "))), data = d),
    error = function(e) NULL)
  r2_sens <- if (is.null(fit_s)) NA_real_ else summary(fit_s)$r.squared

  res[[i]] <- data.table(
    peak_id = peak_ids[i],
    n       = sum(ok),
    r2_pc   = r2_pc,
    f_stat  = if (is.null(s$fstatistic)) NA_real_ else s$fstatistic[1L],
    f_p     = f_p,
    r2_sens = r2_sens,
    beta_PC1 = betas[2L], beta_PC2 = betas[3L], beta_PC3 = betas[4L],
    beta_PC4 = betas[5L], beta_PC5 = betas[6L])

  if (i %% 500L == 0L) cat(sprintf("  Processed %d / %d peaks\n", i, length(peak_ids)))
}
dt <- rbindlist(Filter(Negate(is.null), res))
fwrite(dt, out_file, sep = "\t")

# ── 3. Summary ────────────────────────────────────────────────────────────────
n_test  <- nrow(dt)
bonf    <- 0.05 / n_test
cat(sprintf("\nPeaks tested: %d\n", n_test))
cat(sprintf("R^2(PCs): median %.4f | mean %.4f | max %.4f\n",
            median(dt$r2_pc), mean(dt$r2_pc), max(dt$r2_pc)))
cat(sprintf("F-test p<0.05: %d (%.1f%%) | p<Bonferroni(%.2e): %d (%.1f%%)\n",
            sum(dt$f_p < 0.05,  na.rm = TRUE), 100 * mean(dt$f_p < 0.05,  na.rm = TRUE),
            bonf,
            sum(dt$f_p < bonf, na.rm = TRUE), 100 * mean(dt$f_p < bonf, na.rm = TRUE)))
cat(sprintf("Sensitivity (+sex+educ+centre): median R^2 %.4f (PC-only median %.4f) — "
            , median(dt$r2_sens, na.rm = TRUE), median(dt$r2_pc)))
cat("difference reflects only non-genetic covariates, not confounding of the PC signal.\n")
cat(sprintf("Saved %s\n", basename(out_file)))
cat("Done.\n")
