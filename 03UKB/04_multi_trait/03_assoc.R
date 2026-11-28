## 03_assoc.R  (SLURM array: task i = row i of traits.tsv)
## trait ~ predicted 5hmC + sex + age + educ + PC1-10, per assessment centre,
## then IVW fixed-effect meta across centres (min N = 50 per centre) — same model
## as 02_bmi_assoc/04_assoc.R.
##   quant  : OLS. Solved exactly via Frisch–Waugh–Lovell (residualise outcome and
##            all peaks on the covariate QR once per centre) — identical to lm(),
##            but vectorised over peaks. Peaks with missing predictions in a
##            centre fall back to lm().
##   binary : logistic regression (glm.fit, warm-started from the covariate-only
##            fit); beta = log-OR. Centre skipped if < MIN_CASE cases or controls.

library(data.table)

WKDIR    <- "<PROJECT_DIR>"
TASK_DIR <- file.path(WKDIR, "03UKB/04_multi_trait")
OUT_DIR  <- file.path(TASK_DIR, "results/assoc")
PRED_F   <- file.path(WKDIR, "03UKB/02_bmi_assoc/results/predicted_5hmc.rds")
COV_F    <- file.path(WKDIR, "03UKB/01_prepare_data/results/covariates.txt")
PHENO_F  <- file.path(TASK_DIR, "results/phenos.tsv")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

MIN_N    <- 50L
MIN_CASE <- 10L

args <- commandArgs(trailingOnly = TRUE)
task <- as.integer(if (length(args)) args[1] else Sys.getenv("SLURM_ARRAY_TASK_ID"))
traits <- fread(file.path(TASK_DIR, "traits.tsv"))
stopifnot(!is.na(task), task >= 1L, task <= nrow(traits))
TRAIT <- traits$trait[task]; TYPE <- traits$type[task]

out_meta <- file.path(OUT_DIR, sprintf("assoc_%s.tsv", TRAIT))
out_ctr  <- file.path(OUT_DIR, sprintf("assoc_%s_per_centre.tsv", TRAIT))
if (file.exists(out_meta)) { cat("Output already exists — skipping.\n"); quit(status = 0) }

cat(sprintf("=== 03_assoc: %s (%s) ===\n", TRAIT, TYPE))

## ── 1. data ──────────────────────────────────────────────────────────────────
pred_obj <- readRDS(PRED_F)
pred_mat <- pred_obj$pred; rm(pred_obj)            # peak × eid
peak_ids <- rownames(pred_mat)
samp_ids <- as.integer(colnames(pred_mat))

cov_names <- c("sex", "age", "educ", paste0("PC", 1:10))
cov <- fread(COV_F)[, c("eid", "centre", cov_names), with = FALSE]
ph  <- fread(PHENO_F, select = c("eid", TRAIT))
setnames(ph, TRAIT, "y")
dt <- merge(cov, ph, by = "eid")
dt <- dt[eid %in% samp_ids & !is.na(y) & complete.cases(dt[, ..cov_names])]
dt[, col := match(eid, samp_ids)]
cat(sprintf("Samples: %d%s | peaks: %d\n", nrow(dt),
            if (TYPE == "binary") sprintf(" (%d cases)", sum(dt$y == 1)) else "",
            length(peak_ids)))

## ── 2. per-centre fits ───────────────────────────────────────────────────────
fit_quant <- function(s) {
  C  <- cbind(1, as.matrix(s[, ..cov_names]))
  qc <- qr(C); Q <- qr.Q(qc)[, seq_len(qc$rank), drop = FALSE]
  n  <- nrow(s); dfr <- n - qc$rank - 1L
  ry <- s$y - Q %*% crossprod(Q, s$y)
  X  <- t(pred_mat[, s$col, drop = FALSE])          # n × peaks
  na_pk <- which(colSums(is.na(X)) > 0L)
  X[, na_pk] <- 0
  sdx <- apply(X, 2L, sd)
  R   <- X - Q %*% crossprod(Q, X)
  sxx <- colSums(R^2); sxy <- drop(crossprod(R, ry))
  b   <- sxy / sxx
  rss <- sum(ry^2) - b * sxy
  se  <- sqrt(rss / dfr / sxx)
  t   <- b / se
  res <- data.table(peak_id = peak_ids, beta = b, se = se, t_stat = t,
                    p_value = 2 * pt(-abs(t), dfr), n = n)
  res[sdx < 1e-8, c("beta", "se", "t_stat", "p_value") := NA_real_]
  for (k in na_pk) {                                 # rare: per-sample NA predictions
    d <- data.frame(y = s$y, s[, ..cov_names], pred_hmc = pred_mat[k, s$col])
    d <- d[complete.cases(d), ]
    if (nrow(d) < MIN_N || sd(d$pred_hmc) < 1e-8) { res[k, c("beta","se","t_stat","p_value") := NA_real_]; next }
    ct <- summary(lm(y ~ ., data = d))$coefficients["pred_hmc", ]
    res[k, `:=`(beta = ct[1], se = ct[2], t_stat = ct[3], p_value = ct[4], n = nrow(d))]
  }
  res[!is.na(beta)]
}

fit_binary <- function(s) {
  C   <- cbind(1, as.matrix(s[, ..cov_names]))
  fam <- binomial()
  f0  <- glm.fit(C, s$y, family = fam)
  st0 <- c(ifelse(is.na(f0$coefficients), 0, f0$coefficients), 0)
  j   <- ncol(C) + 1L
  rows <- lapply(seq_along(peak_ids), function(k) {
    x <- pred_mat[k, s$col]
    ok <- !is.na(x)
    if (sum(ok) < MIN_N || sd(x[ok]) < 1e-8) return(NULL)
    f <- tryCatch(glm.fit(cbind(C[ok, , drop = FALSE], x[ok]), s$y[ok],
                          family = fam, start = st0), error = function(e) NULL)
    if (is.null(f) || !f$converged) return(NULL)
    p1 <- f$rank; piv <- f$qr$pivot[seq_len(p1)]
    pos <- match(j, piv); if (is.na(pos)) return(NULL)
    V <- chol2inv(f$qr$qr[seq_len(p1), seq_len(p1), drop = FALSE])
    b <- f$coefficients[j]; se <- sqrt(V[pos, pos]); z <- b / se
    data.table(peak_id = peak_ids[k], beta = b, se = se, t_stat = z,
               p_value = 2 * pnorm(-abs(z)), n = sum(ok))
  })
  rbindlist(rows)
}

centres <- sort(unique(dt$centre))
ctr_list <- list()
for (cc in centres) {
  s <- dt[centre == cc]
  if (nrow(s) < MIN_N) next
  if (TYPE == "binary" && min(sum(s$y == 1), sum(s$y == 0)) < MIN_CASE) {
    cat(sprintf("  centre %s: skipped (%d cases)\n", cc, sum(s$y == 1))); next
  }
  t0 <- Sys.time()
  r <- if (TYPE == "binary") fit_binary(s) else fit_quant(s)
  r[, centre := cc]
  ctr_list[[as.character(cc)]] <- r
  cat(sprintf("  centre %s: n=%d, %d peaks, %.1fs\n", cc, nrow(s), nrow(r),
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
ctr_dt <- rbindlist(ctr_list)
setcolorder(ctr_dt, c("peak_id", "centre"))

## ── 3. IVW meta ──────────────────────────────────────────────────────────────
meta_dt <- ctr_dt[is.finite(beta) & is.finite(se) & se > 0, {
  w <- 1 / se^2; bm <- sum(beta * w) / sum(w); sm <- 1 / sqrt(sum(w))
  .(beta_meta = bm, se_meta = sm, z_meta = bm / sm,
    p_meta = 2 * pnorm(-abs(bm / sm)), n_studies = .N, n_total = sum(n))
}, by = peak_id]
meta_dt <- meta_dt[match(peak_ids, peak_id)][!is.na(peak_id)]

lambda <- median(meta_dt$z_meta^2, na.rm = TRUE) / qchisq(0.5, 1)
cat(sprintf("Peaks: %d | min p: %.2e | lambda_GC: %.3f\n",
            nrow(meta_dt), min(meta_dt$p_meta, na.rm = TRUE), lambda))

fwrite(meta_dt, out_meta, sep = "\t")
fwrite(ctr_dt,  out_ctr,  sep = "\t")
cat("Saved", basename(out_meta), "and", basename(out_ctr), "\nDone.\n")
