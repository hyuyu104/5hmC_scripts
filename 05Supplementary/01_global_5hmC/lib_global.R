# lib_global.R — shared helpers for the global 5hmC group comparison.

# Per-sample global metrics from a samples x peaks matrix.
#   X     : numeric matrix, rownames = sample IDs, cols = peaks.
#   study : vector aligned to rownames(X); peaks are z-scored within each study.
# Returns data.frame (rownames = sample IDs): meanz, mean, median.
global_metrics <- function(X, study) {
  stopifnot(is.matrix(X), nrow(X) == length(study))
  simple_mean <- rowMeans(X, na.rm = TRUE)
  simple_med  <- apply(X, 1L, stats::median, na.rm = TRUE)
  Z <- matrix(NA_real_, nrow(X), ncol(X), dimnames = dimnames(X))
  for (s in unique(study)) {
    idx   <- which(study == s)
    Xs    <- X[idx, , drop = FALSE]
    n     <- colSums(!is.na(Xs))
    mu    <- colMeans(Xs, na.rm = TRUE)
    sumsq <- colSums(Xs^2, na.rm = TRUE)
    varc  <- (sumsq - n * mu^2) / (n - 1)        # vectorized per-peak variance
    sdv   <- sqrt(varc)
    sdv[!is.finite(sdv) | sdv == 0] <- NA_real_  # constant/degenerate peaks excluded
    Z[idx, ] <- sweep(sweep(Xs, 2L, mu, "-"), 2L, sdv, "/")
  }
  meanz <- rowMeans(Z, na.rm = TRUE)
  data.frame(meanz = meanz, mean = simple_mean, median = simple_med,
             row.names = rownames(X))
}

# Fixed-effect inverse-variance-weighted meta-analysis.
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
  list(beta_meta = bm, se_meta = sm, z_meta = zm,
       p_meta = 2 * stats::pnorm(-abs(zm)), n_studies = sum(ok))
}

# Per-stratum lm(metric ~ pheno + covs), IVW-meta the pheno coefficient.
#   df       : data.frame; pheno_col must be numeric 0/1.
#   covs     : character vector of covariate columns (character(0) = unadjusted).
fit_strata_meta <- function(df, metric_col, pheno_col, strata_col,
                            covs = character(0), n_min = 10L) {
  rhs  <- paste(c(pheno_col, covs), collapse = " + ")
  fmla <- stats::as.formula(sprintf("`%s` ~ %s", metric_col, rhs))
  keep <- c(metric_col, pheno_col, strata_col, covs)
  d <- df[stats::complete.cases(df[, keep, drop = FALSE]), , drop = FALSE]
  betas <- numeric(0); ses <- numeric(0)
  ns <- 0L; ntot <- 0L; n0 <- 0L; n1 <- 0L
  for (s in unique(d[[strata_col]])) {
    ds <- d[d[[strata_col]] == s, , drop = FALSE]
    yl <- ds[[pheno_col]]
    if (nrow(ds) < n_min || length(unique(yl)) < 2L) next
    fit <- tryCatch(stats::lm(fmla, data = ds), error = function(e) NULL)
    if (is.null(fit)) next
    ct <- summary(fit)$coefficients
    if (!pheno_col %in% rownames(ct)) next
    betas <- c(betas, ct[pheno_col, "Estimate"])
    ses   <- c(ses,   ct[pheno_col, "Std. Error"])
    ns <- ns + 1L; ntot <- ntot + nrow(ds)
    n0 <- n0 + sum(yl == 0); n1 <- n1 + sum(yl == 1)
  }
  m <- ivw_meta(betas, ses)
  data.frame(beta_meta = m$beta_meta, se_meta = m$se_meta,
             z_meta = m$z_meta, p_meta = m$p_meta,
             n_strata = ns, n_total = ntot, n_group0 = n0, n_group1 = n1)
}
