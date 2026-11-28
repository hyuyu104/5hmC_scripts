# Unit tests for lib_global.R — run: Rscript test_lib.R
source("lib_global.R")
ok <- TRUE
chk <- function(cond, msg) {
  if (isTRUE(cond)) cat("PASS:", msg, "\n")
  else { cat("FAIL:", msg, "\n"); ok <<- FALSE }
}

# --- global_metrics ---
X <- matrix(c(1,2,3,4,  2,4,6,8), nrow = 4,
            dimnames = list(c("s1","s2","s3","s4"), c("p1","p2")))
study <- c("A","A","B","B")
g <- global_metrics(X, study)
chk(isTRUE(all.equal(g$mean,   c(1.5,3,4.5,6))),            "simple mean")
chk(isTRUE(all.equal(g$median, c(1.5,3,4.5,6))),            "median")
# within-study z: each study's 2 samples become -1/sqrt(2), +1/sqrt(2)
chk(isTRUE(all.equal(g$meanz, c(-1,1,-1,1)/sqrt(2))),       "within-study meanz")
chk(isTRUE(all.equal(rownames(g), c("s1","s2","s3","s4"))), "rownames preserved")

# --- ivw_meta ---
m <- ivw_meta(c(2,4), c(1,1))
chk(isTRUE(all.equal(m$beta_meta, 3)),         "ivw beta_meta")
chk(isTRUE(all.equal(m$se_meta, 1/sqrt(2))),   "ivw se_meta")
chk(m$n_studies == 2L,                          "ivw n_studies")
mz <- ivw_meta(numeric(0), numeric(0))
chk(is.na(mz$beta_meta) && mz$n_studies == 0L, "ivw empty -> NA")

# --- fit_strata_meta ---
set.seed(1)
d <- data.frame(stratum = rep(c("A","B"), each = 100),
                group   = rep(0:1, times = 100))
d$x <- rnorm(nrow(d))
d$metric <- 5 * d$group + 0.3 * d$x + rnorm(nrow(d), sd = 0.1)
r <- fit_strata_meta(d, "metric", "group", "stratum", covs = "x", n_min = 10L)
chk(abs(r$beta_meta - 5) < 0.1,                "fit_strata_meta recovers ~5")
chk(r$n_strata == 2L,                          "two strata used")
chk(r$n_group0 == 100L && r$n_group1 == 100L,  "group counts")
# unadjusted path runs and returns finite estimate
ru <- fit_strata_meta(d, "metric", "group", "stratum", covs = character(0), n_min = 10L)
chk(is.finite(ru$beta_meta),                   "unadjusted path finite")

if (!ok) quit(status = 1) else cat("ALL TESTS PASSED\n")
