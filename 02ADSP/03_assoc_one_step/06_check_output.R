library(data.table)

WKDIR   <- "<PROJECT_DIR>"
OLD_DIR <- file.path(WKDIR, "02ADSP/02_pheno_assoc/results")
NEW_DIR <- file.path(WKDIR, "02ADSP/03_assoc_one_step/results")

cat("=== 06_check_output: compare 02_pheno_assoc vs 03_assoc_one_step ===\n\n")

pass <- TRUE
check <- function(label, ok, detail = NULL) {
  cat(sprintf("[%s] %s\n", if (ok) "PASS" else "FAIL", label))
  if (!is.null(detail)) cat("       ", detail, "\n")
  if (!ok) pass <<- FALSE
}

# ── 1. Prediction matrices ────────────────────────────────────────────────────
cat("--- Prediction matrices ---\n")
old_obj <- readRDS(file.path(OLD_DIR, "predicted_5hmc.rds"))
new_obj <- readRDS(file.path(NEW_DIR, "predicted_5hmc.rds"))
A <- old_obj$pred
B <- new_obj$pred

same_peaks   <- identical(sort(rownames(A)), sort(rownames(B)))
same_samples <- identical(sort(colnames(A)), sort(colnames(B)))
check("Same peak IDs",   same_peaks)
check("Same sample IDs", same_samples)

if (same_peaks && same_samples) {
  ord_r <- sort(rownames(A))
  ord_c <- sort(colnames(A))
  cmp   <- all.equal(A[ord_r, ord_c], B[ord_r, ord_c], tolerance = 1e-8)
  check("Prediction values agree (tol=1e-8)", isTRUE(cmp),
        if (!isTRUE(cmp)) paste(head(cmp, 3), collapse = "; ") else NULL)
}
rm(old_obj, new_obj, A, B); gc()

# ── 2. Association tables ─────────────────────────────────────────────────────
cat("\n--- Association tables ---\n")

phenos <- c("Tau_RAW", "pTau_RAW", "PHC_EXF", "PHC_LAN", "PHC_MEM", "AD")
for (ph in phenos) {
  for (suffix in c("", "_per_study")) {
    fn    <- sprintf("assoc_%s%s.tsv", ph, suffix)
    f_old <- file.path(OLD_DIR, fn)
    f_new <- file.path(NEW_DIR, fn)
    if (!file.exists(f_old) || !file.exists(f_new)) {
      check(fn, FALSE, "file missing in one directory"); next
    }
    old_dt <- fread(f_old)
    new_dt <- fread(f_new)
    sort_cols <- intersect(c("peak_id", "study"), names(old_dt))
    setkeyv(old_dt, sort_cols); setkeyv(new_dt, sort_cols)
    cmp <- all.equal(as.data.frame(old_dt), as.data.frame(new_dt), tolerance = 1e-8)
    check(fn, isTRUE(cmp), if (!isTRUE(cmp)) paste(head(cmp, 3), collapse = "; ") else NULL)
  }
}

fn    <- "assoc_all.tsv"
f_old <- file.path(OLD_DIR, fn)
f_new <- file.path(NEW_DIR, fn)
if (!file.exists(f_old) || !file.exists(f_new)) {
  check(fn, FALSE, "file missing in one directory")
} else {
  old_dt <- fread(f_old); new_dt <- fread(f_new)
  setkeyv(old_dt, c("peak_id", "pheno")); setkeyv(new_dt, c("peak_id", "pheno"))
  cmp <- all.equal(as.data.frame(old_dt), as.data.frame(new_dt), tolerance = 1e-8)
  check(fn, isTRUE(cmp), if (!isTRUE(cmp)) paste(head(cmp, 3), collapse = "; ") else NULL)
}

# ── 3. Summary ────────────────────────────────────────────────────────────────
cat("\n")
if (pass) {
  cat("All checks PASSED — pipelines produce identical results.\n")
} else {
  stop("One or more checks FAILED — see output above.")
}
