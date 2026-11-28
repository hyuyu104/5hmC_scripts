## 01_build_phenos.R
## Build the multi-trait outcome table on the SAME sample as the BMI analysis
## (03UKB/01_prepare_data/results/covariates.txt: self-reported white, sex-
## concordant, complete covariates; N = 308,884 with predictions).
##
## Traits (see traits.tsv):
##   bmi            f.21001  raw (kg/m^2) — reruns 02_bmi_assoc as a code check
##   height         f.50     rank-INT
##   ldl            f.30780  rank-INT (no statin adjustment)
##   hba1c          f.30750  rank-INT
##   crp            f.30710  rank-INT
##   reaction_time  f.20023  rank-INT
##   ad_proxy       f.20107 / f.20110 (father / mother illness, any instance):
##                  case = either parent code 10 (AD/dementia);
##                  control = answered the question, no code 10
##   dementia       f.42018 (algorithmic all-cause dementia date): case = any date
##                  (incl. 1900-01-01 "date unknown"); control = everyone else
##   null_perm      INT height permuted within assessment centre (seed 1):
##                  a truly null trait with the same distribution
## All baseline (instance 0) measures. INT is computed within the analysis sample.

library(data.table)

WKDIR   <- "<PROJECT_DIR>"
UKB_DIR <- "<UKB_PHENO_DIR>"
COV_F   <- file.path(WKDIR, "03UKB/01_prepare_data/results/covariates.txt")
OUT_DIR <- file.path(WKDIR, "03UKB/04_multi_trait/results")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

out_f <- file.path(OUT_DIR, "phenos.tsv")
if (file.exists(out_f)) { cat("Output already exists — skipping.\n"); quit(status = 0) }

cat("=== 01_build_phenos: multi-trait outcome table ===\n")

cov <- fread(COV_F)
cat(sprintf("Covariate sample: %d\n", nrow(cov)))

## ── 1. quantitative traits + dementia date (<UKB_BASKET_TRAITS>, Oct 2023 release) ─────
q_fields <- c(height = "f.50.0.0", ldl = "f.30780.0.0", hba1c = "f.30750.0.0",
              crp = "f.30710.0.0", reaction_time = "f.20023.0.0")
a <- fread(file.path(UKB_DIR, "<UKB_BASKET_TRAITS>.tab"),
           select = c("f.eid", unname(q_fields), "f.42018.0.0"),
           colClasses = list(character = "f.42018.0.0"))
setnames(a, c("eid", names(q_fields), "dementia_date"))
a[, dementia := as.integer(!is.na(dementia_date) & dementia_date != "")]
a[, dementia_date := NULL]

## ── 2. AD-by-proxy from parental illness (<UKB_BASKET_BASELINE>) ─────────────────────────
h  <- names(fread(file.path(UKB_DIR, "<UKB_BASKET_BASELINE>.tab"), nrows = 0))
fh <- grep("^f[.](20107|20110)[.]", h, value = TRUE)
b  <- fread(file.path(UKB_DIR, "<UKB_BASKET_BASELINE>.tab"), select = c("f.eid", fh))
gm <- as.matrix(b[, ..fh])
b  <- data.table(eid = b$f.eid,
                 ad_proxy = fifelse(rowSums(gm == 10L, na.rm = TRUE) > 0, 1L,
                            fifelse(rowSums(!is.na(gm)) > 0, 0L, NA_integer_)))
rm(gm)

## ── 3. merge onto the BMI sample ─────────────────────────────────────────────
dt <- merge(cov[, .(eid, bmi, centre)], a, by = "eid", all.x = TRUE)
dt <- merge(dt, b, by = "eid", all.x = TRUE)
dt[is.na(dementia), dementia := 0L]   # not in the release → no dementia record

## ── 4. transforms ────────────────────────────────────────────────────────────
rank_int <- function(x) {
  ok <- !is.na(x); out <- rep(NA_real_, length(x))
  out[ok] <- qnorm((rank(x[ok], ties.method = "average") - 0.5) / sum(ok))
  out
}
for (v in names(q_fields)) set(dt, j = v, value = rank_int(dt[[v]]))

set.seed(1)
dt[, null_perm := if (.N > 1L) sample(height) else height, by = centre]

## ── 5. write ─────────────────────────────────────────────────────────────────
traits <- fread(file.path(WKDIR, "03UKB/04_multi_trait/traits.tsv"))
dt <- dt[, c("eid", traits$trait), with = FALSE]
setorder(dt, eid)
fwrite(dt, out_f, sep = "\t")

summ <- rbindlist(lapply(seq_len(nrow(traits)), function(i) {
  tr <- traits$trait[i]; x <- dt[[tr]]
  data.table(trait = tr, type = traits$type[i], n = sum(!is.na(x)),
             n_case = if (traits$type[i] == "binary") sum(x == 1L, na.rm = TRUE) else NA_integer_)
}))
fwrite(summ, file.path(OUT_DIR, "pheno_summary.tsv"), sep = "\t")
print(summ)
cat("Saved", out_f, "\nDone.\n")
