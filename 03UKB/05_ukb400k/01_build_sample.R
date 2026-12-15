## 01_build_sample.R
## UKB analysis sample, covariates and phenotypes for the ~400k re-analysis.
## Follows Rowland et al. 2022 (HMG 31:2333; PMC9307312), the lab's UKB TWAS:
##   * European = lab k-means clustering on genetic PCs + self-report exclusions
##     (Misa Graff covariate file, column european_all; 451,288 participants),
##     additionally dropping self-reported "Mixed" (field 21000 codes 2xxx), as in
##     Rowland's 01a_generate_exclusion_criteria.sh
##   * withdrawn participants removed (all samples_to_exclude/* lists)
##   * relatives are KEPT; relatedness is handled by REGENIE (step 1)
##   * covariates: age, age^2, sex, PC1-10 (field 22009), assessment centre,
##     genotyping array (field 22000: batch < 0 = UK BiLEVE, else UKB Axiom)
##     + education (field 6138, see below)
##   * quantitative traits: residualised on all covariates, then rank-INT of the
##     residuals (Rowland: "Residuals ... were inverse normal transformed")
## Additional QC beyond Rowland: self-reported sex (f.31) must match genetic sex
## (f.22001).
##
## Education (field 6138, qualifications; replaces field 845, which UKB did not
## collect from degree holders): ISCED-based years as in Okbay et al. 2016:
##   1 college/university degree = 20, 2 A/AS levels = 13, 3 O levels/GCSE = 10,
##   4 CSE = 10, 5 NVQ/HND/HNC = 19, 6 other professional = 15, -7 none = 7,
##   -3 prefer not to answer = NA.  Highest qualification across the six array
##   entries of instance 0.
##
## Outputs (results/):
##   sample_flow.tsv          counts at each filter (no participant IDs)
##   covariates.tsv           eid + covariates (analysis sample)
##   phenos_raw.tsv           eid + 9 traits on the original scale (binary 0/1)
##   pheno_summary.tsv        N (and cases) per trait
##   regenie_keep.txt         FID IID of the analysis sample
##   regenie_covar.tsv        FID IID + covariates (centre as dummies)
##   regenie_pheno_qt.tsv     FID IID + INT residuals of the 7 quantitative traits
##   regenie_pheno_bt.tsv     FID IID + ad_proxy, dementia (0/1, NA)

suppressMessages(library(data.table))

WKDIR   <- "<PROJECT_DIR>"
UKB_DIR <- "<UKB_PHENO_DIR>"
MISA_F  <- file.path(UKB_DIR, "example_scripts_GRM_Misa/covariate_file/UKBb_allcovar_geneticsample_02Feb2021.txt")
WD_DIR  <- file.path(UKB_DIR, "samples_to_exclude")
SAMP_F  <- file.path(UKB_DIR, "sample_files_new/ukb<UKB_APP_ID>_imp_chr1_v3_s<UKB_SAMPLE_N>.sample")
FAM_F   <- file.path(UKB_DIR, "fam_files_new/ukb<UKB_APP_ID>_cal_chr1_v2_s<UKB_FAM_N>.fam")
TASK    <- file.path(WKDIR, "03UKB/05_ukb400k")
OUT     <- file.path(TASK, "results")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

if (file.exists(file.path(OUT, "regenie_pheno_bt.tsv"))) {
  cat("Output already exists - skipping.\n"); quit(status = 0)
}
cat("=== 01_build_sample ===\n")
flow <- list()
step <- function(label, n) { flow[[length(flow) + 1L]] <<- data.table(step = label, n = n)
                             cat(sprintf("  %-60s %d\n", label, n)) }

## ── 1. European (k-means + self-report) from the lab covariate file ─────────
m <- fread(MISA_F, select = c("IID", "european_all", "ethnic_background", "genotype_axiom"))
step("Lab genetic covariate file", nrow(m))
m <- m[european_all == 1L]
step("European (k-means on PCs + self-report exclusions)", nrow(m))
m <- m[!grepl("^2", as.character(ethnic_background))]
step("minus self-reported Mixed (21000 = 2xxx)", nrow(m))
dt <- data.table(eid = m$IID, axiom_misa = m$genotype_axiom)

## ── 2. withdrawals ──────────────────────────────────────────────────────────
wd <- unique(unlist(lapply(list.files(WD_DIR, full.names = TRUE),
                           function(f) suppressWarnings(as.integer(readLines(f))))))
dt <- dt[!eid %in% wd]
step("minus withdrawn participants", nrow(dt))

## ── 3. genotype files ───────────────────────────────────────────────────────
bgen_ids <- fread(SAMP_F, skip = 2L, select = 1L, col.names = "eid")$eid
fam_ids  <- fread(FAM_F, select = 1L, col.names = "eid")$eid
dt <- dt[eid %in% bgen_ids & eid %in% fam_ids]
step("in imputed .sample and genotyped .fam", nrow(dt))

## ── 4. covariates ───────────────────────────────────────────────────────────
a <- fread(file.path(UKB_DIR, "<UKB_BASKET_BASELINE>.tab"), quote = "",
           select = c("f.eid", "f.31.0.0", "f.21022.0.0", paste0("f.6138.0.", 0:5)))
q6138 <- as.matrix(a[, paste0("f.6138.0.", 0:5), with = FALSE])
yrs   <- c(`1` = 20, `2` = 13, `3` = 10, `4` = 10, `5` = 19, `6` = 15, `-7` = 7)
ymat  <- matrix(yrs[as.character(q6138)], nrow = nrow(q6138))
educ  <- suppressWarnings(apply(ymat, 1L, max, na.rm = TRUE))
educ[!is.finite(educ)] <- NA_real_
a <- data.table(eid = a$f.eid, sex = a$f.31.0.0, age = a$f.21022.0.0, educ = educ)

pcs <- paste0("f.22009.0.", 1:10)
b <- fread(file.path(UKB_DIR, "<UKB_BASKET_GENETIC>.tab"),
           select = c("f.eid", "f.54.0.0", "f.22000.0.0", "f.22001.0.0", "f.21001.0.0", pcs))
setnames(b, c("eid", "centre", "batch", "sex_genetic", "bmi", paste0("PC", 1:10)))
b[, array := as.integer(batch > 0)]           # 1 = UKB Axiom, 0 = UK BiLEVE

dt <- merge(dt, a, by = "eid")
dt <- merge(dt, b, by = "eid")
cat(sprintf("  array (f.22000) vs lab genotype_axiom agreement: %.4f\n",
            mean(dt$array == dt$axiom_misa, na.rm = TRUE)))

dt <- dt[!is.na(sex) & !is.na(sex_genetic) & sex == sex_genetic]
step("sex concordant (f.31 = f.22001)", nrow(dt))

cov_names <- c("age", "sex", "educ", "array", "centre", paste0("PC", 1:10))
cat(sprintf("  missing educ (6138) among these: %d\n", sum(is.na(dt$educ))))
dt <- dt[complete.cases(dt[, ..cov_names])]
step("complete covariates (incl. education from f.6138)", nrow(dt))

cat("  education years distribution:\n"); print(table(dt$educ))

## ── 5. phenotypes (same definitions as 04_multi_trait/01_build_phenos.R) ────
q_fields <- c(height = "f.50.0.0", ldl = "f.30780.0.0", hba1c = "f.30750.0.0",
              crp = "f.30710.0.0", reaction_time = "f.20023.0.0")
p <- fread(file.path(UKB_DIR, "<UKB_BASKET_TRAITS>.tab"),
           select = c("f.eid", unname(q_fields), "f.42018.0.0"),
           colClasses = list(character = "f.42018.0.0"))
setnames(p, c("eid", names(q_fields), "dementia_date"))
p[, dementia := as.integer(!is.na(dementia_date) & dementia_date != "")]
p[, dementia_date := NULL]

h  <- names(fread(file.path(UKB_DIR, "<UKB_BASKET_BASELINE>.tab"), nrows = 0, quote = ""))
fh <- grep("^f[.](20107|20110)[.]", h, value = TRUE)
pp <- fread(file.path(UKB_DIR, "<UKB_BASKET_BASELINE>.tab"), quote = "", select = c("f.eid", fh))
gm <- as.matrix(pp[, ..fh])
pp <- data.table(eid = pp$f.eid,
                 ad_proxy = fifelse(rowSums(gm == 10L, na.rm = TRUE) > 0, 1L,
                            fifelse(rowSums(!is.na(gm)) > 0, 0L, NA_integer_)))
rm(gm)

ph <- merge(dt[, .(eid, bmi, centre)], p, by = "eid", all.x = TRUE)
ph <- merge(ph, pp, by = "eid", all.x = TRUE)
ph[is.na(dementia), dementia := 0L]

rank_int <- function(x) {
  ok <- !is.na(x); out <- rep(NA_real_, length(x))
  out[ok] <- qnorm((rank(x[ok], ties.method = "average") - 0.5) / sum(ok))
  out
}
## permuted-null trait: INT height permuted within assessment centre (seed 1)
set.seed(1)
ph[, height_int := rank_int(height)]
ph[, null_perm := if (.N > 1L) sample(height_int) else height_int, by = centre]
ph[, height_int := NULL]

traits <- fread(file.path(TASK, "traits.tsv"))
setorder(ph, eid); setorder(dt, eid)
stopifnot(identical(ph$eid, dt$eid))
fwrite(ph[, c("eid", traits$trait), with = FALSE], file.path(OUT, "phenos_raw.tsv"), sep = "\t")

summ <- rbindlist(lapply(seq_len(nrow(traits)), function(i) {
  tr <- traits$trait[i]; x <- ph[[tr]]
  data.table(trait = tr, type = traits$type[i], n = sum(!is.na(x)),
             n_case = if (traits$type[i] == "binary") sum(x == 1L, na.rm = TRUE) else NA_integer_)
}))
fwrite(summ, file.path(OUT, "pheno_summary.tsv"), sep = "\t")
print(summ)

## ── 6. covariates out ───────────────────────────────────────────────────────
dt[, age_c := age - mean(age)]
dt[, age2 := age_c^2]
fwrite(dt[, c("eid", "age", "age2", "sex", "educ", "array", "centre", paste0("PC", 1:10)), with = FALSE],
       file.path(OUT, "covariates.tsv"), sep = "\t")

## ── 7. REGENIE inputs ───────────────────────────────────────────────────────
ctr  <- factor(dt$centre)
ref  <- names(which.max(table(ctr)))
dum  <- sapply(setdiff(levels(ctr), ref), function(l) as.integer(ctr == l))
colnames(dum) <- paste0("centre_", colnames(dum))
rc <- data.table(FID = dt$eid, IID = dt$eid, age = dt$age_c, age2 = dt$age2, sex = dt$sex,
                 educ = dt$educ, array = dt$array, dt[, paste0("PC", 1:10), with = FALSE], dum)
fwrite(rc, file.path(OUT, "regenie_covar.tsv"), sep = "\t")
fwrite(dt[, .(FID = eid, IID = eid)], file.path(OUT, "regenie_keep.txt"), sep = " ", col.names = FALSE)

## quantitative: residualise on covariates (centre as factor), then rank-INT
X <- model.matrix(~ age_c + age2 + sex + educ + array + factor(centre) +
                    PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10, data = dt)
qt <- traits[type == "quant", trait]
pq <- data.table(FID = dt$eid, IID = dt$eid)
for (tr in qt) {
  y  <- ph[[tr]]; ok <- !is.na(y)
  r  <- rep(NA_real_, length(y))
  r[ok] <- qr.resid(qr(X[ok, , drop = FALSE]), y[ok])
  set(pq, j = tr, value = rank_int(r))
}
fwrite(pq, file.path(OUT, "regenie_pheno_qt.tsv"), sep = "\t", na = "NA")

bt <- traits[type == "binary", trait]
pb <- data.table(FID = dt$eid, IID = dt$eid, ph[, ..bt])
fwrite(pb, file.path(OUT, "regenie_pheno_bt.tsv"), sep = "\t", na = "NA")

fwrite(rbindlist(flow), file.path(OUT, "sample_flow.tsv"), sep = "\t")
cat(sprintf("Analysis sample: %d\nDone.\n", nrow(dt)))
