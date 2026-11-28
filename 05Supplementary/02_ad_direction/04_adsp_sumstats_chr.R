# ADSP AD summary statistics + summary-stat TWAS, one chromosome.
#
# 1. Sample = the exact AD sample of 02ADSP/03_assoc_one_step/05_assoc.R: white case/control
#    subjects with an ADSP prediction and non-missing AD/age/sex (age "90+" -> NA -> dropped).
# 2. SNPs = union of all EN (02b) and OTTERS (rosmap panel; P0.001, P0.05, lassosum, SDPR, PRScs)
#    weight SNPs for peaks on this chromosome, pulled from the ADSP WGS VCF.
# 3. Per cohort: logistic AD ~ SNP + age + sex (plink2 --glm firth-fallback; cohorts with >= 5
#    cases and controls, cohort MAC >= 10), then IVW on log-OR -> per-SNP Z (effect allele A1).
# 4. FUSION TWAS Z = w'z / sqrt(w'Rw) for every peak x model with two LD references:
#    ROSMAP 871 (as in the main 5WAS) and ADSP in-sample genotypes.
# Env: SLURM_ARRAY_TASK_ID = chromosome
suppressMessages(library(data.table))

CHR <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))
stopifnot(!is.na(CHR), CHR >= 1L, CHR <= 22L)

base      <- "<PROJECT_DIR>"
out_dir   <- file.path(base, "05Supplementary/02_ad_direction/results/adsp_ss")
tmp_dir   <- file.path("<SCRATCH_DIR>/scratch_02_ad_direction", sprintf("chr%02d", CHR))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)
model_dir <- file.path(base, "01ENModel/02b_EN_ROSMAP/results/models")
w_dir     <- file.path(base, "04SummStats/03_train_otters/results/rosmap", paste0("chr", CHR))
panel     <- file.path(base, "04SummStats/02_ld_reference/results/rosmap_chr", paste0("chr", CHR))
adsp_res  <- file.path(base, "02ADSP/03_assoc_one_step/results")
OTTERS    <- c("P0.001", "P0.05", "lassosum", "SDPR", "PRScs")
MIN_N_PER_STUDY <- 5L
vcf <- sprintf("<ADSP_GENO_DIR>/gcad.qc.compact_filtered.r4.wgs.36361.GATK.2023.06.06%sbiallelic.genotypes.chr%d.ALL.vcf.bgz",
               if (CHR == 19L) ".v2." else ".", CHR)
sh <- function(cmd) { cat("+", cmd, "\n"); st <- system2("bash", c("-c", shQuote(cmd))); if (st != 0) stop("command failed: ", cmd) }
BGZIP   <- "bgzip"   # htslib 1.17, multithreaded
NTHREAD <- max(1L, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")) - 1L)

# ── 1. Model weights (EN + OTTERS) ───────────────────────────────────────────
mf <- list.files(model_dir, sprintf("^C%02dP.*_elastic_net_model\\.tsv$", CHR), full.names = TRUE)
if (!length(mf)) { cat("no EN models on chr", CHR, "\n"); quit(status = 0) }
en  <- rbindlist(lapply(mf, fread))[model_component == "snp"]
en[, `:=`(POS = as.integer(sub(".*:", "", sub("_.*", "", feature))), A1 = toupper(sub(".*_", "", feature)))]
bim <- fread(paste0(panel, ".bim"), col.names = c("chr", "snp", "cm", "POS", "b1", "b2"))
en  <- merge(en[, .(TargetID = peak_id, POS, A1, ES = coefficient)], bim[, .(POS, b1, b2)], by = "POS", all.x = TRUE)
en[, A2 := fifelse(A1 == b1, b2, fifelse(A1 == b2, b1, NA_character_))][, c("b1", "b2") := NULL]
W <- list(EN = en)
for (m in OTTERS) {
  f <- file.path(w_dir, paste0(m, ".txt"))
  W[[m]] <- if (file.exists(f)) fread(f)[ES != 0, .(TargetID, POS, A1, A2, ES)] else en[0]
}
allpos <- sort(unique(unlist(lapply(W, `[[`, "POS"))))
cat(sprintf("chr%d: %d peaks, %d union model SNP positions\n", CHR, uniqueN(en$TargetID), length(allpos)))

# ── 2. AD sample (mirrors 05_assoc.R) + VCF IDs (mirrors 03_predict_chr.R) ──
pred_ids <- colnames(readRDS(file.path(adsp_res, "predicted_5hmc.rds"))$pred)
cc <- fread("<ADSP_PHENO_DIR>/ADSPCaseControlPhenotypes_DS_2022.08.18.v4_ALL.csv")[Race == 5L,
        .(SUBJID, study = Cohort, AD, age = suppressWarnings(as.numeric(Age)), sex = Sex)]
cc <- cc[SUBJID %in% pred_ids & !is.na(AD) & !is.na(age) & !is.na(sex)]
vcf_ids <- fread(cmd = sprintf("bcftools query -l %s", vcf), header = FALSE)$V1
vmap <- data.table(IID = vcf_ids, SUBJID = sub("^(([^-]+-){2}[^-]+).*", "\\1", vcf_ids))
vmap <- vmap[SUBJID %in% cc$SUBJID][!duplicated(SUBJID)]
cc   <- merge(cc, vmap, by = "SUBJID")
ok_study <- cc[, .(n = .N, lv = uniqueN(AD)), by = study][n >= MIN_N_PER_STUDY & lv == 2L, study]
cc   <- cc[study %in% ok_study]
studies <- data.table(study = sort(unique(cc$study)))[, col := sprintf("S%02d", .I)]
cat(sprintf("AD sample: %d subjects (%d cases), %d cohorts\n", nrow(cc), sum(cc$AD == 1), nrow(studies)))

# ── 3. Extract genotypes -> plink bed ────────────────────────────────────────
samp_f <- file.path(tmp_dir, "samples.txt"); reg_f <- file.path(tmp_dir, "regions.txt")
bcf    <- file.path(tmp_dir, "geno.bcf");    gpref <- file.path(tmp_dir, "geno")
fwrite(data.table(cc$IID), samp_f, col.names = FALSE)
fwrite(data.table(paste0("chr", CHR), allpos, allpos), reg_f, sep = "\t", col.names = FALSE)
if (!file.exists(paste0(gpref, ".bed"))) {
  # Indexed per-site access (-R) is unusable on these WGS VCFs: the shipped .tbi files are
  # stale (BGZF read errors), and even a fresh index re-scans a 16 kb bin of 36k-sample records
  # per site. Instead stream the file once: multithreaded decompression -> fixed-string grep on
  # the "chrN<TAB>POS<TAB>" line prefix (+ header lines) -> bcftools sample subset.
  pat_f <- file.path(tmp_dir, "patterns.txt")
  writeLines(c("##", "#CHROM", sprintf("chr%d\t%d\t", CHR, allpos)), pat_f)
  sh(sprintf("set -o pipefail; %s -@ %d -dc %s | LC_ALL=C grep -F -f %s | bcftools view -S %s -v snps -m2 -M2 -Ob -o %s",
             BGZIP, NTHREAD, vcf, pat_f, samp_f, bcf))
  sh(sprintf("plink2 --bcf %s --set-all-var-ids '@:#:$r:$a' --new-id-max-allele-len 50 truncate --rm-dup force-first --make-bed --out %s --silent", bcf, gpref))
  unlink(bcf)
}

# ── 4. Per-cohort logistic regression (plink2 --glm firth-fallback), IVW on log-OR ──
# One phenotype column per cohort (AD only for that cohort's subjects, NA otherwise; plink2
# binary coding 1 = control, 2 = case). Logistic, NOT the linear probability model of 05_assoc.R:
# with an LPM the SE shrinks with p(1-p), so IVW hands near-all-control cohorts a huge weight
# (WRAP, 2 cases / 561, gets a median 68% of the weight in 05_assoc.R's AD meta).
# Cohorts need >= MIN_CASE_CTRL cases AND controls; each cohort x SNP needs MAC >= MIN_MAC
# (otherwise cohorts with ~1 control / ~2 cases give separation-driven |Z| ~ 1e6).
MIN_CASE_CTRL <- 5L; MIN_MAC <- 10
glm_ok  <- cc[, .(ncase = sum(AD == 1), nctrl = sum(AD == 0)), by = study][pmin(ncase, nctrl) >= MIN_CASE_CTRL, study]
studies <- studies[study %in% glm_ok]
cat(sprintf("SNP-level GWAS cohorts (>= %d cases and controls): %d\n", MIN_CASE_CTRL, nrow(studies)))
ph <- cc[, .(IID)]
for (i in seq_len(nrow(studies)))
  ph[, (studies$col[i]) := fifelse(cc$study == studies$study[i], cc$AD + 1, NA_real_)]
setnames(ph, "IID", "#IID")
fwrite(ph, file.path(tmp_dir, "pheno.txt"), sep = "\t", na = "NA", quote = FALSE)
fwrite(cc[, .(`#IID` = IID, age, sex)], file.path(tmp_dir, "covar.txt"), sep = "\t", quote = FALSE)
glm_pref <- file.path(tmp_dir, "glm")
sh(sprintf("plink2 --bfile %s --pheno %s --covar %s --covar-variance-standardize --glm hide-covar firth-fallback cols=+a1freq --threads %d --out %s --silent",
           gpref, file.path(tmp_dir, "pheno.txt"), file.path(tmp_dir, "covar.txt"), NTHREAD, glm_pref))
gl <- rbindlist(lapply(studies$col, function(s) {
  f <- sprintf("%s.%s.glm.logistic.hybrid", glm_pref, s)
  if (!file.exists(f)) return(NULL)
  g <- fread(f)
  setnames(g, "LOG(OR)_SE", "SE")
  num <- function(x) suppressWarnings(as.numeric(x))       # plink2 may print "inf"/"nan"
  g[, `:=`(OR = num(OR), SE = num(SE), A1_FREQ = num(A1_FREQ), OBS_CT = num(OBS_CT))]
  g <- g[TEST == "ADD" & is.finite(OR) & OR > 0 & is.finite(SE) & SE > 0 &
         2 * OBS_CT * pmin(A1_FREQ, 1 - A1_FREQ) >= MIN_MAC]
  g[, .(ID, POS, REF, ALT, A1, BETA = log(OR), SE, OBS_CT, col = s)]
}))
ss <- gl[, .(n_cohorts = .N, N = sum(OBS_CT), beta = sum(BETA / SE^2) / sum(1 / SE^2),
             Zscore = sum(BETA / SE^2) / sqrt(sum(1 / SE^2))), by = .(ID, POS, REF, ALT, A1)]
ss[, A2 := fifelse(A1 == ALT, REF, ALT)]
ss <- ss[, .(CHROM = CHR, POS, A1, A2, Zscore, N, n_cohorts, ID)]
setorder(ss, POS)
fwrite(ss, file.path(out_dir, sprintf("adsp_AD_sumstats_chr%02d.tsv.gz", CHR)), sep = "\t")
cat(sprintf("Summary stats: %d SNPs (median N %d)\n", nrow(ss), as.integer(median(ss$N))))

# ── 5. Summary-stat TWAS per peak x model, ROSMAP LD and ADSP LD ─────────────
adsp_bim <- fread(paste0(gpref, ".bim"), col.names = c("chr", "ID", "cm", "POS", "a1", "a2"))
akey <- function(pos, x, y) paste(pos, pmin(x, y), pmax(x, y))   # allele-order-free key
ss[, key := akey(POS, A1, A2)]

ld_geno <- function(ids_or_snps, bfile, pfx) {     # standardized genotypes + counted allele
  sl <- tempfile(tmpdir = tmp_dir); pref <- tempfile(tmpdir = tmp_dir)
  writeLines(ids_or_snps, sl)
  system(sprintf("plink --bfile %s --extract %s --recode A --out %s --silent --allow-extra-chr", bfile, sl, pref))
  rf <- paste0(pref, ".raw")
  if (!file.exists(rf)) return(NULL)
  raw <- fread(rf)
  unlink(c(sl, list.files(tmp_dir, paste0("^", basename(pref)), full.names = TRUE)))
  G <- as.matrix(raw[, -(1:6)])
  id  <- sub("_[^_]*$", "", colnames(G)); cnt <- toupper(sub(".*_", "", colnames(G)))
  G <- apply(G, 2, function(x) { x[is.na(x)] <- mean(x, na.rm = TRUE); x })
  sdv <- apply(G, 2, sd); k <- is.finite(sdv) & sdv > 0
  list(Gs = scale(G[, k, drop = FALSE]), id = id[k], cnt = cnt[k])
}

twas <- function(w, L, info) {   # info: data.table(id, POS, a, b) for L's columns (a/b = alleles)
  j  <- match(akey(w$POS, w$A1, w$A2), akey(info$POS, info$a, info$b))
  j  <- match(info$id[j], L$id)
  s  <- fifelse(w$A1 == L$cnt[j], 1, fifelse(w$A2 == L$cnt[j], -1, NA_real_))
  k  <- !is.na(j) & !is.na(s)
  j <- j[k]; b <- w$ES[k] * s[k]; cnt <- L$cnt[j]; kk <- akey(w$POS[k], w$A1[k], w$A2[k])
  g  <- ss[match(kk, ss$key)]
  z  <- fifelse(g$A1 == cnt, 1, fifelse(g$A2 == cnt, -1, NA_real_)) * g$Zscore
  q  <- !is.na(z)
  if (!any(q)) return(list(n = 0L, Z = NA_real_))
  gq <- as.vector(L$Gs[, j[q], drop = FALSE] %*% b[q])
  list(n = sum(q), Z = sum(b[q] * z[q]) / sqrt(var(gq)))
}

ros_info  <- bim[, .(id = snp, POS, a = b1, b = b2)]
adsp_info <- adsp_bim[, .(id = ID, POS, a = a1, b = a2)]
peaks <- sort(unique(en$TargetID))
res <- vector("list", length(peaks))
for (i in seq_along(peaks)) {
  pid <- peaks[i]
  ws  <- lapply(W, function(d) d[TargetID == pid & !is.na(A2)])
  pos <- unique(unlist(lapply(ws, `[[`, "POS")))
  Lr  <- ld_geno(ros_info[POS %in% pos, id], panel)
  La  <- ld_geno(adsp_info[POS %in% pos, id], gpref)
  res[[i]] <- rbindlist(lapply(names(ws), function(m) {
    r <- if (is.null(Lr)) list(n = 0L, Z = NA_real_) else twas(ws[[m]], Lr, ros_info)
    a <- if (is.null(La)) list(n = 0L, Z = NA_real_) else twas(ws[[m]], La, adsp_info)
    data.table(TargetID = pid, model = m, n_weights = nrow(ws[[m]]),
               n_ss_rosmapLD = r$n, Z_ss_rosmapLD = r$Z, n_ss_adspLD = a$n, Z_ss_adspLD = a$Z)
  }))
}
res <- rbindlist(res)
fwrite(res, file.path(out_dir, sprintf("twas_adsp_chr%02d.tsv", CHR)), sep = "\t")
# keep geno.{bed,bim,fam} in scratch for reruns (extraction is the slow step); drop the rest
unlink(setdiff(list.files(tmp_dir, full.names = TRUE), paste0(gpref, c(".bed", ".bim", ".fam"))))
cat(sprintf("chr%d done: %d peaks x %d models\n", CHR, length(peaks), length(W)))
