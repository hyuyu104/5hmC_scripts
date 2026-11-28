# Marginal cis-hmC-QTL summary statistics for OTTERS.
#
# For each peak on chromosome CHR, regress the 02b residualized 5hmC on every SNP within
# +/- 1 Mb (one SNP at a time) and emit OTTERS sst rows:
#     CHROM  POS  A1  A2  Zscore  TargetID  N
# A1 = PLINK-counted (effect) allele encoded in the .raw header (CHR:POS_ALLELE), matching
# the 02b EN feature convention; A2 = complementary allele from the .bim.
#
# The regression is computed in closed form and vectorised over all SNPs in a peak window
# (a per-SNP lm() loop would be ~10^9 fits genome-wide). Genotype extraction mirrors
# 02b/02_fit_en.R: one `plink --recode A` per batch of peaks over the bounding window.
#
# Env:
#   CHR         chromosome (set by SLURM array)
#   SAMPLE_SET  ALL (default) | MAP   -- MAP restricts to MAP samples for the 04 benchmark
suppressMessages(library(data.table))

CHR        <- as.integer(Sys.getenv("CHR", unset = NA))
SAMPLE_SET <- Sys.getenv("SAMPLE_SET", unset = "ALL")
BATCH_SIZE <- 100L
WIN        <- 1e6
stopifnot(!is.na(CHR), SAMPLE_SET %in% c("ALL", "MAP"))

base   <- "<PROJECT_DIR>"
b02    <- file.path(base, "01ENModel/02b_EN_ROSMAP/results")
outdir <- file.path(base, "04SummStats/01_qtl_sumstats/results", SAMPLE_SET)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
bfile  <- "<ROSMAP_DATA_DIR>/GRCh38_CrossMap_sort_miss01_uniq_871_id_nodup_hwe10_maf05_remove_33_duplicated_variants"

resid <- readRDS(file.path(b02, "pheno_residuals.rds"))      # samples x peaks
study <- fread(file.path(b02, "sample_study.tsv"))           # SpecimenID Study
peaks <- fread(file.path(b02, "peak_list.tsv"))[chr_num == CHR]
setorder(peaks, peak_start)
bim   <- fread(paste0(bfile, ".bim"),
               col.names = c("chr","snp","cm","pos","a1_bim","a2_bim"))
setkey(bim, snp)

keep_ids <- rownames(resid)
if (SAMPLE_SET == "MAP") keep_ids <- intersect(keep_ids, study[Study == "MAP", SpecimenID])

meta_cols <- c("FID","IID","PAT","MAT","SEX","PHENOTYPE")
n_batch   <- ceiling(nrow(peaks) / BATCH_SIZE)
out_rows  <- vector("list", nrow(peaks))
op        <- 0L

for (b in seq_len(n_batch)) {
  rows <- ((b - 1L) * BATCH_SIZE + 1L):min(b * BATCH_SIZE, nrow(peaks))
  pb   <- peaks[rows]
  lo   <- max(1L, min(pb$peak_start) - WIN); hi <- max(pb$peak_end) + WIN
  pref <- tempfile()
  system(sprintf("plink --bfile %s --chr %d --from-bp %d --to-bp %d --recode A --out %s --silent",
                 bfile, CHR, lo, hi, pref))
  rawf <- paste0(pref, ".raw")
  if (!file.exists(rawf)) next
  raw  <- fread(rawf)
  file.remove(list.files(dirname(pref), paste0("^", basename(pref)), full.names = TRUE))

  snp_cols <- setdiff(names(raw), meta_cols)
  if (length(snp_cols) < 1) next
  idm <- match(keep_ids, raw$IID); ok <- !is.na(idm)
  ids <- keep_ids[ok]
  if (length(ids) < 20) next
  G <- as.matrix(raw[idm[ok], ..snp_cols])                   # samples x window-SNPs

  hdr_sid <- sub("_[^_]*$", "", snp_cols)                    # "1:1065530"
  hdr_a1  <- sub(".*_", "", snp_cols)                        # counted/effect allele
  hdr_pos <- as.integer(sub(".*:", "", hdr_sid))

  # mean-impute NA dosages (column means), matching 02b
  cmean <- colMeans(G, na.rm = TRUE); cmean[!is.finite(cmean)] <- 0
  na <- which(is.na(G), arr.ind = TRUE)
  if (nrow(na)) G[na] <- cmean[na[, 2L]]

  for (k in seq_len(nrow(pb))) {
    pk    <- pb[k]
    inwin <- which(hdr_pos >= pk$peak_start - WIN & hdr_pos <= pk$peak_end + WIN)
    if (length(inwin) < 1) next
    y  <- resid[ids, pk$peak_id]
    cc <- is.finite(y)
    if (sum(cc) < 20) next
    yc <- y[cc] - mean(y[cc])
    Gs <- G[cc, inwin, drop = FALSE]
    Gc <- sweep(Gs, 2L, colMeans(Gs))
    Sxx <- colSums(Gc^2)
    good <- Sxx > 0
    if (!any(good)) next
    Gc <- Gc[, good, drop = FALSE]; Sxx <- Sxx[good]; cols <- inwin[good]
    Sxy  <- as.vector(crossprod(Gc, yc))
    beta <- Sxy / Sxx
    SSE  <- sum(yc^2) - Sxy^2 / Sxx
    dfree <- sum(cc) - 2L
    se   <- sqrt((SSE / dfree) / Sxx)
    z    <- beta / se                                        # Wald z (df ~ 869 -> ~normal)
    sid  <- hdr_sid[cols]; brow <- bim[sid]
    a2   <- fifelse(hdr_a1[cols] == brow$a1_bim, brow$a2_bim, brow$a1_bim)
    op <- op + 1L
    out_rows[[op]] <- data.table(CHROM = CHR, POS = hdr_pos[cols], A1 = hdr_a1[cols],
                                 A2 = a2, Zscore = z, TargetID = pk$peak_id, N = sum(cc))
  }
}

sst <- rbindlist(out_rows[seq_len(op)])
sst <- sst[!is.na(A2) & is.finite(Zscore)]
setorder(sst, CHROM, POS)
fwrite(sst, file.path(outdir, sprintf("sst_chr%d.txt", CHR)), sep = "\t")
cat(sprintf("[%s chr%d] %d peaks -> %d sst rows (%d peaks with >=1 SNP)\n",
            SAMPLE_SET, CHR, nrow(peaks), nrow(sst), uniqueN(sst$TargetID)))
