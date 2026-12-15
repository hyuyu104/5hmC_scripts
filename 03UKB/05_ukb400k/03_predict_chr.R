## 03_predict_chr.R  (SLURM array 1-22)
## Predict 5hmC for the analysis sample from the ROSMAP EN models, with
## imputation-quality filtering of the model SNPs.
##
## Same scoring as 02_bmi_assoc/02_predict_chr.R (hg19 query via the 00_liftover
## map, two-allele harmonisation, standardisation with the ROSMAP training
## col_mean/col_sd, missing -> training mean = zero contribution), plus:
##   * imputation QC: a model SNP is used only if its UKB imputed record
##     (ukb_mfi_chr*_v3.txt, matched on position + allele pair) has
##     INFO > 0.8 and MAF > 0.05 (Rowland et al. 2022: "Rsq > 0.8, MAF > 0.05").
##     A dropped SNP contributes zero, as for SNPs absent from UKB.
##   * SNPs are processed in chunks so ~450k samples fit in memory.
## Outputs (results/pred/): chr%02d_pred.rds  [peaks x samples]
##                          chr%02d_snps_used.txt, chr%02d_snp_qc.tsv, chr%02d_snp_info.tsv

suppressMessages(library(data.table))

CHR <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))
stopifnot(!is.na(CHR), CHR >= 1L, CHR <= 22L)

WKDIR      <- "<PROJECT_DIR>"
TASK       <- file.path(WKDIR, "03UKB/05_ukb400k")
OUT_DIR    <- file.path(TASK, "results/pred")
MN_F       <- file.path(WKDIR, "03UKB/02_bmi_assoc/results/models_norms.rds")
MAP_F      <- file.path(WKDIR, "03UKB/00_liftover/results/model_snps_hg19.rds")
KEEP_F     <- file.path(TASK, "results/regenie_keep.txt")
BGENIX     <- path.expand("bgenix")
BGEN_DIR   <- "<UKB_IMPUTED_DIR>"
MFI_DIR    <- "<UKB_MFI_DIR>"
SAMPLE_DIR <- "<UKB_SAMPLE_DIR>"
INFO_MIN   <- 0.8
MAF_MIN    <- 0.05
CHUNK      <- 1000L
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

out_rds  <- file.path(OUT_DIR, sprintf("chr%02d_pred.rds", CHR))
used_out <- file.path(OUT_DIR, sprintf("chr%02d_snps_used.txt", CHR))
qc_out   <- file.path(OUT_DIR, sprintf("chr%02d_snp_qc.tsv", CHR))
if (file.exists(out_rds)) { cat("exists - skipping\n"); quit(status = 0) }
cat(sprintf("=== 03_predict_chr: chromosome %d ===\n", CHR))

bgen_file <- file.path(BGEN_DIR, sprintf("ukb_imp_chr%d_v3.bgen", CHR))
samp_file <- file.path(SAMPLE_DIR, sprintf("ukb<UKB_APP_ID>_imp_chr%d_v3_s<UKB_SAMPLE_N>.sample", CHR))
chr_label <- sprintf("%02d", CHR)
comp      <- c(A = "T", T = "A", C = "G", G = "C")
akey      <- function(pos, x, y) paste(pos, pmin(x, y), pmax(x, y))

## ── 1. models / norms for this chromosome ───────────────────────────────────
mn        <- readRDS(MN_F)
pref      <- sprintf("C%02dP", CHR)
model_chr <- mn$models[startsWith(peak_id, pref)]
norm_chr  <- mn$norm[startsWith(peak_id, pref)]
rm(mn); invisible(gc())
setkey(model_chr, peak_id); setkey(norm_chr, peak_id)
peaks <- unique(model_chr$peak_id)
snp_m <- model_chr[model_component == "snp"]
icpt  <- model_chr[model_component == "intercept", .(coefficient = coefficient[1]), by = peak_id]
cat(sprintf("Peaks: %d | model SNP features: %d\n", length(peaks), uniqueN(snp_m$feature)))

## ── 2. hg19 map + imputation QC ─────────────────────────────────────────────
smap <- readRDS(MAP_F)[chr == CHR & feature %in% snp_m$feature]
smap <- smap[!is.na(other_allele)]
mfi  <- fread(file.path(MFI_DIR, sprintf("ukb_mfi_chr%d_v3.txt", CHR)), header = FALSE,
              col.names = c("alt_id", "rsid", "pos", "a1", "a2", "maf", "minor", "info"))
mfi  <- mfi[pos %in% smap$pos_hg19]          # SNVs and indels, as in 02_bmi_assoc
mfi[, key := akey(pos, a1, a2)]
smap[, key_d := akey(pos_hg19, effect_allele, other_allele)]
smap[, key_c := akey(pos_hg19, comp[effect_allele], comp[other_allele])]
smap[, mfi_row := match(key_d, mfi$key)]
smap[is.na(mfi_row), mfi_row := match(key_c, mfi$key)]
smap[, `:=`(info = mfi$info[mfi_row], maf = mfi$maf[mfi_row])]
pass_keys <- mfi[info > INFO_MIN & maf > MAF_MIN, key]
qc <- data.table(chr = CHR,
                 n_model_snps = uniqueN(snp_m$feature),
                 n_hg19_mapped = nrow(smap),
                 n_in_ukb = sum(!is.na(smap$mfi_row)),
                 n_info_le_0.8 = sum(smap$info <= INFO_MIN, na.rm = TRUE),
                 n_maf_le_0.05 = sum(smap$info > INFO_MIN & smap$maf <= MAF_MIN, na.rm = TRUE),
                 n_pass = sum(smap$info > INFO_MIN & smap$maf > MAF_MIN, na.rm = TRUE),
                 info_median = median(smap$info, na.rm = TRUE))
fwrite(smap[, .(feature, pos_hg19, info, maf, pass = !is.na(info) & info > INFO_MIN & maf > MAF_MIN)],
       file.path(OUT_DIR, sprintf("chr%02d_snp_info.tsv", CHR)), sep = "\t")
smap <- smap[!is.na(info) & info > INFO_MIN & maf > MAF_MIN]
setkey(smap, pos_hg19)
print(qc)

## ── 3. sample list ──────────────────────────────────────────────────────────
keep_eids <- fread(KEEP_F, header = FALSE)$V1
bgen_ids  <- fread(samp_file, skip = 2L, select = 1L, col.names = "eid")$eid
keep_eids <- bgen_ids[bgen_ids %in% keep_eids]      # .sample order = plink2 output order
tmp_keep  <- file.path(OUT_DIR, sprintf("tmp_chr%02d_keep.txt", CHR))
fwrite(data.table(keep_eids, keep_eids), tmp_keep, sep = " ", col.names = FALSE)
cat(sprintf("Samples: %d\n", length(keep_eids)))

## ── 4. accumulate predictions chunk by chunk ────────────────────────────────
acc    <- matrix(0, nrow = length(peaks), ncol = length(keep_eids),
                 dimnames = list(peaks, as.character(keep_eids)))
n_used <- setNames(integer(length(peaks)), peaks)
used   <- character(0)
upos   <- unique(smap$pos_hg19)
chunks <- split(upos, ceiling(seq_along(upos) / CHUNK))
tmp    <- file.path(OUT_DIR, sprintf("tmp_chr%02d", CHR))

for (ci in seq_along(chunks)) {
  pos <- chunks[[ci]]
  sh  <- paste0(tmp, ".sh")
  writeLines(c("#!/bin/bash", sprintf("%s -g %s -i %s.bgi %s > %s.bgen", BGENIX, bgen_file, bgen_file,
               paste(sprintf("-incl-range %s:%d-%d", chr_label, pos, pos), collapse = " "), tmp)), sh)
  stopifnot(system(sprintf("bash %s 2> /dev/null", sh)) == 0L)
  stopifnot(system(sprintf(
    "plink2 --bgen %s.bgen ref-first --sample %s --keep %s --export A-transpose --out %s --silent",
    tmp, samp_file, tmp_keep, tmp)) == 0L)
  traw <- fread(paste0(tmp, ".traw"), colClasses = list(character = 1:6))
  unlink(paste0(tmp, c(".sh", ".bgen", ".traw", ".log")))
  samp_cols <- names(traw)[-(1:6)]
  ids <- as.integer(sub("^(\\d+)_\\d+$", "\\1", samp_cols))
  stopifnot(identical(ids, keep_eids))
  traw[, POS := as.integer(POS)]
  u1 <- toupper(traw$COUNTED); u2 <- toupper(traw$ALT)

  ## harmonise each traw row to every model SNP at that position
  rows <- smap[, .(feature, pos_hg19, effect_allele, other_allele)]
  hit  <- merge(data.table(r = seq_len(nrow(traw)), pos_hg19 = traw$POS, u1 = u1, u2 = u2),
                rows, by = "pos_hg19", allow.cartesian = TRUE)
  ea <- hit$effect_allele; oa <- hit$other_allele
  sm <- paste(pmin(ea, oa), pmax(ea, oa)); su <- paste(pmin(hit$u1, hit$u2), pmax(hit$u1, hit$u2))
  smc <- paste(pmin(comp[ea], comp[oa]), pmax(comp[ea], comp[oa]))
  direct <- sm == su; flipped <- !direct & smc == su
  ea_u <- ifelse(flipped, comp[ea], ea)
  hit[, ok := (direct | flipped) & (ea_u == u1 | ea_u == u2)]
  hit[, flip := ea_u == u2]
  hit <- hit[ok == TRUE & akey(pos_hg19, u1, u2) %in% pass_keys]
  hit <- hit[!duplicated(feature)]
  if (nrow(hit) == 0L) { rm(traw); next }

  D <- as.matrix(traw[hit$r, ..samp_cols]); rm(traw)
  fr <- which(hit$flip); if (length(fr)) D[fr, ] <- 2 - D[fr, ]
  rownames(D) <- hit$feature
  used <- c(used, hit$feature)

  ## per-peak standardised weights: w = coef / sd ; offset = -sum(w * mean)
  sm_c <- snp_m[feature %in% hit$feature]
  nm   <- norm_chr[sm_c[, .(peak_id, feature)], on = c("peak_id", "feature")]
  sm_c[, `:=`(m = nm$col_mean, s = nm$col_sd)]
  sm_c[is.na(m), m := 0]; sm_c[!is.finite(s) | s == 0, s := 1]
  sm_c[, w := coefficient / s]
  ## missing dosage -> training mean of that SNP (zero contribution)
  if (anyNA(D)) {
    mrow <- sm_c[, .(m = m[1]), by = feature][match(rownames(D), feature), m]
    for (k in which(rowSums(is.na(D)) > 0)) D[k, is.na(D[k, ])] <- mrow[k]
  }
  W <- matrix(0, nrow = length(peaks), ncol = nrow(D), dimnames = list(peaks, rownames(D)))
  W[cbind(match(sm_c$peak_id, peaks), match(sm_c$feature, rownames(D)))] <- sm_c$w
  off <- sm_c[, .(o = -sum(w * m)), by = peak_id]
  acc <- acc + W %*% D
  acc[off$peak_id, ] <- acc[off$peak_id, ] + off$o
  cnt <- sm_c[, .N, by = peak_id]
  n_used[cnt$peak_id] <- n_used[cnt$peak_id] + cnt$N
  rm(D, W); invisible(gc())
  cat(sprintf("  chunk %d/%d: %d SNPs used\n", ci, length(chunks), nrow(hit)))
}
unlink(tmp_keep)

## ── 5. intercept; peaks with <= 1 usable SNP -> NA (as in 02_bmi_assoc) ─────
acc[icpt$peak_id, ] <- acc[icpt$peak_id, ] + icpt$coefficient
bad <- names(n_used)[n_used <= 1L | !names(n_used) %in% icpt$peak_id]
if (length(bad)) acc[bad, ] <- NA_real_
qc[, `:=`(n_used = length(unique(used)), n_peaks = length(peaks),
          n_peaks_predicted = length(peaks) - length(bad))]
fwrite(qc, qc_out, sep = "\t")
writeLines(unique(used), used_out)
saveRDS(acc, out_rds)
cat(sprintf("Saved %s [%d peaks x %d samples]; %d peaks skipped\nDone.\n",
            out_rds, nrow(acc), ncol(acc), length(bad)))
