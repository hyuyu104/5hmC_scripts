library(data.table)

CHR <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))
stopifnot(!is.na(CHR), CHR >= 1L, CHR <= 22L)

WKDIR   <- "<PROJECT_DIR>"
OUT_DIR <- file.path(WKDIR, "02ADSP/03_assoc_one_step/results")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

out_rds <- file.path(OUT_DIR, sprintf("chr%02d_pred.rds", CHR))
if (file.exists(out_rds)) {
  cat(sprintf("chr%d: output already exists — skipping.\n", CHR))
  quit(status = 0)
}

cat(sprintf("=== 03_predict_chr: chromosome %d ===\n", CHR))

vcf_path <- function(chr) {
  v <- if (chr == 19L) ".v2." else "."
  sprintf(
    "<ADSP_GENO_DIR>/gcad.qc.compact_filtered.r4.wgs.36361.GATK.2023.06.06%sbiallelic.genotypes.chr%d.ALL.vcf.bgz",
    v, chr)
}

gt_to_dosage <- function(gt_vec) {
  vapply(gt_vec, function(g) {
    if (is.na(g) || g %in% c(".", "./.", ".|.")) return(NA_integer_)
    alleles <- strsplit(g, "[/|]")[[1L]]
    if (any(alleles == ".")) return(NA_integer_)
    as.integer(sum(alleles == "1"))
  }, integer(1L))
}

chr_prefix <- sprintf("C%02dP", CHR)

# ── 1. Load model/norm lookup (chr-filtered) ──────────────────────────────────
cat("Loading model/norm lookup...\n")
mn        <- readRDS(file.path(OUT_DIR, "models_norms.rds"))
model_chr <- mn$models[startsWith(peak_id, chr_prefix)]
norm_chr  <- mn$norm[startsWith(peak_id, chr_prefix)]
rm(mn); gc()

chr_peaks <- unique(model_chr$peak_id)
cat(sprintf("Peaks on chr%d: %d\n", CHR, length(chr_peaks)))

snp_rows <- model_chr[model_component == "snp"]
if (length(chr_peaks) == 0L || nrow(snp_rows) == 0L) {
  cat("No peaks or SNPs — saving empty RDS.\n")
  saveRDS(matrix(numeric(0), nrow = 0L, ncol = 0L), out_rds)
  quit(status = 0)
}

# ── 2. Parse feature strings → POS + effect_allele ───────────────────────────
# Feature format: "CHR:POS_ALLELE" e.g. "19:60165_A"
parts <- strsplit(snp_rows$feature, "[:_]")
snp_rows[, POS           := as.integer(vapply(parts, `[[`, character(1L), 2L))]
snp_rows[, effect_allele := toupper(vapply(parts, `[[`, character(1L), 3L))]
uniq_snps <- unique(snp_rows[, .(feature, POS, effect_allele)])
cat(sprintf("Unique SNPs on chr%d: %d\n", CHR, nrow(uniq_snps)))

# ── 3. White VCF samples ──────────────────────────────────────────────────────
white_subj <- fread(file.path(OUT_DIR, "white_samples.tsv"))$SUBJID
vcf        <- vcf_path(CHR)
vcf_ids    <- fread(cmd = sprintf("bcftools query -l %s", vcf), header = FALSE)$V1
trunc_ids  <- sub("^(([^-]+-){2}[^-]+).*", "\\1", vcf_ids)
keep       <- trunc_ids %in% white_subj
white_vcf_ids  <- vcf_ids[keep]
white_subj_ids <- trunc_ids[keep]
# Keep only the first VCF entry per truncated ID (some subjects appear twice)
keep_first     <- !duplicated(white_subj_ids)
white_vcf_ids  <- white_vcf_ids[keep_first]
white_subj_ids <- white_subj_ids[keep_first]
cat(sprintf("White VCF samples: %d / %d (after dedup: %d unique)\n",
            sum(keep), length(vcf_ids), length(white_subj_ids)))

# ── 4. Extract GT + site info from VCF in one bcftools call ──────────────────
samples_tmp <- file.path(OUT_DIR, sprintf("tmp_chr%02d_samples.txt", CHR))
regions_tmp <- file.path(OUT_DIR, sprintf("tmp_chr%02d_regions.txt", CHR))

fwrite(data.table(white_vcf_ids), samples_tmp, col.names = FALSE)
fwrite(data.table(
  CHROM = paste0("chr", CHR),
  START = uniq_snps$POS,
  END   = uniq_snps$POS
), regions_tmp, sep = "\t", col.names = FALSE)

n_samp    <- length(white_vcf_ids)
col_names <- c("CHROM", "POS", "REF", "ALT", white_vcf_ids)

cmd <- sprintf(
  "bcftools view -S %s -R %s %s 2>/dev/null | bcftools query -f '%%CHROM\\t%%POS\\t%%REF\\t%%ALT[\\t%%GT]\\n'",
  samples_tmp, regions_tmp, vcf)

gt_raw <- tryCatch(
  fread(cmd = cmd, header = FALSE, col.names = col_names,
        colClasses = "character"),
  error = function(e) {
    warning(sprintf("bcftools failed for chr%d: %s", CHR, conditionMessage(e)))
    NULL
  }
)

unlink(c(samples_tmp, regions_tmp))

if (is.null(gt_raw) || nrow(gt_raw) == 0L) {
  cat("No genotype rows returned — saving empty RDS.\n")
  saveRDS(matrix(numeric(0), nrow = 0L, ncol = 0L), out_rds)
  quit(status = 0)
}
cat(sprintf("VCF rows extracted: %d\n", nrow(gt_raw)))

# ── 5. Deduplicate by POS, join to uniq_snps ─────────────────────────────────
gt_raw[, POS := as.integer(POS)]
gt_raw <- gt_raw[, .SD[1L], by = POS]

snp_idx <- match(gt_raw$POS, uniq_snps$POS)
valid   <- !is.na(snp_idx)
gt_raw  <- gt_raw[valid]
snp_v   <- uniq_snps[snp_idx[valid]]

# ── 6. Determine orientation in memory (REF/ALT from query output) ────────────
effect_allele <- snp_v$effect_allele          # already uppercased above
vcf_ref       <- toupper(gt_raw$REF)
vcf_alt       <- toupper(gt_raw$ALT)

orientation  <- fifelse(effect_allele == vcf_alt, "match_alt",
                fifelse(effect_allele == vcf_ref, "match_ref", "mismatch"))
flip_applied <- orientation == "match_ref"
keep_rows    <- orientation != "mismatch"

gt_raw       <- gt_raw[keep_rows]
snp_v        <- snp_v[keep_rows]
flip_applied <- flip_applied[keep_rows]

cat(sprintf("Orientation: %d match_alt, %d match_ref (flip), %d mismatch (dropped)\n",
            sum(orientation == "match_alt"), sum(orientation == "match_ref"),
            sum(orientation == "mismatch")))

if (nrow(gt_raw) == 0L) {
  cat("No usable SNPs after orientation filter — saving empty RDS.\n")
  saveRDS(matrix(numeric(0), nrow = 0L, ncol = 0L), out_rds)
  quit(status = 0)
}

# ── 7. Convert GT → integer dosage; apply flip ───────────────────────────────
gt_mat   <- as.matrix(gt_raw[, -(1:4), with = FALSE])
dose_mat <- matrix(NA_integer_, nrow = nrow(gt_mat), ncol = ncol(gt_mat))
for (j in seq_len(ncol(gt_mat)))
  dose_mat[, j] <- gt_to_dosage(gt_mat[, j])
rm(gt_mat); gc()

flip_rows <- which(flip_applied)
if (length(flip_rows) > 0L) {
  blk <- dose_mat[flip_rows, , drop = FALSE]
  blk[!is.na(blk)] <- 2L - blk[!is.na(blk)]
  dose_mat[flip_rows, ] <- blk
}
storage.mode(dose_mat) <- "numeric"
rownames(dose_mat) <- snp_v$feature
colnames(dose_mat) <- white_subj_ids
cat(sprintf("Dosage matrix: %d SNPs × %d samples; %d flipped\n",
            nrow(dose_mat), ncol(dose_mat), length(flip_rows)))

# ── 8. Predict per peak ───────────────────────────────────────────────────────
pred_mat <- matrix(NA_real_, nrow = length(chr_peaks), ncol = length(white_subj_ids),
                   dimnames = list(chr_peaks, white_subj_ids))
n_predicted <- 0L
n_skipped   <- 0L

for (pid in chr_peaks) {
  m           <- model_chr[.(pid)]
  intercept_r <- m[model_component == "intercept"]
  snp_m       <- m[model_component == "snp"]

  if (nrow(intercept_r) == 0L || nrow(snp_m) == 0L) { n_skipped <- n_skipped + 1L; next }
  intercept_v <- intercept_r$coefficient[1L]

  n_peak <- norm_chr[.(pid)]
  avail  <- intersect(snp_m$feature, rownames(dose_mat))
  avail  <- intersect(avail, n_peak$feature)
  if (length(avail) <= 1L) { n_skipped <- n_skipped + 1L; next }

  n_sub    <- n_peak[match(avail, n_peak$feature)]
  col_mean <- n_sub$col_mean
  col_sd   <- n_sub$col_sd
  col_mean[is.na(col_mean)]                 <- 0
  col_sd[!is.finite(col_sd) | col_sd == 0] <- 1

  X     <- dose_mat[avail, , drop = FALSE]
  X_std <- sweep(sweep(X, 1, col_mean, "-"), 1, col_sd, "/")
  X_std[is.na(X_std)] <- 0

  coeff_vec       <- snp_m$coefficient[match(avail, snp_m$feature)]
  pred_mat[pid, ] <- intercept_v + colSums(coeff_vec * X_std)
  n_predicted     <- n_predicted + 1L
}

cat(sprintf("Peaks predicted: %d | Skipped: %d\n", n_predicted, n_skipped))

# ── 9. Save ───────────────────────────────────────────────────────────────────
saveRDS(pred_mat, out_rds)
cat(sprintf("Saved: %s  [%d peaks × %d samples]\n",
            out_rds, nrow(pred_mat), ncol(pred_mat)))
cat("Done.\n")
