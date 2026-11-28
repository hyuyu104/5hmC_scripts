library(data.table)

CHR <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))
stopifnot(!is.na(CHR), CHR >= 1L, CHR <= 22L)

WKDIR    <- "<PROJECT_DIR>"
OUT_DIR  <- file.path(WKDIR, "02ADSP/01_geno_overlap/results")
DOSE_DIR <- file.path(OUT_DIR, "dosage")
dir.create(DOSE_DIR, recursive = TRUE, showWarnings = FALSE)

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

cat(sprintf("=== 04_extract_dosage: chromosome %d ===\n", CHR))

vcf <- vcf_path(CHR)

# ── 1. SNPs to extract (non-mismatch orientation) ─────────────────────────────
orient  <- fread(file.path(OUT_DIR, "orientation_check.tsv"))
chr_snps <- orient[CHROM_int == CHR & orientation != "mismatch"]
cat(sprintf("SNPs to extract on chr%d: %d\n", CHR, nrow(chr_snps)))

if (nrow(chr_snps) == 0L) {
  cat(sprintf("No usable SNPs on chr%d — saving empty RDS.\n", CHR))
  saveRDS(
    list(dosage = NULL, snp_info = data.table(), peak_stats = data.table()),
    file.path(DOSE_DIR, sprintf("chr%02d_dosage.rds", CHR))
  )
  quit(status = 0)
}

# ── 2. Identify white VCF sample IDs ─────────────────────────────────────────
white_subj <- fread(file.path(OUT_DIR, "white_samples.tsv"))$SUBJID

vcf_ids <- fread(cmd = sprintf("bcftools query -l %s", vcf), header = FALSE)$V1
# Truncate: "X-XXX-XX000000-BL-..." → "X-XXX-XX000000" (first 3 hyphen fields)
trunc_ids <- sub("^(([^-]+-){2}[^-]+).*", "\\1", vcf_ids)
keep      <- trunc_ids %in% white_subj
white_vcf_ids  <- vcf_ids[keep]
white_subj_ids <- trunc_ids[keep]
# Keep only the first VCF entry per truncated ID (some subjects appear twice)
keep_first     <- !duplicated(white_subj_ids)
white_vcf_ids  <- white_vcf_ids[keep_first]
white_subj_ids <- white_subj_ids[keep_first]
cat(sprintf("White VCF samples: %d / %d (after dedup: %d unique)\n",
            sum(keep), length(vcf_ids), length(white_vcf_ids)))

# ── 3. Write temp files ───────────────────────────────────────────────────────
samples_tmp <- file.path(OUT_DIR, sprintf("tmp_chr%02d_samples.txt", CHR))
regions_tmp <- file.path(OUT_DIR, sprintf("tmp_chr%02d_regions.txt", CHR))

fwrite(data.table(white_vcf_ids), samples_tmp, col.names = FALSE)
fwrite(data.table(
  CHROM = paste0("chr", CHR),
  START = chr_snps$POS,
  END   = chr_snps$POS
), regions_tmp, sep = "\t", col.names = FALSE)

# ── 4. Extract GT from VCF ────────────────────────────────────────────────────
n_samp    <- length(white_vcf_ids)
col_names <- c("CHROM", "POS", "REF", "ALT", white_vcf_ids)

cmd <- sprintf(
  "bcftools view -S %s -R %s %s 2>/dev/null | bcftools query -f '%%CHROM\\t%%POS\\t%%REF\\t%%ALT[\\t%%GT]\\n'",
  samples_tmp, regions_tmp, vcf)

gt_raw <- tryCatch(
  fread(cmd = cmd, header = FALSE, col.names = col_names,
        colClasses = list(character = 1:(4L + n_samp))),
  error = function(e) {
    warning(sprintf("bcftools extraction failed for chr%d: %s", CHR, conditionMessage(e)))
    NULL
  }
)

unlink(c(samples_tmp, regions_tmp))

if (is.null(gt_raw) || nrow(gt_raw) == 0L) {
  cat("No genotype rows returned — saving empty RDS.\n")
  saveRDS(
    list(dosage = NULL, snp_info = data.table(), peak_stats = data.table()),
    file.path(DOSE_DIR, sprintf("chr%02d_dosage.rds", CHR))
  )
  quit(status = 0)
}
cat(sprintf("VCF rows extracted: %d\n", nrow(gt_raw)))

# Deduplicate by POS (keep first row)
gt_raw[, POS := as.integer(POS)]
gt_raw <- gt_raw[, .SD[1L], by = POS]

# ── 5. Convert GT → integer dosage matrix ────────────────────────────────────
gt_mat   <- as.matrix(gt_raw[, -(1:4), with = FALSE])
dose_mat <- matrix(NA_integer_, nrow = nrow(gt_mat), ncol = ncol(gt_mat))
for (j in seq_len(ncol(gt_mat)))
  dose_mat[, j] <- gt_to_dosage(gt_mat[, j])

# ── 6. Match VCF rows to orientation_check; apply flip ───────────────────────
snp_idx <- match(gt_raw$POS, chr_snps$POS)
valid   <- !is.na(snp_idx)

dose_mat  <- dose_mat[valid, , drop = FALSE]
snp_match <- chr_snps[snp_idx[valid]]

flip_rows <- which(snp_match$flip_applied)
n_flipped <- length(flip_rows)
if (n_flipped > 0L) {
  flipped_block <- dose_mat[flip_rows, , drop = FALSE]
  flipped_block[!is.na(flipped_block)] <- 2L - flipped_block[!is.na(flipped_block)]
  dose_mat[flip_rows, ] <- flipped_block
}

rownames(dose_mat) <- snp_match$feature
colnames(dose_mat) <- white_subj_ids
storage.mode(dose_mat) <- "integer"

# ── 7. Build snp_info ─────────────────────────────────────────────────────────
snp_info <- data.table(
  feature      = snp_match$feature,
  CHROM        = paste0("chr", CHR),
  POS          = snp_match$POS,
  REF          = snp_match$VCF_REF,
  ALT          = snp_match$VCF_ALT,
  flip_applied = snp_match$flip_applied
)

# ── 8. Build peak_stats ───────────────────────────────────────────────────────
per_peak   <- fread(file.path(OUT_DIR, "model_snps_per_peak.tsv"))
snp_ov     <- fread(file.path(OUT_DIR, "snp_overlap.tsv"))
orient_all <- fread(file.path(OUT_DIR, "orientation_check.tsv"))

chr_pp <- per_peak[CHROM_int == CHR]
if (nrow(chr_pp) > 0L) {
  chr_pp <- merge(chr_pp, snp_ov[, .(feature, in_vcf)],
                  by = "feature", all.x = TRUE)
  chr_pp[is.na(in_vcf), in_vcf := FALSE]

  chr_pp <- merge(chr_pp,
                  orient_all[CHROM_int == CHR, .(feature, orientation, flip_applied)],
                  by = "feature", all.x = TRUE)

  peak_stats <- chr_pp[, .(
    n_in_model        = .N,
    n_in_vcf          = sum(in_vcf),
    n_flipped         = sum(flip_applied == TRUE, na.rm = TRUE),
    n_allele_mismatch = sum(in_vcf == TRUE & orientation == "mismatch", na.rm = TRUE),
    prop_missing      = sum(!in_vcf) / .N
  ), by = peak_id]
} else {
  peak_stats <- data.table(
    peak_id = character(), n_in_model = integer(), n_in_vcf = integer(),
    n_flipped = integer(), n_allele_mismatch = integer(), prop_missing = numeric()
  )
}

# ── 9. Save RDS ───────────────────────────────────────────────────────────────
out_rds <- file.path(DOSE_DIR, sprintf("chr%02d_dosage.rds", CHR))
saveRDS(list(dosage = dose_mat, snp_info = snp_info, peak_stats = peak_stats), out_rds)

cat(sprintf("chr%d: %d SNPs x %d samples; %d flipped; saved to %s\n",
            CHR, nrow(dose_mat), ncol(dose_mat), n_flipped, out_rds))
cat("Done.\n")
