library(data.table)

CHR <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))
stopifnot(!is.na(CHR), CHR >= 1L, CHR <= 22L)

WKDIR      <- "<PROJECT_DIR>"
MODELS_DIR <- file.path(WKDIR, "data/01_en_peaks/models")
OUT_DIR    <- file.path(WKDIR, "02ADSP/01_geno_overlap/results")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

vcf_path <- function(chr) {
  v <- if (chr == 19L) ".v2." else "."
  sprintf(
    "<ADSP_GENO_DIR>/gcad.qc.compact_filtered.r4.wgs.36361.GATK.2023.06.06%sbiallelic.genotypes.chr%d.ALL.vcf.bgz",
    v, chr)
}

cat(sprintf("=== 01_check_overlap: chromosome %d ===\n", CHR))

# ── 1. Read model TSVs for peaks on this chromosome ──────────────────────────
# Peak IDs are C{chr:02d}P{index}; match by filename prefix
chr_pattern <- sprintf("^C%02dP", CHR)
model_files <- list.files(MODELS_DIR,
                          pattern = paste0(chr_pattern, ".*_elastic_net_model\\.tsv$"),
                          full.names = TRUE)
cat(sprintf("Model files for chr%d: %d\n", CHR, length(model_files)))

if (length(model_files) == 0L) {
  cat("No model files — saving empty result.\n")
  saveRDS(list(per_peak = data.table(), overlap = data.table()),
          file.path(OUT_DIR, sprintf("chr%02d_snp_raw.rds", CHR)))
  quit(status = 0)
}

model_list <- lapply(model_files, function(f) {
  tryCatch(fread(f), error = function(e) {
    warning(sprintf("Cannot read %s: %s", basename(f), conditionMessage(e)))
    NULL
  })
})
model_list <- Filter(Negate(is.null), model_list)

all_models <- rbindlist(model_list, fill = TRUE)
snp_dt <- all_models[model_component == "snp"]
cat(sprintf("SNP rows: %d\n", nrow(snp_dt)))

if (nrow(snp_dt) == 0L) {
  saveRDS(list(per_peak = data.table(), overlap = data.table()),
          file.path(OUT_DIR, sprintf("chr%02d_snp_raw.rds", CHR)))
  quit(status = 0)
}

# ── 2. Parse feature: "19:60165_A" → CHROM_int, POS, effect_allele ───────────
parts <- strsplit(snp_dt$feature, "[:_]")
snp_dt[, CHROM_int     := as.integer(vapply(parts, `[[`, character(1L), 1L))]
snp_dt[, POS           := as.integer(vapply(parts, `[[`, character(1L), 2L))]
snp_dt[, effect_allele := toupper(vapply(parts, `[[`, character(1L), 3L))]

per_peak <- snp_dt[, .(peak_id, feature, CHROM_int, POS, effect_allele)]
uniq_snps <- unique(snp_dt[, .(feature, CHROM_int, POS, effect_allele)])
cat(sprintf("Unique SNPs on chr%d: %d\n", CHR, nrow(uniq_snps)))

# ── 3. Query ADSP VCF for site info ──────────────────────────────────────────
vcf <- vcf_path(CHR)
regions_tmp <- tempfile(fileext = ".txt")
fwrite(data.table(
  CHROM = paste0("chr", CHR),
  START = uniq_snps$POS,
  END   = uniq_snps$POS
), regions_tmp, sep = "\t", col.names = FALSE)

cmd <- sprintf(
  "bcftools view -G -R %s %s 2>/dev/null | bcftools query -f '%%CHROM\\t%%POS\\t%%REF\\t%%ALT\\n'",
  regions_tmp, vcf)

sites <- tryCatch(
  fread(cmd = cmd, col.names = c("CHROM", "POS", "VCF_REF", "VCF_ALT"),
        colClasses = list(character = 1:4)),
  error = function(e) {
    warning(sprintf("bcftools query failed for chr%d: %s", CHR, conditionMessage(e)))
    data.table(CHROM = character(), POS = character(),
               VCF_REF = character(), VCF_ALT = character())
  }
)
unlink(regions_tmp)

# ── 4. Join and build overlap table ──────────────────────────────────────────
if (nrow(sites) > 0L) {
  sites[, CHROM_int := CHR]
  sites[, POS       := as.integer(POS)]
  sites <- sites[, .SD[1L], by = POS]   # deduplicate
  sites[, VCF_REF := toupper(VCF_REF)]
  sites[, VCF_ALT := toupper(VCF_ALT)]
  vcf_sites <- sites[, .(CHROM_int, POS, VCF_REF, VCF_ALT)]
} else {
  vcf_sites <- data.table(CHROM_int = integer(), POS = integer(),
                          VCF_REF = character(), VCF_ALT = character())
}

overlap <- merge(uniq_snps, vcf_sites, by = c("CHROM_int", "POS"), all.x = TRUE)
overlap[, in_vcf := !is.na(VCF_REF)]

n_found <- sum(overlap$in_vcf)
cat(sprintf("chr%d: %d / %d unique SNPs found in ADSP VCF\n", CHR, n_found, nrow(overlap)))

# ── 5. Save per-chromosome result ─────────────────────────────────────────────
saveRDS(list(per_peak = per_peak, overlap = overlap),
        file.path(OUT_DIR, sprintf("chr%02d_snp_raw.rds", CHR)))
cat("Done.\n")
