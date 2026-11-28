library(data.table)

WKDIR   <- "<PROJECT_DIR>"
OUT_DIR <- file.path(WKDIR, "02ADSP/01_geno_overlap/results")

cat("=== 03_check_orientation: REF/ALT orientation for VCF-present SNPs ===\n")

snp_ov  <- fread(file.path(OUT_DIR, "snp_overlap.tsv"))
present <- snp_ov[in_vcf == TRUE]
cat(sprintf("VCF-present SNPs: %d\n", nrow(present)))

# Uppercase (01 already does this, but be defensive)
present[, effect_allele := toupper(effect_allele)]
present[, VCF_REF       := toupper(VCF_REF)]
present[, VCF_ALT       := toupper(VCF_ALT)]

# Classify orientation
present[, orientation := fcase(
  effect_allele == VCF_ALT, "match_alt",
  effect_allele == VCF_REF, "match_ref",
  default = "mismatch"
)]
present[, flip_applied := orientation == "match_ref"]

# Strand-ambiguous: A/T or C/G pair between effect_allele and VCF_REF
is_ambiguous <- function(a, b) {
  pair <- paste(pmin(a, b), pmax(a, b), sep = "")
  pair %in% c("AT", "CG")
}
present[, strand_ambiguous := is_ambiguous(effect_allele, VCF_REF)]

out <- present[, .(feature, CHROM_int, POS, effect_allele, VCF_REF, VCF_ALT,
                   orientation, flip_applied, strand_ambiguous)]
setorder(out, CHROM_int, POS)
fwrite(out, file.path(OUT_DIR, "orientation_check.tsv"), sep = "\t")

cat(sprintf("\nOrientation summary:\n"))
cat(sprintf("  match_alt  (no flip):     %d\n", sum(out$orientation == "match_alt")))
cat(sprintf("  match_ref  (flip needed): %d\n", sum(out$orientation == "match_ref")))
cat(sprintf("  mismatch   (excluded):    %d\n", sum(out$orientation == "mismatch")))
cat(sprintf("  strand_ambiguous (flagged): %d\n", sum(out$strand_ambiguous)))
cat("orientation_check.tsv written.\nDone.\n")
