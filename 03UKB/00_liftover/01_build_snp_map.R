library(data.table)
suppressMessages({ library(rtracklayer); library(GenomicRanges) })

WKDIR     <- "<PROJECT_DIR>"
OUT_DIR   <- file.path(WKDIR, "03UKB/00_liftover/results")
MODEL_DIR <- file.path(WKDIR, "data/01_en_peaks/models")
BIM       <- paste0("<ROSMAP_DATA_DIR>/",
                    "GRCh38_CrossMap_sort_miss01_uniq_871_id_nodup_hwe10_maf05_remove_33_duplicated_variants.bim")
CHAIN     <- file.path(OUT_DIR, "hg38ToHg19.over.chain")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

out_rds <- file.path(OUT_DIR, "model_snps_hg19.rds")
if (file.exists(out_rds)) { cat("Output already exists — skipping.\n"); quit(status = 0) }
stopifnot(file.exists(CHAIN), file.exists(BIM))

cat("=== 01_build_snp_map: hg38->hg19 + two-allele lookup ===\n")

# -- 1. Union of unique model SNP features ------------------------------------
mf <- list.files(MODEL_DIR, pattern = "_elastic_net_model\\.tsv$", full.names = TRUE)
if (length(mf) == 0L) stop("No model files in ", MODEL_DIR)
ma  <- rbindlist(lapply(mf, fread))
snp <- unique(ma[model_component == "snp", .(feature)])
p <- tstrsplit(snp$feature, "[:_]")
snp[, chr           := as.integer(p[[1]])]
snp[, pos_hg38      := as.integer(p[[2]])]
snp[, effect_allele := toupper(p[[3]])]
snp <- snp[!is.na(chr) & chr >= 1L & chr <= 22L & !is.na(pos_hg38)]
cat(sprintf("Unique autosomal model SNPs: %d\n", nrow(snp)))

# -- 2. Recover both alleles from the training bim (id = chr:pos, hg38) --------
bim <- fread(BIM, header = FALSE, col.names = c("bchr","id","cm","bpos","A1","A2"))
bim[, key := paste0(bchr, ":", bpos)]
snp[, key := paste0(chr, ":", pos_hg38)]
mi <- match(snp$key, bim$key)
snp[, A1 := toupper(bim$A1[mi])]
snp[, A2 := toupper(bim$A2[mi])]
cat(sprintf("SNPs not found in training bim: %d\n", sum(is.na(snp$A1))))

# other_allele = the bim allele that is NOT the effect allele
snp[, other_allele := fifelse(A1 == effect_allele, A2,
                      fifelse(A2 == effect_allele, A1, NA_character_))]
# sanity: effect allele should equal one of the two bim alleles
bad <- snp[!is.na(A1) & A1 != effect_allele & A2 != effect_allele]
if (nrow(bad) > 0L) cat(sprintf("WARNING: %d SNPs whose effect allele matches neither bim allele\n", nrow(bad)))

snp[, palindromic := !is.na(other_allele) &
      ((effect_allele == "A" & other_allele == "T") |
       (effect_allele == "T" & other_allele == "A") |
       (effect_allele == "C" & other_allele == "G") |
       (effect_allele == "G" & other_allele == "C"))]
cat(sprintf("Palindromic (A/T or C/G) SNPs: %d\n", sum(snp$palindromic, na.rm = TRUE)))

# -- 3-4. liftOver hg38 -> hg19 via rtracklayer --------------------------------
# (the liftOver binary is broken on RHEL9: missing libssl.so.10)
chain <- import.chain(CHAIN)                          # chain seqnames are chr1..chr22
gr <- GRanges(seqnames = paste0("chr", snp$chr),
              ranges   = IRanges(start = snp$pos_hg38, end = snp$pos_hg38),
              feature  = snp$feature)
lifted <- liftOver(gr, chain)
n_map  <- elementNROWS(lifted)
ok     <- n_map == 1L                                 # unique 1:1 mappings only
g      <- unlist(lifted[ok])
lift <- data.table(feature  = g$feature,
                   chr_hg19 = as.integer(sub("^chr", "", as.character(seqnames(g)))),
                   pos_hg19 = start(g))
unmapped <- file.path(OUT_DIR, "unmapped.txt")
writeLines(snp$feature[!ok], unmapped)
cat(sprintf("liftOver: %d unique, %d unmapped, %d multi-mapped\n",
            sum(ok), sum(n_map == 0L), sum(n_map > 1L)))

# -- 5. Keep same-chromosome mappings only -------------------------------------
out <- merge(snp, lift, by = "feature", all.x = FALSE)
n_crosschr <- sum(out$chr_hg19 != out$chr)
out <- out[chr_hg19 == chr]
cat(sprintf("Lifted within same chr: %d / %d (%.2f%%) | cross-chr dropped: %d | unmapped: see %s\n",
            nrow(out), nrow(snp), 100 * nrow(out) / nrow(snp), n_crosschr, unmapped))

# -- 6. Save lookup (feature string is the downstream join key) ----------------
final <- out[, .(feature, chr, pos_hg38, pos_hg19, effect_allele, other_allele, palindromic)]
setkey(final, chr, pos_hg19)
saveRDS(final, out_rds)
fwrite(final, file.path(OUT_DIR, "model_snps_hg19.tsv"), sep = "\t")
cat(sprintf("Saved %d SNPs to %s\n", nrow(final), out_rds))
cat("Done.\n")
