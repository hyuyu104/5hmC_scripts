# Harmonize one AD GWAS to the OTTERS testing format: CHROM POS A1 A2 Zscore (hg38).
#   Rscript 02_harmonize_gwas.R <name>          # raw path + build read from config_gwas.tsv
#   Rscript 02_harmonize_gwas.R <name> <raw_file> <build>
#
# Column mapping differs per GWAS: Bellenguez2022 uses the GWAS Catalog harmonised hm_*
# columns; GWAS-SSF files (chromosome/base_pair_location/effect_allele/...) are handled
# generically (z_score if present, else beta/standard_error).
# A1 = effect allele (sign of Zscore refers to A1). Strand-ambiguous SNPs are dropped.
suppressMessages(library(data.table))
src_dir <- "<PROJECT_DIR>/04SummStats/05_gwas_harmonize"
source(file.path(src_dir, "01_liftover_util.R"))
args  <- commandArgs(trailingOnly = TRUE)
NAME  <- args[1]
if (length(args) >= 3) { RAW <- args[2]; BUILD <- args[3] } else {
  cfg <- fread(file.path(src_dir, "config_gwas.tsv"))[name == NAME]
  stopifnot(nrow(cfg) == 1L, !is.na(cfg$raw), nzchar(cfg$raw))
  RAW <- cfg$raw; BUILD <- cfg$build
}
stopifnot(file.exists(RAW))
out   <- file.path(src_dir, "results"); dir.create(out, recursive = TRUE, showWarnings = FALSE)

d <- if (grepl("\\.gz$", RAW)) fread(cmd = paste("zcat", shQuote(RAW))) else fread(RAW)

# --- column map -> CHROM POS A1(effect) A2(other) Zscore ----------------------------------
ssf <- all(c("chromosome", "base_pair_location", "effect_allele", "other_allele") %in% names(d))
g <- if (NAME == "Bellenguez2022") {
  # GWAS Catalog harmonised file: hm_* columns are GRCh38, effect = hm_effect_allele.
  d[, .(CHROM = suppressWarnings(as.integer(hm_chrom)),
        POS = suppressWarnings(as.integer(hm_pos)),
        A1 = toupper(hm_effect_allele), A2 = toupper(hm_other_allele),
        Zscore = as.numeric(hm_beta) / as.numeric(standard_error))]
} else if (ssf) {
  # GWAS-SSF (Wightman2021 GCST013196/7; ADRD consensus 2026 GCST90704646/7/8).
  z <- if ("z_score" %in% names(d)) as.numeric(d$z_score)
       else as.numeric(d$beta) / as.numeric(d$standard_error)
  d[, .(CHROM = suppressWarnings(as.integer(chromosome)),
        POS = suppressWarnings(as.integer(base_pair_location)),
        A1 = toupper(effect_allele), A2 = toupper(other_allele), Zscore = z)]
} else stop("no column map for ", NAME, "; add a branch")
rm(d); invisible(gc())

n_raw <- nrow(g)
g <- g[CHROM %in% 1:22 & is.finite(POS) & is.finite(Zscore)]
g <- g[A1 %chin% c("A","C","G","T") & A2 %chin% c("A","C","G","T") & A1 != A2]   # SNPs only
amb <- (g$A1 == "A" & g$A2 == "T") | (g$A1 == "T" & g$A2 == "A") |
       (g$A1 == "C" & g$A2 == "G") | (g$A1 == "G" & g$A2 == "C")
g <- g[!amb]

if (BUILD == "hg19") {
  n0 <- nrow(g)
  g <- lift_hg19_to_hg38(g, "CHROM", "POS")
  g[, POS := hg38_pos]; g[, c("hg38_chr", "hg38_pos") := NULL]
  cat(sprintf("[%s] liftover hg19->hg38: %d / %d SNPs kept\n", NAME, nrow(g), n0))
}

g <- g[, .(CHROM, POS, A1, A2, Zscore)]
# Drop position duplicates (multi-allelic sites / lift collisions) — OTTERS matches by pos.
dup <- duplicated(g[, .(CHROM, POS)]) | duplicated(g[, .(CHROM, POS)], fromLast = TRUE)
g <- g[!dup]
setorder(g, CHROM, POS)
fwrite(g, file.path(out, sprintf("%s.zscore.txt", NAME)), sep = "\t")
cat(sprintf("[%s] %d / %d variants harmonized (build=%s, lifted=%s, dup-pos dropped=%d)\n",
            NAME, nrow(g), n_raw, BUILD, BUILD == "hg19", sum(dup)))
