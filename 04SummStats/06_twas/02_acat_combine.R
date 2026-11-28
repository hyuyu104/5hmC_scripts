# Combine the five per-method OTTERS TWAS p-values per peak with ACAT-O, then FDR.
#   Rscript 02_acat_combine.R <gwas> <panel>
# Reads <work>/06_twas/<gwas>/<panel>/chr*/{P0.001,P0.05,lassosum,SDPR,PRScs}.txt
# (each: CHROM GeneStart GeneEnd TargetID n_snps FUSION_Z FUSION_PVAL).
suppressMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
GWAS <- args[1]; PANEL <- args[2]
root  <- "<PROJECT_DIR>/04SummStats"
tdir  <- file.path(root, "06_twas/results", GWAS, PANEL)
self  <- file.path(root, "04_benchmark/results", sprintf("selected_peaks_%s.tsv", PANEL))
sel   <- if (file.exists(self)) fread(self)$peak_id else NULL   # restrict if available

# ACAT-O omnibus (equal weights) — Cauchy combination, dependency-free.
acat <- function(p) {
  p <- p[is.finite(p)]
  if (!length(p)) return(NA_real_)
  p <- pmin(pmax(p, 1e-300), 1 - 1e-15)
  stat <- mean(tan((0.5 - p) * pi))
  0.5 - atan(stat) / pi
}

files <- list.files(tdir, pattern = "\\.txt$", recursive = TRUE, full.names = TRUE)
stopifnot(length(files) > 0)
tw <- rbindlist(lapply(files, function(f) {
  d <- fread(f)
  d[, model := sub("\\.txt$", "", basename(f))]
  d[, .(TargetID, model, FUSION_PVAL)]
}), fill = TRUE)

if (!is.null(sel)) tw <- tw[TargetID %in% sel]
omni <- tw[, .(p_omni = acat(FUSION_PVAL), n_models = sum(is.finite(FUSION_PVAL))),
           by = .(peak_id = TargetID)]
omni[, fdr := p.adjust(p_omni, "BH")]
omni[, bonferroni := p.adjust(p_omni, "bonferroni")]
setorder(omni, p_omni)
dir.create(tdir, showWarnings = FALSE, recursive = TRUE)
fwrite(omni, file.path(tdir, "omnibus_acat.tsv"), sep = "\t")
cat(sprintf("[%s/%s] peaks=%d  FDR<0.05=%d  Bonf<0.05=%d\n",
            GWAS, PANEL, nrow(omni), sum(omni$fdr < 0.05, na.rm = TRUE),
            sum(omni$bonferroni < 0.05, na.rm = TRUE)))
