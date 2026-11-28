# Collate ACAT-O omnibus results across all GWAS x panel; flag significant peaks; annotate
# coordinates; cross-reference the few 02ADSP hits.
#   Rscript 01_significant_peaks.R
suppressMessages(library(data.table))
base <- "<PROJECT_DIR>"
tw   <- file.path(base, "04SummStats/06_twas/results")
out  <- file.path(base, "04SummStats/07_results/results"); dir.create(out, TRUE, FALSE)

files <- list.files(tw, "omnibus_acat.tsv", recursive = TRUE, full.names = TRUE)
stopifnot(length(files) > 0)
meta <- function(f){ p <- strsplit(f, "/")[[1]]; n <- length(p); data.table(gwas = p[n-2], panel = p[n-1]) }
all <- rbindlist(lapply(files, function(f) cbind(fread(f), meta(f))), fill = TRUE)

peaks <- fread(file.path(base, "01ENModel/02b_EN_ROSMAP/results/peak_list.tsv"))
all <- merge(all, peaks[, .(peak_id, chr_num, peak_start, peak_end)], by = "peak_id", all.x = TRUE)

# Cross-reference 02ADSP significant peaks if a results table is present.
adsp_dir <- file.path(base, "02ADSP/05_meta_analysis")
adsp_hits <- character(0)
af <- list.files(adsp_dir, "\\.(tsv|csv)$", recursive = TRUE, full.names = TRUE)
if (length(af)) {
  ad <- tryCatch(rbindlist(lapply(af, fread), fill = TRUE), error = function(e) NULL)
  if (!is.null(ad)) {
    pcol <- intersect(c("peak_id","peak","Peak"), names(ad))
    qcol <- intersect(c("fdr","FDR","q","qval","p_meta","P","pval"), names(ad))
    if (length(pcol) && length(qcol))
      adsp_hits <- unique(ad[get(qcol[1]) < 0.05][[pcol[1]]])
  }
}
all[, in_adsp_hit := peak_id %in% adsp_hits]

setorder(all, gwas, panel, p_omni)
fwrite(all, file.path(out, "all_twas_results.tsv"), sep = "\t")
fwrite(all[fdr < 0.05][order(p_omni)], file.path(out, "significant_fdr05.tsv"), sep = "\t")
cat(sprintf("GWASxpanel=%d  rows=%d  FDR<0.05=%d  (overlap 02ADSP hits=%d)\n",
            uniqueN(all[, .(gwas, panel)]), nrow(all),
            sum(all$fdr < 0.05, na.rm = TRUE), sum(all$in_adsp_hit & all$fdr < 0.05, na.rm = TRUE)))
