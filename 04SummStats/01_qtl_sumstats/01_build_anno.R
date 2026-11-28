# Build OTTERS exp_anno from the 02b peak list.
# Output columns (exact order, OTTERS contract): CHROM GeneStart GeneEnd TargetID
suppressMessages(library(data.table))

b02 <- "<PROJECT_DIR>/01ENModel/02b_EN_ROSMAP/results"
out <- "<PROJECT_DIR>/04SummStats/01_qtl_sumstats/results"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

peaks <- fread(file.path(b02, "peak_list.tsv"))   # peak_id chr_str chr_num peak_start peak_end
anno <- peaks[, .(CHROM = chr_num,
                  GeneStart = peak_start,
                  GeneEnd   = peak_end,
                  TargetID  = peak_id)]
setorder(anno, CHROM, GeneStart)
fwrite(anno, file.path(out, "exp_anno.txt"), sep = "\t")
cat(sprintf("Wrote %d peaks to exp_anno.txt\n", nrow(anno)))
