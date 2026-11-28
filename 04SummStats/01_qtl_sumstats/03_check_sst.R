# Assert an sst file matches the OTTERS Stage-I contract.
#   Rscript 03_check_sst.R results/ALL/sst_chr22.txt
suppressMessages(library(data.table))
f <- commandArgs(trailingOnly = TRUE)[1]
d <- fread(f)
stopifnot(identical(names(d), c("CHROM","POS","A1","A2","Zscore","TargetID","N")))
stopifnot(all(d$N >= 20), all(is.finite(d$Zscore)), !anyNA(d$A1), !anyNA(d$A2))
stopifnot(all(nchar(d$A1) >= 1), all(d$A1 != d$A2))
stopifnot(!is.unsorted(d$POS))
cat(sprintf("OK: %s  rows=%d  peaks=%d  |Z|max=%.1f  N range=[%d,%d]\n",
            f, nrow(d), uniqueN(d$TargetID), max(abs(d$Zscore)), min(d$N), max(d$N)))
