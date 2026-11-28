# Assert a harmonized GWAS matches the OTTERS testing contract + report genomic inflation.
#   Rscript 03_check_gwas.R results/Bellenguez2022.zscore.txt
suppressMessages(library(data.table))
f <- commandArgs(trailingOnly = TRUE)[1]
d <- fread(f)
stopifnot(identical(names(d), c("CHROM","POS","A1","A2","Zscore")))
stopifnot(all(d$CHROM %in% 1:22), all(is.finite(d$Zscore)), !is.unsorted(d$CHROM))
stopifnot(all(d$A1 != d$A2), all(nchar(d$A1) == 1L), all(nchar(d$A2) == 1L))
lam <- median(d$Zscore^2) / qchisq(0.5, 1)
cat(sprintf("OK %s: variants=%d  lambda_GC=%.3f  |Z|max=%.1f\n",
            f, nrow(d), lam, max(abs(d$Zscore))))
