## 02_download_gwas.R
## Download GWAS-Catalog associations (GRCh38) for each trait's ontology term
## (traits.tsv: gwas_id; child terms included via efo=true). Needs internet —
## run on the LOGIN node (submit_all.sh does this), not inside a SLURM job.
## Note: height is OBA_VT0001253 (the old EFO_0004339 now returns 0 rows).

library(data.table)

WKDIR   <- "<PROJECT_DIR>"
OUT_DIR <- file.path(WKDIR, "03UKB/04_multi_trait/results/gwas")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

traits <- fread(file.path(WKDIR, "03UKB/04_multi_trait/traits.tsv"))
ids <- unique(traits[!is.na(gwas_id) & gwas_id != "NA", gwas_id])

for (id in ids) {
  f <- file.path(OUT_DIR, sprintf("gwas_%s.tsv", id))
  if (file.exists(f)) { cat(id, ": exists\n"); next }
  url <- paste0("https://www.ebi.ac.uk/gwas/api/search/downloads?q=%22", id, "%22",
                "&pvalfilter=&orfilter=&betafilter=&datefilter=&genomicfilter=",
                "&genotypingfilter=&traitfilter%5B%5D=&dateaddedfilter=",
                "&facet=association&efo=true")
  tmp <- paste0(f, ".part")
  download.file(url, tmp, quiet = TRUE, method = "curl", extra = "-m 900")
  n <- length(readLines(tmp, warn = FALSE)) - 1L
  if (n < 1L) { unlink(tmp); stop(sprintf("%s: GWAS Catalog returned 0 associations", id)) }
  file.rename(tmp, f)
  cat(sprintf("%s: %d associations\n", id, n))
}
cat("Done.\n")
