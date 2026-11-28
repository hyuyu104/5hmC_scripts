# Collect the "Summary of Genetic Correlation Results" tables from rg/*.log into one table,
# plus per-GWAS LDSC h2 / intercept from the same logs.
suppressMessages(library(data.table))
setwd("<PROJECT_DIR>/scratch/03_ad_gwas_overlap")
dir.create("results", showWarnings = FALSE)

nm <- function(x) sub("\\.sumstats\\.gz$", "", basename(x))
rg <- rbindlist(lapply(Sys.glob("rg/*.log"), function(f) {
  L <- readLines(f)
  i <- grep("^Summary of Genetic Correlation Results", L)
  if (!length(i)) { warning("no summary in ", f); return(NULL) }
  j <- i + 1L; k <- j
  while (k + 1L <= length(L) && nzchar(trimws(L[k + 1L]))) k <- k + 1L
  fread(text = paste(trimws(L[j:k]), collapse = "\n"))
}))
rg[, `:=`(p1 = nm(p1), p2 = nm(p2))]
fwrite(rg, "results/ldsc_rg_pairs.tsv", sep = "\t")

# Per-GWAS univariate h2: the summary table reports it for p2; the first set (never a p2) is
# read from its own log's "Heritability of phenotype 1" block
h2 <- unique(rg[, .(gwas = p2, h2_obs, h2_obs_se, h2_int, h2_int_se)], by = "gwas")
first <- setdiff(rg$p1, h2$gwas)
for (s in first) {
  L <- readLines(sprintf("rg/%s.log", s))
  i <- grep("^Heritability of phenotype 1", L)[1]
  # e.g. "Total Observed scale h2: 0.0123 (0.0012)" -> c(0.0123, 0.0012)
  num <- function(pat) {
    x <- sub("^[^:]*:", "", L[grep(pat, L)[grep(pat, L) > i][1]])
    as.numeric(regmatches(x, gregexpr("-?[0-9]*\\.?[0-9]+([eE]-?[0-9]+)?", x))[[1]])
  }
  h <- num("^Total Observed scale h2"); it <- num("^Intercept")
  h2 <- rbind(data.table(gwas = s, h2_obs = h[1], h2_obs_se = h[2], h2_int = it[1], h2_int_se = it[2]), h2)
}
fwrite(h2, "results/ldsc_h2.tsv", sep = "\t")

options(width = 200)
print(rg[, .(p1, p2, rg = round(rg, 3), rg_se = round(se, 3),
             gcov_int = round(gcov_int, 3), gcov_int_se = round(gcov_int_se, 3))])
print(h2)
