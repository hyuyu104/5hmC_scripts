# Imputation R2 for OTTERS weights vs observed 02b residuals (in-sample, optimistic).
#   Rscript 01_impute_r2.R <panel>            panel = rosmap | 1kg_eur
# For each trained peak and each of the 5 models, score GReX = sum(ES * harmonized dosage)
# in ROSMAP and correlate with the observed residual. Dosages always come from the ROSMAP
# per-chr bfile (we are imputing into ROSMAP regardless of which LD panel trained the model).
suppressMessages(library(data.table))
PANEL <- commandArgs(trailingOnly = TRUE)[1]
MODELS <- c("P0.001","P0.05","lassosum","SDPR","PRScs")
base   <- "<PROJECT_DIR>"
wroot  <- file.path(base, "04SummStats/03_train_otters/results", PANEL)
geno   <- file.path(base, "04SummStats/02_ld_reference/results/rosmap_chr")
outdir <- file.path(base, "04SummStats/04_benchmark/results"); dir.create(outdir, TRUE, FALSE)
resid  <- readRDS(file.path(base, "01ENModel/02b_EN_ROSMAP/results/pheno_residuals.rds"))

score_chr <- function(chr) {
  wfiles <- file.path(wroot, sprintf("chr%d", chr), paste0(MODELS, ".txt"))
  names(wfiles) <- MODELS
  wfiles <- wfiles[file.exists(wfiles)]
  if (!length(wfiles)) return(NULL)
  W <- rbindlist(lapply(names(wfiles), function(m) { d <- fread(wfiles[m]); d[, model := m]; d }), fill = TRUE)
  W <- W[is.finite(ES) & ES != 0]
  if (!nrow(W)) return(NULL)

  # one plink extraction per chr over the union of weighted SNPs
  snps <- unique(paste0(W$CHROM, ":", W$POS))
  pref <- tempfile(); writeLines(snps, paste0(pref, ".snps"))
  system(sprintf("plink --bfile %s/chr%d --extract %s.snps --recode A --out %s --silent",
                 geno, chr, pref, pref))
  raw <- paste0(pref, ".raw")
  if (!file.exists(raw)) return(NULL)
  G <- fread(raw); ids <- G$IID
  meta <- c("FID","IID","PAT","MAT","SEX","PHENOTYPE")
  cols <- setdiff(names(G), meta)
  Gm <- as.matrix(G[, ..cols]); rownames(Gm) <- ids
  hdr_pos <- sub("_.*", "", cols)               # "22:15280902"
  hdr_a   <- sub(".*_", "", cols)               # counted allele in .raw
  file.remove(list.files(dirname(pref), paste0("^", basename(pref)), full.names = TRUE))

  keep <- intersect(ids, rownames(resid))
  res <- list()
  for (m in unique(W$model)) for (pk in unique(W[model == m]$TargetID)) {
    wk <- W[model == m & TargetID == pk]
    j  <- match(paste0(wk$CHROM, ":", wk$POS), hdr_pos)
    ok <- !is.na(j); if (sum(ok) < 1) next
    Gp <- Gm[, j[ok], drop = FALSE]; es <- wk$ES[ok]
    flip <- hdr_a[j[ok]] != wk$A1[ok]           # ES is per A1; flip dosage if counted!=A1
    if (any(flip)) Gp[, flip] <- 2 - Gp[, flip]
    Gp[is.na(Gp)] <- 0
    yhat <- as.numeric(Gp %*% es)
    y    <- resid[keep, pk]
    r2   <- suppressWarnings(cor(y, yhat[match(keep, rownames(Gm))], use = "complete.obs")^2)
    res[[length(res) + 1L]] <- data.table(peak_id = pk, panel = PANEL, model = m,
                                          n_snp = sum(ok), impute_r2 = ifelse(is.finite(r2), r2, NA_real_))
  }
  rbindlist(res)
}

out <- rbindlist(lapply(1:22, score_chr))
fwrite(out, file.path(outdir, sprintf("impute_r2_%s.tsv", PANEL)), sep = "\t")
cat(sprintf("[%s] scored rows=%d peaks=%d median R2=%.3f\n",
            PANEL, nrow(out), uniqueN(out$peak_id), median(out$impute_r2, na.rm = TRUE)))
