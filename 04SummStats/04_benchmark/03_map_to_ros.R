# Honest generalization (parallels 02a_EN_MAP): score MAP-trained OTTERS weights in the
# held-out ROS samples and report R2 vs observed ROS residuals.
#   Rscript 03_map_to_ros.R <panel>
# Requires MAP-trained weights (03_train_otters/results_MAP/<panel>), produced by running
# the training array with SST_SET=MAP. Identical scoring to 01_impute_r2.R, restricted to ROS.
suppressMessages(library(data.table))
PANEL <- commandArgs(trailingOnly = TRUE)[1]
MODELS <- c("P0.001","P0.05","lassosum","SDPR","PRScs")
base   <- "<PROJECT_DIR>"
wroot  <- file.path(base, "04SummStats/03_train_otters/results_MAP", PANEL)
geno   <- file.path(base, "04SummStats/02_ld_reference/results/rosmap_chr")
outdir <- file.path(base, "04SummStats/04_benchmark/results"); dir.create(outdir, TRUE, FALSE)
b02    <- file.path(base, "01ENModel/02b_EN_ROSMAP/results")
resid  <- readRDS(file.path(b02, "pheno_residuals.rds"))
study  <- fread(file.path(b02, "sample_study.tsv"))
ros    <- intersect(study[Study == "ROS", SpecimenID], rownames(resid))   # held-out

score_chr <- function(chr) {
  wfiles <- file.path(wroot, sprintf("chr%d", chr), paste0(MODELS, ".txt"))
  names(wfiles) <- MODELS; wfiles <- wfiles[file.exists(wfiles)]
  if (!length(wfiles)) return(NULL)
  W <- rbindlist(lapply(names(wfiles), function(m){ d<-fread(wfiles[m]); d[,model:=m]; d }), fill = TRUE)
  W <- W[is.finite(ES) & ES != 0]; if (!nrow(W)) return(NULL)
  snps <- unique(paste0(W$CHROM, ":", W$POS))
  pref <- tempfile(); writeLines(snps, paste0(pref, ".snps"))
  system(sprintf("plink --bfile %s/chr%d --extract %s.snps --recode A --out %s --silent",
                 geno, chr, pref, pref))
  raw <- paste0(pref, ".raw"); if (!file.exists(raw)) return(NULL)
  G <- fread(raw); meta <- c("FID","IID","PAT","MAT","SEX","PHENOTYPE")
  cols <- setdiff(names(G), meta); Gm <- as.matrix(G[, ..cols]); rownames(Gm) <- G$IID
  hdr_pos <- sub("_.*", "", cols); hdr_a <- sub(".*_", "", cols)
  file.remove(list.files(dirname(pref), paste0("^", basename(pref)), full.names = TRUE))
  keep <- intersect(ros, rownames(Gm))
  res <- list()
  for (m in unique(W$model)) for (pk in unique(W[model == m]$TargetID)) {
    wk <- W[model == m & TargetID == pk]
    j  <- match(paste0(wk$CHROM, ":", wk$POS), hdr_pos); ok <- !is.na(j); if (sum(ok) < 1) next
    Gp <- Gm[, j[ok], drop = FALSE]; es <- wk$ES[ok]
    flip <- hdr_a[j[ok]] != wk$A1[ok]; if (any(flip)) Gp[, flip] <- 2 - Gp[, flip]
    Gp[is.na(Gp)] <- 0
    yhat <- as.numeric(Gp %*% es)
    r2 <- suppressWarnings(cor(resid[keep, pk], yhat[match(keep, rownames(Gm))], use = "complete.obs")^2)
    res[[length(res)+1L]] <- data.table(peak_id = pk, panel = PANEL, model = m,
                                        n_snp = sum(ok), ros_r2 = ifelse(is.finite(r2), r2, NA_real_))
  }
  rbindlist(res)
}

out <- rbindlist(lapply(1:22, score_chr))
fwrite(out, file.path(outdir, sprintf("ros_r2_%s.tsv", PANEL)), sep = "\t")
# Compare to 02a_EN_MAP held-out test_R2 if available.
a2 <- file.path(base, "01ENModel/02a_EN_MAP/results/summary/selected_peaks.tsv")
if (file.exists(a2)) {
  ea <- fread(a2)
  best <- out[, .(ott_ros_r2 = max(ros_r2, na.rm = TRUE)), by = peak_id]
  cmp <- merge(best, ea, by = "peak_id", all.x = TRUE)
  fwrite(cmp, file.path(outdir, sprintf("ros_vs_02a_%s.tsv", PANEL)), sep = "\t")
}
cat(sprintf("[%s] ROS-imputed peaks=%d median ROS-R2=%.3f\n",
            PANEL, uniqueN(out$peak_id), median(out$ros_r2, na.rm = TRUE)))
