## 04_make_pgen.R
## Combine per-chromosome predictions and encode each peak's predicted 5hmC as a
## pseudo-variant for REGENIE step 2 (as Rowland et al. 2022 did for predicted
## expression): dosage d = 2 * (x - min) / (max - min), stored in a PLINK2 pgen.
## A linear rescaling leaves the association test unchanged; betas are converted
## back to "per SD of predicted 5hmC" in 07_summary.R using sd(d).
## Outputs (results/):
##   predicted_5hmc.rds   list(pred = peak x sample matrix, peak_ids, sample_ids)
##   pgen/pred5hmc.{pgen,pvar,psam}
##   pgen/dosage_scale.tsv peak_id, chr, pos, min, max, sd_pred, sd_dosage

suppressMessages(library(data.table))

WKDIR <- "<PROJECT_DIR>"
TASK  <- file.path(WKDIR, "03UKB/05_ukb400k")
RES   <- file.path(TASK, "results")
PGD   <- file.path(RES, "pgen")
dir.create(PGD, recursive = TRUE, showWarnings = FALSE)
if (file.exists(file.path(PGD, "pred5hmc.pgen"))) { cat("exists - skipping\n"); quit(status = 0) }

annot <- fread(file.path(WKDIR, "data/ROSMAP/hmc_gene_annotation.txt"),
               select = c("peak_id", "peak_chr", "peak_start", "peak_end"))
annot[, `:=`(chr = as.integer(sub("chr", "", peak_chr)),
             pos = as.integer(round((as.numeric(peak_start) + as.numeric(peak_end)) / 2)))]

dose_f <- file.path(PGD, "pred5hmc_dosage.txt.gz")
if (!file.exists(dose_f)) {   # (re-runs after a failed import reuse the finished dosage file)
ids <- NULL; mats <- list()
for (chr in 1:22) {
  m <- readRDS(file.path(RES, "pred", sprintf("chr%02d_pred.rds", chr)))
  if (is.null(ids)) ids <- colnames(m) else stopifnot(identical(ids, colnames(m)))
  mats[[chr]] <- m
}
pred <- do.call(rbind, mats); rm(mats); invisible(gc())
saveRDS(list(pred = pred, peak_ids = rownames(pred), sample_ids = ids),
         file.path(RES, "predicted_5hmc.rds"))
cat(sprintf("Predictions: %d peaks x %d samples\n", nrow(pred), ncol(pred)))

ok   <- rowSums(is.na(pred)) == 0L & apply(pred, 1L, function(x) diff(range(x)) > 1e-10)
cat(sprintf("Peaks usable (no NA, non-constant): %d; dropped: %d\n", sum(ok), sum(!ok)))
pred <- pred[ok, , drop = FALSE]
sc   <- data.table(peak_id = rownames(pred))
sc   <- merge(sc, annot[, .(peak_id, chr, pos)], by = "peak_id", sort = FALSE)
setorder(sc, chr, pos)
sc[, `:=`(min = apply(pred[peak_id, , drop = FALSE], 1L, min),
          max = apply(pred[peak_id, , drop = FALSE], 1L, max),
          sd_pred = apply(pred[peak_id, , drop = FALSE], 1L, sd))]
sc[, sd_dosage := 2 * sd_pred / (max - min)]
fwrite(sc, file.path(PGD, "dosage_scale.tsv"), sep = "\t")

## dosage text: ID CHR POS A1 A2 d_1 ... d_n   (one line per peak)
## plink2 layout: [skip0 cols] ID [skip1 = CHR POS] A1 A2 dosages
con <- gzfile(paste0(dose_f, ".tmp"), "w")
for (i in seq_len(nrow(sc))) {
  x <- pred[sc$peak_id[i], ]
  d <- 2 * (x - sc$min[i]) / (sc$max[i] - sc$min[i])
  writeLines(paste(sc$peak_id[i], sc$chr[i], sc$pos[i], "A", "T",
                   paste(sprintf("%.4f", d), collapse = " ")), con)
}
close(con)
file.rename(paste0(dose_f, ".tmp"), dose_f)
fam <- data.table(ids, ids, 0, 0, 0, -9)
fwrite(fam, file.path(PGD, "pred5hmc.fam"), sep = " ", col.names = FALSE)
}

ret <- system(sprintf(paste(
  "plink2 --import-dosage %s noheader skip1=2 chr-col-num=2 pos-col-num=3 format=1",
  "--fam %s --make-pgen --out %s"),
  dose_f, file.path(PGD, "pred5hmc.fam"), file.path(PGD, "pred5hmc")))
stopifnot(ret == 0L)
unlink(dose_f)
cat("Done.\n")
