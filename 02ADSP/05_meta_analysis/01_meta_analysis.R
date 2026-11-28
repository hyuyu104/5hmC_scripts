library(data.table)

WKDIR     <- "<PROJECT_DIR>"
ROSMAP_F  <- file.path(WKDIR, "01ENModel/04_verify_assoc/results/assoc/observed_ad_nia_aa.tsv")
ADSP_F    <- file.path(WKDIR, "02ADSP/03_assoc_one_step/results/assoc_AD_per_study.tsv")
ADSP_META_F <- file.path(WKDIR, "02ADSP/03_assoc_one_step/results/assoc_AD.tsv")
OUT_DIR   <- file.path(WKDIR, "02ADSP/05_meta_analysis/results")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# MAP/ROS are in both datasets — exclude them from ADSP to avoid double-counting
ROSMAP_STUDIES_IN_ADSP <- c("Memory and Aging Project (MAP)", "Religious Orders Study (ROS)")

cat("=== 01_meta_analysis: IVW meta-analysis ROSMAP + ADSP (AD NIA-AA) ===\n")

# ── 1. ROSMAP per-study ───────────────────────────────────────────────────────
rosmap <- fread(ROSMAP_F)
cat(sprintf("ROSMAP: %d rows, studies: %s\n",
            nrow(rosmap), paste(unique(rosmap$study), collapse = ", ")))

rosmap <- rosmap[, .(peak_id, study, beta, se,
                      n      = NA_integer_,
                      source = "ROSMAP")]

# ── 2. ADSP per-study (excluding MAP and ROS) ─────────────────────────────────
adsp <- fread(ADSP_F)
cat(sprintf("ADSP raw: %d rows, %d studies\n",
            nrow(adsp), length(unique(adsp$study))))

adsp <- adsp[!study %in% ROSMAP_STUDIES_IN_ADSP]
cat(sprintf("ADSP after excluding ROSMAP cohorts: %d rows, %d studies\n",
            nrow(adsp), length(unique(adsp$study))))
cat("Remaining ADSP studies:\n")
print(unique(adsp$study))

adsp <- adsp[, .(peak_id, study, beta, se, n, source = "ADSP")]

# ── 3. Combine and write per-study table ─────────────────────────────────────
per_study <- rbind(rosmap, adsp)
cat(sprintf("\nCombined: %d rows, %d unique peaks, %d studies\n",
            nrow(per_study), length(unique(per_study$peak_id)),
            length(unique(per_study$study))))
fwrite(per_study, file.path(OUT_DIR, "assoc_per_study.tsv"), sep = "\t")
cat("Wrote assoc_per_study.tsv\n")

# ── 4. IVW fixed-effect meta-analysis ────────────────────────────────────────
valid <- per_study[!is.na(beta) & !is.na(se) & se > 0]

meta_dt <- valid[, {
  w       <- 1 / se^2
  bm      <- sum(beta * w) / sum(w)
  sem     <- sqrt(1 / sum(w))
  .(beta_meta = bm,
    se_meta   = sem,
    n_studies = .N,
    n_total   = sum(n, na.rm = TRUE),
    n_rosmap  = sum(source == "ROSMAP"),
    n_adsp    = sum(source == "ADSP"))
}, by = peak_id]

meta_dt[, z_meta := beta_meta / se_meta]
meta_dt[, p_meta := 2 * pnorm(-abs(z_meta))]

cat(sprintf("\nMeta-analysis: %d peaks\n", nrow(meta_dt)))
cat(sprintf("  n_studies range: %d – %d\n", min(meta_dt$n_studies), max(meta_dt$n_studies)))

# ── 5. Multiple testing correction ───────────────────────────────────────────
meta_dt[, fdr_p  := p.adjust(p_meta, method = "BH")]
meta_dt[, bonf_p := p.adjust(p_meta, method = "bonferroni")]

# ── 6. Significance summary ───────────────────────────────────────────────────
sig_sum <- meta_dt[, .(
  n_tested = sum(!is.na(p_meta)),
  n_fdr05  = sum(fdr_p  < 0.05, na.rm = TRUE),
  n_bonf05 = sum(bonf_p < 0.05, na.rm = TRUE)
)]
sig_sum[, source := "ROSMAP+ADSP"]
cat("\nSignificance summary (ROSMAP + ADSP combined):\n")
print(sig_sum)

fwrite(sig_sum, file.path(OUT_DIR, "significance_summary.tsv"), sep = "\t")

# ── 7. Comparison with ADSP-only meta-analysis ────────────────────────────────
if (file.exists(ADSP_META_F)) {
  adsp_meta <- fread(ADSP_META_F)
  adsp_sum <- adsp_meta[, .(
    n_tested = sum(!is.na(p_meta)),
    n_fdr05  = sum(p.adjust(p_meta, "BH") < 0.05, na.rm = TRUE),
    n_bonf05 = sum(p.adjust(p_meta, "bonferroni") < 0.05, na.rm = TRUE)
  )]
  adsp_sum[, source := "ADSP-only"]
  cat("\nSignificance summary (ADSP-only for comparison):\n")
  print(adsp_sum)
  comparison <- rbind(adsp_sum, sig_sum)
  fwrite(comparison, file.path(OUT_DIR, "significance_comparison.tsv"), sep = "\t")
  cat("Wrote significance_comparison.tsv\n")
}

# ── 8. Write meta results ─────────────────────────────────────────────────────
fwrite(meta_dt[order(p_meta)], file.path(OUT_DIR, "assoc_meta.tsv"), sep = "\t")
cat("Wrote assoc_meta.tsv\n")

cat("\nTop 10 peaks by p_meta:\n")
print(meta_dt[order(p_meta)][1:min(10, .N),
              .(peak_id, beta_meta, se_meta, p_meta, fdr_p, bonf_p, n_studies)])

cat("Done.\n")
