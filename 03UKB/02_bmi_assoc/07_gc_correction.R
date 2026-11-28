library(data.table)
library(ggplot2)

# ── Genomic-control (GC) correction of the BMI meta-analysis ──────────────────
# Standalone add-on: does NOT modify 04_assoc.R / 05_plots.R outputs.
# The BMI meta-analysis is inflated (λ_GC ≈ 2.33). Classic GC (Devlin & Roeder
# 1999) rescales each test statistic by λ:
#     χ²_gc = χ² / λ   (χ² = z_meta²,  df = 1)
# equivalently  z_gc = z_meta / sqrt(λ),  se_gc = se_meta * sqrt(λ) (β unchanged).
# p-values are recomputed from the deflated χ², then FDR/Bonferroni re-applied.
# By construction the post-correction λ = 1.0 (median χ² maps to the null median);
# the question this script answers is how many peaks survive after deflation.

WKDIR    <- "<PROJECT_DIR>"
OUT_DIR  <- file.path(WKDIR, "03UKB/02_bmi_assoc/results")
ANNOT_F  <- file.path(WKDIR, "data/ROSMAP/hmc_gene_annotation.txt")
PLOT_DIR <- file.path(OUT_DIR, "plots")
dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)

SIG_FDR  <- 0.05
SIG_BONF <- 0.05

cat("=== 07_gc_correction: genomic-control correction of BMI meta-analysis ===\n")

# ── 1. Load meta-analysis results ─────────────────────────────────────────────
dt <- fread(file.path(OUT_DIR, "assoc_bmi.tsv"))
cat(sprintf("Loaded %d peaks\n", nrow(dt)))

# Test statistic on the χ²(1) scale. z_meta is the IVW meta z (β/se); it is the
# statistic λ was defined on in 05_plots.R, so we deflate the same quantity.
dt <- dt[is.finite(z_meta)]
dt[, chisq := z_meta^2]
cat(sprintf("Peaks with finite z_meta: %d\n", nrow(dt)))

# ── 2. Estimate λ_GC and apply the correction ─────────────────────────────────
lambda <- median(dt$chisq, na.rm = TRUE) / qchisq(0.5, df = 1L)
cat(sprintf("λ_GC (median χ² / 0.4549) = %.4f\n", lambda))

if (lambda <= 1) {
  cat("λ_GC ≤ 1: no deflation applied (GC only deflates, never inflates). ",
      "Setting λ = 1 for the corrected columns.\n", sep = "")
  lambda_use <- 1
} else {
  lambda_use <- lambda
}

dt[, chisq_gc := chisq / lambda_use]
dt[, z_gc     := z_meta / sqrt(lambda_use)]          # sign preserved
dt[, se_gc    := se_meta * sqrt(lambda_use)]         # β_meta unchanged
dt[, p_gc     := pchisq(chisq_gc, df = 1L, lower.tail = FALSE)]

# sanity: recompute λ on the corrected statistics (should be ~1)
lambda_post <- median(dt$chisq_gc, na.rm = TRUE) / qchisq(0.5, df = 1L)
cat(sprintf("λ_GC after correction = %.4f (expected ≈ 1)\n", lambda_post))

# ── 3. Multiple-testing correction, before vs after ───────────────────────────
dt[, fdr_p_orig  := p.adjust(p_meta, method = "BH")]
dt[, bonf_p_orig := p.adjust(p_meta, method = "bonferroni")]
dt[, fdr_p_gc    := p.adjust(p_gc,   method = "BH")]
dt[, bonf_p_gc   := p.adjust(p_gc,   method = "bonferroni")]

dt[, sig_cat_gc := fcase(
  bonf_p_gc < SIG_BONF, "Bonferroni",
  fdr_p_gc  < SIG_FDR,  "FDR",
  default = "NS")]

n_tested  <- nrow(dt)
n_fdr_o   <- sum(dt$fdr_p_orig  < SIG_FDR,  na.rm = TRUE)
n_bonf_o  <- sum(dt$bonf_p_orig < SIG_BONF, na.rm = TRUE)
n_fdr_g   <- sum(dt$fdr_p_gc    < SIG_FDR,  na.rm = TRUE)
n_bonf_g  <- sum(dt$bonf_p_gc   < SIG_BONF, na.rm = TRUE)

gc_sum <- data.table(
  pheno            = "bmi",
  n_tested         = n_tested,
  lambda_gc        = round(lambda, 4),
  lambda_post_gc   = round(lambda_post, 4),
  n_fdr05_orig     = n_fdr_o,
  n_bonf05_orig    = n_bonf_o,
  n_fdr05_gc       = n_fdr_g,
  n_bonf05_gc      = n_bonf_g)
fwrite(gc_sum, file.path(OUT_DIR, "gc_correction_summary.tsv"), sep = "\t")
cat("\nGC correction summary:\n"); print(gc_sum)

# ── 4. Annotated corrected results (sorted by corrected p) ────────────────────
if (file.exists(ANNOT_F)) {
  annot <- fread(ANNOT_F, header = TRUE)
  keep_cols <- intersect(c("peak_id", "gene_name", "peak_chr",
                           "peak_start", "peak_end"), names(annot))
  dt <- merge(dt, annot[, ..keep_cols], by = "peak_id", all.x = TRUE)
}

out_cols <- intersect(
  c("peak_id", "gene_name", "peak_chr", "peak_start", "peak_end",
    "beta_meta", "se_meta", "z_meta", "p_meta", "fdr_p_orig", "bonf_p_orig",
    "z_gc", "se_gc", "chisq_gc", "p_gc", "fdr_p_gc", "bonf_p_gc",
    "sig_cat_gc", "n_studies", "n_total"),
  names(dt))
out_dt <- dt[order(p_gc), ..out_cols]
fwrite(out_dt, file.path(OUT_DIR, "assoc_bmi_gc.tsv"), sep = "\t")
cat(sprintf("Saved assoc_bmi_gc.tsv (%d peaks)\n", nrow(out_dt)))

# ── 5. QQ plot: before vs after GC ────────────────────────────────────────────
mk_qq <- function(p, n) {
  s <- sort(p[is.finite(p) & p > 0])
  data.table(expected = -log10(seq_along(s) / (length(s) + 1L)),
             observed = -log10(s), set = n)
}
qq <- rbindlist(list(
  mk_qq(dt$p_meta, sprintf("Uncorrected (lambda = %.2f)", lambda)),
  mk_qq(dt$p_gc,   sprintf("GC-corrected (lambda = %.2f)", lambda_post))))

p_qq <- ggplot(qq, aes(expected, observed, colour = set)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey50", linetype = "dashed") +
  geom_point(size = 0.6, alpha = 0.6) +
  scale_colour_manual(values = c("#4393C3", "#E41A1C")) +
  labs(x = expression("Expected" ~ -log[10](p)),
       y = expression("Observed" ~ -log[10](p)),
       title = "QQ plot - BMI, genomic-control correction",
       colour = NULL) +
  theme_bw(base_size = 13) +
  theme(legend.position = "inside",
        legend.position.inside = c(0.02, 0.98),
        legend.justification = c(0, 1),
        legend.background = element_rect(fill = alpha("white", 0.7)))

ggsave(file.path(PLOT_DIR, "qq_bmi_gc.pdf"), p_qq, width = 5.5, height = 5)
cat("Saved qq_bmi_gc.pdf\n")

cat("\nDone.\n")
