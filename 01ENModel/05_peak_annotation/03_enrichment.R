#!/usr/bin/env Rscript
# 03_enrichment.R — are the 2,059 predictable peaks located differently from the rest?
#   Universe: all tested autosomal peaks (CV R2 available).
#   A. Peak properties: medians, Wilcoxon p, and a joint logistic model (OR per SD).
#   B. Annotation enrichment per category level:
#        Fisher OR (unadjusted)
#        OR adjusted for log10 width                                   ("adj_width")
#        OR adjusted for log10 width, GC, CpG density, 5hmC mean/SD,
#           log10 #cis-SNPs                                            ("adj_full")
#      BH FDR within each annotation family.
#   C. Cross-tissue: among brain-active peaks, how often the same element is active
#      in blood / adipose / liver, predictable vs non-predictable.
# Outputs: results/property_summary.tsv, property_joint_model.tsv, enrichment.tsv,
#          cross_tissue.tsv, summary.txt
suppressPackageStartupMessages(library(data.table))

BASE <- "<PROJECT_DIR>"
OUT  <- file.path(BASE, "01ENModel/05_peak_annotation/results")

d <- fread(file.path(OUT, "peak_annotation.tsv"))[tested == TRUE]
cat(sprintf("== 03_enrichment: %d tested peaks, %d predictable ==\n", nrow(d), sum(d$predictable)))

d[, `:=`(log10_width = log10(width), log10_ncis = log10(n_cis_snp + 1))]
COV <- c("log10_width", "gc", "cpg_density", "hmc_mean", "hmc_sd", "log10_ncis")
stopifnot(all(complete.cases(d[, ..COV])))
for (v in COV) d[, (paste0(v, "_z")) := as.numeric(scale(get(v)))]
COVZ <- paste0(COV, "_z")

# ── A. Peak properties ───────────────────────────────────────────────────────
props <- c("width", "gc", "cpg_density", "cpg_oe", "hmc_mean", "hmc_sd", "n_cis_snp",
           "dist_tss_kb", "E073_active_frac", "h2_local")
prop_tab <- rbindlist(lapply(props, function(v) {
  x1 <- d[predictable == TRUE, get(v)]; x0 <- d[predictable == FALSE, get(v)]
  data.table(property = v,
             median_predictable = median(x1, na.rm = TRUE),
             median_nonpredictable = median(x0, na.rm = TRUE),
             wilcox_p = wilcox.test(x1, x0)$p.value)
}))
fwrite(prop_tab, file.path(OUT, "property_summary.tsv"), sep = "\t")
print(prop_tab)

fj <- glm(reformulate(COVZ, "predictable"), binomial, data = d)
cj <- summary(fj)$coefficients[COVZ, , drop = FALSE]
joint <- data.table(covariate = COV, OR_per_SD = exp(cj[, 1]),
                    lo = exp(cj[, 1] - 1.96 * cj[, 2]), hi = exp(cj[, 1] + 1.96 * cj[, 2]),
                    p = cj[, 4])
fwrite(joint, file.path(OUT, "property_joint_model.tsv"), sep = "\t")
print(joint)

# ── B. Categorical enrichment ────────────────────────────────────────────────
fit_or <- function(x, covs) {
  dd <- data.table(y = d$predictable, x = x, d[, ..covs])
  f <- tryCatch(glm(reformulate(c("x", covs), "y"), binomial, data = dd), error = function(e) NULL)
  if (is.null(f) || !"xTRUE" %in% rownames(summary(f)$coefficients)) return(rep(NA_real_, 4))
  b <- summary(f)$coefficients["xTRUE", ]
  c(exp(b[1]), exp(b[1] - 1.96 * b[2]), exp(b[1] + 1.96 * b[2]), b[4])
}

families <- list(
  gene_feature = "gene_feature", cgi_context = "cgi_context",
  E073_group = "E073_group", E073_state = "E073_state",
  activity_pattern = "activity_pattern",
  E073_active = "E073_active", E062_active = "E062_active",
  E063_active = "E063_active", E066_active = "E066_active",
  zhao_ad = "zhao_ad", zhao_abeta = "zhao_abeta", zhao_tau = "zhao_tau")

enr <- rbindlist(lapply(names(families), function(fam) {
  v <- families[[fam]]
  vals <- as.character(d[[v]]); vals[is.na(vals) | vals == ""] <- "Unannotated"
  levs <- if (is.logical(d[[v]])) "TRUE" else sort(unique(vals))
  rbindlist(lapply(levs, function(l) {
    x <- vals == l
    n1 <- sum(x & d$predictable); n0 <- sum(x & !d$predictable)
    ft <- fisher.test(table(factor(x, c(FALSE, TRUE)), factor(d$predictable, c(FALSE, TRUE))))
    ok <- n1 >= 5
    aw <- if (ok) fit_or(x, "log10_width_z") else rep(NA_real_, 4)
    af <- if (ok) fit_or(x, COVZ)            else rep(NA_real_, 4)
    data.table(family = fam, level = l,
               n_pred = n1, n_nonpred = n0,
               pct_pred = 100 * n1 / sum(d$predictable),
               pct_nonpred = 100 * n0 / sum(!d$predictable),
               OR_fisher = unname(ft$estimate), p_fisher = ft$p.value,
               OR_adj_width = aw[1], lo_adj_width = aw[2], hi_adj_width = aw[3], p_adj_width = aw[4],
               OR_adj_full = af[1], lo_adj_full = af[2], hi_adj_full = af[3], p_adj_full = af[4])
  }))
}))
enr[, `:=`(fdr_fisher = p.adjust(p_fisher, "BH"),
           fdr_adj_width = p.adjust(p_adj_width, "BH"),
           fdr_adj_full = p.adjust(p_adj_full, "BH")), by = family]
fwrite(enr, file.path(OUT, "enrichment.tsv"), sep = "\t")

# ── C. Cross-tissue sharing among brain-active peaks ─────────────────────────
ba <- d[E073_active == TRUE]
ct <- ba[, .N, by = .(predictable, n_other_active)][order(predictable, n_other_active)]
ct[, pct := 100 * N / sum(N), by = predictable]
fwrite(ct, file.path(OUT, "cross_tissue.tsv"), sep = "\t")
fc <- glm(reformulate(c("I(n_other_active > 0)", COVZ), "predictable"), binomial, data = ba)
bc <- summary(fc)$coefficients[2, ]
fa3 <- glm(reformulate(c("I(n_other_active == 3)", COVZ), "predictable"), binomial, data = ba)
b3 <- summary(fa3)$coefficients[2, ]

# ── Summary ──────────────────────────────────────────────────────────────────
sink(file.path(OUT, "summary.txt"))
cat(sprintf("Tested autosomal peaks: %d; predictable: %d\n\n", nrow(d), sum(d$predictable)))
cat("Peak properties (median predictable vs non-predictable):\n"); print(prop_tab)
cat("\nJoint logistic model (OR per SD):\n"); print(joint)
show <- function(fam) {
  cat(sprintf("\n[%s]\n", fam))
  print(enr[family == fam, .(level, n_pred, pct_pred = round(pct_pred, 1),
                              pct_nonpred = round(pct_nonpred, 1),
                              OR_fisher = round(OR_fisher, 2), fdr_fisher = signif(fdr_fisher, 2),
                              OR_adj_full = round(OR_adj_full, 2), fdr_adj_full = signif(fdr_adj_full, 2))])
}
for (f in names(families)) show(f)
cat("\nCross-tissue, brain-active peaks (# of blood/adipose/liver also active):\n"); print(ct)
cat(sprintf("\nAmong brain-active peaks, active in >=1 non-brain tissue: OR_adj_full = %.2f (%.2f-%.2f), p = %.2g\n",
            exp(bc[1]), exp(bc[1] - 1.96 * bc[2]), exp(bc[1] + 1.96 * bc[2]), bc[4]))
cat(sprintf("Among brain-active peaks, active in all 3 non-brain tissues: OR_adj_full = %.2f (%.2f-%.2f), p = %.2g\n",
            exp(b3[1]), exp(b3[1] - 1.96 * b3[2]), exp(b3[1] + 1.96 * b3[2]), b3[4]))
sink()
cat(readLines(file.path(OUT, "summary.txt")), sep = "\n")
