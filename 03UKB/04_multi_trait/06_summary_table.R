## 06_summary_table.R
## Publication-style summary table (gt) of the multi-trait panel: sample size,
## λ_GC, #FDR / #Bonferroni peaks (raw and GC-deflated), and own-trait GWAS-locus
## enrichment (from 04_summary.R + 05_gwas_enrichment.R).
##
## gtsave() to PDF needs webshot2 + Chrome, which the HPC cluster lacks, so run this
## LOCALLY on copies of the two input TSVs:
##   Rscript 06_summary_table.R <results_dir>
## where <results_dir> holds summary_traits.tsv and enrichment/enrichment_summary.tsv.
## Writes <results_dir>/plots/summary_table.{pdf,html}.

suppressMessages({library(data.table); library(gt)})

args <- commandArgs(trailingOnly = TRUE)
RES  <- if (length(args)) args[1] else
  "<PROJECT_DIR>/03UKB/04_multi_trait/results"
OUT  <- file.path(RES, "plots")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

summ <- fread(file.path(RES, "summary_traits.tsv"))
enr  <- fread(file.path(RES, "enrichment", "enrichment_summary.tsv"))

meta <- data.table(
  trait = c("bmi", "height", "ldl", "hba1c", "crp", "reaction_time",
            "ad_proxy", "dementia", "null_perm"),
  label = c("BMI", "Height", "LDL cholesterol", "HbA1c", "C-reactive protein",
            "Reaction time", "AD-by-proxy", "All-cause dementia", "Permuted height"),
  group = c(rep("Quantitative traits", 6), rep("Dementia / Alzheimer's disease", 2),
            "Negative control"))

## enrichment row per trait: Bonferroni set, or FDR set when < 3 Bonferroni peaks
enr <- enr[!is.na(fold)]
enr[, pref := fifelse(set == "Bonferroni", 1L, 2L)]
enr <- enr[order(trait, pref)][, .SD[1], by = trait]
enr <- enr[, .(trait, enr_set = set, n_enr = n_sig, obs = pct_100kb_obs,
               null = pct_100kb_null, fold, p_perm)]

tab <- merge(meta, summ, by = "trait", all.x = TRUE)
tab <- merge(tab, enr, by = "trait", all.x = TRUE)
tab <- tab[match(meta$trait, trait)]
fmt_int <- function(x) formatC(x, format = "d", big.mark = ",")
tab[, n_lab := fifelse(is.na(n_case_analysed), fmt_int(n_analysed),
                       sprintf("%s (%s)", fmt_int(n_analysed), fmt_int(n_case_analysed)))]
tab[, p_lab := fifelse(is.na(p_perm), NA_character_,
               fifelse(p_perm <= 1.1e-4, "< 1e-4", formatC(p_perm, format = "g", digits = 2)))]
tab[, label := fifelse(!is.na(enr_set) & enr_set == "FDR", paste0(label, "†"), label)]

nperm_floor <- "Permutation p is bounded below by 1/(10,000 + 1)."

g <- tab[, .(group, label, n_lab, lambda_gc, n_fdr05, n_bonf05, n_bonf05_gc,
             obs, null, fold, p_lab)] |>
  gt(groupname_col = "group", rowname_col = "label") |>
  tab_header(
    title = "Predicted brain 5hmC associations across UK Biobank traits",
    subtitle = sprintf("2,057 ROSMAP elastic-net 5hmC models applied to up to %s white UKB participants",
                       fmt_int(max(tab$n_analysed, na.rm = TRUE)))) |>
  tab_spanner(label = "Significant peaks", columns = c(n_fdr05, n_bonf05, n_bonf05_gc)) |>
  tab_spanner(label = "Enrichment near same-trait GWAS loci", columns = c(obs, null, fold, p_lab)) |>
  cols_label(
    n_lab = "N (cases)", lambda_gc = md("&lambda;<sub>GC</sub>"),
    n_fdr05 = "FDR < 0.05", n_bonf05 = "Bonferroni", n_bonf05_gc = "Bonferroni (GC)",
    obs = md("Observed<br>% &le; 100 kb"), null = md("Null<br>% &le; 100 kb"),
    fold = "Fold", p_lab = md("p<sub>perm</sub>")) |>
  fmt_number(columns = lambda_gc, decimals = 2) |>
  fmt_number(columns = c(obs, null), decimals = 1) |>
  fmt_number(columns = fold, decimals = 1, pattern = "{x}×") |>
  sub_missing(missing_text = "—") |>
  tab_style(style = cell_text(weight = "bold"), locations = cells_body(columns = fold)) |>
  cols_width(label ~ px(165), n_lab ~ px(130), lambda_gc ~ px(55),
             c(n_fdr05, n_bonf05, n_bonf05_gc) ~ px(85),
             c(obs, null) ~ px(85), fold ~ px(60), p_lab ~ px(70)) |>
  tab_style(style = cell_text(whitespace = "nowrap"), locations = cells_body()) |>
  tab_style(style = cell_text(whitespace = "nowrap"), locations = cells_stub()) |>
  cols_align(align = "right", columns = -label) |>
  tab_style(style = cell_text(weight = "bold"), locations = cells_row_groups()) |>
  tab_style(style = cell_text(color = "grey45", style = "italic"),
            locations = cells_body(rows = group == "Negative control")) |>
  tab_style(style = cell_text(color = "grey45", style = "italic"),
            locations = cells_stub(rows = group == "Negative control")) |>
  tab_footnote("Participants analysed (phenotype, 5hmC prediction and covariates available; centres entering the meta-analysis).",
               locations = cells_column_labels(n_lab)) |>
  tab_footnote(md("Genomic inflation of peak-level meta-analysis z-scores; expected > 1 under polygenicity at this N."),
               locations = cells_column_labels(lambda_gc)) |>
  tab_footnote("After deflating each test statistic by λ (Devlin & Roeder 1999).",
               locations = cells_column_labels(n_bonf05_gc)) |>
  tab_footnote("Share of significant peaks whose midpoint lies within 100 kb of a GWAS-Catalog SNP for the same trait (GRCh38).",
               locations = cells_column_labels(obs)) |>
  tab_footnote("Mean over 10,000 random draws of the same number of non-significant peaks.",
               locations = cells_column_labels(null)) |>
  tab_footnote(nperm_floor, locations = cells_column_labels(p_lab)) |>
  tab_source_note(md(paste(
    "Bonferroni peaks used for enrichment; † FDR peaks used (< 3 Bonferroni peaks).",
    "Per-centre regression of trait on predicted 5hmC + sex, age, education, PC1–10; IVW fixed-effect meta across UKB assessment centres.",
    "Quantitative traits rank-inverse-normal transformed (BMI kept in kg/m²); binary traits logistic.",
    "Negative control: height permuted within assessment centre."))) |>
  opt_table_font(font = list(google_font("Source Sans 3"), default_fonts())) |>
  opt_footnote_marks(marks = "letters") |>
  tab_options(table.font.size = px(13), heading.title.font.size = px(17),
              heading.subtitle.font.size = px(13), footnotes.font.size = px(11),
              source_notes.font.size = px(11), data_row.padding = px(4),
              row_group.padding = px(5), table.border.top.color = "black",
              column_labels.border.bottom.color = "black",
              table_body.border.bottom.color = "black")

gtsave(g, file.path(OUT, "summary_table.html"))
## PDF: print the HTML with headless Chrome on a page sized to the table
## (gtsave's default letter page clips wide tables), then trim with pdfcrop.
pdf_f  <- file.path(OUT, "summary_table.pdf")
html_f <- normalizePath(file.path(OUT, "summary_table.html"))
b <- chromote::ChromoteSession$new()
b$Page$navigate(paste0("file://", html_f)); b$Page$loadEventFired(wait_ = TRUE)
Sys.sleep(1)                                   # let the web font load
dims <- b$Runtime$evaluate(
  "(() => { const r = document.querySelector('table').getBoundingClientRect();
            return JSON.stringify([r.width, r.height]); })()")$result$value
dims <- jsonlite::fromJSON(dims) / 96 + c(1, 4)     # px → inches; generous pad, pdfcrop trims
pdf <- b$Page$printToPDF(paperWidth = dims[1], paperHeight = dims[2],
                         marginTop = 0.2, marginBottom = 0.2, marginLeft = 0.2, marginRight = 0.2,
                         printBackground = TRUE, preferCSSPageSize = FALSE)
writeBin(jsonlite::base64_dec(pdf$data), pdf_f)
b$close()
if (nzchar(Sys.which("pdfcrop")))
  system2("pdfcrop", c("--margins", "8", shQuote(pdf_f), shQuote(pdf_f)), stdout = FALSE)
cat("Saved", pdf_f, "\n")
