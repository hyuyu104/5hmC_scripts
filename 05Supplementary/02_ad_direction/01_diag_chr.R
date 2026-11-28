# Per-chromosome diagnostic: why do AD directions differ between the summary-stat 5WAS
# (OTTERS weights x Bellenguez2022 GWAS) and the individual-level ADSP analysis
# (02b EN weights x ADSP genotypes)?
#
# For every 02b peak on chromosome CHR and every prediction model
# (EN, P0.001, P0.05, lassosum, SDPR, PRScs) this records:
#   - SNP counts: model SNPs, in ROSMAP panel, in GWAS (allele-matched), shared with EN,
#     used by OTTERS TWAS, and (EN only) available in ADSP WGS as used by 02ADSP prediction
#   - TWAS Z recomputed here (FUSION: w'z / sqrt(w'Rw), ROSMAP LD) -> validates vs OTTERS
#     FUSION_Z and gives the EN model's own summary-stat Z on the same GWAS
#   - correlation of each model's predicted 5hmC (GReX) with the EN GReX in ROSMAP 871
# Env: SLURM_ARRAY_TASK_ID = chromosome
suppressMessages(library(data.table))

CHR <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))
stopifnot(!is.na(CHR), CHR >= 1L, CHR <= 22L)

base    <- "<PROJECT_DIR>"
out_dir <- file.path(base, "05Supplementary/02_ad_direction/results/chr")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
model_dir <- file.path(base, "01ENModel/02b_EN_ROSMAP/results/models")
w_dir     <- file.path(base, "04SummStats/03_train_otters/results/rosmap", paste0("chr", CHR))
twas_dir  <- file.path(base, "04SummStats/06_twas/results/Bellenguez2022/rosmap", paste0("chr", CHR))
gwas_f    <- file.path(base, "04SummStats/05_gwas_harmonize/results/Bellenguez2022.zscore.txt")
panel     <- file.path(base, "04SummStats/02_ld_reference/results/rosmap_chr", paste0("chr", CHR))
OTTERS    <- c("P0.001", "P0.05", "lassosum", "SDPR", "PRScs")
vcf <- sprintf("<ADSP_GENO_DIR>/gcad.qc.compact_filtered.r4.wgs.36361.GATK.2023.06.06%sbiallelic.genotypes.chr%d.ALL.vcf.bgz",
               if (CHR == 19L) ".v2." else ".", CHR)

# ── 1. EN models (02b; the exact models 02ADSP applied) ──────────────────────
mf <- list.files(model_dir, sprintf("^C%02dP.*_elastic_net_model\\.tsv$", CHR), full.names = TRUE)
if (!length(mf)) { cat("no EN models on chr", CHR, "\n"); quit(status = 0) }
en <- rbindlist(lapply(mf, fread))[model_component == "snp"]
en[, `:=`(POS = as.integer(sub(".*:", "", sub("_.*", "", feature))),
          A1  = toupper(sub(".*_", "", feature)))]
en <- en[, .(TargetID = peak_id, POS, A1, ES = coefficient)]

bim <- fread(paste0(panel, ".bim"), col.names = c("chr", "snp", "cm", "POS", "b1", "b2"))
en  <- merge(en, bim[, .(POS, b1, b2)], by = "POS", all.x = TRUE)
en[, A2 := fifelse(A1 == b1, b2, fifelse(A1 == b2, b1, NA_character_))][, c("b1", "b2") := NULL]

# ── 2. OTTERS weights + OTTERS TWAS output ───────────────────────────────────
W <- list(EN = en)
for (m in OTTERS) {
  f <- file.path(w_dir, paste0(m, ".txt"))
  W[[m]] <- if (file.exists(f)) fread(f)[ES != 0, .(TargetID, POS, A1, A2, ES)] else
    data.table(TargetID = character(), POS = integer(), A1 = character(), A2 = character(), ES = numeric())
}
tw <- rbindlist(lapply(OTTERS, function(m) {
  f <- file.path(twas_dir, paste0(m, ".txt"))
  if (!file.exists(f)) return(NULL)
  fread(f)[, .(TargetID, model = m, n_twas_otters = n_snps, Z_otters = FUSION_Z)]
}))

# ── 3. GWAS (chr subset) ─────────────────────────────────────────────────────
gw <- fread(cmd = sprintf("awk -F'\\t' 'NR==1 || $1==%d' %s", CHR, gwas_f))
gw <- gw[!duplicated(POS), .(POS, gA1 = A1, gA2 = A2, gZ = Zscore)]

# ── 4. ADSP site availability for EN SNPs (mirrors 02ADSP/03_predict_chr.R) ─
reg <- tempfile(fileext = ".txt")
fwrite(data.table(paste0("chr", CHR), sort(unique(en$POS)), sort(unique(en$POS))),
       reg, sep = "\t", col.names = FALSE)
adsp <- fread(cmd = sprintf("bcftools view -G -R %s %s 2>/dev/null | bcftools query -f '%%POS\\t%%REF\\t%%ALT\\n'", reg, vcf),
              header = FALSE, col.names = c("POS", "REF", "ALT"), colClasses = c("integer", "character", "character"))
unlink(reg)
adsp <- adsp[!duplicated(POS)]              # 03_predict keeps the first row per POS
en_adsp <- merge(en, adsp, by = "POS", all.x = TRUE)
en_adsp[, in_adsp := !is.na(REF) & (A1 == toupper(REF) | A1 == toupper(ALT))]
setkey(en_adsp, TargetID)

# ── 5. Per peak ──────────────────────────────────────────────────────────────
peaks <- sort(unique(en$TargetID))
res <- vector("list", length(peaks))
for (i in seq_along(peaks)) {
  pid <- peaks[i]
  ws  <- lapply(W, function(d) d[TargetID == pid])
  ws$EN_adsp <- en_adsp[.(pid)][in_adsp == TRUE, .(TargetID, POS, A1, A2, ES)]
  allpos <- unique(unlist(lapply(ws, `[[`, "POS")))
  snps <- bim[POS %in% allpos, snp]
  if (!length(snps)) next

  sl <- tempfile(); pref <- tempfile()
  writeLines(snps, sl)
  system(sprintf("plink --bfile %s --extract %s --recode A --out %s --silent", panel, sl, pref))
  raw <- fread(paste0(pref, ".raw"))
  unlink(c(sl, list.files(dirname(pref), paste0("^", basename(pref)), full.names = TRUE)))
  G <- as.matrix(raw[, -(1:6)])
  cpos <- as.integer(sub(".*:", "", sub("_[^_]*$", "", colnames(G))))
  ccnt <- toupper(sub(".*_", "", colnames(G)))
  G <- apply(G, 2, function(x) { x[is.na(x)] <- mean(x, na.rm = TRUE); x })
  sdv <- apply(G, 2, sd); okc <- is.finite(sdv) & sdv > 0
  Gs <- scale(G[, okc, drop = FALSE]); cpos <- cpos[okc]; ccnt <- ccnt[okc]

  score <- function(w) {                   # align weights to counted allele, score GReX + TWAS Z
    j <- match(w$POS, cpos)
    s <- fifelse(w$A1 == ccnt[j], 1, fifelse(w$A2 == ccnt[j], -1, NA_real_))
    k <- !is.na(j) & !is.na(s)
    j <- j[k]; b <- w$ES[k] * s[k]
    grex <- if (length(j)) as.vector(Gs[, j, drop = FALSE] %*% b) else rep(NA_real_, nrow(Gs))
    g <- gw[match(cpos[j], gw$POS)]
    zs <- fifelse(g$gA1 == ccnt[j] & g$gA2 != ccnt[j], 1,
                  fifelse(g$gA2 == ccnt[j], -1, NA_real_)) * g$gZ
    q <- !is.na(zs)
    Z <- if (sum(q) > 0) {
      gq <- as.vector(Gs[, j[q], drop = FALSE] %*% b[q])
      sum(b[q] * zs[q]) / sqrt(var(gq))
    } else NA_real_
    list(n_panel = length(j), n_gwas = sum(q), Z = Z, grex = grex)
  }
  sc <- lapply(ws, score)
  en_pos <- ws$EN$POS
  res[[i]] <- rbindlist(lapply(names(ws), function(m) data.table(
    TargetID = pid, model = m,
    n_weights   = nrow(ws[[m]]),
    n_in_panel  = sc[[m]]$n_panel,
    n_in_gwas   = sc[[m]]$n_gwas,
    n_shared_EN = sum(ws[[m]]$POS %in% en_pos),
    n_in_adsp   = if (m == "EN") nrow(ws$EN_adsp) else NA_integer_,
    Z_recomp    = sc[[m]]$Z,
    r_grex_EN   = suppressWarnings(cor(sc[[m]]$grex, sc$EN$grex)))))
}
res <- rbindlist(res)
res <- merge(res, tw, by = c("TargetID", "model"), all.x = TRUE)
fwrite(res, file.path(out_dir, sprintf("diag_chr%02d.tsv", CHR)), sep = "\t")
cat(sprintf("chr%d: %d peaks, %d rows\n", CHR, length(peaks), nrow(res)))
