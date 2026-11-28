#!/usr/bin/env Rscript
# 02_annotate.R — genomic annotation of every autosomal 5hmC peak (hg38)
#   gene_feature : peak midpoint in Promoter (TSS ±2 kb) > 5'UTR > 3'UTR > Exon > Intron >
#                  Downstream (≤3 kb of gene end) > Distal intergenic   (GENCODE v44 basic)
#   cgi_context  : peak midpoint in CpG island > shore (≤2 kb) > shelf (2–4 kb) > open sea
#   <E>_state    : Roadmap 15-state ChromHMM state covering the most bp of the peak, for
#                  E073 (brain DLPFC), E062 (blood PBMC), E063 (adipose), E066 (liver)
#   <E>_active   : dominant state is active (TssA, TssAFlnk, TxFlnk, EnhG, Enh)
#   zhao_*       : peak is a differential 5hmC region for AD / Abeta / PHF-tau (Zhao et al.)
# Output: results/peak_annotation.tsv
suppressPackageStartupMessages({
  library(data.table); library(GenomicRanges); library(GenomicFeatures); library(txdbmaker)
})

BASE <- "<PROJECT_DIR>"
TASK <- file.path(BASE, "01ENModel/05_peak_annotation")
OUT  <- file.path(TASK, "results")
REF  <- file.path(TASK, "ref")
TISSUES <- c(E073 = "Brain DLPFC", E062 = "Blood PBMC", E063 = "Adipose", E066 = "Liver")

cat("== 02_annotate ==\n")
pk <- fread(file.path(OUT, "peak_features.tsv"))
gr <- GRanges(pk$peak_chr, IRanges(pk$peak_start + 1L, pk$peak_end))
mid <- resize(gr, 1, fix = "center")

# ── 1. Gene features (GENCODE v44 basic) ─────────────────────────────────────
cat("Building TxDb from GENCODE v44 basic...\n")
txdb <- suppressWarnings(suppressMessages(
  makeTxDbFromGFF(file.path(REF, "gencode.v44.basic.annotation.gtf.gz"), format = "gtf")))
std  <- paste0("chr", c(1:22, "X", "Y"))
tx   <- transcripts(txdb); tx <- tx[seqnames(tx) %in% std]
tss  <- resize(tx, 1, fix = "start")
prom <- suppressWarnings(trim(promoters(tx, upstream = 2000, downstream = 2000)))
u5   <- unlist(fiveUTRsByTranscript(txdb))
u3   <- unlist(threeUTRsByTranscript(txdb))
ex   <- exons(txdb)
intr <- unlist(intronsByTranscript(txdb))
gn   <- suppressMessages(genes(txdb))
down <- flank(gn, 3000, start = FALSE)

feat_order <- list(Promoter = prom, `5'UTR` = u5, `3'UTR` = u3, Exon = ex,
                   Intron = intr, Downstream = down)
gene_feature <- rep("Distal intergenic", length(mid))
for (f in rev(names(feat_order)))        # assign low priority first; higher overrides
  gene_feature[overlapsAny(mid, feat_order[[f]], ignore.strand = TRUE)] <- f
pk[, gene_feature := gene_feature]
d2t <- distanceToNearest(mid, tss, ignore.strand = TRUE)
pk[, dist_tss_kb := NA_real_]
pk[queryHits(d2t), dist_tss_kb := mcols(d2t)$distance / 1000]
pk[, overlaps_tss := overlapsAny(gr, tss, ignore.strand = TRUE)]
print(pk[, .N, by = gene_feature][order(-N)])

# ── 2. CpG island context (UCSC hg38 cpgIslandExt) ───────────────────────────
cat("CpG island context...\n")
cgi <- fread(file.path(REF, "cpgIslandExt.txt.gz"), header = FALSE)
cgi_gr <- reduce(GRanges(cgi$V2, IRanges(cgi$V3 + 1L, cgi$V4)))
cgi_gr <- cgi_gr[seqnames(cgi_gr) %in% std]
shore <- GenomicRanges::setdiff(
  reduce(c(flank(cgi_gr, 2000, start = TRUE), flank(cgi_gr, 2000, start = FALSE))), cgi_gr)
shelf <- GenomicRanges::setdiff(
  reduce(c(flank(cgi_gr, 4000, start = TRUE), flank(cgi_gr, 4000, start = FALSE))),
  reduce(c(cgi_gr, shore)))
cgi_context <- rep("Open sea", length(mid))
cgi_context[overlapsAny(mid, shelf)]  <- "Shelf"
cgi_context[overlapsAny(mid, shore)]  <- "Shore"
cgi_context[overlapsAny(mid, cgi_gr)] <- "Island"
pk[, cgi_context := cgi_context]
pk[, overlaps_cgi := overlapsAny(gr, cgi_gr)]
print(pk[, .N, by = cgi_context][order(-N)])

# ── 3. Roadmap ChromHMM (dominant state by bp) ───────────────────────────────
state_group <- c("1_TssA" = "Active TSS", "2_TssAFlnk" = "Active TSS",
                 "3_TxFlnk" = "Transcribed", "4_Tx" = "Transcribed", "5_TxWk" = "Transcribed",
                 "6_EnhG" = "Enhancer", "7_Enh" = "Enhancer",
                 "8_ZNF/Rpts" = "ZNF/repeats", "9_Het" = "Heterochromatin",
                 "10_TssBiv" = "Bivalent", "11_BivFlnk" = "Bivalent", "12_EnhBiv" = "Bivalent",
                 "13_ReprPC" = "Polycomb", "14_ReprPCWk" = "Polycomb", "15_Quies" = "Quiescent")
active_states <- c("1_TssA", "2_TssAFlnk", "3_TxFlnk", "6_EnhG", "7_Enh")

for (E in names(TISSUES)) {
  cat(sprintf("ChromHMM %s (%s)...\n", E, TISSUES[[E]]))
  seg <- fread(file.path(REF, sprintf("%s_15_coreMarks_hg38lift_mnemonics.bed.gz", E)),
               header = FALSE, select = 1:4, col.names = c("chr", "start", "end", "state"))
  stopifnot(all(seg$state %in% names(state_group)))
  sg   <- GRanges(seg$chr, IRanges(seg$start + 1L, seg$end))
  hits <- findOverlaps(gr, sg)
  ov   <- width(pintersect(gr[queryHits(hits)], sg[subjectHits(hits)]))
  dt   <- data.table(q = queryHits(hits), state = seg$state[subjectHits(hits)], bp = ov)
  agg  <- dt[, .(bp = sum(bp)), by = .(q, state)]
  dom  <- agg[agg[, .I[which.max(bp)], by = q]$V1]
  act  <- agg[state %in% active_states, .(bp_active = sum(bp)), by = q]
  st   <- rep(NA_character_, nrow(pk)); st[dom$q] <- dom$state
  fa   <- rep(0, nrow(pk));             fa[act$q] <- act$bp_active
  pk[, (paste0(E, "_state")) := st]
  pk[, (paste0(E, "_group")) := unname(state_group[st])]
  pk[, (paste0(E, "_active")) := !is.na(st) & st %in% active_states]
  pk[, (paste0(E, "_active_frac")) := fa / width]
  cat(sprintf("  unannotated (lifted-over gaps): %d; active: %d\n",
              sum(is.na(st)), sum(pk[[paste0(E, "_active")]])))
}

# Cross-tissue activity pattern (brain vs 3 non-brain tissues)
pk[, n_other_active := E062_active + E063_active + E066_active]
pk[, activity_pattern := fifelse(E073_active & n_other_active == 0, "Brain-only active",
                         fifelse(E073_active & n_other_active == 3, "Active in all 4",
                         fifelse(E073_active, "Brain + some other",
                         fifelse(n_other_active > 0, "Active elsewhere only", "Inactive in all 4"))))]
print(pk[, .N, by = activity_pattern])

# ── 4. Zhao et al. differential 5hmC regions ─────────────────────────────────
zfiles <- c(ad = "ad_2065", abeta = "abload_1770", tau = "phftau_2972")
for (z in names(zfiles)) {
  ids <- fread(file.path(BASE, "data/ROSMAP", sprintf("%sdhmr_zhao_nc.txt", zfiles[[z]])))[[1]]
  nm  <- paste0("zhao_", z)
  pk[, (nm) := peak_id %in% ids]
  cat(sprintf("%s: %d peaks flagged (of %d in file)\n", nm, sum(pk[[nm]]), length(ids)))
}

fwrite(pk, file.path(OUT, "peak_annotation.tsv"), sep = "\t")
cat(sprintf("Wrote %s\n", file.path(OUT, "peak_annotation.tsv")))
