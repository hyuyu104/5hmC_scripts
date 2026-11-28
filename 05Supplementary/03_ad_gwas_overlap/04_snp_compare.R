# SNP- and locus-level comparison of GWAS pairs (matched by rsID, alleles harmonised to set a).
# For each pair (a always a GRCh37 set, so locus windows use a's GRCh37 positions):
#   - variant overlap (rsID shared, allele-harmonised)
#   - z-score correlation: all shared SNPs, and "null" SNPs (P > 0.05 in both; truncation attenuates
#     it, so it is a rough cross-check of the LDSC gcov_int sample-overlap estimate only)
#   - sign concordance / replication of a's genome-wide significant (GWS) SNPs in b
#   - loci: greedy +/-500 kb clumping of GWS SNPs (shared SNPs only); a locus is "shared" if the
#     other GWAS has any GWS SNP within +/-500 kb of the lead
suppressMessages(library(data.table))
setwd("<PROJECT_DIR>/scratch/03_ad_gwas_overlap")
dir.create("results", showWarnings = FALSE)
GWS <- 5e-8; WIN <- 5e5

pairs <- list(c("U_main", "B_main"), c("U_main", "B_noproxy"), c("U_main", "B_nobiobank"),
              c("U_cc", "B_noproxy"), c("U_xukbb", "B_main"),
              c("U_newc", "B_main"), c("U_newc", "B_nobiobank"),
              c("W21_xukbb", "B_main"), c("W21_full", "U_main"), c("W21_full", "B_main"))

cache <- list()
load_set <- function(s) {
  if (is.null(cache[[s]])) cache[[s]] <<- fread(sprintf("prep/%s.tsv.gz", s),
                                                select = c("SNP", "CHR", "BP", "A1", "A2", "Z"))
  cache[[s]]
}

harmonise <- function(a, b) {
  m <- merge(a, b, by = "SNP", suffixes = c(".a", ".b"))
  m[, flip := fifelse(A1.a == A1.b & A2.a == A2.b, 1, fifelse(A1.a == A2.b & A2.a == A1.b, -1, NA_real_))]
  list(n_rs = nrow(m), m = m[!is.na(flip)][, Z.b := Z.b * flip])
}

clump <- function(d, z) {  # d: CHR, BP, z column; returns lead rows (strongest |Z| first)
  d <- d[2 * pnorm(-abs(get(z))) < GWS][order(-abs(get(z)))]
  leads <- d[0]
  while (nrow(d)) {
    top <- d[1]; leads <- rbind(leads, top)
    d <- d[!(CHR == top$CHR & abs(BP - top$BP) <= WIN)]
  }
  leads
}
has_gws_near <- function(leads, d, z) {
  g <- d[2 * pnorm(-abs(get(z))) < GWS]
  vapply(seq_len(nrow(leads)), function(i)
    g[CHR == leads$CHR[i] & abs(BP - leads$BP[i]) <= WIN, .N] > 0, logical(1))
}

res <- rbindlist(lapply(pairs, function(p) {
  a <- load_set(p[1]); b <- load_set(p[2]); h <- harmonise(a, b); m <- h$m
  m[, `:=`(P.a = 2 * pnorm(-abs(Z.a)), P.b = 2 * pnorm(-abs(Z.b)))]
  gw <- m[P.a < GWS]
  null <- m[P.a > 0.05 & P.b > 0.05]
  # loci on shared SNPs, GRCh37 positions of set a
  d <- m[, .(SNP, CHR = CHR.a, BP = BP.a, Z.a, Z.b)]
  la <- clump(d, "Z.a"); lb <- clump(d, "Z.b")
  la[, in_b := has_gws_near(la, d, "Z.b")]; lb[, in_a := has_gws_near(lb, d, "Z.a")]
  if (identical(p, c("U_main", "B_main")))
    fwrite(rbind(la[, .(lead_from = p[1], SNP, CHR, BP, Z.a, Z.b, gws_both = in_b)],
                 lb[, .(lead_from = p[2], SNP, CHR, BP, Z.a, Z.b, gws_both = in_a)]),
           sprintf("results/loci_%s_vs_%s.tsv", p[1], p[2]), sep = "\t")
  data.table(a = p[1], b = p[2], n_a = nrow(a), n_b = nrow(b), n_rsid_shared = h$n_rs,
             n_harmonised = nrow(m), pct_of_a = round(100 * nrow(m) / nrow(a), 1),
             pct_of_b = round(100 * nrow(m) / nrow(b), 1),
             r_z_all = round(cor(m$Z.a, m$Z.b), 3), r_z_null = round(cor(null$Z.a, null$Z.b), 3),
             n_gws_a = nrow(gw), pct_gws_a_same_sign = round(100 * mean(sign(gw$Z.a) == sign(gw$Z.b)), 1),
             pct_gws_a_p05_b = round(100 * mean(gw$P.b < 0.05 & sign(gw$Z.a) == sign(gw$Z.b)), 1),
             pct_gws_a_gws_b = round(100 * mean(gw$P.b < GWS), 1),
             loci_a = nrow(la), loci_a_gws_in_b = sum(la$in_b),
             loci_b = nrow(lb), loci_b_gws_in_a = sum(lb$in_a))
}))
fwrite(res, "results/snp_locus_overlap.tsv", sep = "\t")
options(width = 250); print(res)
cat("Done.\n")
