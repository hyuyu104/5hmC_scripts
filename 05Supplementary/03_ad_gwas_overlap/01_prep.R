# Standardise the EUR AD GWAS summary statistics to one slim format for LDSC and SNP-level comparison:
#   SNP (rsID)  CHR  BP  A1 (effect)  A2  Z  P  N (effective N)
#   U_*  Uffelmann/Wightman 2026 Nature (PGC-ALZ3), GRCh37, rsID given
#   B_*  EADB/IGAP/PGC-ALZ consensus 2026 Nat Genet, GRCh38, rsID given
#   W21_* Wightman 2021 Nat Genet, GRCh37, no rsID -> mapped via U_main chr:pos + alleles
# BP is in each study's own build (B_* = GRCh38); cross-study matching is by rsID only.
suppressMessages(library(data.table))

base  <- "<PROJECT_DIR>/scratch/03_ad_gwas_overlap"
U_dir <- "<GWAS_DIR>/AD42951976"
B_dir <- "<GWAS_DIR>/AD42237039"
W_dir <- "<GWAS_DIR>/AD34493870"
setwd(base)
dir.create("prep", showWarnings = FALSE)

# Drop non-rs / non-finite rows and every copy of a duplicated rsID (multi-allelic sites), then write
out <- function(d, name) {
  d <- d[is.finite(Z) & is.finite(N) & grepl("^rs[0-9]+$", SNP)]
  d <- d[!(SNP %in% SNP[duplicated(SNP)])]
  d[, P := 2 * pnorm(-abs(Z))]
  fwrite(d, sprintf("prep/%s.tsv.gz", name), sep = "\t")
  cat(sprintf("%-12s %9d SNPs, median N %.0f, max N %.0f\n", name, nrow(d), median(d$N), max(d$N)))
  invisible(d)
}

read_u <- function(f) {
  d <- fread(cmd = paste("zcat", file.path(U_dir, f)),
             select = c("chromosome", "base_pair_location", "effect_allele", "other_allele",
                        "beta", "standard_error", "neff", "rsid"))
  d[, .(SNP = rsid, CHR = as.integer(chromosome), BP = as.integer(base_pair_location),
        A1 = toupper(effect_allele), A2 = toupper(other_allele), Z = beta / standard_error, N = neff)]
}
read_b <- function(g) {
  d <- fread(cmd = sprintf("zcat %s/%s/%s.tsv.gz", B_dir, g, g),
             select = c("chromosome", "base_pair_location", "effect_allele", "other_allele",
                        "beta", "standard_error", "rs_id", "Neff_total"))
  d[, .(SNP = rs_id, CHR = suppressWarnings(as.integer(chromosome)), BP = as.integer(base_pair_location),
        A1 = toupper(effect_allele), A2 = toupper(other_allele), Z = beta / standard_error, N = Neff_total)]
}

# ── Uffelmann 2026 (EUR, 23andMe excluded) ───────────────────────────────────
u_main <- out(read_u("main/combined/twent_combined_eur_neff0.6_nsumstats1.txt.gz"), "U_main")
out(read_u("main/case_control/twent_case_control_eur_neff0.6_nsumstats1.txt.gz"),  "U_cc")
out(read_u("new_cohorts/combined/newc_combined_eur_neff0.6_nsumstats1.txt.gz"),     "U_newc")
out(read_u("excl_ukb/combined/twent_xukbb_combined_eur_neff0.6_nsumstats1.txt.gz"), "U_xukbb")

# ── Nat Genet 2026 consensus (EUR) ───────────────────────────────────────────
out(read_b("GCST90704646"), "B_main")
out(read_b("GCST90704647"), "B_noproxy")
out(read_b("GCST90704648"), "B_nobiobank")

# ── Wightman 2021: rsID from U_main by GRCh37 chr:pos + unordered alleles ─────
key <- u_main[, .(CHR, BP, SNP, a = pmin(A1, A2), b = pmax(A1, A2))]
map_w <- function(d) {
  d[, `:=`(a = pmin(A1, A2), b = pmax(A1, A2))]
  m <- key[d, on = .(CHR, BP, a, b), nomatch = NULL]
  cat(sprintf("  W21 rsID mapping: %d / %d rows matched U_main\n", nrow(m), nrow(d)))
  m[, .(SNP, CHR, BP, A1, A2, Z, N)]
}
w <- fread(cmd = sprintf("zcat %s/GCST013196/GCST013196.tsv.gz", W_dir),
           select = c("chromosome", "base_pair_location", "effect_allele", "other_allele",
                      "beta", "standard_error", "N_effective"))
out(map_w(w[, .(CHR = as.integer(chromosome), BP = as.integer(base_pair_location),
                A1 = toupper(effect_allele), A2 = toupper(other_allele),
                Z = beta / standard_error, N = N_effective)]), "W21_xukbb")
w <- fread(cmd = sprintf("zcat %s/GCST013197/GCST013197.tsv.gz", W_dir),
           select = c("chromosome", "base_pair_location", "effect_allele", "other_allele", "z_score", "n"))
out(map_w(w[, .(CHR = as.integer(chromosome), BP = as.integer(base_pair_location),
                A1 = toupper(effect_allele), A2 = toupper(other_allele), Z = z_score, N = n)]), "W21_full")
cat("Done.\n")
