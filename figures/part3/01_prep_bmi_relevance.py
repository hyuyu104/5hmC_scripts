# %%
# Data prep (Part 3) — annotate UKB BMI peaks with nearest BMI-GWAS-locus
#   distance and host-gene BMI flag. Dec 2026: reads the ~446k REGENIE run
#   (03UKB/05_ukb400k; override with HMC_UKB_RES). Writes bmi_peaks_annotated.tsv used by
#   02_fig4_*.py and 03_figS6_*.py. Python port of 03UKB/02_bmi_assoc/06_relevance.R.
#
# 2026-11-10: made identical to the R rules (the numbers quoted in the text):
#   * GWAS Catalog rows whose CHR_ID / CHR_POS hold several values ("1;2", "1 x 2") are
#     dropped (R: as.integer -> NA), not reduced to their first value;
#   * gene lists are split on "," ";" " - " " x " only and upper-cased (splitting on a bare
#     "-" or "x" broke names such as DMXL2 and DTX2P1-UPK3BP1-PMS2P11);
#   * peaks without a host gene get host_is_bmi_gene = NA (not False / not "NA");
#   * BH FDR fixed (the old cummin chain made every peak FDR-significant).
import os
import re
import numpy as np
import pandas as pd
from scipy import stats

BASE = os.environ.get("HMC_BASE", "<PROJECT_DIR>")
UKB = os.environ.get("HMC_UKB_RES", os.path.join(BASE, "03UKB/05_ukb400k/results"))  # Dec 2026 ~446k REGENIE run
OUT = os.path.join(UKB, "bmi_peaks_annotated.tsv")

# %%
# ---- BMI association per peak ----
assoc = pd.read_csv(os.path.join(UKB, "assoc", "assoc_bmi.tsv"), sep="\t")
assoc = assoc[assoc["p_meta"].notna()].sort_values("p_meta").reset_index(drop=True)
m = len(assoc)
assoc["fdr"] = stats.false_discovery_control(assoc["p_meta"])
assoc["bonf"] = (assoc["p_meta"] * m).clip(upper=1)
assoc["sig_bonf"] = assoc["bonf"] < 0.05
assoc["sig_fdr"] = assoc["fdr"] < 0.05
print(f"n tested = {m}, FDR<0.05 = {assoc['sig_fdr'].sum()}, "
      f"Bonf<0.05 = {assoc['sig_bonf'].sum()}")

# ---- peak coordinates + host gene ----
anno = pd.read_csv(os.path.join(BASE, "data/ROSMAP/hmc_gene_annotation.txt"), sep="\t")
anno["chr"] = pd.to_numeric(anno["peak_chr"].str.replace("chr", "", regex=False), errors="coerce")
anno["pos"] = (anno["peak_start"].astype(float) + anno["peak_end"].astype(float)) / 2
anno = anno[anno["chr"].between(1, 22)].drop_duplicates("peak_id")
df = assoc.merge(anno[["peak_id", "chr", "pos", "gene_name"]], on="peak_id", how="inner")
df["chr"] = df["chr"].astype(int)

# %%
# ---- GWAS-Catalog BMI loci (hg38) ----
g = pd.read_csv(os.path.join(BASE, "03UKB/02_bmi_assoc/results/gwas_bmi_assoc.tsv"),
                sep="\t", dtype=str, quoting=3)
bmi_genes = set()
for v in pd.concat([g["MAPPED_GENE"], g["REPORTED GENE(S)"]]).dropna():
    bmi_genes.update(t.strip().upper() for t in re.split(r"[,;]| - | x ", v))
bmi_genes = {t for t in bmi_genes if len(t) > 1 and t not in ("NR", "INTERGENIC")}
g = pd.DataFrame({"chr": pd.to_numeric(g["CHR_ID"], errors="coerce"),
                  "pos": pd.to_numeric(g["CHR_POS"], errors="coerce")}).dropna()
g = g[g["chr"].between(1, 22)]
spos = {int(c): np.sort(d["pos"].values) for c, d in g.groupby("chr")}
print(f"GWAS Catalog BMI SNPs (single-position, autosomal): {len(g)}; genes: {len(bmi_genes)}")


# %%
# ---- nearest BMI SNP distance per peak (same chromosome) ----
def nearest(c, mid):
    a = spos.get(int(c))
    if a is None or not len(a):
        return np.nan
    i = np.searchsorted(a, mid, side="right")
    return float(np.min(np.abs(a[max(i - 1, 0):i + 1] - mid)))


df["dist_nearest_bmi"] = [nearest(c, p) for c, p in zip(df["chr"], df["pos"])]
df["host_is_bmi_gene"] = pd.array(
    [pd.NA if pd.isna(gn) else gn.upper() in bmi_genes for gn in df["gene_name"]], dtype="boolean")

df.to_csv(OUT, sep="\t", index=False)
b = df[df["sig_bonf"]]
ns = df[~df["sig_fdr"]]
print("wrote", OUT)
print(f"Bonferroni peaks with a host gene: {b['gene_name'].notna().sum()}, known BMI gene: "
      f"{int(b['host_is_bmi_gene'].sum())}; non-FDR peaks with a host gene known: "
      f"{ns['host_is_bmi_gene'].mean():.3f}")
print(f"median distance kb: Bonferroni {b['dist_nearest_bmi'].median() / 1e3:.1f}, "
      f"non-FDR {ns['dist_nearest_bmi'].median() / 1e3:.1f}; Bonferroni within 100 kb "
      f"{(b['dist_nearest_bmi'] <= 1e5).mean():.2f}")
