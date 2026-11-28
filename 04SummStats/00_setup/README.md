# 00_setup — OTTERS toolchain

Installs OTTERS + PRS-CS + SDPR + lassosum on the HPC cluster and verifies them with an
end-to-end smoke test on the bundled Example (chromosome 4).

## Scripts

| Script | Purpose |
|---|---|
| `env.sh` | **Sourced** by every later stage. Sets tool paths, activates the `otters` conda env, loads PLINK + R, exports SDPR's `LD_LIBRARY_PATH` and single-thread MKL/OMP settings. |
| `01_install_tools.sh` | Clone repos, create the `otters` conda env, install lassosum + fdrtool, verify SDPR. Idempotent. |
| `02_smoke_test.sh` | Run `training.py` + `testing.py` on the OTTERS Example to confirm the full toolchain works. |

Run on an HPC login/compute node:
```bash
sh 01_install_tools.sh
sh 02_smoke_test.sh        # expect "SMOKE TEST PASSED"
```

## Installed layout (`tools/`)

```
tools/OTTERS    training.py, testing.py, imputing.py, acat.R, Example/
tools/PRScs     PRS-CS (uses the otters env python)
tools/SDPR      precompiled `SDPR` binary + MKL/ + gsl/  (no compilation needed)
```

The `otters` conda env is **separate from `iqtl`** on purpose — OTTERS pins old
pandas/scipy/numpy/pysam (1.4.4 / 1.7.3 / 1.21.5 / 0.19.1) that would otherwise clobber
the shared `iqtl` env. `htslib` in the env provides `bgzip`/`tabix`.

## OTTERS interface facts (verified from the installed repo — these drive later stages)

These were confirmed by reading `tools/OTTERS/example.sh` and `README.md`, and they
**correct/refine the plan**:

1. **Stage I (`training.py`) `--models` token is `PT,lassosum,SDPR,PRScs`** (P+T is one
   token here). It also needs **`--lassosum_ld_blocks=EUR.hg38`** (Berisa–Pickrell EUR
   hg38 blocks; matches our ancestry and build).
2. **Stage II (`testing.py`)/`imputing.py` `--models` token is
   `P0.001,P0.05,lassosum,SDPR,PRScs`** — P+T expands to **two** models (p<0.001 and
   p<0.05). So the ACAT-O omnibus in `06_twas` combines **five** per-peak p-values, not
   four. Benchmark/TWAS scripts must use these five testing-stage model names.
3. **SDPR** requires `export LD_LIBRARY_PATH=...:$SDPR_DIR/MKL/lib:$SDPR_DIR/gsl/lib`
   and single-thread MKL/OMP/NUMEXPR env vars (all in `env.sh`).
4. **LD reference** is supplied per run via `--geno_dir` (PLINK bfile by default, or
   `--geno_type=vcf`). OTTERS builds the per-gene LD internally — we do **not** need
   SDPR's external HapMap3 reference panel.
5. `--r2` is the LD-clumping threshold for Stage I (example uses `0.99`).
6. There is a `prepare.py`, but `training.py` performs preparation internally; the
   example calls `training.py` directly on the raw sst + geno. No separate prepare step.

## Output formats (confirmed from the passing smoke test — drive Tasks 6–10)

- **Stage I training weights** — one file per model in `<out_dir>/`:
  `P0.001.txt`, `P0.05.txt`, `lassosum.txt`, `SDPR.txt`, `PRScs.txt`.
  Columns: `CHROM  POS  A1  A2  TargetID  ES`  (A1 = effect allele, `ES` = SNP weight).
- **Stage II TWAS** — one file per model in `<out_dir>/`, same five names.
  Columns: `CHROM  GeneStart  GeneEnd  TargetID  n_snps  FUSION_Z  FUSION_PVAL`.
  → the TWAS p-value column is **`FUSION_PVAL`** (ACAT-O in `06_twas` reads this).
- OTTERS ships `acat.R` (uses the `ACAT` R package on `FUSION_PVAL`); our `06_twas`
  uses an equivalent dependency-free Cauchy combination over the five models.
