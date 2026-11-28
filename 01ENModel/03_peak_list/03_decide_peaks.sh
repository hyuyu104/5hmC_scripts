#!/usr/bin/env bash
# ============================================================
# 03_decide_peaks.sh
# Populate data/01_en_peaks with the chosen EN training run.
# Soft-links model and normalization files; copies selected_peaks.tsv.
#
# CONFIGURE: set SOURCE to "02a" or "02b" below.
#   02a  MAP-train / ROS held-out test  (cross-study; stricter thresholds)
#   02b  All 871 ROSMAP (production models; lenient cv-R² threshold)
# ============================================================

SOURCE="02a"   # <-- change to "02a" or "02b"

# ── paths ────────────────────────────────────────────────────
WKDIR="<PROJECT_DIR>"
OUT_DIR="${WKDIR}/data/01_en_peaks"

if [[ "$SOURCE" == "02a" ]]; then
    SRC_DIR="${WKDIR}/01ENModel/02a_EN_MAP"
elif [[ "$SOURCE" == "02b" ]]; then
    SRC_DIR="${WKDIR}/01ENModel/02b_EN_ROSMAP"
else
    echo "ERROR: SOURCE must be '02a' or '02b'" >&2
    exit 1
fi

echo "Source: ${SOURCE}  ->  ${SRC_DIR}"

# ── reset output directory ───────────────────────────────────
if [[ -d "$OUT_DIR" ]]; then
    echo "Clearing existing ${OUT_DIR} ..."
    rm -rf "$OUT_DIR"
fi
mkdir -p "$OUT_DIR"

# ── soft links ───────────────────────────────────────────────
# Per-peak coefficient TSVs
ln -s "${SRC_DIR}/results/models"   "${OUT_DIR}/models"

# Per-batch norm RDS files (col_mean / col_sd per SNP)
ln -s "${SRC_DIR}/results/batches"  "${OUT_DIR}/batches"

# ── copy selected peaks (small) ──────────────────────────────
cp "${SRC_DIR}/results/summary/selected_peaks.tsv" "${OUT_DIR}/selected_peaks.tsv"

# ── record which source was used ─────────────────────────────
echo "$SOURCE" > "${OUT_DIR}/source.txt"

echo "Done. ${OUT_DIR}:"
ls -lh "$OUT_DIR"
