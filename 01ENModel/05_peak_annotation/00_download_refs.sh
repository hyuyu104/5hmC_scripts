#!/bin/bash
# 00_download_refs.sh — download hg38 reference annotations (run on a LOGIN node; needs internet)
#   - Roadmap 15-state core ChromHMM (hg38 liftover) for 4 epigenomes:
#       E073 Brain dorsolateral prefrontal cortex (same region as ROSMAP 5hmC)
#       E062 Primary mononuclear cells from peripheral blood
#       E063 Adipose nuclei
#       E066 Liver
#   - UCSC hg38 CpG islands (cpgIslandExt)
#   - GENCODE v44 basic gene annotation (GRCh38)
# Usage: sh 00_download_refs.sh
set -euo pipefail

TASK=<PROJECT_DIR>/01ENModel/05_peak_annotation
REF=$TASK/ref
mkdir -p "$REF"
cd "$REF"

RM=https://egg2.wustl.edu/roadmap/data/byFileType/chromhmmSegmentations/ChmmModels/coreMarks/jointModel/final
for E in E073 E062 E063 E066; do
  f=${E}_15_coreMarks_hg38lift_mnemonics.bed.gz
  [ -s "$f" ] || curl -fsSLO "$RM/$f"
done

[ -s cpgIslandExt.txt.gz ] || \
  curl -fsSLO https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cpgIslandExt.txt.gz

GTF=gencode.v44.basic.annotation.gtf.gz
[ -s "$GTF" ] || \
  curl -fsSLO "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/$GTF"

ls -la "$REF"
for E in E073 E062 E063 E066; do
  echo "$E: $(zcat ${E}_15_coreMarks_hg38lift_mnemonics.bed.gz | head -1)"
done
